"""Passo final: coloca a nuvem de pontos de temperatura na casca com krigagem
ordinaria (OI), nivel a nivel - substitui o nearest-neighbor do ESMF
(interpolate_esmf.py, removido) por uma suavizacao de verdade.

Cada ponto da nuvem (point_cloud.py) e atribuido ao nivel de pressao da casca
mais proximo (point_cloud.assign_to_levels, log-p). Para cada nivel com pontos
suficientes (config.KRIGING_MIN_POINTS), ajusta um variograma
(config.KRIGING_VARIOGRAM_MODEL) e krига a grade inteira da casca em
coordenadas Mercator (metros, dp.grid_axes()) - a grade real do WRF, nao uma
aproximacao em graus de lon/lat. A variancia de krigagem sai de graca do
pykrige e vira a medida de incerteza da interpolacao (a que a proposta
original pedia).

Analise final (temperature_analysis_K): mistura a krigagem com o background do
WRF ponderada pela confianca (1 - variancia/patamar_do_variograma), em vez de
usar a krigagem "pura" em toda a celula do nivel. Sem isso, longe de qualquer
observacao a krigagem so extrapola (tende a media dos dados usados), criando
um efeito "olho de boi"/bolha em volta de estacoes isoladas - exatamente o
artefato que o projeto inteiro queria evitar do 3DVAR. Com a mistura, o
resultado tende ao background (fisicamente coerente) conforme a confianca cai,
que e como um incremento de assimilacao de verdade se comporta.

config.USE_MODEL_BACKGROUND liga/desliga essa mistura. Desligado (modo de
teste/diagnostico), temperature_analysis_K vira a krigagem pura das
observacoes - nenhum valor do modelo entra em lugar nenhum - e niveis que nao
tiverem observacao suficiente pra krigar ficam de fora (NaN) em vez de cair no
background. Serve pra enxergar, sem "photoshop" do modelo, onde a cobertura
real de observacoes sustenta a analise sozinha.
"""

import numpy as np
import xarray as xr
from pykrige.ok import OrdinaryKriging

from pseudo_obs import config, point_cloud
from pseudo_obs.domain_mask import DomainProjection


def _dedupe_by_cell(x_pts, y_pts, temp_pts, cell_size):
    """Agrupa pontos que caem na mesma celula (tamanho da propria grade do WRF)
    e usa a media - evita pontos quase duplicados (ex.: pixel GOES bem em cima
    de uma estacao) deixarem a matriz de krigagem mal condicionada, e reduz
    ainda mais a densidade de fontes muito finas (satelite) sem perder
    informacao real (a grade final so tem essa resolucao mesmo)."""
    key_x = np.round(x_pts / cell_size).astype(np.int64)
    key_y = np.round(y_pts / cell_size).astype(np.int64)
    keys = key_x * np.int64(1_000_003) + key_y
    _, inverse, counts = np.unique(keys, return_inverse=True, return_counts=True)
    sum_x = np.bincount(inverse, weights=x_pts)
    sum_y = np.bincount(inverse, weights=y_pts)
    sum_t = np.bincount(inverse, weights=temp_pts)
    return sum_x / counts, sum_y / counts, sum_t / counts


def krige_level(lat_pts, lon_pts, temp_pts, dp, grid_x, grid_y, anisotropy_angle=0.0):
    x_pts, y_pts = dp.to_projected_xy(lat_pts, lon_pts)
    x_pts, y_pts, temp_pts = _dedupe_by_cell(x_pts, y_pts, temp_pts, cell_size=dp.dx)
    if len(x_pts) < config.KRIGING_MIN_POINTS:
        raise RuntimeError(
            f"apos agrupar pontos na mesma celula, sobraram so {len(x_pts)} "
            f"posicoes distintas (< {config.KRIGING_MIN_POINTS})"
        )
    ok = OrdinaryKriging(
        x_pts, y_pts, temp_pts,
        variogram_model=config.KRIGING_VARIOGRAM_MODEL,
        anisotropy_scaling=config.KRIGING_ANISOTROPY_SCALING,
        anisotropy_angle=anisotropy_angle,
        verbose=False, enable_plotting=False,
    )
    z, variance = ok.execute(
        "grid", grid_x, grid_y, backend="C",
        n_closest_points=min(config.KRIGING_N_CLOSEST_POINTS, len(x_pts) - 1),
    )
    z = np.asarray(z)
    variance = np.asarray(variance)

    # Guarda de sanidade: o ajuste automatico de variograma do pykrige pode
    # divergir numericamente (matriz mal condicionada, poucos pontos quase
    # colineares etc.) sem levantar excecao - so devolve variancia absurda
    # (as vezes ate negativa, o que e fisicamente impossivel). Trata isso como
    # falha, igual a uma excecao, pra cair no fallback de so-background.
    if not np.isfinite(z).all() or not np.isfinite(variance).all():
        raise RuntimeError("campo ou variancia de krigagem com valores nao finitos")
    if variance.min() < -1.0 or variance.max() > 1e4:
        raise RuntimeError(
            f"variancia de krigagem fora da faixa fisica plausivel "
            f"(min={variance.min():.3g}, max={variance.max():.3g} K^2)"
        )
    variance = np.clip(variance, 0.0, None)

    sill_total = float(ok.variogram_model_parameters[0] + ok.variogram_model_parameters[2])
    return z, variance, sill_total


def interpolate_temperature(cloud, dp, casca_lat, casca_lon, n_levels, background,
                             wind_angle_deg=None):
    ny, nx = casca_lat.shape

    temperature_kriged = np.full((n_levels, ny, nx), np.nan, dtype=np.float32)
    if config.USE_MODEL_BACKGROUND:
        temperature_analysis = background.copy().astype(np.float32)
    else:
        # Modo de teste: sem background nenhum entrando na analise - fica NaN
        # onde a krigagem nao rodar (ver "continue"/"except" abaixo).
        temperature_analysis = np.full((n_levels, ny, nx), np.nan, dtype=np.float32)
    kriging_variance = np.full((n_levels, ny, nx), np.nan, dtype=np.float32)
    confidence_weight = np.zeros((n_levels, ny, nx), dtype=np.float32)
    n_obs_used = np.zeros(n_levels, dtype=int)
    level_kriged = np.zeros(n_levels, dtype=bool)

    if len(cloud) == 0:
        return (temperature_kriged, temperature_analysis, kriging_variance,
                confidence_weight, n_obs_used, level_kriged)

    # level_idx ja vem calculado de point_cloud.build_point_cloud (assign_to_levels
    # por coluna) - fonte unica, nao recalcula aqui.
    level_idx_per_point = cloud["level_idx"].values
    grid_x, grid_y = dp.grid_axes()

    for lv in range(n_levels):
        sel = level_idx_per_point == lv
        n_pts = int(sel.sum())
        n_obs_used[lv] = n_pts
        if n_pts < config.KRIGING_MIN_POINTS:
            continue

        lat_pts = cloud["lat"].values[sel]
        lon_pts = cloud["lon"].values[sel]
        temp_pts = cloud["temperature_K"].values[sel]

        angle = float(wind_angle_deg[lv]) if wind_angle_deg is not None else 0.0
        try:
            z, variance, sill_total = krige_level(
                lat_pts, lon_pts, temp_pts, dp, grid_x, grid_y, anisotropy_angle=angle
            )
        except Exception as exc:
            fallback = "mantendo so o background" if config.USE_MODEL_BACKGROUND else "nivel fica sem dado (NaN)"
            print(f"  aviso: krigagem falhou no nivel eta {lv} ({exc}); {fallback} nesse nivel")
            continue

        # confianca: 1 perto da observacao (variancia baixa), 0 no patamar do
        # variograma (tao longe da obs que a krigagem so reflete a media - dai
        # o resultado deve tender ao background, nao a essa extrapolacao).
        weight = np.clip(1.0 - variance / sill_total, 0.0, 1.0) if sill_total > 0 else np.ones_like(variance)

        if config.USE_MODEL_BACKGROUND:
            # celulas sem background (niveis "de preenchimento" da casca, acima da
            # pressao de superficie real do WRF em qualquer coluna): nao ha o que
            # misturar, usa a krigagem pura ali em vez de propagar NaN.
            bg_lv = background[lv]
            no_background = np.isnan(bg_lv)
            weight = np.where(no_background, 1.0, weight)
            bg_lv_safe = np.where(no_background, 0.0, bg_lv)
            temperature_analysis[lv] = weight * z + (1.0 - weight) * bg_lv_safe
        else:
            # Modo de teste: krigagem pura, nenhum valor do modelo entra aqui -
            # e mascara (NaN) onde a confianca e desprezivel, senao a krigagem
            # preencheria a grade inteira mesmo sem observacao nenhuma por perto
            # (o variograma exponencial nunca zera a confianca de verdade).
            temperature_analysis[lv] = np.where(
                weight > config.MIN_CONFIDENCE_NO_BACKGROUND, z, np.nan
            )

        temperature_kriged[lv] = z
        kriging_variance[lv] = variance
        confidence_weight[lv] = weight
        level_kriged[lv] = True

    return (temperature_kriged, temperature_analysis, kriging_variance,
            confidence_weight, n_obs_used, level_kriged)


def build_pseudo_obs(dp=None):
    casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
    casca_lat = casca["lat"].values
    casca_lon = casca["lon"].values
    eta = casca["eta"].values
    pressure_hpa_3d = casca["pressure_hpa"].values
    pressure_hpa_mean = casca["pressure_hpa_mean"].values
    temperature_background_k = casca["temperature_background_K"].values
    wind_angle_deg = casca["wind_angle_deg"].values
    casca.close()

    n_levels = pressure_hpa_3d.shape[0]

    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)

    cloud = point_cloud.build_point_cloud(dp, casca_lat, casca_lon, pressure_hpa_3d)
    (temperature_kriged, temperature_analysis, kriging_variance,
     confidence_weight, n_obs_used, level_kriged) = interpolate_temperature(
        cloud, dp, casca_lat, casca_lon, n_levels, temperature_background_k,
        wind_angle_deg=wind_angle_deg,
    )

    out = xr.Dataset(
        data_vars={
            "pressure_hpa": (
                ("level", "south_north", "west_east"), pressure_hpa_3d,
                {"units": "hPa", "description": "Pressao real por coluna (copiada da casca)"},
            ),
            "temperature_background_K": (
                ("level", "south_north", "west_east"), temperature_background_k,
            ),
            "temperature_kriged_K": (
                ("level", "south_north", "west_east"), temperature_kriged,
            ),
            "temperature_analysis_K": (
                ("level", "south_north", "west_east"), temperature_analysis,
            ),
            "kriging_variance": (
                ("level", "south_north", "west_east"), kriging_variance,
            ),
            "confidence_weight": (
                ("level", "south_north", "west_east"), confidence_weight,
            ),
            "n_obs_used": ("level", n_obs_used),
            "level_kriged": ("level", level_kriged),
        },
        coords={
            "level": ("level", np.arange(n_levels)),
            "eta": ("level", eta),
            "pressure_hpa_mean": ("level", pressure_hpa_mean, {
                "units": "hPa",
                "description": "Media da pressao no dominio, so para referencia/rotulagem - "
                                "a pressao real varia por coluna, ver pressure_hpa",
            }),
            "wind_angle_deg": ("level", wind_angle_deg, {
                "units": "degrees",
                "description": "Angulo do vento medio (uvmet) usado como anisotropy_angle "
                                "na krigagem desse nivel - graus anti-horario a partir do Leste",
            }),
            "lat": (("south_north", "west_east"), casca_lat),
            "lon": (("south_north", "west_east"), casca_lon),
        },
        attrs={
            "description": (
                "Pseudo-observacao de temperatura: temperature_analysis_K e o produto "
                "final (background WRF + krigagem por nivel, misturados pela confianca "
                "1-variancia/patamar); temperature_kriged_K e a krigagem crua, sem "
                "mistura, mantida para diagnostico. Niveis sao os eta nativos do WRF "
                "(nao um eixo de pressao emprestado)."
                if config.USE_MODEL_BACKGROUND else
                "Pseudo-observacao de temperatura (MODO DE TESTE, use_model_background=False): "
                "temperature_analysis_K e a krigagem PURA das observacoes, sem nenhum valor "
                "do modelo - niveis sem observacao suficiente ficam NaN. "
                "temperature_background_K ainda esta aqui so para comparacao/diagnostico, "
                "nao entra na analise. Niveis sao os eta nativos do WRF."
            ),
            "n_points_total": len(cloud),
            "interpolation_method": (
                "anisotropic_ordinary_kriging_confidence_blend" if config.USE_MODEL_BACKGROUND
                else "anisotropic_ordinary_kriging_pure_no_background"
            ),
            "variogram_model": config.KRIGING_VARIOGRAM_MODEL,
            "min_points_per_level": config.KRIGING_MIN_POINTS,
            "anisotropy_scaling": config.KRIGING_ANISOTROPY_SCALING,
            "use_model_background": int(config.USE_MODEL_BACKGROUND),
        },
    )

    out_path = config.OUTPUT_DIR / "pseudo_obs_temperature.nc"
    out.to_netcdf(out_path)
    return out, out_path


def main():
    out, out_path = build_pseudo_obs()
    kriged = out["level_kriged"].values
    n_levels_kriged = int(kriged.sum())
    modo = "normal (com background)" if config.USE_MODEL_BACKGROUND else "TESTE (so observacoes, sem background)"
    print(f"pseudo_obs_temperature.nc salvo em {out_path} - modo: {modo}")
    print(f"{n_levels_kriged}/{len(out['level'])} niveis krigados com sucesso")
    sem_fallback = "sem dado (NaN)" if not config.USE_MODEL_BACKGROUND else "so background (poucos pontos ou falha numerica)"
    for lv, p, n, ok in zip(out["level"].values, out["pressure_hpa_mean"].values,
                            out["n_obs_used"].values, kriged):
        if n > 0:
            marca = "krigado" if ok else sem_fallback
            print(f"  nivel {lv} (~{p:.1f} hPa media): {n} pontos - {marca}")


if __name__ == "__main__":
    main()
