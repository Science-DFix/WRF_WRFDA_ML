"""Passo 1: monta a 'casca' - o volume 3D de referencia usado para testar
contencao e como background da pseudo-observacao.

Grade horizontal: XLAT/XLONG do wrfinput_d01 (275x213, Mercator).
Eixo vertical: os proprios 44 niveis eta (sigma) nativos do WRF (dimensao
bottom_top), nao um eixo de pressao emprestado. Isso importa porque em
coordenada eta a pressao de cada nivel VARIA por coluna (terreno-seguidor):
o nivel eta mais baixo e sempre a superficie real daquela coluna, nunca uma
pressao "abaixo do chao" - ao contrario do que acontecia antes usando os
niveis fixos do produto GOES (ex.: 1100 hPa, que nao existe em coluna nenhuma
do dominio, ja que a pressao de superficie maxima aqui e ~1013 hPa).

Temperatura, pressao e vento vem de diagnosticos validados do wrf-python
("tk", "pressure", "uvmet") em vez de formulas manuais - "tk" foi conferido
contra o calculo manual (theta=T+300, Poisson com P+PB) e bateu a menos de
3e-5 K de diferenca, so arredondamento. "uvmet" da o vento ja destaggerado
pros pontos de massa e rotacionado pra coordenadas terrestres (correto
independente da projecao do dominio) - usado por interpolate_kriging.py pra
krigagem anisotropica (correlacao alongada na direcao do vento).
"""

import netCDF4
import numpy as np
import wrf
import xarray as xr

from pseudo_obs import config


def compute_wrf_fields(wrfinput_path):
    """Pressao (hPa), temperatura (K) e vento U/V (m/s, rotacionado pra terra)
    nos niveis eta nativos do WRF, via diagnosticos do wrf-python."""
    ds = xr.open_dataset(wrfinput_path)
    eta = ds["ZNU"][0].values  # eta nos niveis de massa (bottom_top,)
    ds.close()

    ncfile = netCDF4.Dataset(wrfinput_path)
    pressure_hpa = wrf.getvar(ncfile, "pressure").values  # (bottom_top, south_north, west_east)
    temperature_k = wrf.getvar(ncfile, "tk").values
    uvmet = wrf.getvar(ncfile, "uvmet").values  # (u_v=2, bottom_top, south_north, west_east)
    ncfile.close()

    wind_u, wind_v = uvmet[0], uvmet[1]
    return pressure_hpa, temperature_k, eta, wind_u, wind_v


def compute_wind_angle_deg(wind_u, wind_v):
    """Angulo (graus, anti-horario a partir do Leste/+X) da media VETORIAL do
    vento no dominio, por nivel - usado como anisotropy_angle na krigagem
    (pykrige.core._adjust_for_anisotropy: convencao confirmada empiricamente,
    ver interpolate_kriging.py). Media vetorial (u,v primeiro, angulo depois)
    evita o erro classico de tirar media de grandezas circulares direto."""
    u_mean = wind_u.mean(axis=(1, 2))
    v_mean = wind_v.mean(axis=(1, 2))
    return np.degrees(np.arctan2(v_mean, u_mean))


def build_casca(wrfinput_path=config.WRFINPUT_PATH):
    ds = xr.open_dataset(wrfinput_path)
    lat = ds["XLAT"][0].values
    lon = ds["XLONG"][0].values
    attrs = ds.attrs
    ds.close()

    pressure_hpa, temperature_background_k, eta, wind_u, wind_v = compute_wrf_fields(wrfinput_path)
    n_levels = pressure_hpa.shape[0]
    pressure_hpa_mean = pressure_hpa.mean(axis=(1, 2))
    wind_angle_deg = compute_wind_angle_deg(wind_u, wind_v)

    casca = xr.Dataset(
        data_vars={
            "pressure_hpa": (
                ("level", "south_north", "west_east"), pressure_hpa,
                {"units": "hPa", "description": "Pressao real (wrf-python 'pressure') por "
                                                 "coluna - varia com o terreno, nao e um eixo global"},
            ),
            "pressure_hpa_mean": (
                ("level",), pressure_hpa_mean,
                {"units": "hPa", "description": "Media da pressao no dominio, so para "
                                                 "referencia/rotulagem em graficos - a "
                                                 "pressao real varia por coluna, ver pressure_hpa"},
            ),
            "temperature_background_K": (
                ("level", "south_north", "west_east"), temperature_background_k,
                {"units": "K", "description": "Temperatura real do WRF (wrf-python 'tk'), "
                                               "diretamente nos niveis eta nativos"},
            ),
            "wind_angle_deg": (
                ("level",), wind_angle_deg,
                {"units": "degrees", "description": "Angulo da media vetorial do vento "
                                                     "(wrf-python 'uvmet') no dominio, por nivel - "
                                                     "graus anti-horario a partir do Leste (+X). "
                                                     "Usado como anisotropy_angle na krigagem."},
            ),
        },
        coords={
            "level": ("level", np.arange(n_levels), {
                "description": "Indice do nivel eta nativo do WRF (dimensao bottom_top, "
                                "0=mais perto da superficie, ultimo=topo do modelo)",
            }),
            "eta": ("level", eta, {
                "description": "Valor eta (ZNU, niveis de massa) de cada nivel - "
                                "coordenada sigma-pressao nativa do WRF",
            }),
            "lat": (("south_north", "west_east"), lat, {"units": "degree_north"}),
            "lon": (("south_north", "west_east"), lon, {"units": "degree_east"}),
        },
        attrs={
            "description": "Casca (volume 3D de referencia) para pseudo-observacao WRF+ML-DA - "
                            "niveis eta nativos do WRF, fisicamente consistentes por coluna",
            "source_grid": str(wrfinput_path),
            "MAP_PROJ": attrs["MAP_PROJ"],
            "MAP_PROJ_CHAR": attrs.get("MAP_PROJ_CHAR", ""),
            "TRUELAT1": attrs["TRUELAT1"],
            "TRUELAT2": attrs["TRUELAT2"],
            "STAND_LON": attrs["STAND_LON"],
            "CEN_LAT": attrs["CEN_LAT"],
            "CEN_LON": attrs["CEN_LON"],
            "DX": attrs["DX"],
            "DY": attrs["DY"],
        },
    )
    return casca


def main():
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    casca = build_casca()
    out_path = config.OUTPUT_DIR / "casca_template.nc"
    casca.to_netcdf(out_path)
    p = casca["pressure_hpa"].values
    print(f"casca_template.nc salvo em {out_path}")
    print(f"{len(casca['level'])} niveis eta nativos do WRF")
    print(f"grade horizontal: {casca['lat'].shape}")
    print(f"faixa real de pressao no dominio: {p.min():.1f} a {p.max():.1f} hPa "
          f"(varia por coluna/terreno, nao e um eixo global)")
    print(f"angulo do vento medio por nivel (graus, 0=Leste): "
          f"{np.round(casca['wind_angle_deg'].values[::8], 1)}")


if __name__ == "__main__":
    main()
