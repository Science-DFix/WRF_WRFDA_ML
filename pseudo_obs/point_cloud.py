"""Nuvem de pontos de temperatura: (lat, lon, pressure_hpa, temperature_K, source).

Ao contrario dos loaders da fase 1 (que organizam cada fonte por estacao/coluna
para QC), aqui cada observacao de temperatura vira um ponto independente,
preservando sua posicao real (importante para radiossondas com deriva, onde
cada nivel tem seu proprio lat/lon). Essa nuvem alimenta interpolate_kriging.py.
"""

import numpy as np
import pandas as pd
import xarray as xr

from pseudo_obs import config, load_goes_lvtp
from pseudo_obs.domain_mask import DomainProjection
from pseudo_obs.load_radiosonde_drift import qc_filter_rs_gpx
from pseudo_obs.met_utils import celsius_to_kelvin
from pseudo_obs.station_tables import RADIOSONDE_FIXED_STATIONS

_COLUMNS = ["lat", "lon", "pressure_hpa", "temperature_K", "source"]


def _empty_df():
    return pd.DataFrame({c: [] for c in _COLUMNS})


def from_radiosonde_fixed():
    frames = []
    for code in config.RADIOSONDE_FIXED_CODES:
        _, lat, lon, _ = RADIOSONDE_FIXED_STATIONS[code]
        path = config.RADIOSONDE_DIR / f"2023011100-{code}.csv"
        df = pd.read_csv(path, skipinitialspace=True)
        df.columns = [c.strip() for c in df.columns]
        frames.append(pd.DataFrame({
            "lat": lat,
            "lon": lon,
            "pressure_hpa": df["pressure_hPa"].values,
            "temperature_K": celsius_to_kelvin(df["temperature_C"]),
            "source": f"radiosonde_fixed:{code}",
        }))
    return pd.concat(frames, ignore_index=True)


def from_radiosonde_drift():
    frames = []

    path = config.CAYENNE_PROFILE_PATH
    df = pd.read_csv(path)
    df.columns = [c.strip() for c in df.columns]
    frames.append(pd.DataFrame({
        "lat": df["latitude"].values,
        "lon": df["longitude"].values,
        "pressure_hpa": df["pressure_hPa"].values,
        "temperature_K": celsius_to_kelvin(df["temperature_C"]),
        "source": "radiosonde_drift:81405",
    }))

    path = config.RS_STM_GPX_PATH
    df = pd.read_csv(path)
    df = qc_filter_rs_gpx(df)
    frames.append(pd.DataFrame({
        "lat": df["Latitude"].values,
        "lon": df["Longitude"].values,
        "pressure_hpa": df["Pressure"].values,
        "temperature_K": celsius_to_kelvin(df["Temperature"]),
        "source": "radiosonde_drift:RS-STM-GPX",
    }))

    return pd.concat(frames, ignore_index=True)


def from_inmet():
    path = config.OUTPUT_DIR / "inmet_surface" / "inmet_surface_filtered.csv"
    df = pd.read_csv(path)
    df = df[
        df["has_target_hour_obs"]
        & df["pressure_hpa"].notna()
        & df["temperature_C"].notna()
    ]
    if df.empty:
        return _empty_df()
    return pd.DataFrame({
        "lat": df["lat"].values,
        "lon": df["lon"].values,
        "pressure_hpa": df["pressure_hpa"].values,
        "temperature_K": celsius_to_kelvin(df["temperature_C"]),
        "source": "inmet:" + df["codigo_wmo"].astype(str),
    })


def from_goes(casca_lat=None, casca_lon=None, pressure_bounds=None):
    if casca_lat is None or casca_lon is None or pressure_bounds is None:
        casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
        casca_lat = casca["lat"].values
        casca_lon = casca["lon"].values
        pressure_bounds = (float(casca["pressure_hpa"].min()), float(casca["pressure_hpa"].max()))
        casca.close()

    ds = xr.open_dataset(config.GOES_LVTP_PATH)
    lat_px, lon_px = load_goes_lvtp.compute_goes_latlon(ds)
    dqf = ds["DQF_Overall"].values

    good = (
        np.isfinite(dqf) & (dqf == config.GOES_DQF_GOOD_VALUE)
        & np.isfinite(lat_px) & np.isfinite(lon_px)
    )
    margin_deg = 1.0
    lat_min, lat_max = casca_lat.min() - margin_deg, casca_lat.max() + margin_deg
    lon_min, lon_max = casca_lon.min() - margin_deg, casca_lon.max() + margin_deg
    bbox = (
        good
        & (lat_px >= lat_min) & (lat_px <= lat_max)
        & (lon_px >= lon_min) & (lon_px <= lon_max)
    )

    # decimacao espacial nativa (ver config.GOES_PIXEL_DECIMATION) - evita levar
    # todo pixel (redundante face a resolucao do WRF) pra krigagem
    decim = np.zeros_like(bbox)
    decim[::config.GOES_PIXEL_DECIMATION, ::config.GOES_PIXEL_DECIMATION] = True
    bbox = bbox & decim

    iy, ix = np.where(bbox)
    if len(iy) == 0:
        ds.close()
        return _empty_df()

    # truncamento grosso pelos limites GLOBAIS de pressao do dominio (so pra
    # reduzir volume) - o filtro fino por coluna acontece depois, em
    # build_point_cloud (assign_to_levels), que sabe a pressao real de cada
    # coluna especifica.
    goes_levels_full = ds["pressure"].values
    pmin, pmax = pressure_bounds
    level_idx = np.where((goes_levels_full >= pmin) & (goes_levels_full <= pmax))[0]
    if len(level_idx) == 0:
        ds.close()
        return _empty_df()

    iy_da = xr.DataArray(iy, dims="pts")
    ix_da = xr.DataArray(ix, dims="pts")
    lvt_sel = ds["LVT"].isel(y=iy_da, x=ix_da, pressure=level_idx).values
    ds.close()

    sel_lat = lat_px[iy, ix]
    sel_lon = lon_px[iy, ix]
    sel_levels = goes_levels_full[level_idx]

    n_pixels, n_lv = lvt_sel.shape
    lat_rep = np.repeat(sel_lat, n_lv)
    lon_rep = np.repeat(sel_lon, n_lv)
    press_rep = np.tile(sel_levels, n_pixels)
    temp_flat = lvt_sel.ravel()

    valid = np.isfinite(temp_flat)
    if not valid.any():
        return _empty_df()

    return pd.DataFrame({
        "lat": lat_rep[valid],
        "lon": lon_rep[valid],
        "pressure_hpa": press_rep[valid],
        "temperature_K": temp_flat[valid],
        "source": "goes_lvtp",
    })


def assign_to_levels(lat, lon, pressure_hpa, dp, pressure_hpa_3d):
    """Para cada ponto, acha a coluna (i,j) mais proxima da grade e o nivel eta
    mais proximo (log-p) DENTRO do perfil de pressao real dessa coluna - nao um
    eixo global. Pontos cuja pressao fica fora da faixa fisica da coluna local
    (abaixo do topo do modelo ou acima da pressao de superficie ali) sao
    marcados invalidos (`valid=False`), em vez de forcados no nivel mais
    proximo disponivel.

    Retorna (level_idx, valid), ambos arrays do tamanho de `pressure_hpa`.
    """
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    pressure_hpa = np.asarray(pressure_hpa, dtype=float)

    n_levels, ny, nx = pressure_hpa_3d.shape
    i, j = dp.to_grid_indices(lat, lon)
    i_round = np.clip(np.round(i).astype(int), 0, nx - 1)
    j_round = np.clip(np.round(j).astype(int), 0, ny - 1)

    col_pressure = pressure_hpa_3d[:, j_round, i_round]  # (n_levels, n_pontos)
    p_top = col_pressure.min(axis=0)
    p_surface = col_pressure.max(axis=0)
    valid = (pressure_hpa >= p_top) & (pressure_hpa <= p_surface)

    log_p_point = np.log(pressure_hpa)[None, :]
    log_col = np.log(col_pressure)
    level_idx = np.argmin(np.abs(log_p_point - log_col), axis=0)

    return level_idx, valid


def build_point_cloud(dp=None, casca_lat=None, casca_lon=None, pressure_hpa_3d=None):
    if pressure_hpa_3d is None:
        casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
        pressure_hpa_3d = casca["pressure_hpa"].values
        if casca_lat is None:
            casca_lat = casca["lat"].values
        if casca_lon is None:
            casca_lon = casca["lon"].values
        casca.close()

    pressure_bounds = (float(pressure_hpa_3d.min()), float(pressure_hpa_3d.max()))
    frames = [
        from_radiosonde_fixed(),
        from_radiosonde_drift(),
        from_inmet(),
        from_goes(casca_lat, casca_lon, pressure_bounds),
    ]
    frames = [f for f in frames if len(f) > 0]
    if not frames:
        return _empty_df()
    cloud = pd.concat(frames, ignore_index=True)

    cloud = cloud[np.isfinite(cloud["pressure_hpa"].values) & (cloud["pressure_hpa"].values > 0)]

    # Descarta pontos fora da casca (ex.: as 3 radiossondas fixas fora do dominio -
    # Tabatinga, Cruzeiro do Sul, Rio Branco - senao contaminariam colunas de borda
    # na interpolacao).
    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)
    inside, _, _ = dp.is_inside_batch(cloud["lat"].values, cloud["lon"].values)
    cloud = cloud[inside].reset_index(drop=True)

    # Descarta pontos fora do alcance FISICO da coluna mais proxima (ex.: o topo
    # da sondagem de Cayenne chega a 11 hPa, bem acima do topo do modelo ali;
    # ou uma leitura de superficie sobre terreno mais alto que a coluna do WRF
    # mais proxima) - em vez de forcar no nivel eta mais proximo disponivel.
    level_idx, vertical_valid = assign_to_levels(
        cloud["lat"].values, cloud["lon"].values, cloud["pressure_hpa"].values,
        dp, pressure_hpa_3d,
    )
    cloud = cloud[vertical_valid].reset_index(drop=True)
    cloud["level_idx"] = level_idx[vertical_valid]
    return cloud


def main():
    cloud = build_point_cloud()
    print(f"nuvem de pontos (dentro da casca): {len(cloud)} observacoes de temperatura")
    print(cloud.groupby(cloud["source"].str.split(":").str[0]).size())


if __name__ == "__main__":
    main()
