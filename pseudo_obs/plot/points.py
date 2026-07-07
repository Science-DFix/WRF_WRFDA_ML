"""Extrai os pontos 'realmente usados' (apos o mesmo filtro aplicado em
point_cloud.build_point_cloud: pressao valida, dentro da faixa vertical da
casca e dentro do dominio) por fonte, para os graficos de avaliacao visual.

Radiossondas com deriva sao separadas em subida/descida (Cayenne so tem
subida; RS-STM-GPX tem os dois, divididos pelo pico de altitude) - ao
contrario de point_cloud.py, que trata as duas juntas como uma fonte so.
"""

import numpy as np
import pandas as pd
import xarray as xr

from pseudo_obs import config, point_cloud
from pseudo_obs.load_radiosonde_drift import qc_filter_rs_gpx
from pseudo_obs.met_utils import celsius_to_kelvin


def _filter_used(df, dp, levels):
    if len(df) == 0:
        return df
    valid_pressure = (
        np.isfinite(df["pressure_hpa"].values)
        & (df["pressure_hpa"].values >= levels.min())
        & (df["pressure_hpa"].values <= levels.max())
    )
    df = df[valid_pressure]
    inside, _, _ = dp.is_inside_batch(df["lat"].values, df["lon"].values)
    return df[inside].reset_index(drop=True)


def _dedupe_stations(df):
    """Para fontes com 1 lat/lon fixo e muitos niveis (radiossonda fixa, INMET,
    GOES por pixel), reduz a um ponto por localizacao horizontal - o que
    importa pra ver 'onde' a observacao entrou, nao repetir 1 marker por nivel."""
    if len(df) == 0:
        return df.assign(n_levels=[])
    out = df.groupby(["lat", "lon"], as_index=False).agg(
        n_levels=("pressure_hpa", "size"),
        source=("source", "first"),
    )
    return out


def load_casca():
    casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
    lat = casca["lat"].values
    lon = casca["lon"].values
    # media da pressao no dominio (hPa) - so pra filtro/rotulagem aproximados;
    # a pressao real varia por coluna (ver casca["pressure_hpa"])
    levels = casca["pressure_hpa_mean"].values
    casca.close()
    return lat, lon, levels


def domain_boundary(casca_lat, casca_lon):
    """Amostra o contorno real da casca (Mercator) percorrendo as 4 bordas da
    grade, em vez de so ligar os 4 cantos com retas."""
    top_lat, top_lon = casca_lat[0, :], casca_lon[0, :]
    right_lat, right_lon = casca_lat[:, -1], casca_lon[:, -1]
    bottom_lat, bottom_lon = casca_lat[-1, ::-1], casca_lon[-1, ::-1]
    left_lat, left_lon = casca_lat[::-1, 0], casca_lon[::-1, 0]
    lat = np.concatenate([top_lat, right_lat, bottom_lat, left_lat, top_lat[:1]])
    lon = np.concatenate([top_lon, right_lon, bottom_lon, left_lon, top_lon[:1]])
    return lat, lon


def radiosonde_fixed_points(dp, levels):
    df = _filter_used(point_cloud.from_radiosonde_fixed(), dp, levels)
    stations = _dedupe_stations(df)
    if len(stations):
        stations["label"] = stations["source"].str.split(":").str[1]
    return stations


def inmet_points(dp, levels):
    df = _filter_used(point_cloud.from_inmet(), dp, levels)
    stations = _dedupe_stations(df)
    if len(stations):
        stations["label"] = stations["source"].str.split(":").str[1]
    return stations


def goes_points(dp, casca_lat, casca_lon, levels):
    pressure_bounds = (float(levels.min()), float(levels.max()))
    df = _filter_used(point_cloud.from_goes(casca_lat, casca_lon, pressure_bounds), dp, levels)
    stations = _dedupe_stations(df)
    if len(stations):
        stations["label"] = "pixel GOES"
    return stations


def radiosonde_drift_ascent_descent(dp, levels):
    frames_ascent = []

    path = config.CAYENNE_PROFILE_PATH
    df = pd.read_csv(path)
    df.columns = [c.strip() for c in df.columns]
    frames_ascent.append(pd.DataFrame({
        "lat": df["latitude"].values,
        "lon": df["longitude"].values,
        "pressure_hpa": df["pressure_hPa"].values,
        "temperature_K": celsius_to_kelvin(df["temperature_C"]),
        "source": "Cayenne (81405)",
    }))

    path = config.RS_STM_GPX_PATH
    df = pd.read_csv(path)
    df = qc_filter_rs_gpx(df)
    peak_idx = int(np.nanargmax(df["Altitude"].values))
    subida = df.iloc[: peak_idx + 1]
    descida = df.iloc[peak_idx + 1:]

    frames_ascent.append(pd.DataFrame({
        "lat": subida["Latitude"].values,
        "lon": subida["Longitude"].values,
        "pressure_hpa": subida["Pressure"].values,
        "temperature_K": celsius_to_kelvin(subida["Temperature"]),
        "source": "RS-STM-GPX (subida)",
    }))
    descent_df = pd.DataFrame({
        "lat": descida["Latitude"].values,
        "lon": descida["Longitude"].values,
        "pressure_hpa": descida["Pressure"].values,
        "temperature_K": celsius_to_kelvin(descida["Temperature"]),
        "source": "RS-STM-GPX (descida)",
    })

    ascent = _filter_used(pd.concat(frames_ascent, ignore_index=True), dp, levels)
    descent = _filter_used(descent_df, dp, levels)
    return ascent, descent


def load_final_field():
    """Campo final: temperature_analysis_K (krigagem + background, ja
    misturados por confianca em interpolate_kriging.py). Com niveis eta
    nativos do WRF, todo nivel tem background em toda coluna por construcao
    (nao existe mais 'nivel de preenchimento' sem dado) - o filtro de niveis
    100% NaN fica so como rede de seguranca. `levels` aqui e
    pressure_hpa_mean (media no dominio, so pra rotulagem - a pressao real
    varia por coluna, ver pressure_hpa). Reaproveitado por volumetric_field()
    e por build_slices.py."""
    ds = xr.open_dataset(config.OUTPUT_DIR / "pseudo_obs_temperature.nc")
    lat2d = ds["lat"].values
    lon2d = ds["lon"].values
    levels = ds["pressure_hpa_mean"].values
    final = ds["temperature_analysis_K"].values
    ds.close()

    valid_level = ~np.all(np.isnan(final.reshape(len(levels), -1)), axis=1)
    final = final[valid_level]
    levels = levels[valid_level]

    return lat2d, lon2d, levels, final


def load_background_and_analysis():
    """Background do WRF e analise final (krigagem+mistura), mesmo eixo de
    niveis. `levels` e pressure_hpa_mean (media no dominio, so pra rotulagem -
    a pressao real varia por coluna). Usado por build_level_comparison.py."""
    ds = xr.open_dataset(config.OUTPUT_DIR / "pseudo_obs_temperature.nc")
    lat2d = ds["lat"].values
    lon2d = ds["lon"].values
    levels = ds["pressure_hpa_mean"].values
    background = ds["temperature_background_K"].values
    analysis = ds["temperature_analysis_K"].values
    ds.close()
    return lat2d, lon2d, levels, background, analysis


def volumetric_field(step=6):
    """Campo final amostrado a cada `step` pontos horizontais, com pressao
    convertida em altitude aproximada (formula barometrica padrao), pronto
    para go.Volume.

    Duas pegadinhas do go.Volume descobertas testando com kaleido (renderizando
    a figura como PNG estatico ate achar o bug de verdade):

    1. Ele NAO tolera nenhum NaN no array de valores - nem uma fracao pequena
       (4.5% ja bastava). Com NaN, o trace falha silenciosamente e os eixos
       caem no range padrao (-1 a 1), sem erro nenhum. Os niveis 100% NaN sao
       descartados em load_final_field() antes de chegar aqui.
    2. x,y,z,value precisam ser 'flattened' na mesma convencao de
       np.meshgrid(..., indexing='ij') seguida de .ravel() (eixo 0 variando
       mais devagar, eixo 2 mais rapido) - igual ao exemplo oficial da Plotly.
    """
    lat2d, lon2d, levels, final = load_final_field()

    if np.isnan(final).any():
        raise RuntimeError(
            "campo final tem NaN parcial (nao so em niveis inteiros) - "
            "go.Volume nao renderiza com NaN, precisa tratar esses casos tambem"
        )

    # lon so varia por coluna, lat so varia por linha (grade Mercator regular de
    # verdade - confirmado: 1 valor unico de lon por coluna, 1 de lat por linha).
    lon_1d = lon2d[0, ::step]
    lat_1d = lat2d[::step, 0]
    alt_km = 44.331 * (1.0 - (levels / 1013.25) ** (1.0 / 5.255))

    final_ds = final[:, ::step, ::step]  # (n_levels_validos, ny, nx)
    value_grid = np.transpose(final_ds, (2, 1, 0))  # -> (nx, ny, n_levels), casa com X,Y,Z abaixo

    X, Y, Z = np.meshgrid(lon_1d, lat_1d, alt_km, indexing="ij")

    return X.ravel(), Y.ravel(), Z.ravel(), value_grid.ravel()
