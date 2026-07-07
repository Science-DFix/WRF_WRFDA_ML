"""Passo 3: radiossondas com deriva, ja georreferenciadas ponto-a-ponto.

- 2023011100-81405.csv (Cayenne): time,longitude,latitude por nivel, so subida,
  vento meteorologico (direcao/modulo) real -> convertido para U/V.
- RS-STM-GPX-2024-01-11-00Z.csv: registro GPS de alta taxa, subida+descida no
  mesmo arquivo (separadas pelo pico de altitude). Speed/Heading sao o
  deslocamento do proprio balao (GPS), nao vento meteorologico com convencao
  'de onde vem' - por isso NAO sao convertidos para U/V aqui, ficam brutos.
"""

import numpy as np
import pandas as pd
import xarray as xr

from pseudo_obs import config
from pseudo_obs.domain_mask import DomainProjection
from pseudo_obs.met_utils import celsius_to_kelvin, interp_to_levels, wind_to_uv


def _report_row(source, id_, name, lat, lon, dp, frac_inside=None):
    inside, i, j = dp.is_inside(lat, lon)
    row = {
        "source": source,
        "id": id_,
        "name": name,
        "lat": lat,
        "lon": lon,
        "inside_casca": inside,
        "grid_i": round(i, 2),
        "grid_j": round(j, 2),
    }
    if frac_inside is not None:
        row["frac_samples_inside"] = round(frac_inside, 3)
    return row


def process_cayenne(dp, levels):
    path = config.CAYENNE_PROFILE_PATH
    df = pd.read_csv(path)
    df.columns = [c.strip() for c in df.columns]

    lat = df["latitude"].values
    lon = df["longitude"].values
    inside_mask, i_arr, j_arr = dp.is_inside_batch(lat, lon)
    frac_inside = float(inside_mask.mean())

    df_in = df[inside_mask]
    pressure = df_in["pressure_hPa"].values
    t_k = celsius_to_kelvin(df_in["temperature_C"])
    u, v = wind_to_uv(df_in["wind direction_degree"], df_in["wind speed_m/s"])

    ds = xr.Dataset(
        data_vars={
            "temperature_K": ("level", interp_to_levels(pressure, t_k, levels)),
            "U": ("level", interp_to_levels(pressure, u, levels)),
            "V": ("level", interp_to_levels(pressure, v, levels)),
            "mixing_ratio_g_kg": (
                "level",
                interp_to_levels(pressure, df_in["mixing ratio_g/kg"], levels),
            ),
        },
        coords={"level": ("level", levels, {"units": "hPa"})},
        attrs={
            "station_code": "81405",
            "station_name": "Cayenne Matoury",
            "launch_lat": float(lat[0]),
            "launch_lon": float(lon[0]),
            "frac_samples_inside_casca": frac_inside,
            "n_obs_levels_total": len(df),
            "n_obs_levels_inside": int(inside_mask.sum()),
            "source_file": str(path),
        },
    )

    out_dir = config.OUTPUT_DIR / "radiosonde_drift"
    out_dir.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(out_dir / "81405.nc")

    return _report_row(
        "radiosonde_drift", "81405", "Cayenne Matoury",
        float(lat[0]), float(lon[0]), dp, frac_inside,
    )


def qc_filter_rs_gpx(df):
    """QC basico: descarta leituras nao-fisicas (aquecimento do sensor no lancamento,
    GPS sem fix etc.). Reaproveitado por point_cloud.py."""
    valid = (
        df["Altitude"].notna()
        & df["Temperature"].between(-90, 60)
        & df["Relative humidity"].between(0, 100)
    )
    return df[valid].reset_index(drop=True)


def process_rs_stm_gpx(dp, levels):
    path = config.RS_STM_GPX_PATH
    df = pd.read_csv(path)
    df = qc_filter_rs_gpx(df)

    peak_idx = int(np.nanargmax(df["Altitude"].values))
    segments = {
        "subida": df.iloc[: peak_idx + 1],
        "descida": df.iloc[peak_idx + 1:],
    }

    out_vars = {}
    for phase, seg in segments.items():
        lat = seg["Latitude"].values
        lon = seg["Longitude"].values
        inside_mask, _, _ = dp.is_inside_batch(lat, lon)
        seg_in = seg[inside_mask]

        pressure = seg_in["Pressure"].values
        t_k = celsius_to_kelvin(seg_in["Temperature"])

        out_vars[f"temperature_K_{phase}"] = ("level", interp_to_levels(pressure, t_k, levels))
        out_vars[f"dewpoint_K_{phase}"] = (
            "level",
            interp_to_levels(pressure, celsius_to_kelvin(seg_in["Dew point"]), levels),
        )
        out_vars[f"n_obs_{phase}"] = len(seg)
        out_vars[f"n_obs_inside_{phase}"] = int(inside_mask.sum())

    launch_lat = float(df["Latitude"].iloc[0])
    launch_lon = float(df["Longitude"].iloc[0])
    all_lat = df["Latitude"].values
    all_lon = df["Longitude"].values
    inside_all, _, _ = dp.is_inside_batch(all_lat, all_lon)
    frac_inside = float(inside_all.mean())

    data_vars = {k: v for k, v in out_vars.items() if isinstance(v, tuple)}
    scalar_attrs = {k: v for k, v in out_vars.items() if not isinstance(v, tuple)}

    ds = xr.Dataset(
        data_vars=data_vars,
        coords={"level": ("level", levels, {"units": "hPa"})},
        attrs={
            "station_name": "RS-STM (Santarem)",
            "launch_lat": launch_lat,
            "launch_lon": launch_lon,
            "frac_samples_inside_casca": frac_inside,
            "peak_altitude_m": float(df["Altitude"].iloc[peak_idx]),
            "source_file": str(path),
            **scalar_attrs,
        },
    )

    out_dir = config.OUTPUT_DIR / "radiosonde_drift"
    out_dir.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(out_dir / "RS-STM-GPX.nc")

    return _report_row(
        "radiosonde_drift", "RS-STM-GPX", "RS-STM (Santarem)",
        launch_lat, launch_lon, dp, frac_inside,
    )


def process_all(dp=None, levels=None):
    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)
    if levels is None:
        casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
        # media da pressao no dominio, so pra QC/rotulagem - ver casca_template.nc
        levels = casca["pressure_hpa_mean"].values
        casca.close()

    return [
        process_cayenne(dp, levels),
        process_rs_stm_gpx(dp, levels),
    ]


def main():
    rows = process_all()
    for row in rows:
        status = "DENTRO" if row["inside_casca"] else "FORA"
        frac = row.get("frac_samples_inside", "?")
        print(f"{row['id']} ({row['name']}): lancamento {status} da casca "
              f"(i={row['grid_i']}, j={row['grid_j']}), fracao amostras dentro={frac}")


if __name__ == "__main__":
    main()
