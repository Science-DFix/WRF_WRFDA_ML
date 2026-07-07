"""Passo 2: radiossondas 'fixas' (2023011100-<codigo>.csv), sem lat/lon no arquivo.

Junta cada perfil com a coordenada da estacao (station_tables), testa contra a
casca (domain_mask) e interpola T, U, V, razao de mistura para o eixo vertical
padrao da casca.
"""

import pandas as pd
import xarray as xr

from pseudo_obs import config
from pseudo_obs.domain_mask import DomainProjection
from pseudo_obs.met_utils import celsius_to_kelvin, interp_to_levels, wind_to_uv
from pseudo_obs.station_tables import RADIOSONDE_FIXED_STATIONS


def load_profile_csv(path):
    df = pd.read_csv(path, skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    return df


def process_station(code, dp, levels):
    name, lat, lon, elev = RADIOSONDE_FIXED_STATIONS[code]
    path = config.RADIOSONDE_DIR / f"2023011100-{code}.csv"
    df = load_profile_csv(path)

    inside, i, j = dp.is_inside(lat, lon)

    u, v = wind_to_uv(df["wind direction_degree"], df["wind speed_m/s"])
    t_k = celsius_to_kelvin(df["temperature_C"])
    pressure = df["pressure_hPa"].values

    data = {
        "temperature_K": interp_to_levels(pressure, t_k, levels),
        "U": interp_to_levels(pressure, u, levels),
        "V": interp_to_levels(pressure, v, levels),
        "mixing_ratio_g_kg": interp_to_levels(pressure, df["mixing ratio_g/kg"], levels),
    }

    ds = xr.Dataset(
        data_vars={k: ("level", v) for k, v in data.items()},
        coords={"level": ("level", levels, {"units": "hPa"})},
        attrs={
            "station_code": code,
            "station_name": name,
            "lat": lat,
            "lon": lon,
            "elevation_m": elev,
            "inside_casca": int(inside),
            "grid_i": i,
            "grid_j": j,
            "n_obs_levels": len(df),
            "pressure_min_hpa": float(pressure.min()),
            "pressure_max_hpa": float(pressure.max()),
            "source_file": str(path),
        },
    )
    return ds, {
        "source": "radiosonde_fixed",
        "id": code,
        "name": name,
        "lat": lat,
        "lon": lon,
        "inside_casca": inside,
        "grid_i": round(i, 2),
        "grid_j": round(j, 2),
    }


def process_all(dp=None, levels=None):
    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)
    if levels is None:
        casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
        # media da pressao no dominio, so pra QC/rotulagem - ver casca_template.nc
        levels = casca["pressure_hpa_mean"].values
        casca.close()

    out_dir = config.OUTPUT_DIR / "radiosonde_fixed"
    out_dir.mkdir(parents=True, exist_ok=True)

    report_rows = []
    for code in config.RADIOSONDE_FIXED_CODES:
        ds, row = process_station(code, dp, levels)
        ds.to_netcdf(out_dir / f"{code}.nc")
        report_rows.append(row)
    return report_rows


def main():
    rows = process_all()
    for row in rows:
        status = "DENTRO" if row["inside_casca"] else "FORA"
        print(f"{row['id']} ({row['name']}): {status} da casca "
              f"(i={row['grid_i']}, j={row['grid_j']})")


if __name__ == "__main__":
    main()
