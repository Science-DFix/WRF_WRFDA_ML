"""Passo 4: GOES ABI L2 LVTP - perfil vertical de temperatura por pixel.

Calcula lat/lon de cada pixel a partir da projecao geoestacionaria
(goes_imager_projection), filtra por qualidade (DQF_Overall == 0), e faz a
colocacao (nearest-neighbor) de cada coluna da casca com o pixel GOES mais
proximo dentro de uma tolerancia (config.GOES_COLLOCATION_MAX_DIST_GRIDPTS).

Como o eixo vertical da casca ja e derivado dos niveis de pressao do proprio
GOES (ver build_casca.py), aqui e so uma selecao de niveis, sem interpolacao
vertical.

Nota de cobertura: o GOES-18 ("GOES-West", subponto -137W) usado inicialmente
tinha 0% de pixels de boa qualidade (DQF_Overall=0) dentro da casca - a
Amazonia fica no limbo do disco visivel dele. Trocado pelo GOES-16
("GOES-East", subponto -75W, config.GOES_LVTP_PATH), que cobre a regiao de
verdade (~40% das colunas da casca com pixel compativel). O modulo em si e
agnostico ao satelite - so depende do arquivo apontado em config.
"""

import numpy as np
import xarray as xr
from pyproj import CRS, Transformer
from scipy.spatial import cKDTree

from pseudo_obs import config
from pseudo_obs.domain_mask import DomainProjection


def compute_goes_latlon(ds):
    proj = ds["goes_imager_projection"].attrs
    h = proj["perspective_point_height"]
    a = proj["semi_major_axis"]
    b = proj["semi_minor_axis"]
    lon0 = proj["longitude_of_projection_origin"]
    sweep = proj["sweep_angle_axis"]

    geos_crs = CRS.from_proj4(
        f"+proj=geos +h={h} +a={a} +b={b} +lon_0={lon0} +sweep={sweep} +units=m +no_defs"
    )
    to_lonlat = Transformer.from_crs(geos_crs, geos_crs.geodetic_crs, always_xy=True)

    x_m = ds["x"].values * h
    y_m = ds["y"].values * h
    xx, yy = np.meshgrid(x_m, y_m)  # shape (y, x), casa com LVT(y, x, pressure)
    lon, lat = to_lonlat.transform(xx, yy)
    return lat, lon


def process(dp=None, levels=None, casca_lat=None, casca_lon=None):
    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)
    if levels is None or casca_lat is None or casca_lon is None:
        casca = xr.open_dataset(config.OUTPUT_DIR / "casca_template.nc")
        # media da pressao no dominio, so pra QC/rotulagem - ver casca_template.nc
        levels = casca["pressure_hpa_mean"].values
        casca_lat = casca["lat"].values
        casca_lon = casca["lon"].values
        casca.close()

    ds = xr.open_dataset(config.GOES_LVTP_PATH)
    lat_px, lon_px = compute_goes_latlon(ds)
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

    iy, ix = np.where(bbox)
    ny, nx = casca_lat.shape
    n_levels = len(levels)

    if len(iy) == 0:
        temperature = np.full((ny, nx, n_levels), np.nan, dtype=np.float32)
        matched = np.zeros((ny, nx), dtype=bool)
        dist_out = np.full((ny, nx), np.nan)
    else:
        sel_lat = lat_px[iy, ix]
        sel_lon = lon_px[iy, ix]

        # distancia medida em "pixels WRF" (unidades de i,j fracionario da grade),
        # consistente com config.GOES_COLLOCATION_MAX_DIST_GRIDPTS
        px_i, px_j = dp.to_grid_indices(sel_lat, sel_lon)
        tree = cKDTree(np.column_stack([px_i, px_j]))

        ci, cj = dp.to_grid_indices(casca_lat.ravel(), casca_lon.ravel())
        dist, nn_idx = tree.query(np.column_stack([ci, cj]), k=1)

        matched_flat = dist <= config.GOES_COLLOCATION_MAX_DIST_GRIDPTS

        goes_levels_full = ds["pressure"].values
        level_idx = np.array(
            [int(np.argmin(np.abs(goes_levels_full - lv))) for lv in levels]
        )

        iy_da = xr.DataArray(iy, dims="pts")
        ix_da = xr.DataArray(ix, dims="pts")
        lvt_sel = ds["LVT"].isel(y=iy_da, x=ix_da).values  # (n_pixels_bbox, pressure)
        profiles = lvt_sel[:, level_idx]  # (n_pixels_bbox, n_levels)

        temperature_flat = np.full((ny * nx, n_levels), np.nan, dtype=np.float32)
        temperature_flat[matched_flat] = profiles[nn_idx[matched_flat]]

        temperature = temperature_flat.reshape(ny, nx, n_levels)
        matched = matched_flat.reshape(ny, nx)
        dist_out = dist.reshape(ny, nx)

    ds.close()

    out = xr.Dataset(
        data_vars={
            "temperature_K": (("south_north", "west_east", "level"), temperature),
            "distance_gridpts": (("south_north", "west_east"), dist_out),
            "matched": (("south_north", "west_east"), matched),
        },
        coords={
            "level": ("level", levels, {"units": "hPa"}),
            "lat": (("south_north", "west_east"), casca_lat),
            "lon": (("south_north", "west_east"), casca_lon),
        },
        attrs={
            "description": "GOES LVTP colocado por vizinho mais proximo nas colunas da casca",
            "source_file": str(config.GOES_LVTP_PATH),
            "max_collocation_dist_gridpts": config.GOES_COLLOCATION_MAX_DIST_GRIDPTS,
            "dqf_good_value": config.GOES_DQF_GOOD_VALUE,
        },
    )

    out_dir = config.OUTPUT_DIR / "goes_lvtp"
    out_dir.mkdir(parents=True, exist_ok=True)
    out.to_netcdf(out_dir / "goes_lvtp_colocado.nc")

    n_matched = int(matched.sum())
    frac_matched = n_matched / (ny * nx)

    return [{
        "source": "goes_lvtp",
        "id": "GOES_LVTP",
        "name": "GOES ABI L2 LVTP",
        "lat": float(casca_lat.mean()),
        "lon": float(casca_lon.mean()),
        "inside_casca": n_matched > 0,
        "grid_i": "",
        "grid_j": "",
        "frac_columns_matched": round(frac_matched, 3),
    }]


def main():
    rows = process()
    for row in rows:
        print(
            f"GOES LVTP: {row['frac_columns_matched']*100:.1f}% das colunas da casca "
            "tem pixel GOES compativel dentro da tolerancia"
        )


if __name__ == "__main__":
    main()
