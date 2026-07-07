"""Teste de contencao na grade (casca) do WRF via projecao Mercator real do wrfinput_d01.

Evita bounding-box de lat/lon: projeta o ponto para o espaco (x,y) do WRF e
verifica se cai dentro dos indices [0, nx-1] x [0, ny-1] da grade.
"""

import numpy as np
import xarray as xr
from pyproj import CRS, Transformer


class DomainProjection:
    def __init__(self, wrfinput_path):
        ds = xr.open_dataset(wrfinput_path)
        attrs = ds.attrs

        map_proj = int(attrs["MAP_PROJ"])
        if map_proj != 3:
            raise NotImplementedError(
                f"MAP_PROJ={map_proj} nao suportado (so Mercator/3 foi implementado)"
            )

        truelat1 = float(attrs["TRUELAT1"])
        stand_lon = float(attrs["STAND_LON"])
        cen_lat = float(attrs["CEN_LAT"])
        cen_lon = float(attrs["CEN_LON"])
        self.dx = float(attrs["DX"])
        self.dy = float(attrs["DY"])
        self.nx = ds.sizes["west_east"]
        self.ny = ds.sizes["south_north"]

        # Mesma esfera de referencia usada internamente pelo WRF (raio 6370 km).
        self.crs = CRS.from_proj4(
            f"+proj=merc +lat_ts={truelat1} +lon_0={stand_lon} "
            "+R=6370000 +units=m +no_defs"
        )
        self._to_xy = Transformer.from_crs(
            self.crs.geodetic_crs, self.crs, always_xy=True
        )

        cen_x, cen_y = self._to_xy.transform(cen_lon, cen_lat)
        # CEN_LAT/CEN_LON e o centro geometrico do dominio (indices (nx-1)/2, (ny-1)/2).
        self.origin_x = cen_x - self.dx * (self.nx - 1) / 2.0
        self.origin_y = cen_y - self.dy * (self.ny - 1) / 2.0

        self.lat = ds["XLAT"].values[0]
        self.lon = ds["XLONG"].values[0]

        ds.close()

    def to_grid_indices(self, lat, lon):
        """Converte lat/lon (escalar ou array) para indices fracionarios (i, j)."""
        x, y = self._to_xy.transform(lon, lat)
        i = (np.asarray(x) - self.origin_x) / self.dx
        j = (np.asarray(y) - self.origin_y) / self.dy
        return i, j

    def is_inside(self, lat, lon, margin=0.0):
        """Retorna (dentro: bool, i: float, j: float) para um unico ponto."""
        i, j = self.to_grid_indices(lat, lon)
        inside = bool(
            (-margin <= i <= self.nx - 1 + margin)
            and (-margin <= j <= self.ny - 1 + margin)
        )
        return inside, float(i), float(j)

    def is_inside_batch(self, lats, lons, margin=0.0):
        """Versao vetorizada: retorna (mascara_bool, i, j) como arrays numpy."""
        i, j = self.to_grid_indices(np.asarray(lats), np.asarray(lons))
        inside = (
            (i >= -margin) & (i <= self.nx - 1 + margin)
            & (j >= -margin) & (j <= self.ny - 1 + margin)
        )
        return inside, i, j

    def to_projected_xy(self, lat, lon):
        """Converte lat/lon (escalar ou array) para as coordenadas Mercator (metros)
        nativas da grade do WRF - o espaco correto para krigar (grade regular de verdade,
        ao contrario de lon/lat, que distorce um pouco pela projecao)."""
        return self._to_xy.transform(np.asarray(lon), np.asarray(lat))

    def grid_axes(self):
        """Eixos 1D regulares (x, y em metros) da propria grade do WRF."""
        x = self.origin_x + self.dx * np.arange(self.nx)
        y = self.origin_y + self.dy * np.arange(self.ny)
        return x, y
