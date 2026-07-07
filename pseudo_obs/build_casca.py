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
"""

import numpy as np
import xarray as xr

from pseudo_obs import config

RD_CP = 287.0 / 1004.5  # R_d/Cp_d, usado na formula de Poisson (theta -> T)


def compute_wrf_fields(wrfinput_path):
    """Pressao real (hPa) e temperatura real (K) nos niveis eta nativos do WRF,
    a partir de T (perturbacao de temperatura potencial), P e PB:
    theta = T + 300, T_real = theta*(P/P0)^(Rd/Cp)."""
    ds = xr.open_dataset(wrfinput_path)
    theta = ds["T"][0].values + 300.0  # (bottom_top, south_north, west_east)
    pressure_pa = (ds["P"][0] + ds["PB"][0]).values
    eta = ds["ZNU"][0].values  # eta nos niveis de massa (bottom_top,)
    ds.close()

    pressure_hpa = pressure_pa / 100.0
    temperature_k = theta * (pressure_pa / 100000.0) ** RD_CP
    return pressure_hpa, temperature_k, eta


def build_casca(wrfinput_path=config.WRFINPUT_PATH):
    ds = xr.open_dataset(wrfinput_path)
    lat = ds["XLAT"][0].values
    lon = ds["XLONG"][0].values
    attrs = ds.attrs
    ds.close()

    pressure_hpa, temperature_background_k, eta = compute_wrf_fields(wrfinput_path)
    n_levels = pressure_hpa.shape[0]
    pressure_hpa_mean = pressure_hpa.mean(axis=(1, 2))

    casca = xr.Dataset(
        data_vars={
            "pressure_hpa": (
                ("level", "south_north", "west_east"), pressure_hpa,
                {"units": "hPa", "description": "Pressao real (P+PB) por coluna - "
                                                 "varia com o terreno, nao e um eixo global"},
            ),
            "pressure_hpa_mean": (
                ("level",), pressure_hpa_mean,
                {"units": "hPa", "description": "Media da pressao no dominio, so para "
                                                 "referencia/rotulagem em graficos - a "
                                                 "pressao real varia por coluna, ver pressure_hpa"},
            ),
            "temperature_background_K": (
                ("level", "south_north", "west_east"), temperature_background_k,
                {"units": "K", "description": "Temperatura real do WRF (T+300, Poisson "
                                               "com P+PB), diretamente nos niveis eta nativos"},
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


if __name__ == "__main__":
    main()
