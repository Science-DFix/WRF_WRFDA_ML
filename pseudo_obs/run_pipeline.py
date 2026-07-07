"""Orquestra o pipeline completo (passos 1-6):

1. build_casca       - monta o volume 3D de referencia (grade + temperatura de
                        background do WRF) a partir do wrfinput_d01
2. load_radiosonde_fixed  - radiossondas fixas (8 estacoes, coords via IGRA2)
3. load_radiosonde_drift  - radiossondas com deriva (Cayenne + RS-STM-GPX)
4. load_goes_lvtp     - perfis de satelite GOES colocados na casca
5. load_inmet_surface - estacoes de superficie INMET dentro da casca
6. interpolate_kriging - nuvem de pontos de temperatura de todas as fontes,
                        colocada na casca nivel a nivel via krigagem ordinaria (OI)

Os passos 2-5 fazem so geolocalizacao/validacao/organizacao (sem interpolacao
espacial); o passo 6 e quem produz a pseudo-observacao de temperatura.
"""

import pandas as pd

from pseudo_obs import build_casca, config, interpolate_kriging
from pseudo_obs import load_goes_lvtp, load_inmet_surface
from pseudo_obs import load_radiosonde_drift, load_radiosonde_fixed
from pseudo_obs.domain_mask import DomainProjection


def main():
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Passo 1: construindo a casca ===")
    casca = build_casca.build_casca()
    casca.to_netcdf(config.OUTPUT_DIR / "casca_template.nc")
    pressure_hpa_3d = casca["pressure_hpa"].values
    pressure_hpa_mean = casca["pressure_hpa_mean"].values
    casca_lat = casca["lat"].values
    casca_lon = casca["lon"].values
    print(f"casca: grade {casca_lat.shape}, {pressure_hpa_3d.shape[0]} niveis eta nativos "
          f"(pressao real {pressure_hpa_3d.min():.0f} a {pressure_hpa_3d.max():.0f} hPa, "
          "varia por coluna/terreno)")

    dp = DomainProjection(config.WRFINPUT_PATH)

    # Passos 2-4 usam pressure_hpa_mean (media no dominio) so para rotulagem/QC
    # diagnostico - nao alimentam a krigagem, que reaproveita os arquivos brutos
    # direto via point_cloud.py com o filtro fisico por coluna (passo 6).
    print("\n=== Passo 2: radiossondas fixas ===")
    rows_fixed = load_radiosonde_fixed.process_all(dp, pressure_hpa_mean)

    print("=== Passo 3: radiossondas com deriva ===")
    rows_drift = load_radiosonde_drift.process_all(dp, pressure_hpa_mean)

    print("=== Passo 4: GOES LVTP ===")
    rows_goes = load_goes_lvtp.process(dp, pressure_hpa_mean, casca_lat, casca_lon)

    print("=== Passo 5: estacoes de superficie INMET ===")
    rows_inmet, inmet_summary = load_inmet_surface.process_all(dp)

    print("=== Passo 6: interpolacao da temperatura com krigagem (OI) ===")
    pseudo_obs_ds, pseudo_obs_path = interpolate_kriging.build_pseudo_obs(dp)
    n_levels_kriged = int(pseudo_obs_ds["level_kriged"].values.sum())
    variance = pseudo_obs_ds["kriging_variance"].values
    print(f"pseudo_obs_temperature.nc: {n_levels_kriged}/{len(pseudo_obs_ds['level'])} "
          f"niveis krigados, {pseudo_obs_ds.attrs['n_points_total']} pontos usados, "
          f"variancia media de krigagem = {variance[~pd.isna(variance)].mean():.2f} K^2")

    all_rows = rows_fixed + rows_drift + rows_goes + rows_inmet
    report = pd.DataFrame(all_rows)
    report_path = config.OUTPUT_DIR / "domain_check_report.csv"
    report.to_csv(report_path, index=False)

    print("\n=== Resumo ===")
    for source in ["radiosonde_fixed", "radiosonde_drift"]:
        sub = report[report["source"] == source]
        n_in = int(sub["inside_casca"].sum())
        print(f"{source}: {n_in}/{len(sub)} dentro da casca")
        for _, r in sub.iterrows():
            status = "DENTRO" if r["inside_casca"] else "FORA"
            print(f"  {r['id']} ({r['name']}): {status}")

    print(f"goes_lvtp: fracao de colunas da casca com pixel compativel = "
          f"{rows_goes[0]['frac_columns_matched']*100:.1f}%")
    print(f"inmet_surface: {inmet_summary['estacoes_dentro_casca']}/"
          f"{inmet_summary['total_estacoes_zip']} estacoes dentro da casca "
          f"({inmet_summary['estacoes_com_obs_alvo']} com obs na hora-alvo)")

    print(f"\nRelatorio completo salvo em {report_path}")
    print(f"Pseudo-observacao de temperatura salva em {pseudo_obs_path}")
    print(f"Saidas por fonte em {config.OUTPUT_DIR}")


if __name__ == "__main__":
    main()
