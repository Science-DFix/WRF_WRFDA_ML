"""Passo 5: estacoes de superficie INMET (2023_dados_INMET.zip).

Selecao por lat/lon (cabecalho de cada CSV), nao por nome/UF: le so o
cabecalho de cada estacao (sem descomprimir o arquivo inteiro), testa contra a
casca, e para as que estao dentro le os dados completos e extrai a linha da
data/hora-alvo (00 UTC, mesma referencia das radiossondas).
"""

import io
import zipfile

import pandas as pd

from pseudo_obs import config
from pseudo_obs.domain_mask import DomainProjection

TARGET_COLUMNS = {
    "PRESSAO ATMOSFERICA AO NIVEL DA ESTACAO, HORARIA (mB)": "pressure_hpa",
    "TEMPERATURA DO AR - BULBO SECO, HORARIA (°C)": "temperature_C",
    "TEMPERATURA DO PONTO DE ORVALHO (°C)": "dewpoint_C",
    "UMIDADE RELATIVA DO AR, HORARIA (%)": "relative_humidity_pct",
    "VENTO, DIREÇÃO HORARIA (gr) (° (gr))": "wind_dir_deg",
    "VENTO, VELOCIDADE HORARIA (m/s)": "wind_speed_ms",
}


def _parse_header(lines):
    def val(line):
        return line.split(";", 1)[1].strip()

    header = {}
    for line in lines:
        line = line.strip()
        if line.startswith("REGIAO"):
            header["regiao"] = val(line)
        elif line.startswith("UF"):
            header["uf"] = val(line)
        elif line.startswith("ESTACAO"):
            header["estacao"] = val(line)
        elif line.startswith("CODIGO"):
            header["codigo_wmo"] = val(line)
        elif line.startswith("LATITUDE"):
            header["lat"] = float(val(line).replace(",", "."))
        elif line.startswith("LONGITUDE"):
            header["lon"] = float(val(line).replace(",", "."))
        elif line.startswith("ALTITUDE"):
            header["altitude"] = float(val(line).replace(",", "."))
    return header


def scan_stations(zip_path, dp):
    """Le so o cabecalho (8 linhas) de cada estacao do zip e testa contra a casca."""
    stations = []
    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            with z.open(name) as f:
                lines = [f.readline().decode("latin1") for _ in range(8)]
            header = _parse_header(lines)
            if "lat" not in header or "lon" not in header:
                continue
            inside, i, j = dp.is_inside(header["lat"], header["lon"])
            stations.append({
                "file": name, "inside_casca": inside, "grid_i": i, "grid_j": j, **header,
            })
    return stations


def read_target_hour(zip_path, name, target_date, target_hour_utc):
    with zipfile.ZipFile(zip_path) as z:
        raw = z.read(name).decode("latin1")
    lines = raw.splitlines()
    df = pd.read_csv(io.StringIO("\n".join(lines[8:])), sep=";", decimal=",")
    df.columns = [c.strip() for c in df.columns]

    hour_str = f"{target_hour_utc:02d}00 UTC"
    row = df[(df["Data"] == target_date) & (df["Hora UTC"].str.strip() == hour_str)]
    if row.empty:
        return None
    row = row.iloc[0]
    out = {}
    for col, key in TARGET_COLUMNS.items():
        if col in df.columns:
            out[key] = row[col]
    return out


def process_all(dp=None):
    if dp is None:
        dp = DomainProjection(config.WRFINPUT_PATH)

    stations = scan_stations(config.INMET_ZIP_PATH, dp)
    inside_stations = [s for s in stations if s["inside_casca"]]

    rows = []
    for st in inside_stations:
        obs = read_target_hour(
            config.INMET_ZIP_PATH, st["file"], config.TARGET_DATE_INMET, config.TARGET_HOUR_UTC
        )
        row = {
            "codigo_wmo": st["codigo_wmo"],
            "estacao": st["estacao"],
            "uf": st["uf"],
            "lat": st["lat"],
            "lon": st["lon"],
            "altitude_m": st["altitude"],
            "grid_i": round(st["grid_i"], 2),
            "grid_j": round(st["grid_j"], 2),
            "has_target_hour_obs": obs is not None,
        }
        if obs:
            row.update(obs)
        rows.append(row)

    out_dir = config.OUTPUT_DIR / "inmet_surface"
    out_dir.mkdir(parents=True, exist_ok=True)
    df_out = pd.DataFrame(rows)
    df_out.to_csv(out_dir / "inmet_surface_filtered.csv", index=False)

    report_rows = [{
        "source": "inmet_surface",
        "id": r["codigo_wmo"],
        "name": r["estacao"],
        "lat": r["lat"],
        "lon": r["lon"],
        "inside_casca": True,
        "grid_i": r["grid_i"],
        "grid_j": r["grid_j"],
    } for r in rows]

    summary = {
        "total_estacoes_zip": len(stations),
        "estacoes_dentro_casca": len(inside_stations),
        "estacoes_com_obs_alvo": int(df_out["has_target_hour_obs"].sum()) if rows else 0,
    }
    return report_rows, summary


def main():
    report_rows, summary = process_all()
    print(f"INMET: {summary['total_estacoes_zip']} estacoes no zip, "
          f"{summary['estacoes_dentro_casca']} dentro da casca, "
          f"{summary['estacoes_com_obs_alvo']} com observacao na data/hora-alvo")
    for row in report_rows:
        print(f"  {row['id']} {row['name']}: i={row['grid_i']}, j={row['grid_j']}")


if __name__ == "__main__":
    main()
