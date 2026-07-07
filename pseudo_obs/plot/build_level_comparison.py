"""Compara, num nivel de pressao escolhido: background do WRF, pseudo-observacao
final (analise) e a diferenca entre os dois (modelo - pseudo-obs).

Roda com: python -m pseudo_obs.plot.build_level_comparison <hPa>
Exemplo:  python -m pseudo_obs.plot.build_level_comparison 500
Saida: pseudo_obs/plot/output/comparacao_<hPa>hpa.png
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pseudo_obs.plot import palette, points

OUTPUT_DIR = Path(__file__).resolve().parent / "output"


def nearest_level_index(levels, target_hpa):
    return int(np.argmin(np.abs(levels - target_hpa)))


def build_figure(target_hpa):
    lat2d, lon2d, levels, background, analysis = points.load_background_and_analysis()
    boundary_lat, boundary_lon = points.domain_boundary(lat2d, lon2d)
    idx = nearest_level_index(levels, target_hpa)
    level_real = float(levels[idx])

    bg = background[idx]
    an = analysis[idx]
    diff = bg - an  # modelo - pseudo-obs

    if np.isnan(bg).all():
        print(f"aviso: nivel {level_real:.1f} hPa nao tem background do WRF "
              "(nivel de preenchimento acima da pressao de superficie real) - "
              "a analise ainda pode ter dado (so de observacao).")

    temp_vmin = np.nanmin([np.nanmin(bg) if not np.isnan(bg).all() else np.nan,
                           np.nanmin(an) if not np.isnan(an).all() else np.nan])
    temp_vmax = np.nanmax([np.nanmax(bg) if not np.isnan(bg).all() else np.nan,
                           np.nanmax(an) if not np.isnan(an).all() else np.nan])
    temp_norm = palette.matplotlib_norm(temp_vmin, temp_vmax)

    max_abs_diff = np.nanmax(np.abs(diff)) if not np.isnan(diff).all() else 1.0
    diff_norm = palette.matplotlib_norm(-max_abs_diff, max_abs_diff, vcenter=0.0)

    cmap = palette.matplotlib_cmap()

    fig, axes = plt.subplots(1, 3, figsize=(19, 5.8))
    panels = [
        (axes[0], bg, "Background (WRF)", temp_norm, "Temperatura (K)"),
        (axes[1], an, "Pseudo-observação (análise)", temp_norm, "Temperatura (K)"),
        (axes[2], diff, "Diferença (modelo − pseudo-obs)", diff_norm, "ΔT (K)"),
    ]
    for ax, field, title, norm, cbar_label in panels:
        pcm = ax.pcolormesh(lon2d, lat2d, field, cmap=cmap, norm=norm, shading="auto")
        ax.plot(boundary_lon, boundary_lat, color=palette.MUTED_INK, linewidth=1)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel("lon")
        ax.set_ylabel("lat")
        ax.set_aspect("equal")
        fig.colorbar(pcm, ax=ax, label=cbar_label, shrink=0.85)

    fig.suptitle(f"Nível {level_real:.1f} hPa — branco = 0 °C (painéis 1-2) / sem diferença (painel 3)",
                 fontsize=13)
    fig.tight_layout()
    return fig, level_real


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level_hpa", type=float, help="nível de pressão alvo, em hPa (ex.: 500)")
    args = parser.parse_args()

    fig, level_real = build_figure(args.level_hpa)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUTPUT_DIR / f"comparacao_{level_real:.0f}hpa.png"
    fig.savefig(out_path, dpi=150, facecolor="white")
    print(f"salvo em {out_path}")


if __name__ == "__main__":
    main()
