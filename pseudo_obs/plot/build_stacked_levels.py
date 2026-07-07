"""Reproduz o estilo do exemplo de referencia (382_2018_4460_Fig1.jpeg): niveis
de pressao empilhados como planos horizontais numa perspectiva 3D, sem Plotly -
so matplotlib (mpl_toolkits.mplot3d).

Cobre a camada inteira (todos os 67 niveis da casca, nao so uma amostra): cada
figura empilha 3 niveis; a proxima figura pega os proximos 3, e assim ate
acabar - 23 figuras no total, salvas como PNGs numerados e reunidas num PDF
de multiplas paginas.

Paleta: azul -> branco -> laranja, com o branco centrado em 0 C (273.15 K) -
a mesma para todas as figuras deste projeto que mostram temperatura.

Roda com: python -m pseudo_obs.plot.build_stacked_levels
Saida: pseudo_obs/plot/output/niveis_empilhados/*.png +
       pseudo_obs/plot/output/niveis_empilhados.pdf
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (registra o projection="3d")

from pseudo_obs.plot import palette, points

OUTPUT_DIR = Path(__file__).resolve().parent / "output" / "niveis_empilhados"
OUTPUT_PDF = Path(__file__).resolve().parent / "output" / "niveis_empilhados.pdf"

LEVELS_PER_FIGURE = 3
# lat a esquerda, lon embaixo a direita (igual ao exemplo enviado) - achado
# testando varios angulos: azim=-60 deixava "lat" a direita, -120 espelha
# pro lado certo sem mudar quem fica embaixo (lon).
VIEW_ELEV, VIEW_AZIM = 18, -120

# espacamento vertical ARTIFICIAL entre os planos empilhados (nao a altitude
# real): niveis consecutivos da casca ficam so ~15-25 hPa (as vezes <0.5 km)
# um do outro, entao usar a altitude de verdade deixava os 3 planos quase
# colados (o do meio praticamente sumia). Cada plano fica nesse espacamento
# fixo; o valor real (hPa e km) continua no rotulo de cada plano.
SYNTHETIC_LAYER_SPACING_KM = 3.0


def _chunk(seq, size):
    return [seq[i:i + size] for i in range(0, len(seq), size)]


def build_figure(level_idxs, lat2d, lon2d, levels, final):
    alt_km = 44.331 * (1.0 - (levels / 1013.25) ** (1.0 / 5.255))

    vmin = min(final[i].min() for i in level_idxs)
    vmax = max(final[i].max() for i in level_idxs)
    norm = palette.matplotlib_norm(vmin, vmax)
    cmap = palette.matplotlib_cmap()
    # levels EXPLICITOS (nao um inteiro) - senao contourf reescala cada chamada
    # dentro do proprio range LOCAL dos dados, e as cores deixam de ser
    # comparaveis entre niveis (300K precisa ser a mesma cor em qualquer altura)
    shared_levels = np.linspace(norm.vmin, norm.vmax, 30)

    fig = plt.figure(figsize=(9, 9))
    ax = fig.add_subplot(111, projection="3d")

    # do mais alto (topo) pro mais baixo (superficie); cada um recebe uma
    # "fatia" de altura sintetica igualmente espacada, so pra separar
    # visualmente - nao e a escala real.
    ordered = sorted(level_idxs, key=lambda i: alt_km[i], reverse=True)
    n = len(ordered)
    for rank, idx in enumerate(ordered):
        z_synthetic = (n - 1 - rank) * SYNTHETIC_LAYER_SPACING_KM
        cs = ax.contourf(
            lon2d, lat2d, final[idx],
            zdir="z", offset=z_synthetic,
            levels=shared_levels, cmap=cmap, norm=norm, alpha=0.92,
        )
        ax.text(
            lon2d.min() - 1.5, lat2d.max(), z_synthetic,
            f"{levels[idx]:.0f} hPa (~{alt_km[idx]:.1f} km)",
            fontsize=10, color="#52514e", va="center", ha="right",
        )

    ax.set_zlim(-1, (n - 1) * SYNTHETIC_LAYER_SPACING_KM + 1)
    ax.set_xlabel("lon")
    ax.set_ylabel("lat")
    ax.set_zticks([])
    ax.view_init(elev=VIEW_ELEV, azim=VIEW_AZIM)
    ax.set_box_aspect((1.3, 1.3, 1.0))

    cbar = fig.colorbar(cs, ax=ax, shrink=0.6, pad=0.1)
    cbar.set_label("Temperatura (K) — branco = 0 °C")

    p_first = levels[level_idxs[0]]
    p_last = levels[level_idxs[-1]]
    fig.suptitle(f"Pseudo-observação de temperatura — níveis {p_first:.0f} a {p_last:.0f} hPa",
                 fontsize=13)
    fig.text(0.5, 0.005, "separação vertical exagerada para clareza — não está em escala real",
              ha="center", fontsize=9, color="#898781")
    fig.tight_layout()
    fig.subplots_adjust(left=0.16)
    return fig


def main():
    lat2d, lon2d, levels, final = points.load_final_field()
    groups = _chunk(list(range(len(levels))), LEVELS_PER_FIGURE)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    with PdfPages(OUTPUT_PDF) as pdf:
        for i, group in enumerate(groups, start=1):
            fig = build_figure(group, lat2d, lon2d, levels, final)
            png_path = OUTPUT_DIR / f"niveis_{i:02d}.png"
            fig.savefig(png_path, dpi=150, facecolor="white")
            pdf.savefig(fig, facecolor="white")
            plt.close(fig)

    print(f"{len(groups)} figuras salvas em {OUTPUT_DIR}/")
    print(f"PDF combinado em {OUTPUT_PDF}")


if __name__ == "__main__":
    main()
