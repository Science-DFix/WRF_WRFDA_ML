"""Fatias horizontais da pseudo-observacao: um mapa 2D (lat x lon) por nivel de
pressao, no estilo do exemplo de referencia (382_2018_4460_Fig1.jpeg - niveis
empilhados). Cada figura tem 3 subplots empilhados (1 nivel por subplot); a
camada inteira (todos os niveis validos da casca, nao so uma amostra) e
coberta gerando varias figuras em sequencia, na mesma pagina.

Roda com: python -m pseudo_obs.plot.build_slices
Saida: pseudo_obs/plot/output/fatias_niveis.html
"""

from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from pseudo_obs.plot import palette, points

OUTPUT_HTML = Path(__file__).resolve().parent / "output" / "fatias_niveis.html"

MUTED_INK = palette.MUTED_INK

LEVELS_PER_FIGURE = 3


def _chunk(seq, size):
    return [seq[i:i + size] for i in range(0, len(seq), size)]


def build_slice_figure(lon_1d, lat_1d, level_idxs, levels, final, boundary_lat, boundary_lon):
    n_rows = len(level_idxs)
    alt_km = 44.331 * (1.0 - (levels[list(level_idxs)] / 1013.25) ** (1.0 / 5.255))

    titles = [
        f"{levels[idx]:.1f} hPa (~{alt:.1f} km)"
        for idx, alt in zip(level_idxs, alt_km)
    ]
    fig = make_subplots(rows=n_rows, cols=1, subplot_titles=titles, vertical_spacing=0.08)

    for row, idx in enumerate(level_idxs, start=1):
        field = final[idx]
        zmin, zmax = palette.symmetric_range(float(np.nanmin(field)), float(np.nanmax(field)))
        fig.add_trace(
            go.Heatmap(
                x=lon_1d, y=lat_1d, z=field,
                zmin=zmin, zmax=zmax,
                colorscale=palette.DIVERGING_COLORSCALE, zsmooth="best",
                colorbar=dict(title="K", len=1.0 / n_rows * 0.85, thickness=14),
            ),
            row=row, col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=boundary_lon, y=boundary_lat, mode="lines",
                line=dict(color=MUTED_INK, width=1),
                hoverinfo="skip", showlegend=False,
            ),
            row=row, col=1,
        )

    # posiciona cada colorbar no centro vertical do seu proprio subplot
    heatmap_traces = [t for t in fig.data if isinstance(t, go.Heatmap)]
    for row, trace in enumerate(heatmap_traces, start=1):
        yaxis_key = "yaxis" if row == 1 else f"yaxis{row}"
        domain = fig.layout[yaxis_key].domain
        y_center = (domain[0] + domain[1]) / 2
        trace.colorbar.y = y_center
        trace.colorbar.yanchor = "middle"

    for row in range(1, n_rows + 1):
        fig.update_xaxes(title_text="lon" if row == n_rows else None,
                          showgrid=False, zeroline=False, color=MUTED_INK, row=row, col=1)
        fig.update_yaxes(title_text="lat", showgrid=False, zeroline=False,
                          color=MUTED_INK, row=row, col=1)

    fig.update_layout(
        height=280 * n_rows,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=MUTED_INK, family="system-ui, -apple-system, 'Segoe UI', sans-serif"),
        margin=dict(l=50, r=70, t=40, b=40),
    )
    for ann in fig.layout.annotations:
        ann.font = dict(color=MUTED_INK, size=13)

    return fig


def build_all_figures(step=2):
    lat2d, lon2d, levels, final = points.load_final_field()
    boundary_lat, boundary_lon = points.domain_boundary(lat2d, lon2d)
    # downsample leve so pra aliviar o tamanho da pagina (23 figuras x 3 mapas) -
    # zsmooth="best" no Heatmap disfarça a perda de resolucao visualmente
    lon_1d = lon2d[0, ::step]
    lat_1d = lat2d[::step, 0]
    final = final[:, ::step, ::step]

    # do nivel mais proximo da superficie para o topo (ordem descendente de pressao)
    all_idxs = list(range(len(levels)))
    groups = _chunk(all_idxs, LEVELS_PER_FIGURE)

    figures = []
    for group in groups:
        fig = build_slice_figure(lon_1d, lat_1d, group, levels, final, boundary_lat, boundary_lon)
        figures.append((levels[group[0]], levels[group[-1]], fig))
    return figures, len(levels)


PAGE_TEMPLATE = """<style>
.viz-root {{
  --surface-1: #fcfcfb; --page-plane: #f9f9f7;
  --text-primary: #0b0b0b; --text-secondary: #52514e;
  --border: rgba(11,11,11,0.10);
  background: var(--page-plane); color: var(--text-primary);
  font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
  padding: 24px; max-width: 1000px; margin: 0 auto;
}}
@media (prefers-color-scheme: dark) {{
  .viz-root {{ --surface-1: #1a1a19; --page-plane: #0d0d0d; --text-primary: #ffffff;
    --text-secondary: #c3c2b7; --border: rgba(255,255,255,0.10); }}
}}
:root[data-theme="dark"] .viz-root {{ --surface-1: #1a1a19; --page-plane: #0d0d0d;
  --text-primary: #ffffff; --text-secondary: #c3c2b7; --border: rgba(255,255,255,0.10); }}
:root[data-theme="light"] .viz-root {{ --surface-1: #fcfcfb; --page-plane: #f9f9f7;
  --text-primary: #0b0b0b; --text-secondary: #52514e; --border: rgba(11,11,11,0.10); }}
.viz-root h1 {{ font-size: 1.2rem; margin-bottom: 4px; }}
.viz-root p {{ color: var(--text-secondary); font-size: 0.9rem; }}
.viz-card {{ background: var(--surface-1); border: 1px solid var(--border);
  border-radius: 12px; padding: 8px; margin-bottom: 20px; overflow-x: auto; }}
.viz-card h2 {{ font-size: 0.85rem; color: var(--text-secondary); margin: 4px 8px; }}
</style>
<div class="viz-root">
  <h1>Pseudo-observação WRF+ML-DA — fatias por nível de pressão</h1>
  <p>Campo final (background + krigagem) fatiado nível a nível, do mais próximo da
  superfície até o topo da casca — {n_levels} níveis no total, agrupados de
  {levels_per_figure} em {levels_per_figure} por figura.</p>
{cards}
</div>
"""

CARD_TEMPLATE = """  <div class="viz-card">
    <h2>Níveis {p_first:.1f} a {p_last:.1f} hPa</h2>
{fig_div}
  </div>
"""


def main():
    figures, n_levels = build_all_figures()

    cards = []
    for i, (p_first, p_last, fig) in enumerate(figures):
        fig_div = fig.to_html(
            full_html=False,
            include_plotlyjs="inline" if i == 0 else False,
            config={"responsive": True},
        )
        cards.append(CARD_TEMPLATE.format(p_first=p_first, p_last=p_last, fig_div=fig_div))

    html = PAGE_TEMPLATE.format(
        n_levels=n_levels, levels_per_figure=LEVELS_PER_FIGURE, cards="".join(cards)
    )
    OUTPUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_HTML.write_text(html, encoding="utf-8")
    print(f"salvo em {OUTPUT_HTML}")
    print(f"{len(figures)} figuras, {n_levels} niveis no total")


if __name__ == "__main__":
    main()
