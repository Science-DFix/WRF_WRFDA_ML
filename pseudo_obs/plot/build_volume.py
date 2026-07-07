"""Grafico 3D volumetrico (unico foco deste script) do campo final da
pseudo-observacao (background + krigagem), todos os niveis da casca.

Fica isolado do resto de propósito: misturar 'scene' (3D) com paineis 'xy'
(2D) num make_subplots com colspan e um caso de uso fragil do Plotly (o
dominio da cena saia degenerado e o volume renderizava em branco). Uma
figura 3D sozinha, com dominio padrao [0,1]x[0,1], nao tem esse problema.

Roda com: python -m pseudo_obs.plot.build_volume
Saida: pseudo_obs/plot/output/volume_3d.html
"""

from pathlib import Path

import numpy as np
import plotly.graph_objects as go

from pseudo_obs.plot import palette, points

OUTPUT_HTML = Path(__file__).resolve().parent / "output" / "volume_3d.html"

MUTED_INK = palette.MUTED_INK


def build_volume_figure(step=6, opacity=0.15, surface_count=21):
    lon_v, lat_v, alt_v, temp_v = points.volumetric_field(step=step)
    temp_min, temp_max = palette.symmetric_range(
        float(np.nanmin(temp_v)), float(np.nanmax(temp_v))
    )

    fig = go.Figure(
        data=go.Volume(
            x=lon_v, y=lat_v, z=alt_v, value=temp_v,
            isomin=temp_min, isomax=temp_max,
            opacity=opacity, surface_count=surface_count,
            colorscale=palette.DIVERGING_COLORSCALE,
            colorbar=dict(title="K"),
            caps=dict(x_show=False, y_show=False, z_show=False),
        )
    )
    fig.update_layout(
        title="Pseudo-observação de temperatura — domínio 3D (todos os níveis, krigagem/OI)",
        height=750,
        scene=dict(
            xaxis_title="lon", yaxis_title="lat", zaxis_title="altitude aprox. (km)",
            xaxis_color=MUTED_INK, yaxis_color=MUTED_INK, zaxis_color=MUTED_INK,
            aspectmode="manual", aspectratio=dict(x=1.4, y=1.4, z=0.9),
        ),
        paper_bgcolor="rgba(0,0,0,0)",
        font=dict(color=MUTED_INK, family="system-ui, -apple-system, 'Segoe UI', sans-serif"),
        margin=dict(l=10, r=10, t=60, b=10),
    )
    return fig, len(temp_v)


PAGE_TEMPLATE = """<style>
.viz-root {{
  --surface-1: #fcfcfb; --page-plane: #f9f9f7;
  --text-primary: #0b0b0b; --text-secondary: #52514e;
  --border: rgba(11,11,11,0.10);
  background: var(--page-plane); color: var(--text-primary);
  font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
  padding: 24px; max-width: 1100px; margin: 0 auto;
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
  border-radius: 12px; padding: 8px; }}
</style>
<div class="viz-root">
  <h1>Pseudo-observação WRF+ML-DA — volume 3D</h1>
  <p>Campo final (background do WRF + observações krigadas) em todos os 67 níveis de
  pressão da casca, amostrado a cada 6 pontos horizontais (~{n_volumetric} pontos no
  total). Renderização volumétrica translúcida (go.Volume) — arraste para rotacionar.</p>
  <div class="viz-card">
{volume_div}
  </div>
</div>
"""


def main():
    fig, n_volumetric = build_volume_figure()
    volume_div = fig.to_html(full_html=False, include_plotlyjs="inline", config={"responsive": True})
    html = PAGE_TEMPLATE.format(volume_div=volume_div, n_volumetric=n_volumetric)
    OUTPUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_HTML.write_text(html, encoding="utf-8")
    print(f"salvo em {OUTPUT_HTML}")
    print(f"{n_volumetric} pontos no volumetrico")


if __name__ == "__main__":
    main()
