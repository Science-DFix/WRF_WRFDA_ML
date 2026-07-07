"""Grafico 2D (so localizacao) dos pontos efetivamente usados na nuvem de
observacao, um painel por fonte: radiossonda fixa, radiossonda deriva
(subida/descida), GOES, INMET. Separado do grafico 3D de proposito (ver
build_volume.py) - sao preocupacoes independentes, sem risco de um quebrar
o outro.

Roda com: python -m pseudo_obs.plot.build_locations
Saida: pseudo_obs/plot/output/localizacao_pontos.html
"""

from pathlib import Path

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from pseudo_obs import config
from pseudo_obs.domain_mask import DomainProjection
from pseudo_obs.plot import points

OUTPUT_HTML = Path(__file__).resolve().parent / "output" / "localizacao_pontos.html"

BLUE_SEQUENTIAL = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7",
                   "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#0d366b"]
COLORSCALE_BLUE = [[i / (len(BLUE_SEQUENTIAL) - 1), c] for i, c in enumerate(BLUE_SEQUENTIAL)]
CATEGORICAL_BLUE = "#2a78d6"
MUTED_INK = "#898781"
WARNING = "#fab219"


def _add_boundary(fig, boundary_lat, boundary_lon, col):
    fig.add_trace(
        go.Scatter(
            x=boundary_lon, y=boundary_lat, mode="lines",
            line=dict(color=MUTED_INK, width=1),
            hoverinfo="skip", showlegend=False,
        ),
        row=1, col=col,
    )


def _add_identity_points(fig, df, col, name):
    if len(df) == 0:
        fig.add_annotation(
            text=f"⚠ sem pontos usados<br>({name})", showarrow=False,
            font=dict(color=WARNING, size=12), row=1, col=col,
        )
        return
    fig.add_trace(
        go.Scatter(
            x=df["lon"], y=df["lat"], mode="markers",
            marker=dict(color=CATEGORICAL_BLUE, size=9, line=dict(width=1, color="white")),
            text=[f"{lbl}<br>{n} nivel(is) usado(s)" for lbl, n in zip(df["label"], df["n_levels"])],
            hovertemplate="%{text}<extra></extra>",
            showlegend=False,
        ),
        row=1, col=col,
    )


def _add_drift_points(fig, df, col, name, showscale):
    if len(df) == 0:
        fig.add_annotation(
            text=f"⚠ sem pontos usados<br>({name})", showarrow=False,
            font=dict(color=WARNING, size=12), row=1, col=col,
        )
        return
    marker = dict(color=df["pressure_hpa"], colorscale=COLORSCALE_BLUE, size=5, showscale=showscale)
    if showscale:
        marker["colorbar"] = dict(title="hPa", len=0.8)
    fig.add_trace(
        go.Scatter(
            x=df["lon"], y=df["lat"], mode="markers",
            marker=marker,
            text=[f"{p:.0f} hPa, {t - 273.15:.1f} °C" for p, t in zip(df["pressure_hpa"], df["temperature_K"])],
            hovertemplate="%{text}<extra></extra>",
            showlegend=False,
        ),
        row=1, col=col,
    )


def build_locations_figure():
    dp = DomainProjection(config.WRFINPUT_PATH)
    casca_lat, casca_lon, levels = points.load_casca()
    boundary_lat, boundary_lon = points.domain_boundary(casca_lat, casca_lon)

    fixed_df = points.radiosonde_fixed_points(dp, levels)
    ascent_df, descent_df = points.radiosonde_drift_ascent_descent(dp, levels)
    goes_df = points.goes_points(dp, casca_lat, casca_lon, levels)
    inmet_df = points.inmet_points(dp, levels)

    fig = make_subplots(
        rows=1, cols=5,
        horizontal_spacing=0.04,
        subplot_titles=(
            "Radiossonda fixa", "Radiossonda deriva — subida",
            "Radiossonda deriva — descida", "GOES LVTP", "INMET",
        ),
    )

    panels = [
        (fixed_df, "identity", "Radiossonda fixa", 1),
        (ascent_df, "drift", "Radiossonda deriva — subida", 2),
        (descent_df, "drift", "Radiossonda deriva — descida", 3),
        (goes_df, "identity", "GOES LVTP", 4),
        (inmet_df, "identity", "INMET", 5),
    ]
    for df, kind, name, col in panels:
        _add_boundary(fig, boundary_lat, boundary_lon, col=col)
        if kind == "identity":
            _add_identity_points(fig, df, col=col, name=name)
        else:
            _add_drift_points(fig, df, col=col, name=name, showscale=(col == 2))

    for col in range(1, 6):
        fig.update_xaxes(range=[boundary_lon.min() - 0.5, boundary_lon.max() + 0.5],
                          showgrid=False, zeroline=False, color=MUTED_INK,
                          title_text="lon" if col == 1 else None, row=1, col=col)
        fig.update_yaxes(range=[boundary_lat.min() - 0.5, boundary_lat.max() + 0.5],
                          showgrid=False, zeroline=False, color=MUTED_INK,
                          title_text="lat" if col == 1 else None, row=1, col=col)

    fig.update_layout(
        height=420,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=MUTED_INK, family="system-ui, -apple-system, 'Segoe UI', sans-serif"),
        margin=dict(l=40, r=40, t=40, b=20),
    )
    for ann in fig.layout.annotations:
        if ann.text and "⚠" not in ann.text:
            ann.font = dict(color=MUTED_INK, size=13)

    counts = dict(
        n_fixed=len(fixed_df), n_ascent=len(ascent_df), n_descent=len(descent_df),
        n_goes=len(goes_df), n_inmet=len(inmet_df),
    )
    return fig, counts


PAGE_TEMPLATE = """<style>
.viz-root {{
  --surface-1: #fcfcfb; --page-plane: #f9f9f7;
  --text-primary: #0b0b0b; --text-secondary: #52514e;
  --border: rgba(11,11,11,0.10);
  background: var(--page-plane); color: var(--text-primary);
  font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
  padding: 24px; max-width: 1400px; margin: 0 auto;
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
  border-radius: 12px; padding: 8px; overflow-x: auto; }}
.viz-summary {{ display: flex; gap: 18px; flex-wrap: wrap; margin: 10px 0 18px 0;
  font-size: 0.85rem; color: var(--text-secondary); }}
.viz-summary b {{ color: var(--text-primary); }}
</style>
<div class="viz-root">
  <h1>Pseudo-observação WRF+ML-DA — localização dos pontos usados</h1>
  <p>Pontos efetivamente usados na nuvem de observação (após filtro de domínio e faixa
  vertical), um painel por fonte. O contorno cinza é a borda real da casca.</p>
  <div class="viz-summary">
    <span><b>{n_fixed}</b> pontos radiossonda fixa</span>
    <span><b>{n_ascent}</b> pontos subida</span>
    <span><b>{n_descent}</b> pontos descida</span>
    <span><b>{n_goes}</b> pontos GOES</span>
    <span><b>{n_inmet}</b> estações INMET</span>
  </div>
  <div class="viz-card">
{locations_div}
  </div>
</div>
"""


def main():
    fig, counts = build_locations_figure()
    locations_div = fig.to_html(full_html=False, include_plotlyjs="inline", config={"responsive": True})
    html = PAGE_TEMPLATE.format(locations_div=locations_div, **counts)
    OUTPUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_HTML.write_text(html, encoding="utf-8")
    print(f"salvo em {OUTPUT_HTML}")
    print(counts)


if __name__ == "__main__":
    main()
