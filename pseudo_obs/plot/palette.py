"""Paleta de cores compartilhada pelos scripts de plot deste projeto.

Temperatura: diverging azul (frio) -> branco (0 C) -> laranja (quente), com o
branco sempre ancorado em ZERO_C_K - nao uma paleta sequencial (a antiga, so
azul, nao deixava claro onde ficava o congelamento nem separava bem frio de
quente à primeira vista).
"""

import numpy as np

ZERO_C_K = 273.15

DIVERGING_COLORS = [
    "#0d366b", "#184f95", "#256abf", "#5598e7", "#9ec5f4", "#cde2fb",
    "#fdf3ec", "#fbd7b7", "#f3a969", "#eb6834", "#c14e1e", "#8a3712",
]
DIVERGING_COLORSCALE = [[i / (len(DIVERGING_COLORS) - 1), c] for i, c in enumerate(DIVERGING_COLORS)]

MUTED_INK = "#898781"
WARNING = "#fab219"
CATEGORICAL_BLUE = "#2a78d6"


def symmetric_range(vmin, vmax, vcenter=ZERO_C_K, min_half_range=1.0):
    """Faixa (vmin_sym, vmax_sym) simetrica ao redor de vcenter, contendo
    [vmin, vmax] - garante que o branco caia exatamente no centro da paleta
    (fracao 0.5), mesmo com dados assimetricos ao redor do 0 C."""
    half_range = max(vmax - vcenter, vcenter - vmin, min_half_range)
    return vcenter - half_range, vcenter + half_range


def matplotlib_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("blue_white_orange", DIVERGING_COLORS, N=256)


def matplotlib_norm(vmin, vmax, vcenter=ZERO_C_K):
    from matplotlib.colors import TwoSlopeNorm
    vmin_sym, vmax_sym = symmetric_range(vmin, vmax, vcenter)
    return TwoSlopeNorm(vmin=vmin_sym, vcenter=vcenter, vmax=vmax_sym)
