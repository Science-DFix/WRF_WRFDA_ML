"""Utilitarios meteorologicos pequenos, reaproveitados pelos parsers de radiossonda/GOES."""

import numpy as np
from scipy.interpolate import PchipInterpolator


def wind_to_uv(direction_deg, speed):
    """Direcao meteorologica (de onde o vento vem, graus a partir do norte) + modulo -> (U, V) em m/s."""
    direction_deg = np.asarray(direction_deg, dtype=float)
    speed = np.asarray(speed, dtype=float)
    rad = np.deg2rad(direction_deg)
    u = -speed * np.sin(rad)
    v = -speed * np.cos(rad)
    return u, v


def celsius_to_kelvin(t_celsius):
    return np.asarray(t_celsius, dtype=float) + 273.15


def interp_to_levels(pressure_hpa, values, target_levels_hpa):
    """Interpola 'values' (definidos em pressure_hpa) para target_levels_hpa, com
    PCHIP (cubico shape-preserving, sem overshoot em inversoes) em log(pressao).
    Fora do range observado -> NaN (sem extrapolar)."""
    pressure_hpa = np.asarray(pressure_hpa, dtype=float)
    values = np.asarray(values, dtype=float)
    target_levels_hpa = np.asarray(target_levels_hpa, dtype=float)

    valid = np.isfinite(pressure_hpa) & np.isfinite(values) & (pressure_hpa > 0)
    if valid.sum() < 2:
        return np.full(target_levels_hpa.shape, np.nan)

    p = pressure_hpa[valid]
    v = values[valid]
    order = np.argsort(p)
    p = p[order]
    v = v[order]

    # PCHIP exige x estritamente crescente: remove niveis de pressao duplicados
    p_unique, idx_unique = np.unique(p, return_index=True)
    v_unique = v[idx_unique]
    if len(p_unique) < 2:
        return np.full(target_levels_hpa.shape, np.nan)

    log_p = np.log(p_unique)
    log_target = np.log(target_levels_hpa)

    interpolator = PchipInterpolator(log_p, v_unique, extrapolate=False)
    result = interpolator(log_target)
    return np.asarray(result, dtype=float)
