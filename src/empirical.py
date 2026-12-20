"""
Empirical benchmarks digitised from the published record.

Sources
-------
Ashton, J.C. (2000) The Evolution of Avian Growth Rates in Variable
    Environments. Unpublished PhD thesis, Massey University, New Zealand.
Ashton, J.C. & Armstrong, D.P. (2002) Facultative prioritization of wing
    growth in the Welcome Swallow Hirundo neoxena. Ibis 144: 470-477.

The growth trajectories in Fig. 3 of the Ibis paper were fitted with the
four-parameter Janoschek function, not a symmetric logistic:

    Y(t) = A - (A - Y0) * exp(-k * t**delta)

The Janoschek form was chosen because it places the inflection point freely
-- delta controls where the curve turns over -- without the convergence
instability that the Richards equation suffers. It is, however, a purely
phenomenological shape parameter: delta is estimated from the data and has
no mechanistic interpretation. One of the claims this model makes is that
the asymmetric inflection timing delta describes is an *emergent*
consequence of allocation rules and the energy budget, and so does not need
to be fitted at all.
"""

import numpy as np
from scipy.optimize import curve_fit

# --------------------------------------------------------------------------
# Digitised Fig. 3, Ashton & Armstrong (2002)
# Mass is normalised to reduced-brood peak mass (18.92 g); wing length to
# reduced-brood maximum wing length.
# --------------------------------------------------------------------------

FIG3_MASS_REDUCED = (
    np.array([1.0, 3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 15.0]),
    np.array([0.09, 0.17, 0.31, 0.50, 0.70, 0.84, 0.93, 0.97]),
)
FIG3_MASS_ENLARGED = (
    np.array([1.0, 3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 15.0]),
    np.array([0.09, 0.17, 0.31, 0.48, 0.65, 0.78, 0.86, 0.90]),
)
FIG3_WING_REDUCED = (
    np.array([1.0, 5.0, 9.0, 13.0, 17.0, 21.0]),
    np.array([0.05, 0.14, 0.32, 0.59, 0.82, 0.94]),
)
FIG3_WING_ENLARGED = (
    np.array([1.0, 5.0, 9.0, 13.0, 17.0, 21.0]),
    np.array([0.05, 0.14, 0.32, 0.59, 0.82, 0.94]),
)

# Table 2 (means +/- SD) and Table 1 ratios.
TABLE2 = {
    "enlarged": {"n": 7, "brood_initial": 3.14, "brood_experimental": 4.29,
                 "mass_rate": 1.69, "mass_rate_sd": 0.05,
                 "peak_mass": 17.57, "peak_mass_sd": 0.15,
                 "wing_rate": 4.99, "wing_rate_sd": 0.12},
    "reduced": {"n": 4, "brood_initial": 3.75, "brood_experimental": 1.75,
                "mass_rate": 1.85, "mass_rate_sd": 0.11,
                "peak_mass": 18.92, "peak_mass_sd": 1.06,
                "wing_rate": 5.00, "wing_rate_sd": 0.18},
}

TABLE1 = {
    "by_brood": {"n": 19, "DM_NM": 0.34, "DM_NM_se": 0.02,
                 "DW_NW": 0.97, "DW_NW_se": 0.03},
    "by_site": {"n": 8, "DM_NM": 0.35, "DM_NM_se": 0.02,
                "DW_NW": 0.98, "DW_NW_se": 0.03},
}

# Gut-content control, November 1999, n = 5 chicks: of 0.84 +/- 0.06 g lost
# over 6.5 h, 0.79 +/- 0.05 g was recovered as faeces. Mass lost during an
# acute fast is therefore overwhelmingly gut clearance, not tissue catabolism.
GUT_CONTROL = {"n": 5, "mass_lost_g": 0.84, "mass_lost_sd": 0.06,
               "faeces_g": 0.79, "faeces_sd": 0.05}

# Fig. A3 of the thesis: daily energy requirement, kJ/day.
FIG_A3 = {
    "blackbird": {"day1": 25.0, "peak": 120.0, "peak_day": 11.0, "day15": 95.0},
    "petrel_max": {"day1": 45.0, "peak": 150.0, "peak_day": 23.5, "day43": 120.0},
    "petrel_mean": {"day1": 35.0, "plateau": 105.0, "plateau_from": 28.0},
    "petrel_min": {"day1": 25.0, "plateau": 75.0, "plateau_from": 35.0},
}

# Mass variability index V (thesis, Appendix 3).
V_INDEX = {"blackbird": 0.05, "petrel": 0.33}


# --------------------------------------------------------------------------
# Janoschek growth function
# --------------------------------------------------------------------------

def janoschek(t, A, Y0, k, delta):
    """Four-parameter Janoschek growth function.

    Y(t) = A - (A - Y0) * exp(-k * t**delta)

    A      asymptote
    Y0     value at t = 0
    k      rate constant
    delta  shape parameter governing where the inflection falls. delta <= 1
           gives a decelerating curve with no inflection; delta > 1 gives a
           sigmoid whose inflection sits at t = ((delta - 1)/(k*delta))**(1/delta).
    """
    t = np.asarray(t, dtype=float)
    return A - (A - Y0) * np.exp(-k * np.power(np.maximum(t, 1e-12), delta))


def janoschek_inflection(k, delta):
    """Age of the inflection point, or nan if the curve has none."""
    if delta <= 1.0:
        return float("nan")
    return float(((delta - 1.0) / (k * delta)) ** (1.0 / delta))


def fit_janoschek(t, y, A_guess=None):
    """Least-squares fit of the Janoschek function.

    Returns (params, stderr, r_squared) with params = (A, Y0, k, delta).
    """
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    A0 = float(A_guess if A_guess is not None else max(y.max() * 1.05, y.max() + 1e-3))

    p0 = [A0, max(y.min() * 0.5, 1e-3), 0.02, 2.0]
    bounds = ([y.max() * 0.8, 0.0, 1e-6, 0.2],
              [y.max() * 3.0 + 1e-6, max(y.min(), 1e-6) * 5 + 1e-3, 10.0, 8.0])

    popt, pcov = curve_fit(janoschek, t, y, p0=p0, bounds=bounds, maxfev=200000)
    resid = y - janoschek(t, *popt)
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    perr = np.sqrt(np.diag(pcov))
    return popt, perr, r2


def fit_all_fig3():
    """Fit all four Fig. 3 curves. Returns a dict keyed by curve name."""
    curves = {
        "mass_reduced": FIG3_MASS_REDUCED,
        "mass_enlarged": FIG3_MASS_ENLARGED,
        "wing_reduced": FIG3_WING_REDUCED,
        "wing_enlarged": FIG3_WING_ENLARGED,
    }
    out = {}
    for name, (t, y) in curves.items():
        popt, perr, r2 = fit_janoschek(t, y, A_guess=1.0)
        A, Y0, k, delta = popt
        out[name] = {
            "t": t, "y": y,
            "A": A, "Y0": Y0, "k": k, "delta": delta,
            "stderr": perr, "r2": r2,
            "inflection": janoschek_inflection(k, delta),
        }
    return out


if __name__ == "__main__":
    print("Janoschek fits to Fig. 3 of Ashton & Armstrong (2002)")
    print(f"{'curve':<16}{'A':>8}{'Y0':>8}{'k':>10}{'delta':>8}"
          f"{'infl(d)':>10}{'R^2':>9}")
    for name, f in fit_all_fig3().items():
        print(f"{name:<16}{f['A']:8.3f}{f['Y0']:8.3f}{f['k']:10.5f}"
              f"{f['delta']:8.3f}{f['inflection']:10.2f}{f['r2']:9.5f}")
