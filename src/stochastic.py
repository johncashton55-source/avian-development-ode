"""
Stochastic provisioning: food arrival as a Poisson process.

The growth and allocation equations of model.py are deterministic and are not
altered here. Only the input is random. Food pulses arrive at the event times
t_i of a homogeneous Poisson process of rate lam (per day), and each pulse is
delivered over an exponentially fading bout of time constant TAU_B:

    x(t) = 1 / (lam * TAU_B) * sum_{t_i <= t} exp(-(t - t_i) / TAU_B)

    I(t) = a * min(p(t) * f_meal * m_eff * q_diet * x(t), kappa_D * D)

where p(t) is 1 except in the swallow, whose mean delivery follows the
requirement of a well-fed chick (model_revised.supply_factor).

x has expectation 1 for every lam, so changing lam changes how unpredictable
the food delivered to the nest is and not how much is delivered on average.
Its coefficient of variation is 1 / sqrt(2 * lam * TAU_B). As lam grows the
constant-provisioning model is recovered. The indicator phi(t) that controls
torpor and gut atrophy becomes min(x, 1).

The comparison is a common garden: body plan, energetics and food arrivals are
held constant and only the allocation rule is exchanged, so differences in
outcome are attributable to the rule. Each simulated chick experiences the
same arrival sequence under every rule.

The ensemble integrator is a vectorised transcription of model.rhs. Run this
file to check it against model.rhs and model.simulate and to print the results:

    python src/stochastic.py
"""

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

from model import (ABUNDANCE, EPS_F, EPS_L, ETA_CAT, ETA_L, F_SWITCH, Regime,
                   rhs)
from model_revised import PETREL, SWALLOW, simulate, supply_factor, swallow

TAU_B = 0.30           # d, bout time constant (petrel digesta retention)
STARVE_LOSS = 0.25     # starved once core soma is this far below its maximum
WING_OK = 0.90         # adequate wing chord, as a fraction of the target
N_CHICKS = 1000
LAMBDAS = (1, 1.5, 2, 3, 4, 6, 8, 12, 16, 32)     # pulses per day
DT = 0.02              # d
SEED = 20261221

# Allocation rules, taken from the parameter sets of the archetypes.
RULES = {
    "facultative": dict(policy="facultative", theta0=0.0, theta_max=1.0,
                        order=("W", "D", "S"), defend=("W",),
                        defend_frac=1.0),
    "fat": dict(policy="fat_priority", theta0=0.38, theta_max=0.90,
                order=("D", "S", "W"), defend=(), defend_frac=0.0),
    "fixed": dict(policy="fat_priority", theta0=0.90, theta_max=0.90,
                  order=(), defend=(), defend_frac=0.0),
}
# Diagnostic only: the facultative rule without fat-financed wing growth.
NO_DEFENCE = dict(RULES["facultative"], defend=(), defend_frac=0.0)

RULE_NAMES = {"facultative": "facultative", "fat": "obligate fat-priority",
              "fixed": "fixed growth-priority"}


def with_rule(sp, rule):
    """The body plan of `sp` with another allocation rule."""
    return replace(sp, **(NO_DEFENCE if rule == "no_defence"
                          else RULES[rule]))


# --------------------------------------------------------------------------
# Forcing
# --------------------------------------------------------------------------

def poisson_forcing(lam, t_end, n, rng, dt=DT, tau=TAU_B):
    """x(t) on a half-step grid for n chicks; array (2 * steps + 1, n).

    Starts from the stationary distribution by running in for 20 tau.
    """
    h = dt / 2.0
    steps = int(round(t_end / dt)) * 2
    burn = int(np.ceil(20.0 * tau / h))
    decay = np.exp(-h / tau)
    gain = 1.0 / (lam * tau)
    # exact update: Poisson count per half step, each arrival uniform in it
    mean_carry = tau / h * (1.0 - decay)
    out = np.empty((steps + 1, n))
    x = np.zeros(n)
    for i in range(-burn, steps + 1):
        x = x * decay + gain * mean_carry * rng.poisson(lam * h, n)
        if i >= 0:
            out[i] = x
    return out


# --------------------------------------------------------------------------
# Vectorised right-hand side (transcribes model.rhs)
# --------------------------------------------------------------------------

def rhs_vec(t, y, sp, x, p=1.0):
    """d/dt of (W, D, S, F) for an ensemble, given supply x (one per chick).

    p is the age-specific delivery factor (model_revised.supply_factor).
    """
    W, D, S, F = np.maximum(y, 0.0)
    L = W + D + S
    phi = np.minimum(x, 1.0)

    m_eff = np.minimum(sp.m_meal, sp.c_gut * D)
    intake = sp.a_assim * np.minimum(sp.f_meal * m_eff * sp.q_diet * x * p,
                                     sp.kappa_D * D)
    rel = np.clip(L / sp.L_inf, 0.0, 1.0)
    mu = sp.mu0 + (1.0 - sp.mu0) * rel ** sp.p_mu
    maint = (sp.m0 * L ** sp.alpha * mu + sp.m_D * D) \
        * (1.0 - sp.tau_torpor * (1.0 - phi))
    E = intake - maint
    delta = sp.delta_max / (1.0 + np.exp(-sp.s_rec * (t - sp.t_rec)))

    sched = sp.W_inf / (1.0 + np.exp(-sp.r_W_sched * (t - sp.t_mid_W)))
    G = {"W": sp.r_W_sched * sched * (1.0 - sched / sp.W_inf)
         * np.maximum(0.0, 1.0 - (W / sp.W_inf) ** 6),
         "D": np.maximum(sp.r_D * D * (1.0 - D / sp.D_inf), 0.0),
         "S": np.maximum(sp.r_S * S * (1.0 - S / sp.S_inf), 0.0)}
    demand = EPS_L * (G["W"] + G["D"] + G["S"])

    # surplus branch
    Ep = np.maximum(E, 1e-12)
    if sp.policy == "facultative":
        th = np.minimum(sp.theta_max, demand / Ep)
    elif sp.policy == "lean_priority":
        th = np.minimum(sp.theta_max, np.maximum(sp.theta0, demand / Ep))
    else:
        th = sp.theta0
    budget = th * Ep
    up = {}
    if sp.order:
        left = budget
        for k in sp.order:
            take = np.minimum(EPS_L * G[k], left)
            up[k] = take / EPS_L
            left = left - take
    else:
        scale = np.minimum(1.0, budget / np.maximum(demand, 1e-12))
        up = {k: G[k] * scale for k in G}
    E_fat = Ep - EPS_L * (up["W"] + up["D"] + up["S"])
    G_F = np.maximum(sp.r_F * (F + 0.05) * (1.0 - F / sp.F_inf), 0.0)
    dF_up = np.minimum(E_fat / EPS_F, G_F) - delta * F

    # deficit branch
    w = F / (F + F_SWITCH)
    on = np.where(F > F_SWITCH, w, 0.0) * sp.defend_frac
    down = {k: (on * G[k] if k in sp.defend else 0.0 * F) for k in G}
    cost = EPS_L * (down["W"] + down["D"] + down["S"])
    dF_dn = w * (E - cost) / ETA_CAT - delta * F
    down["S"] = down["S"] + (1.0 - w) * E / ETA_L

    fed = E >= 0.0
    dW, dD, dS = (np.where(fed, up[k], down[k]) for k in "WDS")
    dD = dD - sp.k_atrophy * D * (1.0 - phi)
    return np.array([dW, dD, dS, np.where(fed, dF_up, dF_dn)])


# --------------------------------------------------------------------------
# Ensemble integration
# --------------------------------------------------------------------------

def run_ensemble(sp, X, dt=DT, starve_loss=STARVE_LOSS, keep=(),
                 margin=None):
    """Integrate one chick per column of X by classical RK4.

    A chick starves when core soma falls `starve_loss` below its own previous
    maximum; its state is frozen from then on.
    """
    steps, n = (X.shape[0] - 1) // 2, X.shape[1]
    y = np.tile(np.array([[sp.W0], [sp.D0], [sp.S0], [sp.F0]]), (1, n))
    alive = np.ones(n, bool)
    death = np.full(n, np.nan)
    Smax = y[2].copy()
    empty = np.zeros(n)
    trace = {i: np.full((steps + 1, 4), np.nan) for i in keep}
    for i in keep:
        trace[i][0] = y[:, i]
    P = supply_factor(sp, np.arange(2 * steps + 1) * dt / 2, margin)
    for j in range(steps):
        t = j * dt
        p0, p1, p2 = P[2 * j], P[2 * j + 1], P[2 * j + 2]
        x0, x1, x2 = X[2 * j], X[2 * j + 1], X[2 * j + 2]
        k1 = rhs_vec(t, y, sp, x0, p0)
        k2 = rhs_vec(t + dt / 2, y + dt / 2 * k1, sp, x1, p1)
        k3 = rhs_vec(t + dt / 2, y + dt / 2 * k2, sp, x1, p1)
        k4 = rhs_vec(t + dt, y + dt * k3, sp, x2, p2)
        new = np.maximum(y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 0.0)
        y = np.where(alive, new, y)
        Smax = np.maximum(Smax, y[2])
        empty += alive * (y[3] < F_SWITCH) * dt
        dead = alive & (y[2] < (1.0 - starve_loss) * Smax)
        death[dead] = t + dt
        alive &= ~dead
        for i in keep:
            if alive[i]:
                trace[i][j + 1] = y[:, i]
    wing = sp.wing_length(y[0])
    return {"alive": alive, "death": death, "y": y, "wing": wing,
            "wing_rel": wing / sp.wing_fledge, "empty": empty,
            "lean": y[0] + y[1] + y[2],
            "t": np.arange(steps + 1) * dt, "trace": trace}


def wilson(k, n, z=1.96):
    """95% Wilson score interval for a proportion."""
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def compare_rules(sp, lam, n=N_CHICKS, seed=SEED, tau=TAU_B, dt=DT,
                  rules=tuple(RULES), **kw):
    """Run every rule on the same n arrival sequences."""
    rng = np.random.default_rng([seed, int(round(1000 * lam)),
                                 int(sp.T_fledge)])
    X = poisson_forcing(lam, sp.T_fledge, n, rng, dt=dt, tau=tau)
    out = {}
    for rule in rules:
        r = run_ensemble(with_rule(sp, rule), X, dt=dt, **kw)
        ok = r["alive"] & (r["wing_rel"] >= WING_OK)
        r["survival"] = r["alive"].mean()
        r["success"] = ok.mean()
        r["wing_surv"] = (np.median(r["wing_rel"][r["alive"]])
                          if r["alive"].any() else np.nan)
        out[rule] = r
    return out


# --------------------------------------------------------------------------
def self_check():
    """The transcription must agree with model.py."""
    rng = np.random.default_rng(1)
    worst = 0.0
    for base in (SWALLOW, PETREL):
        for rule in RULES:
            sp = with_rule(base, rule)
            for _ in range(400):
                y = rng.uniform(0.02, 1.0, 4) * np.array(
                    [sp.W_inf, sp.D_inf, sp.S_inf, sp.F_inf])
                y[3] *= rng.choice([1.0, 0.001])
                t, x = rng.uniform(0, sp.T_fledge), rng.exponential(1.0)
                ref = rhs(t, [*y, 0.0], sp,
                          Regime("x", f_scale=max(x, 1.0),
                                 phi_floor=min(x, 1.0)))[:4]
                got = rhs_vec(t, y[:, None], sp, np.array([x]))[:, 0]
                worst = max(worst, np.max(np.abs(got - ref)))
    print(f"  right-hand side, largest difference from model.rhs: {worst:.1e}")
    assert worst < 1e-9
    for base in (SWALLOW, PETREL):
        steps = int(round(base.T_fledge / DT)) * 2 + 1
        r = run_ensemble(base, np.ones((steps, 1)))
        s = simulate(base, ABUNDANCE)
        err = max(abs(r["y"][i, 0] / s[k][-1] - 1)
                  for i, k in enumerate("WDSF"))
        print(f"  {base.name}, constant supply, largest relative difference "
              f"from model.simulate at fledging: {err:.1e}")
        assert err < 2e-3


def _point(job):
    """One sweep point, reduced to summary statistics."""
    sp, lam, kw = job
    out = {}
    res = compare_rules(sp, lam, **kw)
    ref = res["facultative"]["alive"]
    for rule, r in res.items():
        n, a = len(r["alive"]), r["alive"]
        q = (np.percentile(r["wing_rel"][a], [25, 50, 75])
             if a.sum() >= 20 else [np.nan] * 3)
        ok = a & (r["wing_rel"] >= WING_OK)
        out[rule] = {"n": n, "survival": a.mean(), "success": ok.mean(),
                     "survival_ci": wilson(a.sum(), n),
                     "success_ci": wilson(ok.sum(), n),
                     "wing": list(q), "empty": r["empty"].mean(),
                     # paired: chicks that lived under one rule only
                     "only_here": int((a & ~ref).sum()),
                     "only_facultative": int((ref & ~a).sum())}
    return out


def run_jobs(jobs):
    workers = max(1, min(6, (os.cpu_count() or 2) - 2))
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(_point, jobs))


def sweep(bodies=(SWALLOW, PETREL), lambdas=LAMBDAS):
    """{body key: {rule: {lam: summary}}} for the whole comparison."""
    jobs = [(sp, lam, {}) for sp in bodies for lam in lambdas]
    out = {sp.key: {rule: {} for rule in RULES} for sp in bodies}
    for (sp, lam, _), res in zip(jobs, run_jobs(jobs)):
        for rule, r in res.items():
            out[sp.key][rule][lam] = r
    return out


def sensitivity(lam=3):
    """Repeat one intermediate point with each arbitrary choice varied."""
    every = tuple(RULES) + ("no_defence",)
    cases = [("reference", dict(rules=every)),
             ("time step halved", dict(dt=DT / 2)),
             ("different seed", dict(seed=SEED + 1)),
             ("bout 0.15 d", dict(tau=0.15)), ("bout 0.60 d", dict(tau=0.60)),
             ("starved at 15% loss", dict(starve_loss=0.15)),
             ("starved at 35% loss", dict(starve_loss=0.35))]
    runs = [(sp, c, kw) for sp in (SWALLOW, PETREL) for c, kw in cases]
    full = dict(rules=every)
    runs += [(swallow(0.05), "fat 5%", full), (swallow(0.11), "fat 11%", full),
             (swallow(0.08, "constant"), "constant delivery", full),
             (SWALLOW, "margin 0%", dict(full, margin=0.0)),
             (SWALLOW, "margin 25%", dict(full, margin=0.25))]
    jobs = [(sp, lam, kw) for sp, _, kw in runs]
    labels = [(sp.name, c) for sp, c, _ in runs]
    return list(zip(labels, run_jobs(jobs)))


def main():
    self_check()
    res = sweep()
    for body, rules in res.items():
        print(f"\n{body} body plan, {N_CHICKS} chicks per point")
        print(f"{'lam':>6}  {'rule':<22}{'survival':>9}{'success':>9}"
              f"{'wing|surv':>11}{'d empty':>9}{'only here':>11}{'only fac':>10}")
        for lam in LAMBDAS:
            for rule in RULES:
                r = rules[rule][lam]
                print(f"{lam:6.1f}  {RULE_NAMES[rule]:<22}"
                      f"{r['survival']:9.3f}{r['success']:9.3f}"
                      f"{r['wing'][1]:11.3f}{r['empty']:9.2f}"
                      f"{r['only_here']:11d}{r['only_facultative']:10d}")
    print("\nsensitivity at 3 pulses per day: survival / success")
    for (body, case), r in sensitivity():
        print(f"  {body:<22}{case:<22}" + "  ".join(
            f"{k} {v['survival']:.3f}/{v['success']:.3f}"
            for k, v in r.items()))


if __name__ == "__main__":
    main()
