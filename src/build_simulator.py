"""
Generate docs/index.html, the zero-dependency browser simulator.

The simulator is generated rather than hand-written so that the species
parameters and the bird outlines in the browser are read directly from
model.py and make_assets.py. There is no second copy of the parameter set to
drift out of step with the one the manuscript figures use.

The output is a single self-contained HTML file: no CDN, no framework, no
build step, no external asset. It integrates the same four-compartment
system with classical RK4 and draws to a <canvas>.

Run:  python src/build_simulator.py
"""

import json
import os

from make_assets import ASSET_FOR, BIRDS, VIEW, to_svg_d
from model import EPS_F, EPS_L, ETA_CAT, ETA_L, F_SWITCH, SPECIES

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
DOCS = os.path.join(ROOT, "docs")

COLOUR = {"petrel": "#0072B2", "swift": "#D55E00",
          "swallow": "#009E73", "blackbird": "#CC79A7"}

FIELDS = ["key", "name", "latin", "archetype",
          "W_inf", "D_inf", "S_inf", "F_inf",
          "r_W", "r_W_sched", "t_mid_W", "r_D", "r_S", "r_F",
          "W0", "D0", "S0", "F0",
          "f_meal", "m_meal", "q_diet", "a_assim",
          "kappa_D", "c_gut", "k_atrophy", "tau_gut",
          "m0", "alpha", "mu0", "p_mu", "m_D", "tau_torpor",
          "defend", "defend_frac", "policy", "theta0", "theta_max", "order",
          "delta_max", "t_rec", "s_rec",
          "T_fledge", "wing_fledge", "wing_hatch", "beta_wing", "W_ref",
          "V_food"]


def species_payload():
    out = []
    for sp in SPECIES:
        d = {f: getattr(sp, f) for f in FIELDS}
        d["defend"] = list(d["defend"])
        d["order"] = list(d["order"])
        d["colour"] = COLOUR[sp.key]
        d["asset"] = ASSET_FOR[sp.key]
        d["L_inf"] = sp.L_inf
        out.append(d)
    return out


def svg_payload():
    return {name: to_svg_d(fn()) for name, fn in BIRDS.items()}


HTML = """<!DOCTYPE html>
<html lang="en-NZ">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Avian development: a four-compartment allocation model</title>
<style>
  :root {
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b; --muted: #475569;
    --border: #e2e8f0; --accent: #0072B2; --ink: #191919;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0; background: var(--bg); color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto,
                 "Helvetica Neue", Arial, sans-serif;
    line-height: 1.65;
  }
  header {
    background: linear-gradient(135deg, #0f172a 0%, #0072B2 100%);
    color: #fff; padding: 2.2rem 1.5rem 1.8rem; text-align: center;
  }
  header h1 { margin: 0 0 .35rem; font-size: 1.95rem; font-weight: 650; }
  header p { margin: 0 auto; max-width: 60rem; opacity: .88; font-size: .95rem; }
  .wrap { max-width: 1280px; margin: 0 auto; padding: 1.5rem 1.2rem 3rem; }
  .card {
    background: var(--card); border: 1px solid var(--border);
    border-radius: 11px; padding: 1.1rem 1.2rem; margin-bottom: 1.1rem;
    box-shadow: 0 1px 2px rgba(15,23,42,.04);
  }
  h2 { font-size: 1.02rem; margin: 0 0 .8rem; letter-spacing: .01em; }
  .species-row { display: flex; gap: .7rem; flex-wrap: wrap; }
  .species-btn {
    flex: 1 1 220px; display: flex; align-items: center; gap: .6rem;
    background: #fff; border: 1.5px solid var(--border); border-radius: 10px;
    padding: .55rem .75rem; cursor: pointer; text-align: left;
    font: inherit; color: var(--text); transition: border-color .15s, background .15s;
  }
  .species-btn:hover { background: #f1f5f9; }
  .species-btn[aria-pressed="true"] { border-color: currentColor; background: #f8fbff; }
  .species-btn svg { width: 62px; height: 40px; flex: none; }
  .species-btn .nm { font-weight: 620; font-size: .9rem; line-height: 1.2; }
  .species-btn .lt { font-style: italic; font-size: .76rem; color: var(--muted); }
  .species-btn .ar { font-size: .72rem; color: var(--muted); }
  .grid { display: grid; grid-template-columns: 320px 1fr; gap: 1.1rem; }
  .ctrl { margin-bottom: .95rem; }
  .ctrl label { display: flex; justify-content: space-between;
                font-size: .83rem; color: var(--muted); margin-bottom: .2rem; }
  .ctrl label b { color: var(--text); font-variant-numeric: tabular-nums; font-weight: 620; }
  input[type=range] { width: 100%; accent-color: var(--accent); }
  .toggles { display: flex; gap: .5rem; flex-wrap: wrap; margin-bottom: .9rem; }
  .toggle {
    font: inherit; font-size: .82rem; padding: .35rem .7rem; cursor: pointer;
    background: #fff; border: 1.5px solid var(--border); border-radius: 7px;
    color: var(--muted);
  }
  .toggle[aria-pressed="true"] { border-color: var(--accent); color: var(--accent);
                                 background: #eff8ff; font-weight: 600; }
  button.reset { background: #0f172a; color: #fff; border: 0; border-radius: 7px;
                 padding: .4rem .9rem; font: inherit; font-size: .82rem; cursor: pointer; }
  .metrics { display: grid; grid-template-columns: repeat(auto-fit, minmax(118px,1fr));
             gap: .5rem; margin-bottom: .9rem; }
  .metric { background: #f8fafc; border: 1px solid var(--border);
            border-radius: 8px; padding: .45rem .6rem; }
  .metric .k { font-size: .7rem; color: var(--muted); text-transform: uppercase;
               letter-spacing: .04em; }
  .metric .v { font-size: 1.12rem; font-weight: 650;
               font-variant-numeric: tabular-nums; }
  canvas { width: 100%; height: auto; display: block; }
  .legend { display: flex; gap: 1rem; flex-wrap: wrap; font-size: .78rem;
            color: var(--muted); margin-top: .5rem; }
  .legend i { display: inline-block; width: 22px; height: 0;
              border-top-width: 2.5px; vertical-align: middle; margin-right: .3rem; }
  .eq { background: #f8fafc; border: 1px solid var(--border); border-radius: 8px;
        padding: .7rem .9rem; font-size: .83rem; overflow-x: auto; }
  .eq code { font-family: ui-monospace, SFMono-Regular, Consolas, monospace; }
  footer { border-top: 1px solid var(--border); margin-top: 1.5rem;
           padding-top: 1rem; font-size: .78rem; color: var(--muted); }
  @media (max-width: 900px) { .grid { grid-template-columns: 1fr; } }
</style>
</head>
<body>
<header>
  <h1>Growth and allocation in the altricial nestling</h1>
  <p>A four-compartment ordinary differential equation model of how a chick
     divides a limited energy budget between flight apparatus, digestive
     tract, core soma and fat. Integrated live in your browser.</p>
</header>

<div class="wrap">

  <div class="card">
    <h2>Life-history archetype</h2>
    <div class="species-row" id="speciesRow"></div>
  </div>

  <div class="grid">
    <div>
      <div class="card">
        <h2>Provisioning</h2>
        <div class="ctrl"><label>Meal frequency <b><span id="vF"></span> /day</b></label>
          <input type="range" id="sF" min="10" max="200" value="100"></div>
        <div class="ctrl"><label>Meal size <b><span id="vM"></span> %</b></label>
          <input type="range" id="sM" min="10" max="200" value="100"></div>
        <div class="ctrl"><label>Diet quality <b><span id="vQ"></span> kJ/g</b></label>
          <input type="range" id="sQ" min="30" max="200" value="100"></div>
        <div class="ctrl"><label>Food shortfall <b><span id="vS"></span> %</b></label>
          <input type="range" id="sS" min="0" max="60" value="0"></div>
      </div>

      <div class="card">
        <h2>Episodic fasting</h2>
        <div class="ctrl"><label>Fast duration <b><span id="vFD"></span> h</b></label>
          <input type="range" id="sFD" min="0" max="24" value="0"></div>
        <div class="ctrl"><label>Interval between fasts <b><span id="vFI"></span> d</b></label>
          <input type="range" id="sFI" min="1" max="14" value="3"></div>
        <p style="font-size:.78rem;color:var(--muted);margin:.3rem 0 0">
          Set duration to zero for continuous provisioning. Fasting bites
          hardest in species with no fat reserve to draw on.</p>
      </div>

      <div class="card">
        <h2>Display</h2>
        <div class="toggles">
          <button class="toggle" id="tRaw" aria-pressed="true">Raw</button>
          <button class="toggle" id="tNorm" aria-pressed="false">Normalised</button>
          <button class="toggle" id="tBase" aria-pressed="true">Abundance baseline</button>
        </div>
        <button class="reset" id="btnReset">Reset to published values</button>
      </div>
    </div>

    <div>
      <div class="card">
        <h2 id="panelTitle"></h2>
        <div class="metrics" id="metrics"></div>
        <canvas id="cv" width="1500" height="980"></canvas>
        <div class="legend" id="legend"></div>
      </div>

      <div class="card">
        <h2>The system being integrated</h2>
        <div class="eq"><code>
          M = W + D + S + F &nbsp;&nbsp;(wing, digestive tract, soma, fat)<br>
          I = a &middot; min( f &middot; min(m, c<sub>gut</sub>D) &middot; q &middot; ramp(L), &kappa;<sub>D</sub>D )<br>
          C = ( m<sub>0</sub> L<sup>&alpha;</sup> &middot; &mu;(L) + m<sub>D</sub> D ) &middot; torpor<br>
          E<sub>net</sub> = I &minus; C<br>
          E<sub>net</sub> &ge; 0: lean gets &theta;E<sub>net</sub> by priority, the balance becomes fat<br>
          E<sub>net</sub> &lt; 0: fat is catabolised at &eta;<sub>cat</sub>; wing-priority taxa keep
          building wing from that fat<br>
          dF/dt includes the pre-fledging recession &minus;&delta;(t)F
        </code></div>
      </div>
    </div>
  </div>

  <footer>
    <p><strong>Teaching and research model.</strong> Parameters are calibrated
    against Ashton (2000, PhD thesis, Massey University) and Ashton &amp;
    Armstrong (2002, <em>Ibis</em> 144: 470&ndash;477). Values are modelling
    quantities, not clinical or veterinary guidance.</p>
  </footer>
</div>

<script>
"use strict";
const SPECIES = __SPECIES__;
const SVGD = __SVGD__;
const VIEWBOX = "__VIEWBOX__";
const EPS_L = __EPS_L__, EPS_F = __EPS_F__, ETA_CAT = __ETA_CAT__,
      ETA_L = __ETA_L__, F_SWITCH = __F_SWITCH__;

let cur = SPECIES[2];                       // Welcome Swallow
let ui = null;
let mode = "raw", showBase = true;

function defaults(sp) {
  return { f: sp.f_meal, m: 1.0, q: sp.q_diet, cut: 0.0, fastH: 0.0, fastI: 3.0 };
}

/* ---------------- model ---------------- */
function maturity(sp, L) {
  const rel = Math.min(Math.max(L / sp.L_inf, 0), 1);
  return sp.mu0 + (1 - sp.mu0) * Math.pow(rel, sp.p_mu);
}
function deltaOf(sp, t) {
  return sp.delta_max / (1 + Math.exp(-sp.s_rec * (t - sp.t_rec)));
}
function phiOf(p, t) {
  if (p.fastH <= 0.01) return 1.0;
  const period = p.fastI, frac = (p.fastH / 24) / period;
  const u = (t % period) / period;
  return u < frac ? 0.0 : 1.0;
}
function theta(sp, Enet, leanDemand) {
  if (sp.policy === "facultative")
    return Enet > 0 ? Math.min(1.0, leanDemand / Enet) : 1.0;
  if (sp.policy === "lean_priority")
    return Math.min(sp.theta_max, Math.max(sp.theta0, 0));
  return sp.theta0;                                   // fat_priority
}
function cascade(Elean, dem, order) {
  const out = { W: 0, D: 0, S: 0 };
  let rem = Math.max(Elean, 0);
  if (!order || order.length === 0) {
    const tot = dem.W + dem.D + dem.S;
    if (tot <= 0) return out;
    const s = Math.min(1, rem / tot);
    return { W: dem.W * s, D: dem.D * s, S: dem.S * s };
  }
  for (const k of order) { const take = Math.min(dem[k], rem); out[k] = take; rem -= take;
                           if (rem <= 0) break; }
  return out;
}
function rhs(sp, p, t, y) {
  const W = Math.max(y[0], 1e-9), D = Math.max(y[1], 1e-9),
        S = Math.max(y[2], 1e-9), F = Math.max(y[3], 0),
        Gc = Math.max(y[4], 0);
  const L = W + D + S;
  const phi = phiOf(p, t);
  const scale = 1 - p.cut;

  const mEff = Math.min(sp.m_meal * p.m * scale, sp.c_gut * D);
  const ramp = 1.0;
  const Igross = p.f * scale * mEff * p.q * phi * ramp;
  const Iass = sp.a_assim * Math.min(Igross, sp.kappa_D * D);
  const torpor = 1 - sp.tau_torpor * (1 - phi);
  const C = (sp.m0 * Math.pow(L, sp.alpha) * maturity(sp, L) + sp.m_D * D) * torpor;
  const Enet = Iass - C;
  const del = deltaOf(sp, t);

  const Wsch = sp.W_inf / (1 + Math.exp(-sp.r_W_sched * (t - sp.t_mid_W)));
  let GW = sp.r_W_sched * Wsch * (1 - Wsch / sp.W_inf);
  GW *= Math.max(0, 1 - Math.pow(W / sp.W_inf, 6));
  const G = { W: Math.max(GW, 0),
              D: Math.max(sp.r_D * D * (1 - D / sp.D_inf), 0),
              S: Math.max(sp.r_S * S * (1 - S / sp.S_inf), 0) };
  const dem = { W: EPS_L * G.W, D: EPS_L * G.D, S: EPS_L * G.S };
  const leanDemand = dem.W + dem.D + dem.S;

  let dW, dD, dS, dF;
  if (Enet >= 0) {
    const th = theta(sp, Enet, leanDemand);
    const a = cascade(th * Enet, dem, sp.order);
    dW = a.W / EPS_L; dD = a.D / EPS_L; dS = a.S / EPS_L;
    const Efat = Enet - EPS_L * (dW + dD + dS);
    const GF = Math.max(sp.r_F * (F + 0.05) * (1 - F / sp.F_inf), 0);
    dF = Math.min(Efat / EPS_F, GF) - del * F;
  } else {
    dW = 0; dD = 0; dS = 0;
    const w = F / (F + F_SWITCH);
    let cost = 0;
    if (sp.defend.length > 0 && F > F_SWITCH) {
      for (const k of sp.defend) {
        const got = sp.defend_frac * G[k] * w;
        if (k === "W") dW = got; else if (k === "D") dD = got; else dS = got;
      }
      cost = EPS_L * (dW + dD + dS);
    }
    dF = w * ((Enet - cost) / ETA_CAT) - del * F;
    dS += (1 - w) * (Enet / ETA_L);
  }
  // Gut atrophy: an unfed tract shrinks, and since assimilation capacity
  // is proportional to D, that throttles intake after refeeding. Bounded
  // by the authors' control, which left at most ~0.05 g of the 0.84 g
  // acute loss unaccounted for by faeces.
  dD -= sp.k_atrophy * D * (1 - phi);
  // Digesta: not tissue, not part of M, but part of what a balance reads.
  const dGc = (Igross / Math.max(p.q, 1e-9)) - Gc / sp.tau_gut;
  return [dW, dD, dS, dF, dGc];
}
function wingMM(sp, W) {
  const r = Math.max(W, 0) / sp.W_ref;
  return sp.wing_hatch + (sp.wing_fledge - sp.wing_hatch) * Math.pow(r, sp.beta_wing);
}
/* classical fourth-order Runge-Kutta, fixed step */
function integrate(sp, p) {
  const h = 0.005, n = Math.round(sp.T_fledge / h);
  const m0 = Math.min(sp.m_meal * p.m, sp.c_gut * sp.D0);
  let y = [sp.W0, sp.D0, sp.S0, sp.F0, p.f * m0 * sp.tau_gut];
  const keep = Math.max(1, Math.round(n / 600));
  const out = { t: [], W: [], D: [], S: [], F: [], M: [], wing: [], Gc: [] };
  const push = (t, y) => {
    out.t.push(t); out.W.push(y[0]); out.D.push(y[1]);
    out.S.push(y[2]); out.F.push(Math.max(y[3], 0));
    out.M.push(y[0] + y[1] + y[2] + Math.max(y[3], 0));
    out.Gc.push(Math.max(y[4], 0));
    out.wing.push(wingMM(sp, y[0]));
  };
  push(0, y);
  for (let i = 0; i < n; i++) {
    const t = i * h;
    const k1 = rhs(sp, p, t, y);
    const y2 = y.map((v, j) => v + h / 2 * k1[j]);
    const k2 = rhs(sp, p, t + h / 2, y2);
    const y3 = y.map((v, j) => v + h / 2 * k2[j]);
    const k3 = rhs(sp, p, t + h / 2, y3);
    const y4 = y.map((v, j) => v + h * k3[j]);
    const k4 = rhs(sp, p, t + h, y4);
    y = y.map((v, j) => v + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]));
    for (let j = 0; j < 5; j++) if (!isFinite(y[j])) y[j] = 0;
    y[3] = Math.max(y[3], 0); y[4] = Math.max(y[4], 0);
    if ((i + 1) % keep === 0) push(t + h, y);
  }
  return out;
}

/* ---------------- drawing ---------------- */
const CV = document.getElementById("cv"), CX = CV.getContext("2d");
const SERIES = [
  { k: "M",    lab: "total mass (g)",   col: "#0072B2", dash: [] },
  { k: "wing", lab: "wing chord (mm)",  col: "#D55E00", dash: [] },
  { k: "F",    lab: "fat F (g)",        col: "#009E73", dash: [7, 4] },
  { k: "Gc",   lab: "digesta (g)",      col: "#CC79A7", dash: [2, 3] },
];
function niceMax(v) {
  if (v <= 0) return 1;
  const e = Math.pow(10, Math.floor(Math.log10(v)));
  return Math.ceil(v / e * 2) / 2 * e;
}
function draw(run, base) {
  const W = CV.width, H = CV.height;
  CX.clearRect(0, 0, W, H);
  const rows = 2, cols = 2, pad = 78, gapx = 92, gapy = 86;
  const pw = (W - pad * 2 - gapx) / cols, ph = (H - pad * 2 - gapy) / rows;

  SERIES.forEach((s, i) => {
    const cx0 = pad + (i % cols) * (pw + gapx);
    const cy0 = pad + Math.floor(i / cols) * (ph + gapy);
    const series = run[s.k], bseries = base ? base[s.k] : null;

    let ymax = 0;
    for (const v of series) ymax = Math.max(ymax, v);
    if (bseries) for (const v of bseries) ymax = Math.max(ymax, v);
    let lo = 0, hi = 1;
    if (mode === "norm") { hi = 1.45; }
    else { hi = niceMax(ymax * 1.08); }

    const X = t => cx0 + (t / cur.T_fledge) * pw;
    const norm = arr => {
      const ref = arr[arr.length - 1] || Math.max(...arr) || 1;
      return v => v / ref;
    };
    const fv = mode === "norm" ? norm(bseries || series) : (v => v);
    const Y = v => cy0 + ph - ((fv(v) - lo) / (hi - lo)) * ph;

    // frame + grid
    CX.strokeStyle = "#dcdcdc"; CX.lineWidth = 1; CX.setLineDash([]);
    CX.font = "15px -apple-system, Segoe UI, Roboto, sans-serif";
    CX.fillStyle = "#666";
    for (let g = 0; g <= 4; g++) {
      const yy = cy0 + ph - (g / 4) * ph;
      CX.beginPath(); CX.moveTo(cx0, yy); CX.lineTo(cx0 + pw, yy); CX.stroke();
      const val = lo + (g / 4) * (hi - lo);
      CX.textAlign = "right"; CX.textBaseline = "middle";
      CX.fillText(val >= 100 ? val.toFixed(0) : val.toFixed(val < 2 ? 2 : 1),
                  cx0 - 9, yy);
    }
    CX.strokeStyle = "#999";
    CX.beginPath(); CX.moveTo(cx0, cy0); CX.lineTo(cx0, cy0 + ph);
    CX.lineTo(cx0 + pw, cy0 + ph); CX.stroke();
    CX.textAlign = "center"; CX.textBaseline = "top";
    for (let g = 0; g <= 4; g++) {
      const tt = (g / 4) * cur.T_fledge;
      CX.fillText(tt.toFixed(0), X(tt), cy0 + ph + 9);
    }
    CX.fillStyle = "#191919"; CX.textAlign = "left"; CX.textBaseline = "alphabetic";
    CX.font = "600 17px -apple-system, Segoe UI, Roboto, sans-serif";
    CX.fillText(mode === "norm" ? s.lab + "  (normalised)" : s.lab, cx0, cy0 - 14);
    CX.font = "14px -apple-system, Segoe UI, Roboto, sans-serif";
    CX.fillStyle = "#666"; CX.textAlign = "center";
    CX.fillText("age (days)", cx0 + pw / 2, cy0 + ph + 44);

    // baseline
    if (bseries && showBase) {
      CX.strokeStyle = "#b9c2cc"; CX.lineWidth = 4; CX.setLineDash([]);
      CX.beginPath();
      for (let j = 0; j < bseries.length; j++) {
        const x = X(base.t[j]), y = Y(bseries[j]);
        j ? CX.lineTo(x, y) : CX.moveTo(x, y);
      }
      CX.stroke();
    }
    // run
    CX.strokeStyle = s.col; CX.lineWidth = 3; CX.setLineDash(s.dash);
    CX.beginPath();
    for (let j = 0; j < series.length; j++) {
      const x = X(run.t[j]), y = Y(series[j]);
      j ? CX.lineTo(x, y) : CX.moveTo(x, y);
    }
    CX.stroke(); CX.setLineDash([]);
  });
}

/* ---------------- ui ---------------- */
function fmt(v, d) { return (Math.round(v * Math.pow(10, d)) / Math.pow(10, d)).toFixed(d); }

function buildSpecies() {
  const row = document.getElementById("speciesRow");
  row.innerHTML = "";
  SPECIES.forEach(sp => {
    const b = document.createElement("button");
    b.className = "species-btn";
    b.style.color = sp.colour;
    b.setAttribute("aria-pressed", sp.key === cur.key ? "true" : "false");
    b.innerHTML =
      '<svg viewBox="' + VIEWBOX + '" aria-hidden="true">' +
      '<g fill="none" stroke="currentColor" stroke-width="5" ' +
      'stroke-linecap="round" stroke-linejoin="round">' +
      '<path d="' + SVGD[sp.asset] + '"/></g></svg>' +
      '<span><span class="nm" style="color:var(--text)">' + sp.name + '</span><br>' +
      '<span class="lt">' + sp.latin + '</span><br>' +
      '<span class="ar">' + sp.archetype + '</span></span>';
    b.onclick = () => { cur = sp; ui = defaults(sp); syncInputs(); refresh(); buildSpecies(); };
    row.appendChild(b);
  });
}
function syncInputs() {
  document.getElementById("sF").value = Math.round(ui.f / cur.f_meal * 100);
  document.getElementById("sM").value = Math.round(ui.m * 100);
  document.getElementById("sQ").value = Math.round(ui.q / cur.q_diet * 100);
  document.getElementById("sS").value = Math.round(ui.cut * 100);
  document.getElementById("sFD").value = Math.round(ui.fastH);
  document.getElementById("sFI").value = Math.round(ui.fastI);
}
function readInputs() {
  ui.f = cur.f_meal * (+document.getElementById("sF").value) / 100;
  ui.m = (+document.getElementById("sM").value) / 100;
  ui.q = cur.q_diet * (+document.getElementById("sQ").value) / 100;
  ui.cut = (+document.getElementById("sS").value) / 100;
  ui.fastH = +document.getElementById("sFD").value;
  ui.fastI = +document.getElementById("sFI").value;
}
function refresh() {
  document.getElementById("vF").textContent = fmt(ui.f, 1);
  document.getElementById("vM").textContent = Math.round(ui.m * 100);
  document.getElementById("vQ").textContent = fmt(ui.q, 2);
  document.getElementById("vS").textContent = Math.round(ui.cut * 100);
  document.getElementById("vFD").textContent = fmt(ui.fastH, 0);
  document.getElementById("vFI").textContent = fmt(ui.fastI, 0);

  const run = integrate(cur, ui);
  const base = integrate(cur, defaults(cur));
  draw(run, base);

  document.getElementById("panelTitle").textContent =
    cur.name + " \\u2014 " + cur.archetype + ", fledging at day " +
    cur.T_fledge.toFixed(0);

  const peak = Math.max(...run.M), fl = run.M[run.M.length - 1];
  const bpeak = Math.max(...base.M), bwing = base.wing[base.wing.length - 1];
  const wing = run.wing[run.wing.length - 1];
  const cards = [
    ["peak mass", fmt(peak, 2) + " g"],
    ["fledging mass", fmt(fl, 2) + " g"],
    ["fledge / peak", fmt(fl / peak, 3)],
    ["wing at fledging", fmt(wing, 1) + " mm"],
    ["mass vs baseline", fmt(100 * peak / bpeak, 1) + " %"],
    ["wing vs baseline", fmt(100 * wing / bwing, 1) + " %"],
  ];
  document.getElementById("metrics").innerHTML = cards.map(c =>
    '<div class="metric"><div class="k">' + c[0] + '</div><div class="v">' +
    c[1] + '</div></div>').join("");

  document.getElementById("legend").innerHTML =
    SERIES.map(s => '<span><i style="border-top-style:' +
      (s.dash.length ? "dashed" : "solid") + ';border-top-color:' + s.col +
      '"></i>' + s.lab + '</span>').join("") +
    (showBase ? '<span><i style="border-top-color:#b9c2cc;border-top-width:4px"></i>' +
      'abundance baseline</span>' : "");
}

["sF", "sM", "sQ", "sS", "sFD", "sFI"].forEach(id =>
  document.getElementById(id).addEventListener("input", () => { readInputs(); refresh(); }));

function setMode(m) {
  mode = m;
  document.getElementById("tRaw").setAttribute("aria-pressed", m === "raw");
  document.getElementById("tNorm").setAttribute("aria-pressed", m === "norm");
  refresh();
}
document.getElementById("tRaw").onclick = () => setMode("raw");
document.getElementById("tNorm").onclick = () => setMode("norm");
document.getElementById("tBase").onclick = e => {
  showBase = !showBase;
  e.currentTarget.setAttribute("aria-pressed", showBase);
  refresh();
};
document.getElementById("btnReset").onclick = () => {
  ui = defaults(cur); syncInputs(); refresh();
};

ui = defaults(cur);
buildSpecies(); syncInputs(); refresh();
</script>
</body>
</html>
"""


def main():
    os.makedirs(DOCS, exist_ok=True)
    html = (HTML
            .replace("__SPECIES__", json.dumps(species_payload()))
            .replace("__SVGD__", json.dumps(svg_payload()))
            .replace("__VIEWBOX__",
                     f"{VIEW[0]:.0f} {VIEW[1]:.0f} {VIEW[2]:.0f} {VIEW[3]:.0f}")
            .replace("__EPS_L__", repr(EPS_L))
            .replace("__EPS_F__", repr(EPS_F))
            .replace("__ETA_CAT__", repr(ETA_CAT))
            .replace("__ETA_L__", repr(ETA_L))
            .replace("__F_SWITCH__", repr(F_SWITCH)))
    out = os.path.join(DOCS, "index.html")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"wrote {os.path.relpath(out, ROOT)}  ({len(html):,} bytes)")
    for bad in ("http://", "https://", "cdn.", "<script src"):
        assert bad not in html.replace("http://www.w3.org/2000/svg", ""), \
            f"external reference found: {bad}"
    print("verified: no external references")


if __name__ == "__main__":
    main()
