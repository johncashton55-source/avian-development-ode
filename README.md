# Avian development: a four-compartment allocation model

A mechanistic ODE model of growth and resource allocation in the altricial
nestling, built on and calibrated against Ashton (2000) and Ashton &
Armstrong (2002).

The chick is partitioned into flight apparatus, digestive tract, core soma
and adipose reserve. Allocation is an explicit consequence of a priority
rule acting on a shared energy budget, so the strategies described in the
life-history literature — fat priority, lean priority, fixed allocation —
become settings of the same system rather than separate models.

**The headline result.** Calibrating the per-chick food shortfall in the
brood-enlargement experiment against the *mass* response alone, the model
predicts a wing-growth ratio of **1.000** where **0.998** was observed. The
wing result is out of sample: nothing in the fit sees the wing data.

---

## Quick start

```bash
pip install -r requirements.txt

python src/calibrate.py          # validate against the published record
python src/make_assets.py        # bird line art -> assets/
python src/run_simulations.py    # Figures 1-4 -> figures/
python src/make_tables.py        # LaTeX tables -> paper/
python src/build_simulator.py    # browser simulator -> docs/index.html
```

Open `docs/index.html` in any browser. It needs no server, no network and no
build step.

To rebuild the manuscript:

```bash
cd paper && pdflatex manuscript.tex && pdflatex manuscript.tex
```

---

## Layout

```
avian-development-ode/
├── src/
│   ├── model.py              four-compartment system, species parameters
│   ├── empirical.py          digitised published data; Janoschek fitting
│   ├── calibrate.py          validation harness (29 checks)
│   ├── fit_parameters.py     joint solve for maintenance and meal size
│   ├── make_assets.py        parametric bird outlines -> SVG and PNG
│   ├── run_simulations.py    Figures 1-4, 300 dpi PNG and vector PDF
│   ├── make_tables.py        LaTeX tables, generated from the model
│   └── build_simulator.py    generates docs/index.html from model.py
├── assets/                   four bird outlines, SVG + 300 dpi transparent PNG
├── figures/                  Figures 1-4 as PNG and PDF
├── docs/
│   ├── index.html            zero-dependency browser simulator
│   ├── mathematical_formalism.md
│   └── mathematical_formalism.tex
├── paper/
│   ├── manuscript.tex
│   ├── manuscript.pdf
│   ├── table_parameters.tex  generated
│   └── table_validation.tex  generated
├── requirements.txt
├── LICENSE
└── README.md
```

---

## The four archetypes

| Species | Archetype | Nestling period | Behaviour under shortfall |
|---|---|---|---|
| Madeiran Storm-Petrel *Oceanodroma castro* | Obligate fat-priority, pelagic | 62 d | Sacrifices wing, defends mass |
| Common Swift *Apus apus* | Fat-priority with facultative hypothermia | 42 d | Sacrifices wing, defends mass |
| Welcome Swallow *Hirundo neoxena* | Facultative wing-priority | 22 d | **Defends wing at the expense of mass** |
| Common Blackbird *Turdus merula* | Balanced somatic | 17 d | Pro rata: both slow together |

---

## Validation

`src/calibrate.py` runs 29 checks against independently published
measurements and prints each one beside its target. All 29 pass. The
comparisons cover peak and fledging mass, wing chord, the daily
energy-requirement curve of thesis Fig. A3, the brood-manipulation ratios,
the Janoschek shape parameters fitted to *Ibis* Fig. 3, and the acute
deprivation ratios.

Two independent integrators are used as a cross-check: the Python reference
integrates with LSODA, the browser simulator with classical fixed-step RK4.
They agree on peak mass, fledging mass and fledging wing chord to three
significant figures for all four species.

### One discrepancy, reported rather than tuned away

The model reproduces the wing response to acute 6.5 h deprivation
(`DW/NW` 0.999 against 0.97) and the direction and significance of the
mass/wing contrast, but returns `DM/NM ≈ 0.80` against 0.34 observed.

This is structural. A 6.5 h fast withholds about 13.5% of the energy
delivered across the 48 h measurement window, so in a tissue-only budget it
cannot remove two thirds of two days' net accretion unless growth is already
near zero. The authors' own gut-content control shows why: 0.79 g of the
0.84 g lost during the fast was recovered as faeces, so acute mass loss is
overwhelmingly digesta, which the model does not carry. Post-fast
competitive asymmetry against unmanipulated siblings is a second,
brood-level effect outside the model's scope.

The sustained brood manipulation is free of both confounds, and there the
agreement is close. Adding gut contents as a fifth, non-structural
compartment is the obvious next step.

---

## Two modelling decisions worth knowing about

**Wing demand follows age, not attained size.** Remigial growth is driven by
follicle activity on a developmental schedule. If wing demand were instead
logistic in attained wing mass, a chick that fell behind would automatically
*demand* less wing, leaving nothing for an allocation rule to defend — with
that formulation the model returned a wing ratio of 0.57 against 0.998
observed.

**Maintenance intensity matures.** Altricial hatchlings are brooded and
metabolically immature, and resting intensity per gram rises through the
nestling period. Without this term, an allometric coefficient anchored on
fledging mass demands roughly ten times too much from a one-gram hatchling
and the chick cannot bootstrap out of the hatchling state at all.

Both were found by the model failing in an informative way, and both are
documented in `docs/mathematical_formalism.md`.

---

## Notes on provenance

This work builds on the two-compartment draft and extends it in two ways:
the lean compartment is resolved into wing, gut and soma, so that allocation
*between* structural tissues can be represented at all; and wing is tracked
as a mass with an allometric conversion to chord, rather than as a length
directly.

The repository is deliberately sited outside OneDrive. OneDrive's sync
client can corrupt a `.git` directory by rewriting object files while git
holds them open.

---

## References

Ashton, J.C. (2000) *The Evolution of Avian Growth Rates in Variable
Environments*. Unpublished PhD thesis, Massey University, New Zealand.

Ashton, J.C. & Armstrong, D.P. (2002) Facultative prioritization of wing
growth in the Welcome Swallow *Hirundo neoxena*. *Ibis* 144: 470–477.

Congdon, B.C. (1990) Brood enlargement and postnatal development in the
Black Noddy *Anous minutus*. *Emu* 90: 241–247.

Ricklefs, R.E. (1979) Adaptation, constraint, and compromise in avian
postnatal development. *Biological Reviews* 54: 269–290.

---

## Licence

MIT. See `LICENSE`.
