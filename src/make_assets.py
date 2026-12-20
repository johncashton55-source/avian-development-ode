"""
Pen-and-ink outline drawings of the four study species.

Each bird is defined once, as a set of cubic-Bezier subpaths in a shared
coordinate space. The same definition is emitted two ways:

  * as an SVG `d` attribute, for assets/<species>.svg and the web simulator;
  * as a matplotlib.path.Path of MOVETO/CURVE4 vertices, for the figure
    panels and the 300 dpi transparent PNGs.

Keeping one source of truth means the line art in the manuscript figures and
in the browser cannot drift apart, and no external rasteriser (Inkscape,
ImageMagick, cairosvg) is needed anywhere in the pipeline.

Style: uniform 2.2 px black stroke, no fill, no shading, no hatching --
diagnostic outline only, in the manner of a field-guide silhouette key.

Run:  python src/make_assets.py
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path

STROKE_PX = 2.2
VIEW = (0.0, 0.0, 400.0, 260.0)   # x, y, width, height

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.normpath(os.path.join(HERE, "..", "assets"))


# --------------------------------------------------------------------------
# Geometry.  Each subpath is (start_point, [(c1, c2, end), ...]).
# Coordinates are in SVG convention: y increases downward.
# --------------------------------------------------------------------------

def _bird(body_depth=1.0, bill_len=1.0, bill_deep=0.5, head=1.0,
          tail_len=1.0, tail_fork=0.0, tail_square=0.0,
          wing_len=1.0, wing_width=1.0, wing_sweep=0.0, wing_round=0.0,
          legs=0.0):
    """Generic passerine-type outline in right-facing profile.

    One continuous contour runs bill tip -> crown -> mantle -> tail ->
    belly -> throat -> bill tip, so head, body and tail read as a single
    animal rather than as separate shapes. The two wings are drawn as open
    curves springing from the shoulder.

    The parameters are the diagnostic measurements that separate the four
    study species: relative wing length and the degree to which the wing is
    swept (scythe-like) or rounded, tail length and the depth of the fork,
    bill length, and body depth.
    """
    cx, cy = 196.0, 130.0                 # body centre
    bd = 46.0 * body_depth                # half-depth of the body
    hx = cx + 72.0                        # head centre x
    hy = cy - 22.0 * head
    hr = 26.0 * head                      # head radius
    bx = hx + hr + 54.0 * bill_len        # bill tip x
    by = hy + 2.0
    tb_x = cx - 86.0                      # tail base x
    tip_x = tb_x - 86.0 * tail_len        # tail tip x

    sub = []

    # ---- continuous outline -------------------------------------------
    outline_start = (bx, by)
    outline = [
        # upper mandible back to the forehead
        ((bx - 18 * bill_len, by - 5 * bill_deep),
         (hx + hr * 0.75, hy - hr * 0.55),
         (hx + hr * 0.15, hy - hr * 0.98)),
        # crown over to the nape
        ((hx - hr * 0.70, hy - hr * 1.10),
         (hx - hr * 1.20, hy - hr * 0.80),
         (hx - hr * 1.35, hy - hr * 0.25)),
        # nape into the mantle: the first control continues the crown's
        # direction so the join does not kink into a spike
        ((hx - hr * 1.55, hy - hr * 0.05),
         (cx + 30, cy - bd * 0.80),
         (cx - 18, cy - bd * 0.92)),
        # mantle down to the rump
        ((cx - 48, cy - bd * 0.84),
         (tb_x + 14, cy - bd * 0.52),
         (tb_x, cy - bd * 0.34)),
        # upper edge of the tail to the tip
        ((tb_x - 30 * tail_len, cy - bd * 0.30 - 6 * tail_fork),
         (tip_x + 20, cy - bd * 0.12 - 14 * tail_fork),
         (tip_x, cy + 2 - 18 * tail_fork)),
    ]
    if tail_fork > 0.05:
        # inner notch of a forked tail
        outline += [
            ((tip_x + 34, cy + 8), (tb_x - 30, cy + 10), (tb_x - 18, cy + 12)),
            ((tip_x + 30, cy + 20 + 10 * tail_fork),
             (tip_x + 8, cy + 26 + 16 * tail_fork),
             (tip_x - 2, cy + 30 + 20 * tail_fork)),
            ((tip_x + 28, cy + 30 + 14 * tail_fork),
             (tb_x - 24, cy + 24),
             (tb_x, cy + bd * 0.34)),
        ]
    else:
        # square-ended tail
        outline += [
            ((tip_x - 3, cy + 10 + 10 * tail_square),
             (tip_x - 1, cy + 20 + 12 * tail_square),
             (tip_x + 6, cy + 26 + 12 * tail_square)),
            ((tb_x - 40, cy + 22), (tb_x - 16, cy + bd * 0.40),
             (tb_x, cy + bd * 0.44)),
        ]
    outline += [
        # belly
        ((cx - 46, cy + bd * 1.02), (cx + 8, cy + bd * 1.12),
         (cx + 48, cy + bd * 0.92)),
        # flank up into the throat
        ((hx - hr * 1.00, cy + bd * 0.46),
         (hx - hr * 0.40, hy + hr * 1.02),
         (hx + hr * 0.42, hy + hr * 0.92)),
        # chin and lower mandible back to the bill tip
        ((hx + hr * 0.95, hy + hr * 0.50),
         (hx + hr * 1.05, hy + 10 * bill_deep),
         (bx - 20 * bill_len, by + 7 * bill_deep)),
        ((bx - 10 * bill_len, by + 4), (bx - 4, by + 2), (bx, by)),
    ]
    sub.append((outline_start, outline))

    # ---- wings ---------------------------------------------------------
    sh_x, sh_y = cx + 30, cy - bd * 0.70       # shoulder, far wing
    L = 150.0 * wing_len
    far_tip = (sh_x - L, sh_y - 56 - 34 * wing_sweep + 30 * wing_round)
    sub.append(((sh_x, sh_y), [
        ((sh_x - L * 0.34, sh_y - 36 - 18 * wing_sweep),
         (sh_x - L * 0.74, sh_y - 54 - 30 * wing_sweep),
         far_tip),
        ((far_tip[0] - 16, far_tip[1] + 12 * (1 + wing_round)),
         (sh_x - L * 0.60, sh_y - 16 + 24 * wing_width),
         (sh_x - L * 0.16, sh_y + 6 + 10 * wing_width)),
    ]))

    sh2_x, sh2_y = cx + 22, cy + bd * 0.34     # shoulder, near wing
    near_tip = (sh2_x - L * 0.96, sh2_y + 66 + 32 * wing_sweep - 28 * wing_round)
    sub.append(((sh2_x, sh2_y), [
        ((sh2_x - L * 0.32, sh2_y + 40 + 16 * wing_sweep),
         (sh2_x - L * 0.72, sh2_y + 62 + 28 * wing_sweep),
         near_tip),
        ((near_tip[0] + 2, near_tip[1] - 16 * (1 + wing_round)),
         (sh2_x - L * 0.52, sh2_y + 20 - 20 * wing_width),
         (sh2_x - L * 0.10, sh2_y - 2 - 8 * wing_width)),
    ]))

    # ---- legs (only where they are a useful field mark) ----------------
    if legs > 0.05:
        fx, fy = cx + 6, cy + bd * 1.02
        sub.append(((fx, fy), [((fx - 2, fy + 10 * legs),
                                (fx - 4, fy + 18 * legs),
                                (fx - 5, fy + 26 * legs))]))
        sub.append(((fx - 5, fy + 26 * legs), [((fx - 13, fy + 31 * legs),
                                                (fx - 21, fy + 33 * legs),
                                                (fx - 28, fy + 33 * legs))]))
        sub.append(((fx - 5, fy + 26 * legs), [((fx + 3, fy + 31 * legs),
                                                (fx + 11, fy + 34 * legs),
                                                (fx + 18, fy + 34 * legs))]))
    return sub


def _petrel():
    """Madeiran Storm-Petrel: long slender wings bent at the carpal, forked
    tail, tube-nosed bill, small head, short legs."""
    return _bird(body_depth=0.96, bill_len=0.78, bill_deep=0.85, head=0.92,
                 tail_len=0.88, tail_fork=0.85,
                 wing_len=1.22, wing_width=0.62, wing_sweep=0.55,
                 legs=0.55)


def _swift():
    """Common Swift: extreme scythe wings, tiny bill, very short tail,
    cigar-shaped body, no functional perching legs."""
    return _bird(body_depth=0.80, bill_len=0.34, bill_deep=0.35, head=0.86,
                 tail_len=0.62, tail_fork=0.30,
                 wing_len=1.48, wing_width=0.42, wing_sweep=1.00,
                 legs=0.0)


def _swallow():
    """Welcome Swallow: deeply forked tail with long outer streamers,
    triangular pointed wings, broad gape, compact body."""
    return _bird(body_depth=0.88, bill_len=0.44, bill_deep=0.70, head=0.94,
                 tail_len=1.10, tail_fork=1.00,
                 wing_len=1.16, wing_width=0.58, wing_sweep=0.38,
                 legs=0.0)


def _blackbird():
    """Common Blackbird: short rounded broad wings, long square-ended tail,
    strong legs, slender pointed bill, deep body."""
    return _bird(body_depth=1.12, bill_len=1.00, bill_deep=0.55, head=1.04,
                 tail_len=1.02, tail_fork=0.0, tail_square=1.0,
                 wing_len=0.80, wing_width=1.00, wing_sweep=0.0,
                 wing_round=1.0, legs=1.0)


BIRDS = {
    "procellariiforme": _petrel,
    "swift": _swift,
    "swallow": _swallow,
    "blackbird": _blackbird,
}

# species key in model.py -> asset basename
ASSET_FOR = {
    "petrel": "procellariiforme",
    "swift": "swift",
    "swallow": "swallow",
    "blackbird": "blackbird",
}


# --------------------------------------------------------------------------
# Emitters
# --------------------------------------------------------------------------

def to_svg_d(subpaths):
    """Render subpaths as a single SVG path `d` string."""
    parts = []
    for start, curves in subpaths:
        parts.append(f"M {start[0]:.1f} {start[1]:.1f}")
        for c1, c2, end in curves:
            parts.append(f"C {c1[0]:.1f} {c1[1]:.1f} "
                         f"{c2[0]:.1f} {c2[1]:.1f} "
                         f"{end[0]:.1f} {end[1]:.1f}")
    return " ".join(parts)


def to_mpl_path(subpaths, flip_y=True, height=None):
    """Render subpaths as a matplotlib Path.

    SVG y grows downward and matplotlib y grows upward, so the vertices are
    flipped unless the caller asks otherwise.
    """
    h = VIEW[3] if height is None else height
    verts, codes = [], []

    def pt(p):
        return (p[0], h - p[1]) if flip_y else (p[0], p[1])

    for start, curves in subpaths:
        verts.append(pt(start))
        codes.append(Path.MOVETO)
        for c1, c2, end in curves:
            verts.extend([pt(c1), pt(c2), pt(end)])
            codes.extend([Path.CURVE4] * 3)
    return Path(np.asarray(verts, dtype=float), codes)


SVG_TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg"
     viewBox="{vx:.0f} {vy:.0f} {vw:.0f} {vh:.0f}"
     width="{vw:.0f}" height="{vh:.0f}"
     role="img" aria-labelledby="title-{name}">
  <title id="title-{name}">{label}</title>
  <g fill="none" stroke="#000000" stroke-width="{sw}"
     stroke-linecap="round" stroke-linejoin="round">
    <path d="{d}"/>
  </g>
</svg>
"""

LABELS = {
    "procellariiforme": "Procellariiform (Madeiran Storm-Petrel) outline",
    "swift": "Common Swift outline",
    "swallow": "Welcome Swallow outline",
    "blackbird": "Common Blackbird outline",
}


def write_svg(name, subpaths):
    os.makedirs(ASSETS, exist_ok=True)
    path = os.path.join(ASSETS, f"{name}.svg")
    svg = SVG_TEMPLATE.format(
        vx=VIEW[0], vy=VIEW[1], vw=VIEW[2], vh=VIEW[3],
        name=name, label=LABELS[name], sw=STROKE_PX, d=to_svg_d(subpaths))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(svg)
    return path


def write_png(name, subpaths, dpi=300):
    """Transparent-background 300 dpi line art, drawn through matplotlib."""
    os.makedirs(ASSETS, exist_ok=True)
    path = os.path.join(ASSETS, f"{name}.png")

    w_in = VIEW[2] / 100.0
    h_in = VIEW[3] / 100.0
    fig = plt.figure(figsize=(w_in, h_in), dpi=dpi)
    fig.patch.set_alpha(0.0)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    ax.patch.set_alpha(0.0)
    ax.set_xlim(VIEW[0], VIEW[0] + VIEW[2])
    ax.set_ylim(VIEW[1], VIEW[1] + VIEW[3])
    ax.set_aspect("equal")

    draw_bird(ax, name, bbox=(VIEW[0], VIEW[1], VIEW[2], VIEW[3]))
    fig.savefig(path, dpi=dpi, transparent=True,
                bbox_inches=None, pad_inches=0)
    plt.close(fig)
    return path


def draw_bird(ax, name, bbox, lw=None, color="#000000", zorder=5):
    """Draw a bird outline into `ax`, fitted to bbox = (x0, y0, w, h).

    Used both for the standalone PNGs and for the inset silhouettes beside
    the growth-curve panels in Figures 1 and 2.
    """
    from matplotlib.patches import PathPatch
    from matplotlib.transforms import Affine2D

    subpaths = BIRDS[name]()
    p = to_mpl_path(subpaths)

    x0, y0, w, h = bbox
    sx = w / VIEW[2]
    sy = h / VIEW[3]
    s = min(sx, sy)
    # centre within the bbox
    dx = x0 + (w - VIEW[2] * s) / 2.0
    dy = y0 + (h - VIEW[3] * s) / 2.0
    tr = Affine2D().scale(s, s).translate(dx, dy) + ax.transData

    patch = PathPatch(p, transform=tr, facecolor="none", edgecolor=color,
                      linewidth=(STROKE_PX if lw is None else lw),
                      joinstyle="round", capstyle="round", zorder=zorder)
    ax.add_patch(patch)
    return patch


def main():
    os.makedirs(ASSETS, exist_ok=True)
    print(f"writing line art to {ASSETS}")
    for name, fn in BIRDS.items():
        subpaths = fn()
        sp = write_svg(name, subpaths)
        pp = write_png(name, subpaths)
        n_sub = len(subpaths)
        n_curve = sum(len(c) for _, c in subpaths)
        print(f"  {name:<18} {n_sub:2d} subpaths, {n_curve:3d} Bezier segments"
              f"  -> {os.path.basename(sp)}, {os.path.basename(pp)}")


if __name__ == "__main__":
    main()
