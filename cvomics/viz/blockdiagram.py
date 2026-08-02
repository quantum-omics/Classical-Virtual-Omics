"""
blockdiagram.py — declarative block-and-arrow diagrams with geometric self-audits.

Written for the graphical abstracts of the classical port-Hamiltonian digital-twin
manuscripts. The point of this module is that layout correctness is *computed*,
not eyeballed: you declare boxes and links, and `audit()` refuses to pass a figure
whose labels collide, whose text overflows its box, whose connectors cut through
an unrelated block, or whose arrows start or end inside a box rather than on its
boundary.

Design rules encoded here (each one came from a real defect):

  * Every connector segment is axis-aligned. `ortho_link` ASSERTS on a slanted
    segment, so a diagonal cannot reach the page by accident.
  * A connector is ONE continuous path with rounded corners, not a chain of
    per-segment arrows — chained segments show visible joints at every corner.
  * Arrowheads are small filled triangles anchored AT the endpoint and oriented
    by the final (axis-aligned) segment, so head and line always agree.
  * Endpoints are clipped to the source and target boundaries: an arrow touches
    the boxes, never crosses into them.
  * Figures are designed at TRUE PRINT SIZE. A diagram authored at 13 in and
    printed at 5.6 in renders 8.6 pt labels at 3.6 pt — illegible. Size the
    canvas from the page's text dimensions so the include scale is ~1.0.

Usage
-----
    from blockdiagram import Diagram

    d = Diagram(width_in=7.5, height_in=8.78)
    d.box("H", 0.075, 0.535, 0.79, 0.122, "storage",
          eq=r"$\\mathcal{H}(\\mathbf{x})$", body=["five compartments"],
          edge="#1f77b4", face="#e3f0f9")
    ...
    d.vertical("state", "H")
    d.horizontal("omics", "gate")
    d.elbow("grad", "J", ymid=0.372)
    report = d.audit()          # dict of violation lists; all must be empty
    d.save("fig.png", dpi=300)

Python 3.9+, matplotlib only.
"""

from __future__ import annotations

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, PathPatch, Polygon
from matplotlib.path import Path

# ---------------------------------------------------------------- palette ----
# Colour-blind-safe; each role keeps its colour across every figure in the series.
PALETTE = {
    "store": "#1f77b4",   # storage / energy
    "route": "#2ca02c",   # lossless routing
    "diss":  "#d62728",   # dissipation
    "port":  "#ff7f0e",   # exchange with the environment
    "clock": "#7B4FA8",   # oscillators
    "ink":   "#222222",   # neutral
    "bg":    "#f5f5f5",
    "grey":  "#8c8c8c",
}

# Font sizes in points, chosen so that at include scale ~1.0 they print true.
FS_TITLE, FS_EQ, FS_BODY, FS_NOTE = 8.4, 10.0, 7.4, 7.2


def apply_style():
    """Serif text, mathtext matched to it, no top/right spines."""
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "axes.linewidth": 0.8,
        "savefig.bbox": None,
        "figure.dpi": 110,
    })


# ------------------------------------------------------------------ paths ----
def rounded_path(pts, rad=0.012):
    """One continuous Path through axis-aligned `pts` with rounded corners.

    Chaining separate arrow patches leaves visible joints; a single Path does not.
    """
    pts = [np.asarray(p, float) for p in pts]
    verts, codes = [pts[0]], [Path.MOVETO]
    for i in range(1, len(pts) - 1):
        p, c, n = pts[i - 1], pts[i], pts[i + 1]
        d_in = c - p
        d_out = n - c
        L_in = np.linalg.norm(d_in) or 1.0
        L_out = np.linalg.norm(d_out) or 1.0
        r = min(rad, L_in / 2, L_out / 2)
        a = c - d_in / L_in * r
        b = c + d_out / L_out * r
        verts += [a, c, b]
        codes += [Path.LINETO, Path.CURVE3, Path.CURVE3]
    verts.append(pts[-1])
    codes.append(Path.LINETO)
    return Path(verts, codes)


def ortho_link(ax, pts, color="#4a4a4a", lw=1.6, dashed=False, head=True,
               rad=0.012, head_len=0.0095, head_width=0.0058):
    """Draw a strictly axis-aligned connector with a small triangular head.

    Raises AssertionError on any slanted segment — diagonals are a layout bug,
    not a style choice, so they fail loudly rather than silently shipping.
    """
    for i in range(len(pts) - 1):
        dx = abs(pts[i + 1][0] - pts[i][0])
        dy = abs(pts[i + 1][1] - pts[i][1])
        assert dx < 1e-9 or dy < 1e-9, \
            "slanted segment %d: %s -> %s" % (i, pts[i], pts[i + 1])

    p, q = np.array(pts[-2], float), np.array(pts[-1], float)
    n = (q - p) / (np.linalg.norm(q - p) or 1.0)
    perp = np.array([-n[1], n[0]])
    # Stop the stem just short of the tip so no line shows through the head.
    q_stem = q - n * (head_len * 0.90) if head else q
    stem = list(pts[:-1]) + [tuple(q_stem)]

    if len(stem) == 2:
        ax.add_patch(FancyArrowPatch(
            stem[0], stem[1], arrowstyle="-", mutation_scale=1, linewidth=lw,
            color=color, zorder=3, shrinkA=0, shrinkB=0,
            linestyle=(0, (5, 3)) if dashed else "-"))
    else:
        ax.add_patch(PathPatch(
            rounded_path(stem, rad), fill=False, edgecolor=color, linewidth=lw,
            linestyle=(0, (5, 3)) if dashed else "-", zorder=3,
            capstyle="butt", joinstyle="round"))

    if head:
        base = q - n * head_len
        ax.add_patch(Polygon([q, base + perp * head_width,
                              base - perp * head_width],
                             closed=True, facecolor=color, edgecolor=color,
                             lw=0.3, zorder=5))


# ---------------------------------------------------------------- diagram ----
class Diagram:
    """A block-and-arrow diagram in normalised figure coordinates (0..1)."""

    def __init__(self, width_in, height_in, facecolor="white"):
        apply_style()
        self.W, self.H = float(width_in), float(height_in)
        self.aspect = self.W / self.H          # to make boxes physically square
        self.fig = plt.figure(figsize=(self.W, self.H))
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set_xlim(0, 1)
        self.ax.set_ylim(0, 1)
        self.ax.axis("off")
        self.fig.patch.set_facecolor(facecolor)
        self.B = {}          # key -> geometry dict
        self.links = []      # list of point lists
        self.texts = []      # in-box text artists
        self.notes = []      # free-standing label artists
        self._fit = []       # text-does-not-fit violations

    # -- geometry helpers ---------------------------------------------------
    def square(self, side_w):
        """Height, in figure units, that makes a box of width `side_w` square."""
        return side_w * self.aspect

    # -- content ------------------------------------------------------------
    def box(self, key, x, y, w, h, title, body=(), eq=None, edge="#222222",
            face="white", dashed=False, lw=None, title_color=None):
        """Place a rounded box and stack title / equation / body lines inside it.

        Line heights are MEASURED, not assumed: a tall equation would otherwise
        collide with the line beneath it.
        """
        self.ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.005,rounding_size=0.007",
            linewidth=lw if lw is not None else 1.3,
            edgecolor=edge, facecolor=face, zorder=2,
            linestyle=(0, (3.5, 2)) if dashed else "-"))
        self.B[key] = dict(x=x, y=y, w=w, h=h, cx=x + w / 2, cy=y + h / 2,
                           l=x, r=x + w, bot=y, top=y + h)

        items = [(title, FS_TITLE, "bold", title_color or edge)]
        if eq:
            items.append((eq, FS_EQ, "normal", PALETTE["ink"]))
        items += [(ln, FS_BODY, "normal", "#3a3a3a") for ln in body]

        r = self.fig.canvas.get_renderer()
        hs, ws = [], []
        for txt, fs, fw, _ in items:
            t = self.ax.text(0.5, 0.5, txt, fontsize=fs, fontweight=fw, alpha=0)
            bb = t.get_window_extent(r).transformed(self.fig.transFigure.inverted())
            hs.append(bb.height)
            ws.append(bb.width)
            t.remove()

        gap = 0.006
        total = sum(hs) + gap * (len(hs) - 1)
        yy = y + h / 2 + total / 2
        for (txt, fs, fw, col), hh, ww in zip(items, hs, ws):
            self.texts.append(self.ax.text(
                x + w / 2, yy - hh / 2, txt, ha="center", va="center",
                fontsize=fs, fontweight=fw, color=col, zorder=4))
            yy -= hh + gap
            if ww > w - 0.012:
                self._fit.append((key, txt[:34], round(float(ww), 3), round(w, 3)))
        if total > h - 0.010:
            self._fit.append((key, "STACK TOO TALL", round(float(total), 3), round(h, 3)))
        return self.B[key]

    def note(self, x, y, txt, color="#6a6a6a", ha="center", va="center",
             boxed=True, fontsize=None):
        """A free-standing italic annotation, white-boxed so it reads over a line."""
        kw = dict(fc="white", ec="none", pad=1.5) if boxed else None
        self.notes.append(self.ax.text(
            x, y, txt, ha=ha, va=va, fontsize=fontsize or FS_NOTE, style="italic",
            color=color, bbox=kw, zorder=6))

    # -- connectors ---------------------------------------------------------
    def vertical(self, src, dst, x=None, **kw):
        """Pure vertical from src's edge to dst's edge."""
        a, b = self.B[src], self.B[dst]
        xx = x if x is not None else a["cx"]
        down = b["cy"] < a["cy"]
        pts = [(xx, a["bot"] if down else a["top"]),
               (xx, b["top"] if down else b["bot"])]
        ortho_link(self.ax, pts, **kw)
        self.links.append(pts)
        return pts

    def horizontal(self, src, dst, y=None, **kw):
        """Pure horizontal from src's edge to dst's edge."""
        a, b = self.B[src], self.B[dst]
        yy = y if y is not None else a["cy"]
        right = b["cx"] > a["cx"]
        pts = [(a["r"] if right else a["l"], yy),
               (b["l"] if right else b["r"], yy)]
        ortho_link(self.ax, pts, **kw)
        self.links.append(pts)
        return pts

    def elbow(self, src, dst, ymid, **kw):
        """Down, across, down — for links between different columns."""
        a, b = self.B[src], self.B[dst]
        pts = [(a["cx"], a["bot"]), (a["cx"], ymid),
               (b["cx"], ymid), (b["cx"], b["top"])]
        ortho_link(self.ax, pts, **kw)
        self.links.append(pts)
        return pts

    def route(self, pts, **kw):
        """An explicit axis-aligned polyline (e.g. a feedback path in a margin)."""
        ortho_link(self.ax, pts, **kw)
        self.links.append(pts)
        return pts

    def bidirectional(self, src, dst, y=None, color=None, lw=1.5):
        """Double-headed horizontal link (a symmetric coupling)."""
        a, b = self.B[src], self.B[dst]
        yy = y if y is not None else a["cy"]
        col = color or PALETTE["ink"]
        style = "-|>,head_length=0.36,head_width=0.20"
        for xy, xytext in (((b["l"], yy), (a["r"], yy)),
                           ((a["r"], yy), (b["l"], yy))):
            self.ax.annotate("", xy=xy, xytext=xytext,
                             arrowprops=dict(arrowstyle=style, color=col, lw=lw,
                                             shrinkA=0, shrinkB=0))
        self.links.append([(a["r"], yy), (b["l"], yy)])

    # -- audits -------------------------------------------------------------
    # -- audits -------------------------------------------------------------
    def audit(self, pad=0.004, tol=0.014):
        """Return a dict of violation lists. A publishable figure has all empty.

        EIGHT checks. The first six catch structural collisions; the last two were
        added after figures passed the original six and still looked wrong on the
        page, because a label can collide with a CONNECTOR or sit on top of a BOX
        without any two labels overlapping and without any connector crossing a
        block:

          text_overlaps      two labels occupying the same pixels
          box_overlaps       two blocks intersecting
          outside_canvas     a block past the figure edge
          text_does_not_fit  a string wider, or a stack taller, than its box
          through_blocks     a connector crossing a block it does not join
          endpoints_inside   an arrow starting/ending inside a box, not on it
          text_on_line       a free label sitting on a connector it does not label
          text_on_box        a free label overlapping a block it is not inside
        """
        r = self.fig.canvas.get_renderer()
        inv = self.fig.transFigure.inverted()

        def fig_bbox(artist):
            return artist.get_window_extent(r).transformed(inv)

        arts = [t for t in self.texts + self.notes
                if t.get_text().strip() and t.get_visible()]
        bbs = [(t.get_text()[:26], t.get_window_extent(r)) for t in arts]
        text_ov = [(a, b) for i, (a, ba) in enumerate(bbs)
                   for b, bb in bbs[i + 1:] if ba.overlaps(bb)]

        def rects_overlap(u, v):
            return not (u["r"] + pad <= v["l"] or v["r"] + pad <= u["l"] or
                        u["top"] + pad <= v["bot"] or v["top"] + pad <= u["bot"])

        ks = list(self.B)
        box_ov = [(ks[i], ks[j]) for i in range(len(ks)) for j in range(i + 1, len(ks))
                  if rects_overlap(self.B[ks[i]], self.B[ks[j]])]
        outside = [k for k, v in self.B.items()
                   if v["l"] < -1e-9 or v["r"] > 1 + 1e-9
                   or v["bot"] < -1e-9 or v["top"] > 1 + 1e-9]

        def seg_hits(p, q, bb, m=pad):
            for t in np.linspace(0.06, 0.94, 40):
                x = p[0] + (q[0] - p[0]) * t
                y = p[1] + (q[1] - p[1]) * t
                if bb["l"] - m < x < bb["r"] + m and bb["bot"] - m < y < bb["top"] + m:
                    return True
            return False

        through, ends_inside = [], []
        for pts in self.links:
            ends = [pts[0], pts[-1]]
            for k, bb in self.B.items():
                joins = any(abs(e[0] - bb["cx"]) < bb["w"] / 2 + tol and
                            abs(e[1] - bb["cy"]) < bb["h"] / 2 + tol for e in ends)
                if joins:
                    continue
                for i in range(len(pts) - 1):
                    if seg_hits(pts[i], pts[i + 1], bb):
                        through.append(k)
                        break
            for q in ends:
                for k, v in self.B.items():
                    if (v["l"] + 0.002 < q[0] < v["r"] - 0.002 and
                            v["bot"] + 0.002 < q[1] < v["top"] - 0.002):
                        ends_inside.append((k, tuple(round(c, 3) for c in q)))

        # ---- text vs connector -------------------------------------------
        # A label that annotates a line is DRAWN WITH A WHITE BOX (boxed=True),
        # which masks the line beneath it, so those are legitimate. An unboxed
        # label crossed by a line is a defect.
        text_on_line = []
        for t_art in self.notes:
            if not t_art.get_text().strip() or not t_art.get_visible():
                continue
            if t_art.get_bbox_patch() is not None:      # white-boxed: masks the line
                continue
            bb = fig_bbox(t_art)
            for pts in self.links:
                hit = False
                for i in range(len(pts) - 1):
                    p, q = pts[i], pts[i + 1]
                    for s in np.linspace(0.0, 1.0, 60):
                        x = p[0] + (q[0] - p[0]) * s
                        y = p[1] + (q[1] - p[1]) * s
                        if bb.x0 < x < bb.x1 and bb.y0 < y < bb.y1:
                            hit = True
                            break
                    if hit:
                        break
                if hit:
                    text_on_line.append((t_art.get_text()[:26],
                                         tuple(round(c, 3) for c in pts[0])))
                    break

        # ---- text vs box --------------------------------------------------
        # In-box text is placed by .box() and is fine by construction. A free
        # label (a .note) that lands on top of a block is a defect even when it
        # is white-boxed, because it hides part of that block.
        text_on_box = []
        for t_art in self.notes:
            if not t_art.get_text().strip() or not t_art.get_visible():
                continue
            bb = fig_bbox(t_art)
            for k, v in self.B.items():
                if not (bb.x1 <= v["l"] or v["r"] <= bb.x0 or
                        bb.y1 <= v["bot"] or v["top"] <= bb.y0):
                    text_on_box.append((t_art.get_text()[:26], k))

        # ---- a leg running inside the box it joins -----------------------
        # Legal: leave an edge and go straight out. Illegal: leave the edge and
        # travel back across that same box's interior before turning. The
        # through_blocks check cannot see this, because the box IS a joined box.
        leg_inside = []
        for pts in self.links:
            for k, v in self.B.items():
                touches = any(abs(e[0] - v["cx"]) < v["w"] / 2 + tol and
                              abs(e[1] - v["cy"]) < v["h"] / 2 + tol
                              for e in (pts[0], pts[-1]))
                if not touches:
                    continue
                for i in range(len(pts) - 1):
                    p, q = pts[i], pts[i + 1]
                    mids = [(p[0] + (q[0] - p[0]) * s, p[1] + (q[1] - p[1]) * s)
                            for s in (0.35, 0.5, 0.65)]
                    if all(v["l"] + 0.004 < mx < v["r"] - 0.004 and
                           v["bot"] + 0.004 < my < v["top"] - 0.004
                           for mx, my in mids):
                        leg_inside.append((k, tuple(round(c, 3) for c in p),
                                           tuple(round(c, 3) for c in q)))
                        break

        return dict(leg_inside_own_box=leg_inside,
                    text_overlaps=text_ov, box_overlaps=box_ov,
                    outside_canvas=outside, text_does_not_fit=list(self._fit),
                    through_blocks=sorted(set(through)),
                    endpoints_inside=ends_inside,
                    text_on_line=text_on_line, text_on_box=text_on_box)

    @staticmethod
    def is_clean(report):
        return all(len(v) == 0 for v in report.values())

    def save(self, path, dpi=300):
        self.fig.savefig(path, dpi=dpi, facecolor=self.fig.get_facecolor())
        return path
