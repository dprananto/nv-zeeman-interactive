"""Regenerate docs/interface_annotated.png from the real GUI code.

Run from anywhere:  python docs/make_screenshot.py
The window frame and matplotlib toolbar are not part of the rendered image.
"""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.patches import Rectangle

DOCS = Path(__file__).resolve().parent
sys.path.insert(0, str(DOCS.parent / "src"))
warnings.filterwarnings("ignore", message=".*non-interactive.*")

import nv_zeeman_interactive as app  # noqa: E402  (builds the figure on import)

# Example state: a general field direction, so all four NV families separate
app.sl_theta.set_val(30)
app.sl_phi.set_val(20)
app._cursor_move_to(30)
for tb in (app.tb_theta, app.tb_phi, app.tb_bmax, app.tb_cursor):
    tb.cursor.set_visible(False)

# (number, left, top, right, bottom) in pixels on the 1500 x 800 figure
W, H = 1500, 800
REGIONS = [
    (1, 28, 34, 611, 563),
    (2, 620, 34, 1211, 563),
    (3, 572, 565, 1142, 589),
    (4, 92, 628, 952, 708),
    (5, 36, 724, 952, 756),
    (6, 956, 628, 1056, 756),
    (7, 1222, 34, 1496, 314),
    (8, 1250, 314, 1480, 484),
    (9, 1236, 500, 1480, 798),
]
COLOR = "#b0007a"
for n, x0, y0, x1, y1 in REGIONS:
    app.fig.add_artist(Rectangle(
        (x0 / W, 1 - y1 / H), (x1 - x0) / W, (y1 - y0) / H,
        transform=app.fig.transFigure, fill=False, ec=COLOR, lw=1.6, zorder=50))
    app.fig.text(x0 / W, 1 - y0 / H, str(n), color="white", fontsize=12,
                 fontweight="bold", ha="center", va="center", zorder=60,
                 bbox=dict(boxstyle="circle,pad=0.3", fc=COLOR, ec="white", lw=1.2))

app.fig.savefig(DOCS / "interface_annotated.png", dpi=150, facecolor="white")
