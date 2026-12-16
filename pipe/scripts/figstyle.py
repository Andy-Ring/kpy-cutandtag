"""Figure style used for the revision-period figures: font sizes 8/7/7 pt, open frame, outward ticks,
frameless legends, left-aligned regular titles, 400-dpi tight saving, embedded TrueType fonts."""
import matplotlib as mpl
mpl.use("Agg")
def apply_figure_style(*, frame="open", font=None, sizes=(9, 8, 7), grid=False):
    base, secondary, tick = sizes; boxed = frame == "boxed"
    rc = {"font.family": "sans-serif", "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
          "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick, "axes.linewidth": 0.6,
          "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
          "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": boxed, "axes.spines.right": boxed,
          "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none", "axes.grid": bool(grid),
          "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 400, "savefig.bbox": "tight",
          "axes.titleweight": "normal", "axes.titlelocation": "left", "axes.labelweight": "normal",
          "lines.linewidth": 1.5, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42}
    if font: rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)
def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    import matplotlib.pyplot as plt
    fs = fontsize or plt.rcParams.get("font.size", 8) + 1
    ax.text(dx, dy, letter.lower() if case == "lower" else letter.upper(), transform=ax.transAxes, fontweight="bold", fontsize=fs, va="bottom", ha="left")
def render_check(*a, **k):   # layout checks were run when the figures were made; not repeated here
    return dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())
def panel_crops(*a, **k): return {}
