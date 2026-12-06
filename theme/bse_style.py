"""Shared matplotlib/seaborn styling for the Causal Inference & ML TA slides.

Same structure as the Econometrics TA theme (bse_style.py), with the colours
of the Causal Inference decks: slate + magma accents on an ivory background.

Usage, at the top of a slide deck's first code cell:

    import sys
    sys.path.insert(0, "../theme")
    import bse_style
    bse_style.apply()
"""

import os

import matplotlib as mpl
import matplotlib.font_manager as fm

_THEME_DIR = os.path.dirname(os.path.abspath(__file__))
_FONT_PATH = os.path.join(_THEME_DIR, "fonts", "SourceSerif4-Variable.ttf")

# Same colours as theme/ci-theme.scss: slate cover + matplotlib "magma" accents
SLATE = "#3A4E50"       # cover and section dividers
PURPLE = "#3B0F70"      # magma 0.20: first series
PURPLE_MID = "#8C2981"  # magma 0.40
PINK = "#DE4968"        # magma 0.60: second series
PINK_LIGHT = "#F4B6C2"  # light tint of PINK (backgrounds, "missing")
ORANGE = "#FC8961"      # magma 0.75: third series / highlights
NAVY = "#2B3A3C"        # headings, reference lines (dark slate)
BLACK = "#0D0D0D"
GRAY = "#E6E4DA"        # grid lines, warm to sit on the ivory background
IVORY = "#FFFFF8"       # slide background

# Old names, kept so older decks (TA2_v2) still run
BLUE, BLUE_LIGHT, PLUM, PLUM_LIGHT = PURPLE, PURPLE_MID, PINK, PINK_LIGHT

PALETTE = [PURPLE, PINK, ORANGE, PURPLE_MID, SLATE]


def apply():
    """Register the slide font and set matplotlib rcParams for all charts."""
    if os.path.exists(_FONT_PATH):
        fm.fontManager.addfont(_FONT_PATH)
        font_name = fm.FontProperties(fname=_FONT_PATH).get_name()
    else:
        font_name = "serif"

    try:
        import seaborn as sns
        sns.set_theme(style="whitegrid")
        sns.set_palette(PALETTE)
    except ImportError:
        pass

    mpl.rcParams.update({
        "font.family": font_name,
        "font.size": 13,
        "text.color": BLACK,
        "axes.titlesize": 15,
        "axes.titleweight": "bold",
        "axes.titlecolor": NAVY,
        "axes.labelsize": 13,
        "axes.labelcolor": BLACK,
        "axes.edgecolor": BLACK,
        "axes.linewidth": 1.0,
        "axes.facecolor": IVORY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "axes.prop_cycle": mpl.cycler(color=PALETTE),
        "grid.color": GRAY,
        "grid.linewidth": 0.8,
        "grid.alpha": 0.9,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 12,
        "legend.frameon": False,
        "figure.facecolor": IVORY,
        "figure.dpi": 150,
        "savefig.dpi": 150,
        "savefig.facecolor": IVORY,
    })

    return font_name
