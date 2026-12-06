"""Helpers shared by the Causal Inference & ML TA decks (same tools as the
Econometrics TA decks: Stata 'Results' windows, Stata logs, animated figures,
small DAGs). Import after bse_style.apply()."""

import html as _html
import re

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch

import bse_style as S

FENCE = "`" * 3      # a literal fence at line start would end a Quarto cell
SYM = dict(fontfamily="DejaVu Sans")   # ✓ ✗ are missing from the slide serif font
RED, GREEN, GRAY_TXT = "#C0392B", "#1E8449", "#7A7A7A"


def tex(s):
    """$...$ -> \\(...\\) and $$...$$ -> \\[...\\] so MathJax typesets math inside raw HTML."""
    s = re.sub(r"\$\$(.+?)\$\$", lambda m: "\\[" + m.group(1) + "\\]", s, flags=re.S)
    return re.sub(r"(?<!\\)\$(.+?)(?<!\\)\$", lambda m: "\\(" + m.group(1) + "\\)", s)


def html_out(s):
    """Emit raw HTML from an `output: asis` cell (math in $...$ is typeset)."""
    parts = re.split(r'(src="data:[^"]*")', s)       # never touch base64 images
    s = "".join(p if p.startswith('src="data:') else tex(p) for p in parts)
    print(f"\n{FENCE}{{=html}}\n{s}\n{FENCE}\n")


def stata_win(txt, hl=(), size="small", head="Results", good=(), bad=()):
    """Plain-text Stata output inside the Stata 'Results' window (theme/stata-results.css).
    hl: substrings of lines to highlight; good / bad: substrings coloured green / red."""
    body = ""
    for line in txt.strip("\n").split("\n"):
        e = _html.escape(line)
        for g in good:
            e = e.replace(_html.escape(g), f'<span class="good">{_html.escape(g)}</span>')
        for b in bad:
            e = e.replace(_html.escape(b), f'<span class="bad">{_html.escape(b)}</span>')
        body += f'<span class="hl-line">{e}</span>' if any(h in line for h in hl) else e + "\n"
    return (f'<div class="app-window stata-results {size}"><div class="stata-pane-head">{head}</div>'
            f'<div class="stata-pane-body">{body.rstrip()}</div></div>')


def stata_log(name, drop=("Iteration", "Fitting", "Favoring", "Computing", "Minimizing"), keep_from=None,
              keep_to=None):
    """Output of one block of logs/make_slide_outputs.do (logs/<name>.log),
    without the log header/footer and the command echo.
    keep_from / keep_to: only keep the lines between the first line containing
    keep_from and the last line containing keep_to (both included)."""
    lines = open(f"logs/{name}.log").read().splitlines()
    a = next(i for i, l in enumerate(lines) if l.strip().startswith("opened on:")) + 1
    b = max(i for i, l in enumerate(lines) if l.startswith(". log close"))
    out, skip = [], False
    for l in lines[a:b]:
        if l.startswith(". "):          # command echo (and its continuation lines)
            skip = True
            continue
        if skip and l.startswith("> "):
            continue
        skip = False
        if l.startswith(drop):
            continue
        out.append(l)
    if keep_from:
        out = out[next(i for i, l in enumerate(out) if keep_from in l):]
    if keep_to:
        out = out[:max(i for i, l in enumerate(out) if keep_to in l) + 1]
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip("\n")


def stata_num(name, row, col=0):
    """A number from a Stata table in logs/<name>.log: the col-th number after 'row |'."""
    for l in open(f"logs/{name}.log").read().splitlines():
        if l.strip().startswith(row) and "|" in l:
            return float(l.split("|")[1].split()[col])
    raise KeyError(row)


def fig_html(fig, height=420, alt="figure"):
    """A static matplotlib figure as an inline <img> (same look as the animated ones)."""
    import base64
    import io
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, facecolor=plt.rcParams["savefig.facecolor"])
    plt.close(fig)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    return (f'<img src="data:image/png;base64,{b64}" alt="{alt}" '
            f'style="height:{height}px;width:auto;max-width:100%;display:block;margin:0.2em auto;'
            f'box-shadow:none;border:none;">')


def anim_steps(s, items, height=470, fig_w=64, box=None):
    """Animated figure on the left + a numbered list of steps on the right.
    items = [(frame, html)]: the step appears together with that frame (frame 0 = from the start)."""
    w_in, h_in = s.fig.get_size_inches()
    height = int(min(height, 1180 * fig_w / 100 * h_in / w_in))
    fhtml = s.html(height, first_index=0)
    plt.close(s.fig)
    lis = "".join(f'<li class="fragment" data-fragment-index="{fr - 1}">{txt}</li>' if fr else f"<li>{txt}</li>"
                  for fr, txt in items)
    steps = f'<ol class="anim-steps">{lis}</ol>'
    if box:
        steps = f'<div class="algo-box"><div class="algo-title">{box}</div>{steps}</div>'
    html_out(f'<div class="anim-row"><div class="anim-fig" style="flex:0 0 {fig_w}%">{fhtml}</div>{steps}</div>')


# ---------------------------------------------------------------------------
# DAGs
# ---------------------------------------------------------------------------
def node(ax, x, y, lab, col, fill=False, dashed=False, r=0.075, fs=20):
    c = ax.add_patch(Circle((x, y), r, facecolor=col if fill else S.IVORY, edgecolor=col, lw=2.6,
                            ls=(0, (4, 3)) if dashed else "-", zorder=3))
    t = ax.text(x, y, lab, ha="center", va="center", fontsize=fs, fontstyle="italic", fontweight="bold",
                color="white" if fill else col, zorder=4)
    return [c, t]


def edge(ax, p, q, col, rad=0.0, dashed=False, lw=2.4, alpha=1.0, r=0.075):
    fig = ax.figure
    bb = ax.get_position()
    pts = fig.get_figwidth() * 72 * bb.width / np.diff(ax.get_xlim())[0]
    a = FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=20, color=col, lw=lw, alpha=alpha,
                        ls=(0, (5, 3)) if dashed else "-", connectionstyle=f"arc3,rad={rad}",
                        shrinkA=r * pts + 3, shrinkB=r * pts + 3, zorder=2)
    ax.add_patch(a)
    return [a]


def label(ax, xy, txt, dy=0.11, col="#555", fs=12.5, va="top"):
    return [ax.text(xy[0], xy[1] - dy, txt, ha="center", va=va, fontsize=fs, color=col)]


def vis(arts, on=True):
    for a in arts:
        a.set_visible(on)


def booktabs(df, hl_cols=(), fmt="{:,.2f}", font=0.6):
    """A data frame as a booktabs-style HTML table (theme: table.booktabs).
    Float columns use `fmt`, everything else is printed as is."""
    cols = list(df.columns)
    head = "".join(f"<th>{c}</th>" for c in cols)
    body = ""
    for row in df.itertuples(index=False):
        cells = ""
        for c, v in zip(cols, row):
            txt = fmt.format(v) if isinstance(v, (float, np.floating)) else str(v)
            cells += f'<td class="em">{txt}</td>' if c in hl_cols else f"<td>{txt}</td>"
        body += f"<tr>{cells}</tr>"
    return (f'<table class="booktabs" style="font-size:{font}em"><thead><tr>{head}</tr></thead>'
            f'<tbody>{body}</tbody></table>')
