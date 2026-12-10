"""Publication figures for the DNA fiber assay notebooks.

boxplot_with_statistics : one experiment, every fiber + box + median
superplot               : several experiments, fibers + replicate means
effect_plot             : fold change vs control with confidence intervals
superplot_with_effect   : the two above side by side
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator, MultipleLocator, NullLocator
from scipy.stats import gaussian_kde

# Under WSL, Arial is only installed on the Windows side
for _font in ("arial.ttf", "arialbd.ttf", "ariali.ttf"):
    _path = os.path.join("/mnt/c/Windows/Fonts", _font)
    if os.path.exists(_path):
        font_manager.fontManager.addfont(_path)

# Colour-blind safe (Okabe-Ito); every replicate also gets its own marker
REPLICATE_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00"]
REPLICATE_MARKERS = ["o", "s", "^", "D", "v", "P"]

INK = "#222222"
MUTED = "#777777"

# Figures are drawn at their final printed size, so font sizes are real points
STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.8,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,      # editable text in Illustrator / Inkscape
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}
# Also used when a notebook draws the figure, so that it looks like the saved file
plt.rcParams.update(STYLE)


# =====================================================
# HELPERS
# =====================================================

def p_to_stars(p):
    """Significance label of a p-value; "" if there is no p-value."""
    if pd.isna(p):
        return ""
    if p < 0.0001:
        return "****"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


def format_p(p):
    """Exact p-value as text, e.g. "0.012" or "<0.0001"."""
    if pd.isna(p):
        return ""
    if p < 0.0001:
        return "<0.0001"
    return f"{p:.2g}" if p < 0.01 else f"{p:.2f}" if p >= 0.1 else f"{p:.3f}"


def save_figure(fig, save_dir, save_name, ext=("pdf", "png"), dpi=600):
    """Save a figure in one or several formats (PDF stays editable vector art)."""
    os.makedirs(save_dir, exist_ok=True)
    for e in [ext] if isinstance(ext, str) else ext:
        path = os.path.join(save_dir, f"{save_name}.{e}")
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        print(f"Plot saved to: {path}")


def _swarm_offsets(values, width, rng):
    """Horizontal offsets that follow the density of the values (violin-shaped)."""
    values = np.asarray(values, float)
    if len(values) < 3 or np.ptp(values) == 0:
        return rng.uniform(-0.3, 0.3, len(values)) * width
    density = gaussian_kde(values)(values)
    return rng.uniform(-1, 1, len(values)) * width * density / density.max()


def _check(data, var, sample_order, extra=()):
    missing = {"Sample_name", var, *extra} - set(data.columns)
    if missing:
        raise ValueError(f"Missing dataframe columns: {', '.join(sorted(missing))}")
    absent = [s for s in sample_order if not (data["Sample_name"] == s).any()]
    if absent:
        raise ValueError(f"No values for: {absent}. Samples in the data: "
                         f"{sorted(data['Sample_name'].unique())}")
    return (data[data["Sample_name"].isin(sample_order)]
            .dropna(subset=[var]).copy())


def _set_scale(ax, values, ylim, percentile):
    """Zoom the y axis; returns the number of points beyond it.

    ylim=None: the axis runs from the lowest value to the `percentile` of the
    data, so that a few extreme fibers do not compress the rest.
    """
    if ylim is None:
        low, high = values.min(), np.percentile(values, percentile)
        pad = 0.04 * (high - low)
        ylim = (max(0, low - pad), high + pad)
    ax.set_ylim(*ylim)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8, steps=[1, 2, 2.5, 5, 10]))
    return ylim, int(((values > ylim[1]) | (values < ylim[0])).sum())


def _draw_points(ax, x, values, ylim, color, marker, size, alpha):
    """Fibers; values beyond the axis are open triangles on its edge."""
    x, values = np.asarray(x), np.asarray(values)
    above, below = values > ylim[1], values < ylim[0]
    inside = ~(above | below)
    ax.scatter(x[inside], values[inside], s=size, marker=marker, color=color,
               alpha=alpha, linewidths=0, zorder=2)
    for mask, edge, tri in ((above, ylim[1], "^"), (below, ylim[0], "v")):
        if not mask.any():
            continue
        ax.scatter(x[mask], np.full(mask.sum(), edge), s=size * 1.6, marker=tri,
                   facecolors="none", edgecolors=color, linewidths=0.8,
                   clip_on=False, zorder=4)


def _annotate(ax, table, sample_order, label, p_col, show_p):
    """Significance above the axis.

    Up to 3 comparisons: brackets. More: one label above each sample (all against
    the same control), which leaves the height of the figure to the data.
    Returns the height used, in axis fractions.
    """
    table = [] if table is None else table
    rows = [(r["Group_1"], r["Group_2"], r[p_col]) for _, r in table.iterrows()] if len(table) else []
    rows = [r for r in rows if r[0] in sample_order and r[1] in sample_order and pd.notna(r[2])]
    if not rows:
        return 0.0
    trans = ax.get_xaxis_transform()
    height = ax.get_window_extent().height / ax.figure.dpi * 72   # axis height in points

    def put(x, y, p, plain=False):
        s = p_to_stars(p)
        text = f"{'p ' if plain else ''}{format_p(p)}" if show_p else s
        is_star = not show_p and s != "n.s."
        ax.text(x, y - (3 / height if is_star else 0), text, transform=trans, ha="center",
                va="bottom", fontsize=11 if is_star else 7.5,
                color=INK if p < 0.05 else MUTED, clip_on=False)

    if len(rows) <= 3:
        step = 16 / height
        rows = sorted(rows, key=lambda r: abs(sample_order.index(r[0]) - sample_order.index(r[1])))
        for i, (a, b, p) in enumerate(rows):
            xa, xb = sorted((sample_order.index(a), sample_order.index(b)))
            y = 1 + 8 / height + i * step
            tick = 3 / height
            ax.plot([xa, xa, xb, xb], [y - tick, y, y, y - tick], transform=trans,
                    color=INK, linewidth=0.8, clip_on=False)
            put((xa + xb) / 2, y + 1 / height, p, plain=True)
        return (8 + 16 * len(rows)) / height

    controls = {r[0] for r in rows}
    if len(controls) != 1:
        raise ValueError("More than 3 comparisons must share one control (Group_1).")
    control = controls.pop()
    y = 1 + 7 / height
    ax.text(sample_order.index(control), y, "ref.", transform=trans, ha="center", va="bottom",
            fontsize=7.5, style="italic", color=MUTED)
    for _, b, p in rows:
        put(sample_order.index(b), y, p)
    return 18 / height


def _write_overall(ax, overall, offset):
    """Name and p-value of the overall test (means of replicates) above the axis."""
    if overall is None:
        return
    row = overall[overall["Level"] == "Means of replicates"].iloc[0]
    if pd.isna(row["p-value"]):
        return
    text = format_p(row["p-value"])
    ax.annotate(f"{row['Test']}, p {'' if text.startswith('<') else '= '}{text}", (0.5, 1),
                xytext=(0, offset), xycoords="axes fraction", textcoords="offset points",
                ha="center", va="bottom", fontsize=7.5,
                color=INK if row["p-value"] < 0.05 else MUTED)


def _format_x(ax, sample_order, sample_labels, counts=None, rotation=None):
    labels = [(sample_labels or {}).get(s, s) for s in sample_order]
    if counts is not None:
        labels = [f"{label}\n{counts[s]}" for label, s in zip(labels, sample_order)]
    ax.set_xticks(range(len(sample_order)), labels)
    if rotation:
        plt.setp(ax.get_xticklabels(), rotation=rotation, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(sample_order) - 0.4)
    ax.tick_params(axis="x", length=0, pad=4)


def _annotation_points(ax, fraction):
    """Height used by `_annotate`, converted from axis fractions to points."""
    return fraction * ax.get_window_extent().height / ax.figure.dpi * 72


def _scale_note(n_beyond):
    if not n_beyond:
        return ""
    return f"Open triangles: {n_beyond} value{'s' if n_beyond > 1 else ''} beyond the axis"


# =====================================================
# ONE EXPERIMENT
# =====================================================

def boxplot_with_statistics(data,
                            var,
                            sample_order,
                            sample_labels=None,
                            sample_colors=None,
                            sample_markers=None,
                            figsize=None,
                            stats=None,
                            p_col="p_adj",
                            show_p=False,
                            y_axis="",
                            ylim=None,
                            percentile=99,
                            save_dir=None,
                            save_name="",
                            ext=("pdf", "png")):
    """Every fiber of one experiment with a box (quartiles) and the median.

    stats      : table returned by `u_test`; the stars come from its `p_col`
                 column, so they always agree with the exported statistics
    show_p     : write p-values instead of stars
    ylim       : (low, high) of the y axis; None = automatic zoom
    percentile : upper end of the automatic zoom; the few values above it are
                 drawn as open triangles on the edge and counted below the plot
    figsize    : inches, at the final printed size
    """
    sample_order = list(sample_order)
    plot_data = _check(data, var, sample_order)
    sample_colors, sample_markers = sample_colors or {}, sample_markers or {}
    figsize = figsize or (0.9 + 0.55 * len(sample_order), 3.0)
    rng = np.random.default_rng(4)

    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=figsize)
        ylim, n_beyond = _set_scale(ax, plot_data[var].to_numpy(), ylim, percentile)
        counts = {}
        for x, sample in enumerate(sample_order):
            values = plot_data.loc[plot_data["Sample_name"] == sample, var].to_numpy()
            counts[sample] = len(values)
            _draw_points(ax, x + _swarm_offsets(values, 0.34, rng), values, ylim,
                         sample_colors.get(sample, "#888888"), sample_markers.get(sample, "o"),
                         size=9, alpha=0.55)
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            ax.add_patch(plt.Rectangle((x - 0.24, q1), 0.48, q3 - q1, facecolor="none",
                                       edgecolor=INK, linewidth=0.8, zorder=3))
            ax.plot([x - 0.24, x + 0.24], [median, median], color=INK, linewidth=2,
                    solid_capstyle="butt", zorder=3)

        _format_x(ax, sample_order, sample_labels, counts)
        ax.set_ylabel(y_axis or var)
        fig.tight_layout()
        _annotate(ax, stats, sample_order, sample_labels, p_col, show_p)
        ax.text(0, -0.17 * 3.0 / figsize[1], "  ".join(filter(None, ["n = fibers", _scale_note(n_beyond)])),
                transform=ax.transAxes, fontsize=6.5, color=MUTED, va="top")
        if save_dir is not None:
            save_figure(fig, save_dir, save_name or var, ext)
    return fig, ax


# =====================================================
# SEVERAL EXPERIMENTS
# =====================================================

def _replicate_styles(data):
    replicates = list(data["Replicate"].unique())
    if len(replicates) > len(REPLICATE_COLORS):
        raise ValueError(f"superplot supports up to {len(REPLICATE_COLORS)} replicates")
    return {r: (REPLICATE_COLORS[i], REPLICATE_MARKERS[i]) for i, r in enumerate(replicates)}


def _draw_superplot(ax, data, var, sample_order, sample_labels, styles, stat, error,
                    ylim, percentile, connect, y_axis):
    rng = np.random.default_rng(4)
    ylim, n_beyond = _set_scale(ax, data[var].to_numpy(), ylim, percentile)
    centres = (data.groupby(["Sample_name", "Replicate"])[var].agg(stat)
                   .unstack("Replicate").reindex(index=sample_order, columns=list(styles)))
    # Replicates of a sample stand side by side, always in the same order, and the
    # summary (mean and error bar) to the right of them
    shift = dict(zip(styles, np.linspace(-0.32, 0.12, len(styles)) if len(styles) > 1 else [-0.1]))

    for replicate, (color, marker) in styles.items():
        xs = np.arange(len(sample_order)) + shift[replicate]
        for x, sample in zip(xs, sample_order):
            values = data.loc[(data["Sample_name"] == sample) &
                              (data["Replicate"] == replicate), var].to_numpy()
            if len(values):
                _draw_points(ax, x + _swarm_offsets(values, 0.3 / len(styles), rng), values,
                             ylim, color, "o", size=6, alpha=0.4)
        if connect:
            ax.plot(xs, centres[replicate], color=color, linewidth=1, alpha=0.8, zorder=4)
        ax.scatter(xs, centres[replicate], s=38, marker=marker, color=color,
                   edgecolors="black", linewidths=0.9, zorder=6)

    for x, sample in enumerate(sample_order):
        values = centres.loc[sample].dropna().to_numpy()
        mean = values.mean()
        x = x + 0.33
        ax.plot([x - 0.1, x + 0.1], [mean, mean], color=INK, linewidth=2,
                solid_capstyle="butt", zorder=5)
        if len(values) > 1:
            err = values.std(ddof=1) / (np.sqrt(len(values)) if error == "sem" else 1)
            ax.errorbar(x, mean, yerr=err, color=INK, linewidth=1, capsize=2, zorder=5)

    _format_x(ax, sample_order, sample_labels)
    ax.set_ylabel(y_axis or var)
    return n_beyond


def _replicate_legend(target, styles, **kwargs):
    handles = [Line2D([], [], marker=m, linestyle="", markersize=5.5, markerfacecolor=c,
                      markeredgecolor="black", markeredgewidth=0.8, label=r)
               for r, (c, m) in styles.items()]
    return target.legend(handles=handles, frameon=False, handletextpad=0.2, **kwargs)


def superplot(data, var, sample_order, sample_labels=None, stats=None, overall=None, stat="mean",
              error="sd", p_col="p_adj", show_p=False, connect=None, y_axis="", ylim=None,
              percentile=99, figsize=None, save_dir=None, save_name="", ext=("pdf", "png")):
    """SuperPlot: small dots = fibers, large symbols = replicate means.

    Colour and marker = experiment. Black bar = mean of the replicate means, error
    bar = SD (error="sd") or SEM (error="sem") between experiments.

    stats   : table returned by `replicate_test`
    overall : table returned by `friedman_test` or `kruskal_test`; its p-value for
              the means of replicates is written above the plot
    stat    : "mean" or "median"; use the same value as in `replicate_test`
    connect : join the replicate means of an experiment (default: up to 4 samples)
    ylim, percentile, show_p, figsize : see `boxplot_with_statistics`
    """
    sample_order = list(sample_order)
    data = _check(data, var, sample_order, extra=("Replicate",))
    styles = _replicate_styles(data)
    connect = len(sample_order) <= 4 if connect is None else connect
    figsize = figsize or (1.3 + 0.62 * len(sample_order), 3.2)
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=figsize)
        n_beyond = _draw_superplot(ax, data, var, sample_order, sample_labels, styles, stat,
                                   error, ylim, percentile, connect, y_axis)
        fig.tight_layout()
        used = _annotate(ax, stats, sample_order, sample_labels, p_col, show_p)
        _write_overall(ax, overall, _annotation_points(ax, used) + 8)
        _replicate_legend(ax, styles, loc="upper left", bbox_to_anchor=(1, 1), title="Experiment")
        if n_beyond:
            ax.text(0, -0.12, _scale_note(n_beyond), transform=ax.transAxes, fontsize=6.5,
                    color=MUTED, va="top")
        if save_dir is not None:
            save_figure(fig, save_dir, save_name or f"superplot_{var}", ext)
    return fig, ax


def _draw_effects(ax, data, var, table, control, sample_order, sample_labels, styles, stat, xlim):
    """Horizontal fold-change plot: one row per sample, the control is the line at 1."""
    rows = [s for s in sample_order if s != control]
    centres = data.groupby(["Sample_name", "Replicate"])[var].agg(stat).unstack("Replicate")
    ratios = centres.div(centres.loc[control])
    table = table.set_index("Group_2")
    ax.axvline(1, color=MUTED, linewidth=0.8, linestyle=(0, (4, 3)), zorder=1)
    offsets = dict(zip(styles, np.linspace(-0.14, 0.14, len(styles)) if len(styles) > 1 else [0]))
    for y, sample in enumerate(rows):
        for replicate, (color, marker) in styles.items():
            ax.scatter(ratios.loc[sample, replicate], y + 0.24 + offsets[replicate] / 2, s=16,
                       marker=marker, color=color, edgecolors="none", alpha=0.9, zorder=2)
        r = table.loc[sample]
        if pd.notna(r["CI_low"]):
            ax.plot([r["CI_low"], r["CI_high"]], [y, y], color=INK, linewidth=1.4, zorder=3)
        ax.scatter(r["Fold"], y, s=30, marker="o", color=INK, zorder=4)
        ax.text(1.02, y, format_p(r["p_adj"]), transform=ax.get_yaxis_transform(), va="center",
                fontsize=7.5, color=INK if r["p_adj"] < 0.05 else MUTED)
    ax.text(1.02, -0.62, "p adj." if len(rows) > 1 else "p", transform=ax.get_yaxis_transform(), va="center",
            fontsize=7.5, color=INK)
    ax.set_xscale("log")
    if xlim is None:
        shown = np.concatenate([ratios.loc[rows].to_numpy().ravel(),
                                table[["CI_low", "CI_high"]].to_numpy(float).ravel(), [1.0]])
        shown = shown[np.isfinite(shown)]
        xlim = (shown.min() / 1.03, shown.max() * 1.03)
    ax.set_xlim(*xlim)
    span = xlim[1] - xlim[0]
    step = next((s for s in (0.1, 0.2, 0.25, 0.5, 1) if span / s <= 6), 2)
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_yticks(range(len(rows)), [(sample_labels or {}).get(s, s) for s in rows])
    pad = max(0.5, (4 - len(rows)) / 2)      # keeps one or two rows together
    ax.set_ylim(len(rows) - 1 + pad, -pad)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"Fold change vs {(sample_labels or {}).get(control, control)}")


def effect_plot(data, var, table, sample_order, sample_labels=None, stat="mean", xlim=None,
                figsize=None, save_dir=None, save_name="", ext=("pdf", "png")):
    """Fold change vs the control: the figure in which differences are easiest to see.

    Coloured symbols = ratio sample / control inside each experiment, black dot and
    line = mean fold change with its confidence interval (from `replicate_test`).
    An interval that does not cross 1 is significant at the chosen alpha.
    The axis is logarithmic, so 0.5x and 2x are equally far from 1.
    """
    sample_order = list(sample_order)
    data = _check(data, var, sample_order, extra=("Replicate",))
    styles = _replicate_styles(data)
    control = table["Group_1"].iloc[0]
    figsize = figsize or (3.4, 0.9 + 0.36 * len(sample_order))
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=figsize)
        _draw_effects(ax, data, var, table, control, sample_order, sample_labels, styles, stat, xlim)
        fig.tight_layout()
        if save_dir is not None:
            save_figure(fig, save_dir, save_name or f"effect_{var}", ext)
    return fig, ax


def superplot_with_effect(data, var, table, sample_order, sample_labels=None, overall=None,
                          stat="mean", error="sd", show_p=False, connect=None, y_axis="", ylim=None, xlim=None,
                          percentile=99, figsize=None, save_dir=None, save_name="",
                          ext=("pdf", "png")):
    """Two-panel figure: A = `superplot`, B = `effect_plot` of the same test.

    overall : table returned by `friedman_test` or `kruskal_test` (optional), its
              p-value is shown above panel A
    """
    sample_order = list(sample_order)
    data = _check(data, var, sample_order, extra=("Replicate",))
    styles = _replicate_styles(data)
    control = table["Group_1"].iloc[0]
    connect = len(sample_order) <= 4 if connect is None else connect
    left = 0.7 + 0.5 * len(sample_order)
    figsize = figsize or (left + 2.6, 3.3)
    with plt.rc_context(STYLE):
        fig, (ax, bx) = plt.subplots(1, 2, figsize=figsize, width_ratios=[left, 1.9])
        n_beyond = _draw_superplot(ax, data, var, sample_order, sample_labels, styles, stat,
                                   error, ylim, percentile, connect, y_axis)
        _draw_effects(bx, data, var, table, control, sample_order, sample_labels, styles, stat, xlim)
        fig.tight_layout(w_pad=2, rect=(0, 0.07, 0.96, 0.93))
        used = _annotate(ax, table, sample_order, sample_labels, "p_adj", show_p)
        _write_overall(ax, overall, _annotation_points(ax, used) + 8)
        for a, letter in ((ax, "A"), (bx, "B")):
            a.annotate(letter, (0, 1), xytext=(-30, 16), xycoords="axes fraction",
                       textcoords="offset points", fontsize=11, fontweight="bold")
        _replicate_legend(fig, styles, loc="lower center", ncols=len(styles),
                          bbox_to_anchor=(0.5, -0.02), columnspacing=1.4)
        if n_beyond:
            ax.annotate(_scale_note(n_beyond), (1, 0), xytext=(0, -24), xycoords="axes fraction",
                        textcoords="offset points", ha="right", fontsize=6.5, color=MUTED)
        if save_dir is not None:
            save_figure(fig, save_dir, save_name or f"superplot_{var}", ext)
    return fig, (ax, bx)
