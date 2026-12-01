from __future__ import annotations

import matplotlib.collections as mp_collections
import matplotlib.colors as mp_colors
import matplotlib.patches as mp_patches
import matplotlib.transforms as mp_transforms
import numpy as np
from matplotlib.axes import Axes

from rnavigate import data, plots


def get_contrasting_colors(colors):
    """Get contrasting colors for a list of colors.

    Returns a list of "k" (black) or "w" (white) for each color in the input list,
    which ever contrasts better with the input color.

    Parameters
    ----------
    colors : list of str
        List of colors to get contrasting colors for.

    Returns
    -------
    list of str
        List of "k" or "w" for each color in the input list.
    """
    contrasting = ["k"] * len(colors)
    for i, color in enumerate(colors):
        r, g, b = mp_colors.to_rgb(color)
        if (r * 0.299 + g * 0.587 + b * 0.114) < 175 / 256:
            contrasting[i] = "w"
    return np.array(contrasting)


def adjust_spines(ax, spines):
    """Places the given spines on the given axis, removes others.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to adjust the spines of.
    spines : list of str
        The spines to adjust. Valid options are "left", "right", "top", and "bottom".
    """
    for loc, spine in ax.spines.items():
        if loc in spines:
            spine.set_position(("outward", 10))  # outward by 10 points
        else:
            spine.set_color("none")  # don't draw spine
    if "left" in spines:
        ax.yaxis.set_ticks_position("left")
    else:
        ax.yaxis.set_ticks([])
    if "bottom" in spines:
        ax.xaxis.set_ticks_position("bottom")
    else:
        ax.xaxis.set_ticks([])


def clip_spines(ax, spines):
    """Clips the given spines to the range of the ticks.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to clip the spines of.
    spines : list of str
        The spines to clip. Valid options are "left", "right", "top", and "bottom".
    """
    for spine in spines:
        if spine in ["left", "right"]:
            ticks = ax.get_yticks()
        if spine in ["top", "bottom"]:
            ticks = ax.get_xticks()
        ax.spines[spine].set_bounds((min(ticks), max(ticks)))


def get_nt_ticks(sequence, region, gap):
    """Get the ticks and labels for a region of a sequence.

    Dashes are ignored when counting nucleotide positions.

    Parameters
    ----------
    sequence : str or rnavigate.data.Sequence
        The sequence to get ticks and labels for.
    region : tuple of int
        The region of the sequence to get ticks and labels for.
    gap : int
        The gap between major ticks.

    Returns
    -------
    ticks, labels : tuple of list of int
        The ticks and labels for the given region of the sequence.
    """
    sequence = data.Sequence(sequence)
    start, end = sequence.get_region(region)
    labels = []
    ticks = []
    pos = 0
    for i, nt in enumerate(sequence.sequence):
        valid = nt not in "-."
        if valid:
            pos += 1
        if valid & (pos % gap == 0 or pos == start) and start <= pos <= end:
            labels.append(pos)
            ticks.append(i + 1)
    return ticks, labels


def set_nt_ticks(ax, sequence, region, major, minor):
    """Set the ticks and labels for a region of a sequence.

    Dashes are ignored when counting nucleotide positions.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to set the ticks and labels of.
    sequence : str or rnavigate.data.Sequence
        The sequence to set ticks and labels for.
    region : tuple of int
        The region of the sequence to set ticks and labels for.
    major : int
        The gap between major ticks.
    minor : int
        The gap between minor ticks.
    """
    ticks, labels = get_nt_ticks(sequence, region, major)
    ax.set_xticks(ticks=ticks)
    ax.set_xticklabels(labels=labels)
    ax.set_xticks(minor=True, ticks=get_nt_ticks(sequence, region, minor)[0])


def box_xtick_labels(ax):
    """Place a transparent box behind the xtick labels of the provided axis."""
    for label in ax.get_xticklabels():
        label.set_bbox(
            {
                "facecolor": "white",
                "edgecolor": "None",
                "alpha": 0.5,
                "boxstyle": "round,pad=0.1,rounding_size=0.2",
            }
        )


def plot_sequence_alignment(
    ax: Axes,
    alignment: data.SequenceAlignment,
    labels: tuple[str, str] | list[str],
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
) -> None:
    """Plot a sequence alignment into a band along the x-axis of a plot.

    The band holds three equal rows. The first sequence fills the bottom row, with its
    nucleotide numbers below the band. The second sequence fills the top row, with its
    nucleotide numbers above the band on a second axes that follows `transform`.
    Matching positions are shaded grey in the middle row.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the alignment on.
    alignment : rnavigate.data.Alignment
        The alignment to plot.
    labels : tuple of str
        The labels for the two sequences in the alignment.
    transform : matplotlib.transforms.Transform
        Maps (nucleotide, y) to display coordinates. See `track_transform`.
    offset : float
        The bottom edge of the band, in the y units of `transform`.
    height : float
        The height of the band, in the y units of `transform`. Each sequence takes a
        third of it.

    Returns
    -------
    None
    """
    al1 = alignment.alignment1
    al2 = alignment.alignment2
    sequence_height = height / 3
    # ticks outside the current limits would widen them; keep the plotted region
    xlim = ax.get_xlim()
    top = offset + height
    plots.plot_sequence_track(ax, al1, transform, offset, sequence_height)
    plots.plot_sequence_track(
        ax, al2, transform, top - sequence_height, sequence_height
    )

    def to_data(y):
        display_y = transform.transform((0, y))
        return ax.transData.inverted().transform(display_y)[1]

    set_nt_ticks(ax=ax, sequence=al1, region=(1, len(al1)), major=20, minor=5)
    ax.set_xlim(xlim)
    ax.set_xlabel(labels[0], loc="left")
    ax.spines["bottom"].set(position=("data", to_data(offset)), visible=False)
    # an inset over the top row, placed through `transform` so its top edge stays on
    # the band's top edge when the axes limits or the figure size change
    ax2 = ax.inset_axes(
        [0, top - sequence_height, 1, sequence_height],
        transform=mp_transforms.blended_transform_factory(ax.transAxes, transform),
    )
    ax2.set(xlim=xlim, yticks=[])
    ax2.patch.set_visible(False)
    ax2.xaxis.tick_top()
    ax2.xaxis.set_label_position("top")
    set_nt_ticks(ax=ax2, sequence=al2, region=(1, len(al2)), major=20, minor=5)
    ax2.set_xlim(xlim)
    ax2.set_xlabel(labels[1], loc="left")

    for spine in ["top", "bottom", "left", "right"]:
        ax2.spines[spine].set_visible(False)
    for spine in ["top", "bottom", "left", "right"]:
        ax.spines[spine].set_visible(False)

    for idx, (nt1, nt2) in enumerate(zip(al1, al2)):
        if nt1.upper().replace("T", "U") == nt2.upper().replace("T", "U"):
            ax.fill_between(
                x=[idx + 0.5, idx + 1.5],
                y1=offset + sequence_height,
                y2=top - sequence_height,
                color="grey",
                ec="none",
                transform=transform,
            )
    ax.set_xlim(xlim)


def get_arc_height(span: float, max_arc_height: float | None = None) -> float:
    """Get the height of an arc spanning ``span`` nucleotides.

    Parameters
    ----------
    span : float
        Distance between the arc's endpoints, in nucleotides.
    max_arc_height : float or None, optional
        Maximum arc height, ``H``, in nucleotides. If None (default), arcs are
        semicircles and the height is ``span / 2``.

    Returns
    -------
    float
        The arc's height, in nucleotides.

    Notes
    -----
    With ``max_arc_height`` set, the height is ``R = (d/2) / (1 + (d/2) / H)``,
    where ``d = span`` and ``H = max_arc_height``. ``R`` is close to ``d/2`` for short
    spans and ``H`` for long spans.
    """
    half_span = span / 2.0
    if max_arc_height is None:
        return half_span
    return half_span / (1.0 + half_span / max_arc_height)


def _pill_outline(
    left: float, right: float, height: float, n_points: int = 24
) -> np.ndarray:
    """Get vertices of a half-pill outline, ordered from left to right.

    The outline is a quarter circle of radius ``height`` rising from
    ``(left, 0)``, a flat top at ``height``, and a quarter circle falling to
    ``(right, 0)``. It is a semicircle if ``height`` is half the width.
    """
    theta = np.linspace(np.pi, np.pi / 2, n_points + 1)
    rise = np.column_stack(
        [left + height * (1 + np.cos(theta)), height * np.sin(theta)]
    )
    fall = rise[::-1] * [-1, 1] + [left + right, 0]
    return np.concatenate([rise, fall])


def get_arc_shape(
    i: int, j: int, max_arc_height: float | None = None, n_points: int = 24
) -> tuple[np.ndarray, np.ndarray]:
    """Get the outer and inner outlines of the shape for an arc from i to j.

    The shape is the area between two half-pill outlines: a quarter circle
    rising from the baseline, a flat top, and a quarter circle falling back to
    the baseline. The outer outline runs from ``i - 0.5`` to ``j + 0.5`` with
    height ``R(d + 1)``, and the inner outline runs from ``i + 0.5`` to
    ``j - 0.5`` with height ``R(d - 1)``, where ``d = j - i`` and ``R`` is
    ``get_arc_height``.

    Parameters
    ----------
    i : int
        Position of the left endpoint (``i < j``).
    j : int
        Position of the right endpoint.
    max_arc_height : float or None, optional
        Maximum arc height, ``H``, in nucleotides. If None (default), the shape is
        a 1-nt-wide semicircular band.
    n_points : int, optional
        Number of line segments per quarter circle. Default is 24.

    Returns
    -------
    outer : numpy.ndarray
        Outer outline vertices, shape (N, 2), ordered from left to right.
    inner : numpy.ndarray
        Inner outline vertices, shape (N, 2), ordered from left to right.

    Notes
    -----
    The inner outline of (i, j) is identical to the outer outline of
    (i + 1, j - 1), so stacked base pairs tile into a solid band. Because heights
    depend only on span, nested arcs never overlap and crossing arcs always cross.
    """
    span = j - i
    outer = _pill_outline(
        i - 0.5, j + 0.5, get_arc_height(span + 1, max_arc_height), n_points
    )
    inner = _pill_outline(
        i + 0.5, j - 0.5, get_arc_height(span - 1, max_arc_height), n_points
    )
    return outer, inner


def plot_interactions_arcs(
    ax: Axes,
    interactions: data.Interactions,
    panel: str,
    yvalue: float = 0,
    region: tuple[int, int] | str = "all",
    max_arc_height: float | None = None,
) -> None:
    """Plot interactions as arcs.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the interactions on.
    interactions : rnavigate.data.Interactions
        The interactions to plot.
    panel : "top" or "bottom"
        The panel to plot the interactions on.
    yvalue : float, optional
        The y-value at which to plot the interactions.
    region : tuple of int, optional
        The region of the sequence to plot interactions for.
    max_arc_height : float or None, optional
        Maximum arc height in nucleotides. If None (default), arcs are semicircles.
        Otherwise, arcs are flat-top pill shapes, good for long RNAs. Their heights
        approach ``max_arc_height``, see ``get_arc_shape``.
    """
    mn, mx = interactions.get_region(region)
    ij_colors = interactions.get_ij_colors()
    patch_list = []
    for i, j, color in zip(*ij_colors):
        if j < i:  # flip the order
            i, j = j, i
        if not (mn <= i <= mx) and not (mn <= j <= mx):
            continue
        if max_arc_height is not None:
            outer, inner = get_arc_shape(i, j, max_arc_height)
            vertices = np.concatenate([outer, inner[::-1]])
            if panel == "bottom":
                vertices[:, 1] *= -1
            vertices[:, 1] += yvalue
            patch_list.append(mp_patches.Polygon(vertices, fc=color, ec="none"))
            continue
        center = ((i + j) / 2.0, yvalue)
        if panel == "top":
            theta1, theta2 = 0, 180
        elif panel == "bottom":
            theta1, theta2 = 180, 360
        radius = 0.5 + (j - i) / 2.0
        patch_list.append(
            mp_patches.Wedge(
                center, radius, theta1, theta2, color=color, width=1, ec="none"
            )
        )
    ax.add_collection(mp_collections.PatchCollection(patch_list, match_original=True))


def plot_profile_bars(
    ax, profile, scale_factor=1, plot_error=True, bottom=0, region="all"
):
    """Plot per-nucleotide data as colored bars.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the profile on.
    profile : rnavigate.data.Profile
        The profile to plot.
    scale_factor : float, optional
        The factor by which to multiply per-nucleotide values.
    plot_error : bool, optional
        Whether to plot error bars.
    bottom : float, optional
        The y-value at which to plot the bars.
    region : tuple of int, optional
        The region of the sequence to plot bars for.
    """
    mn, mx = profile.get_region(region)
    data = profile.get_plotting_dataframe()
    values = data["Values"]
    colormap = data["Colors"]
    nts = data["Nucleotide"]
    if plot_error and ("Errors" in data.columns):
        yerr = data["Errors"] * scale_factor
        ax.bar(
            nts[mn - 1 : mx],
            values[mn - 1 : mx] * scale_factor,
            align="center",
            bottom=bottom,
            width=1,
            color=colormap[mn - 1 : mx],
            edgecolor=colormap[mn - 1 : mx],
            linewidth=0.0,
            yerr=yerr[mn - 1 : mx],
            ecolor=(0, 0, 1 / 255.0),
            capsize=0,
        )
    else:
        ax.bar(
            nts[mn - 1 : mx],
            values[mn - 1 : mx] * scale_factor,
            align="center",
            width=1,
            color=colormap[mn - 1 : mx],
            bottom=bottom,
            edgecolor=colormap[mn - 1 : mx],
            linewidth=0.0,
        )


def plot_profile_skyline(ax, profile, label, columns, errors):
    """Plot per-nucleotide data as a skyline plot.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the profile on.
    profile : rnavigate.data.Profile
        The profile to plot.
    label : str
        The label to use for the plot legend.
    columns : list of str
        The columns of the profile to plot.
    errors : list of str
        The columns of the profile to use for error bars.
    """
    if columns is None:
        columns = profile.metric
    if isinstance(columns, str) and isinstance(errors, (str, type(None))):
        columns = [columns]
        errors = [errors]
    if errors is None:
        errors = [None] * len(columns)
    if len(errors) != len(columns):
        raise ValueError("columns and errors lists must be the same length")
    for column, error in zip(columns, errors):
        plot_profile = profile.copy()
        plot_profile.metric = {"metric_column": column, "error_column": error}
        plotting_dataframe = plot_profile.get_plotting_dataframe()
        y = plotting_dataframe["Values"]
        nucleotides = plotting_dataframe["Nucleotide"]
        lines = ax.plot(
            nucleotides,
            y,
            drawstyle="steps-mid",
            label=f"{label}: {column.replace('_', ' ')}",
        )
        if error is not None:
            yerr = plotting_dataframe["Errors"]
            ax.fill_between(
                nucleotides,
                y - yerr,
                y + yerr,
                step="mid",
                color=lines[0].get_color(),
                alpha=0.25,
                lw=0,
            )
