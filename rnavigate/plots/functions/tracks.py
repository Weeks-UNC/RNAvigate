from __future__ import annotations

import matplotlib as mp
import matplotlib.colors as mp_colors
import matplotlib.patches as mp_patches
import matplotlib.transforms as mp_transforms
import numpy as np
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh

from rnavigate import data, styles

FONT_PROPERTIES = ("family", "size", "weight", "style", "variant", "stretch")


def _check_font(font: dict | None) -> dict:
    """Return `font` as a dictionary, raising if it has an unknown property."""
    if font is None:
        return {}
    if not isinstance(font, dict):
        raise ValueError(
            f"font must be a dictionary of font properties, got {font!r}. "
            f"Allowed properties: {', '.join(FONT_PROPERTIES)}."
        )
    for key in font:
        if key not in FONT_PROPERTIES:
            raise ValueError(
                f"Unknown font property {key!r}. "
                f"Allowed properties: {', '.join(FONT_PROPERTIES)}."
            )
    return font


def _clip_span(start, end, mn, mx):
    """Clip a span of nucleotides to the region, or None if outside.

    Returns the span's edges: nucleotide i covers i - 0.5 to i + 0.5, so a span from
    1 to 12 returns (0.5, 12.5).
    """
    start, end = min(start, end), max(start, end)
    if end < mn or start > mx:
        return None
    return max(start, mn) - 0.5, min(end, mx) + 0.5


class _TrackYTransform(mp_transforms.Affine2DBase):
    """Maps y to an origin (a data value or axes fraction) plus y inches or data units.

    The matrix is computed when it is used, so it follows changes to the axes limits,
    the axes position, and the figure size.
    """

    def __init__(self, ax, y, coords, unit):
        super().__init__()
        self._ax = ax
        self._y = y
        self._coords = coords
        self._unit = unit
        self._mtx = None
        self.set_children(ax.transData, ax.transAxes, ax.figure.dpi_scale_trans)

    def get_matrix(self):
        if self._invalid or self._mtx is None:
            if self._coords == "data":
                origin_transform = self._ax.transData
            else:
                origin_transform = self._ax.transAxes
            origin = origin_transform.transform((0, self._y))[1]
            if self._unit == "inch":
                scale_transform = self._ax.figure.dpi_scale_trans
            else:
                scale_transform = self._ax.transData
            (_, y0), (_, y1) = scale_transform.transform([(0, 0), (0, 1)])
            self._mtx = np.array([[1.0, 0.0, 0.0], [0.0, y1 - y0, origin], [0, 0, 1]])
            self._inverted = None
            self._invalid = 0
        return self._mtx


def track_transform(
    ax: Axes, y: float, coords: str = "data", unit: str = "data"
) -> mp_transforms.Transform:
    """Get a transform for drawing track bands along the x-axis of a plot.

    The transform maps (nucleotide, y) to display coordinates. Nucleotides are in data
    units. y is measured from an origin, `y`, in `unit`.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to draw the tracks on.
    y : float
        The origin of the y-axis: a data value if `coords` is "data", or a fraction of
        the axes height if `coords` is "axes".
    coords : "data" or "axes", defaults to "data"
        The coordinate system of `y`.
    unit : "inch" or "data", defaults to "data"
        The unit of y-values drawn with the transform: inches, or data units of `ax`.

    Returns
    -------
    matplotlib.transforms.Transform
        The transform. It follows later changes to the axes limits and figure size.

    Raises
    ------
    ValueError
        If `coords` or `unit` is not one of the options above.
    """
    if coords not in ("data", "axes"):
        raise ValueError(f'coords must be "data" or "axes", got {coords!r}')
    if unit not in ("inch", "data"):
        raise ValueError(f'unit must be "inch" or "data", got {unit!r}')
    if coords == "data" and unit == "data":
        return mp_transforms.Affine2D().translate(0, y) + ax.transData
    return mp_transforms.blended_transform_factory(
        ax.transData, _TrackYTransform(ax, y, coords, unit)
    )


# 1-dimensional x-axis tracks
def plot_sequence_track(
    ax: Axes,
    sequence: str | data.Sequence,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    region: tuple[int, int] | str = "all",
    font: dict | None = None,
) -> None:
    """Plot a sequence track into a band along the x-axis of a plot.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the sequence track on.
    sequence : str or rnavigate.data.Sequence
        The sequence to plot. A "." is a blank position (e.g. unaligned in a
        projected sequence) and draws nothing.
    transform : matplotlib.transforms.Transform
        Maps (nucleotide, y) to display coordinates. See `track_transform`.
    offset : float
        The bottom edge of the band, in the y units of `transform`.
    height : float
        The height of the band, in the y units of `transform`. Letters are centered
        vertically in the band.
    region : list of 2 int, defaults to "all"
        Start and end positions of the region to plot. If "all", plot the entire
        sequence.
    font : dict, optional
        Matplotlib font properties for the letters: "family", "size", "weight",
        "style", "variant", or "stretch". Defaults are 4 pt bold monospace. Has no
        effect when the sequence bar style is "bars".

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If `font` has a property not listed above.
    """
    font = _check_font(font)
    style = styles.settings["sequence_bar"]
    ymin, ymax = ax.get_ylim()

    sequence = data.Sequence(sequence)
    mn, mx = sequence.get_region(region)
    sequence = sequence.sequence[mn - 1 : mx]

    if style == "alphabet":
        font_prop = mp.font_manager.FontProperties(
            **{"family": "monospace", "style": "normal", "weight": "bold", "size": "4"}
            | font
        )
        for i, nt in enumerate(sequence):
            if nt == ".":
                continue
            ax.text(
                i + mn,
                offset + height / 2,
                nt,
                fontproperties=font_prop,
                color=styles.get_nt_color(nt),
                horizontalalignment="center",
                verticalalignment="center",
                transform=transform,
            )
    if style == "bars":
        sequence = list(sequence)
        colors = [styles.get_nt_color(nt) for nt in sequence]
        is_uppercase = np.char.isupper(sequence)
        heights = np.full(len(sequence), height / 2)
        heights *= is_uppercase + 1
        heights *= np.char.not_equal(sequence, "-")
        heights *= np.char.not_equal(sequence, ".")
        x = np.arange(mn, mx + 1)
        ax.bar(
            x,
            heights,
            bottom=offset,
            width=1,
            color=colors,
            ec="none",
            clip_on=False,
            transform=transform,
        )
    ax.set_ylim(ymin, ymax)


def plot_profile_track(
    ax: Axes,
    profile: data.Profile,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    region: tuple[int, int] | str = "all",
) -> QuadMesh:
    """Plot a profile track into a band along the x-axis of a plot.

    Each nucleotide is one cell, 1 nt wide, filling the band, in the color its bar
    would have: the profile's own colormap and normalization, from
    ``profile.get_plotting_dataframe()["Colors"]``. Cells are transparent exactly
    where "Values" is NaN: missing data, positions outside the profile's alignment,
    and positions masked by ``profile.filter()``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the profile track on.
    profile : rnavigate.data.Profile
        The profile to plot.
    transform : matplotlib.transforms.Transform
        Maps (nucleotide, y) to display coordinates. See `track_transform`.
    offset : float
        The bottom edge of the band, in the y units of `transform`.
    height : float
        The height of the band, in the y units of `transform`.
    region : tuple of 2 int, defaults to "all"
        Start and end positions of the region to plot. If "all", plot the entire
        sequence.

    Returns
    -------
    matplotlib.collections.QuadMesh
        The cells, drawn as one mesh.
    """
    mn, mx = profile.get_region(region)
    plotting_data = profile.get_plotting_dataframe().iloc[mn - 1 : mx]
    colors = mp_colors.to_rgba_array(plotting_data["Colors"].to_numpy())
    colors[plotting_data["Values"].isna().to_numpy(), 3] = 0
    edges = np.arange(mn, mx + 2) - 0.5
    mesh = ax.pcolormesh(
        edges,
        [offset, offset + height],
        np.zeros((1, mx - mn + 1)),
        shading="flat",
        edgecolors="face",
        linewidth=0,
        clip_on=False,
        transform=transform,
    )
    # without an array, the mesh uses the face colors rather than a colormap
    mesh.set_array(None)
    mesh.set_facecolor(colors)
    return mesh


def plot_annotation_track(
    ax: Axes,
    annotation: data.Annotation,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    region: tuple[int, int] | str = "all",
) -> None:
    """Plot an annotation track into a band along the x-axis of a plot.

    Sites, spans, and groups are drawn as thick lines through the middle of the band.
    Primers are drawn as arrows.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the annotation track on.
    annotation : rnavigate.data.Annotation
        The annotation to plot.
    transform : matplotlib.transforms.Transform
        Maps (nucleotide, y) to display coordinates. See `track_transform`.
    offset : float
        The bottom edge of the band, in the y units of `transform`.
    height : float
        The height of the band, in the y units of `transform`.
    region : list of 2 int, defaults to "all"
        Start and end positions of the region to plot. If "all", plot the entire
        sequence.

    Returns
    -------
    None
    """
    mn, mx = annotation.get_region(region)
    color = annotation.color
    yvalue = offset + height / 2

    def plot_span(start, end, alpha=1):
        span = _clip_span(start, end, mn, mx)
        if span is None:
            return
        ax.plot(
            span,
            [yvalue] * 2,
            color=color,
            alpha=alpha,
            lw=5,
            solid_capstyle="butt",
            clip_on=False,
            transform=transform,
        )

    a_type = annotation.annotation_type
    if a_type == "spans":
        for start, end in annotation:
            plot_span(start, end)
    elif a_type == "sites":
        for site in annotation.data["site"]:
            plot_span(site, site)
    elif a_type == "group":
        sites = annotation.data["site"]
        plot_span(min(sites), max(sites), alpha=0.5)
        for site in sites:
            plot_span(site, site)
    elif a_type == "primers":
        for start, end in annotation:
            if start > end:
                start, end = start + 0.5, end - 0.5
            else:
                start, end = start - 0.5, end + 0.5
            ax.arrow(
                x=start,
                y=yvalue,
                dx=end - start + 1,
                dy=0,
                color=color,
                shape="right",
                clip_on=False,
                head_width=height * 0.8,
                head_length=3,
                length_includes_head=True,
                transform=transform,
            )


def plot_annotation_bars(
    ax: Axes, annotation: data.Annotation, region: tuple[int, int] | str = "all"
) -> None:
    """Plot an annotation as vertical bars spanning the height of a plot.

    Spans and primers are drawn as shaded regions, sites as dotted lines, and groups
    as a shaded region with a dotted line at each site. This is not a track: it draws
    over the plot's data area.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the annotation on.
    annotation : rnavigate.data.Annotation
        The annotation to plot.
    region : list of 2 int, defaults to "all"
        Start and end positions of the region to plot. If "all", plot the entire
        sequence.

    Returns
    -------
    None
    """
    mn, mx = annotation.get_region(region)
    color = annotation.color

    def plot_span(start, end):
        span = _clip_span(start, end, mn, mx)
        if span is not None:
            ax.axvspan(*span, fc=color, ec="none", alpha=0.1)

    def plot_site(site):
        if mn <= site <= mx:
            ax.axvline(site, color=color, ls=":")

    a_type = annotation.annotation_type
    if a_type in ("spans", "primers"):
        for start, end in annotation:
            plot_span(start, end)
    elif a_type == "sites":
        for site in annotation.data["site"]:
            plot_site(site)
    elif a_type == "group":
        sites = annotation.data["site"]
        plot_span(min(sites), max(sites))
        for site in sites:
            plot_site(site)


def plot_domain_track(
    ax: Axes,
    spans: data.Annotation,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    region: tuple[int, int] | str = "all",
    font: dict | None = None,
) -> None:
    """Plot a domain track into a band along the x-axis of a plot.

    Each domain is a box filling the band, labelled with its name.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot the domain track on.
    spans : rnavigate.data.Annotation
        The domain spans to plot.
    transform : matplotlib.transforms.Transform
        Maps (nucleotide, y) to display coordinates. See `track_transform`.
    offset : float
        The bottom edge of the band, in the y units of `transform`.
    height : float
        The height of the band, in the y units of `transform`.
    region : list of 2 int, defaults to "all"
        Start and end positions of the region to plot. If "all", plot the entire
        sequence.
    font : dict, optional
        Matplotlib font properties for the domain names: "family", "size", "weight",
        "style", "variant", or "stretch". The default size is 9 pt.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If `font` has a property not listed above.
    """
    font = _check_font(font)
    mn, mx = spans.get_region(region)
    name = spans.name
    color = spans.color
    for start, end in spans:
        if start > mx or end < mn:
            continue
        start = max([mn, start])
        end = min([mx, end])
        rect = mp_patches.Rectangle(
            xy=(start - 0.5, offset),
            width=end - start + 1,
            height=height,
            linewidth=1,
            edgecolor="black",
            facecolor=color,
            clip_on=False,
            transform=transform,
        )
        ax.add_patch(rect)
        ax.text(
            x=(end - start) / 2 + start,
            y=offset + height / 2,
            s=name,
            zorder=25,
            horizontalalignment="center",
            verticalalignment="center",
            fontdict={"size": 9} | font,
            clip_on=False,
            transform=transform,
        )
