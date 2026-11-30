from __future__ import annotations

import matplotlib as mp
import matplotlib.colors as mp_colors
import matplotlib.patches as mp_patches
import matplotlib.transforms as mp_transforms
import numpy as np
from matplotlib.axes import Axes
from matplotlib.collections import PatchCollection, PolyCollection
from matplotlib.patches import Path, PathPatch

from rnavigate import styles
from rnavigate.plots.functions.tracks import _check_font


def plot_interactions_circle(ax, seq_circle, interactions):
    """Plot interactions on a circle plot.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes to plot on.
    seq_circle : rnavigate.data.SequenceCircle
        The sequence circle object containing nucleotide positions.
    interactions : rnavigate.data.Interactions
        The interactions to be plotted as arcs between nucleotides.
    """
    radius = seq_circle.radius
    theta = seq_circle.data["Theta"]
    ij_colors = interactions.get_ij_colors()
    patches = []
    for i, j, color in zip(*ij_colors):
        if j < i:
            i, j = j, i
        theta_i = theta[i - 1]
        theta_j = theta[j - 1]
        # scaling the center point towards zero depending on angle(i,j)
        theta_center = (theta_i + theta_j) / 2
        theta_diff = theta_j - theta_i
        if theta_diff > np.pi:
            theta_diff = 2 * np.pi - theta_diff
            theta_center -= np.pi
        r_center = radius * (1 - (theta_diff / 2 / np.pi)) ** 4
        verts = [[theta_i, radius], [theta_center, r_center], [theta_j, radius]]
        codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
        patches.append(PathPatch(Path(verts, codes), fc="none", ec=color))
    ax.add_collection(PatchCollection(patches, match_original=True))


class _CircleTrackTransform(mp_transforms.Affine2DBase):
    """Maps (theta, inches out from the ring) to (theta, r) in data units.

    The matrix is computed when it is used, so it follows changes to `rmax`, the
    axes position, and the figure size.
    """

    def __init__(self, ax: Axes, ring_radius: float) -> None:
        super().__init__()
        self._ax = ax
        self._ring_radius = ring_radius
        self._mtx = None
        self.set_children(ax.transData, ax.figure.dpi_scale_trans)

    def get_matrix(self):
        if self._invalid or self._mtx is None:
            # display distance of one radial data unit, at theta = 0
            origin, one = self._ax.transData.transform([(0, 0), (0, 1)])
            pixels_per_data = np.hypot(*(one - origin))
            data_per_inch = self._ax.figure.dpi / pixels_per_data
            self._mtx = np.array(
                [[1.0, 0.0, 0.0], [0.0, data_per_inch, self._ring_radius], [0, 0, 1]]
            )
            self._inverted = None
            self._invalid = 0
        return self._mtx


def circle_track_transform(ax: Axes, ring_radius: float) -> mp_transforms.Transform:
    """Get a transform for drawing circular track bands outside a circle plot's ring.

    The transform maps (theta, inches out from the ring) to display coordinates:
    the radius in data units is ``ring_radius + inches * (data units per inch)``,
    read when the artist is drawn, so bands keep their radial size in inches when
    `rmax` or the figure size change. Paths are drawn through the polar projection,
    so bars and meshes follow the circle.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The polar axes to draw the tracks on.
    ring_radius : float
        The radius of the nucleotide ring, in data units.

    Returns
    -------
    matplotlib.transforms.Transform
        The transform.
    """
    return _CircleTrackTransform(ax, ring_radius) + ax.transData


def _theta_edges(seq_circle, start: int, end: int) -> np.ndarray:
    """Angles along a span of nucleotides, from the first one's edge to the last's.

    Nucleotide i covers half the angle between neighbours on each side of its
    theta. The span is sampled at least every degree, so lines follow the circle.
    """
    theta = seq_circle.data["Theta"].to_numpy()
    half_step = (theta[1] - theta[0]) / 2 if len(theta) > 1 else np.pi / 360
    start, end = min(start, end), max(start, end)
    first, last = theta[start - 1] - half_step, theta[end - 1] + half_step
    points = max(2, int(np.ceil(np.degrees(last - first))) + 1)
    return np.linspace(first, last, points)


def plot_annotation_track_circle(
    ax: Axes,
    seq_circle,
    annotation,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
) -> None:
    """Plot an annotation track into a circular band around a circle plot's ring.

    Sites, spans, and groups are drawn as thick lines along the middle of the
    band, as on linear annotation tracks. Primers are drawn as half arrows, the head
    on the inner side for forward primers and the outer side for reverse primers.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The polar axes to plot the annotation track on.
    seq_circle : rnavigate.data.SequenceCircle
        The nucleotide positions around the circle.
    annotation : rnavigate.data.Annotation
        The annotation to plot.
    transform : matplotlib.transforms.Transform
        Maps (theta, r) to display coordinates. See `circle_track_transform`.
    offset : float
        The inner edge of the band, in the r units of `transform`.
    height : float
        The radial thickness of the band, in the r units of `transform`.

    Returns
    -------
    None
    """
    color = annotation.color
    middle = offset + height / 2

    def plot_span(start, end, alpha=1):
        thetas = _theta_edges(seq_circle, start, end)
        ax.plot(
            thetas,
            np.full_like(thetas, middle),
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
        theta = seq_circle.data["Theta"].to_numpy()
        step = theta[1] - theta[0] if len(theta) > 1 else np.pi / 180
        head_width = height * 0.4
        for start, end in annotation:
            thetas = _theta_edges(seq_circle, start, end)
            if start > end:
                thetas = thetas[::-1]
                side = 1
            else:
                side = -1
            tip = thetas[-1]
            base = tip - np.sign(tip - thetas[0]) * min(3 * step, abs(tip - thetas[0]))
            ax.plot(
                thetas,
                np.full_like(thetas, middle),
                color=color,
                lw=1,
                clip_on=False,
                transform=transform,
            )
            ax.add_patch(
                mp_patches.Polygon(
                    [(tip, middle), (base, middle), (base, middle + side * head_width)],
                    closed=True,
                    color=color,
                    clip_on=False,
                    transform=transform,
                )
            )


def _text_rotation(theta: float, flip_bottom: bool) -> float:
    """Rotation in degrees (counterclockwise) of text at `theta` that follows the circle.

    `theta` is clockwise from the top. With `flip_bottom`, text on the bottom half
    is turned 180 degrees so that it reads right side up.
    """
    theta = np.mod(theta, 2 * np.pi)
    rotation = -np.degrees(theta)
    if flip_bottom and np.pi / 2 < theta < 3 * np.pi / 2:
        rotation += 180
    return rotation


def _wedge(thetas: np.ndarray, inner: float, outer: float) -> np.ndarray:
    """Vertices of a band between two radii, with arcs sampled along `thetas`."""
    return np.concatenate(
        [
            np.column_stack([thetas, np.full_like(thetas, inner)]),
            np.column_stack([thetas[::-1], np.full_like(thetas, outer)]),
        ]
    )


def plot_sequence_track_circle(
    ax: Axes,
    seq_circle,
    sequence: str,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    font: dict | None = None,
) -> None:
    """Plot a sequence track into a circular band around a circle plot's ring.

    Letters follow the circle clockwise all the way round, so they are upside down
    on the bottom half; they are never flipped.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The polar axes to plot the sequence track on.
    seq_circle : rnavigate.data.SequenceCircle
        The nucleotide positions around the circle.
    sequence : str
        The sequence to plot, one character per nucleotide of `seq_circle`. A "."
        is a blank position (e.g. unaligned in a projected sequence) and draws
        nothing.
    transform : matplotlib.transforms.Transform
        Maps (theta, r) to display coordinates. See `circle_track_transform`.
    offset : float
        The inner edge of the band, in the r units of `transform`.
    height : float
        The radial thickness of the band, in the r units of `transform`.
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
    theta = seq_circle.data["Theta"].to_numpy()
    sequence = list(sequence)
    if styles.settings["sequence_bar"] == "alphabet":
        font_prop = mp.font_manager.FontProperties(
            **{"family": "monospace", "style": "normal", "weight": "bold", "size": "4"}
            | font
        )
        for angle, nt in zip(theta, sequence):
            if nt == ".":
                continue
            ax.text(
                angle,
                offset + height / 2,
                nt,
                fontproperties=font_prop,
                color=styles.get_nt_color(nt),
                horizontalalignment="center",
                verticalalignment="center",
                rotation=_text_rotation(angle, flip_bottom=False),
                rotation_mode="anchor",
                clip_on=False,
                transform=transform,
            )
    else:
        step = theta[1] - theta[0] if len(theta) > 1 else np.pi / 180
        colors = [styles.get_nt_color(nt) for nt in sequence]
        is_uppercase = np.char.isupper(sequence)
        heights = np.full(len(sequence), height / 2)
        heights *= is_uppercase + 1
        heights *= np.char.not_equal(sequence, "-")
        heights *= np.char.not_equal(sequence, ".")
        polygons = [
            _wedge(
                np.linspace(angle - step / 2, angle + step / 2, 2), offset, offset + h
            )
            for angle, h in zip(theta, heights)
        ]
        ax.add_collection(
            PolyCollection(
                polygons,
                facecolors=colors,
                edgecolors="none",
                clip_on=False,
                transform=transform,
            )
        )


def plot_domain_track_circle(
    ax: Axes,
    seq_circle,
    spans,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
    font: dict | None = None,
) -> None:
    """Plot a domain track into a circular band around a circle plot's ring.

    Each domain is a box filling the band, labelled with its name. Names follow the
    circle, flipped on the bottom half so that they read right side up.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The polar axes to plot the domain track on.
    seq_circle : rnavigate.data.SequenceCircle
        The nucleotide positions around the circle.
    spans : rnavigate.data.Annotation
        The domain spans to plot.
    transform : matplotlib.transforms.Transform
        Maps (theta, r) to display coordinates. See `circle_track_transform`.
    offset : float
        The inner edge of the band, in the r units of `transform`.
    height : float
        The radial thickness of the band, in the r units of `transform`.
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
    for start, end in spans:
        thetas = _theta_edges(seq_circle, start, end)
        ax.add_patch(
            mp_patches.Polygon(
                _wedge(thetas, offset, offset + height),
                closed=True,
                linewidth=1,
                edgecolor="black",
                facecolor=spans.color,
                clip_on=False,
                transform=transform,
            )
        )
        middle = (thetas[0] + thetas[-1]) / 2
        ax.text(
            middle,
            offset + height / 2,
            spans.name,
            zorder=25,
            horizontalalignment="center",
            verticalalignment="center",
            rotation=_text_rotation(middle, flip_bottom=True),
            rotation_mode="anchor",
            fontdict={"size": 9} | font,
            clip_on=False,
            transform=transform,
        )


def plot_profile_track_circle(
    ax: Axes,
    seq_circle,
    profile,
    transform: mp_transforms.Transform,
    offset: float,
    height: float,
) -> PolyCollection:
    """Plot a profile track into a circular band around a circle plot's ring.

    Each nucleotide is one cell, filling the band, in the color its bar would have:
    the profile's own colormap and normalization, from
    ``profile.get_plotting_dataframe()["Colors"]``. Cells are transparent exactly
    where "Values" is NaN: missing data, positions outside the profile's alignment,
    and positions masked by ``profile.filter()``.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The polar axes to plot the profile track on.
    seq_circle : rnavigate.data.SequenceCircle
        The nucleotide positions around the circle.
    profile : rnavigate.data.Profile
        The profile to plot, on the plotting sequence of `seq_circle`.
    transform : matplotlib.transforms.Transform
        Maps (theta, r) to display coordinates. See `circle_track_transform`.
    offset : float
        The inner edge of the band, in the r units of `transform`.
    height : float
        The radial thickness of the band, in the r units of `transform`.

    Returns
    -------
    matplotlib.collections.PolyCollection
        The cells, drawn as one collection.
    """
    plotting_data = profile.get_plotting_dataframe()
    colors = mp_colors.to_rgba_array(plotting_data["Colors"].to_numpy())
    colors[plotting_data["Values"].isna().to_numpy(), 3] = 0
    theta = seq_circle.data["Theta"].to_numpy()
    step = theta[1] - theta[0] if len(theta) > 1 else np.pi / 180
    points = max(2, int(np.ceil(np.degrees(step))) + 1)
    polygons = [
        _wedge(
            np.linspace(angle - step / 2, angle + step / 2, points),
            offset,
            offset + height,
        )
        for angle in theta
    ]
    collection = PolyCollection(
        polygons,
        facecolors=colors,
        edgecolors="face",
        linewidths=0,
        clip_on=False,
        transform=transform,
    )
    ax.add_collection(collection)
    return collection
