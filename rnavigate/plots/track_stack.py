"""TrackStack: track stack layout and linear drawing."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import matplotlib as mp
import matplotlib.lines as mp_lines
import matplotlib.markers as mp_markers
import matplotlib.transforms as mp_transforms
from matplotlib.artist import Artist
from matplotlib.axes import Axes

from rnavigate import data
from rnavigate.plots.functions.tracks import (
    plot_annotation_track,
    plot_domain_track,
    plot_profile_track,
    plot_sequence_track,
    track_transform,
)

TRACK_HEIGHT_UNIT_IN = 1 / 16
# The track dictionary schema: each type key and the optional keys it accepts. A gap
# takes only its height, as its value. `PlottingArgumentParser` validates track
# dictionaries against this, and `font` against
# `rnavigate.plots.functions.tracks.FONT_PROPERTIES`.
TRACK_KEYS = {
    "profile": ("height", "label", "shared"),
    "domains": ("height", "label", "shared", "font"),
    "annotations": ("height", "label", "shared"),
    "sequence": ("height", "label", "shared", "font"),
    "gap": (),
}
TRACK_TYPES = tuple(TRACK_KEYS)
DEFAULT_HEIGHTS = {"sequence": 2, "annotations": 2, "domains": 3, "profile": 3}


@dataclass(frozen=True)
class Band:
    """One track of a stack, placed in track height units.

    Attributes
    ----------
    type : str
        The track type: "profile", "domains", "annotations", "sequence", or "gap".
    value : object
        The track's data: a list of domain spans, a list of annotations, a sequence,
        a profile, or None for a gap.
    offset : float
        The band's edge nearest the nucleotide axis, in track height units from it.
    height : float
        The band's height in track height units.
    label : str or None
        The track label, or None if the track has no label.
    font : dict or None
        Font properties for the track's text (domain names, sequence letters).
    """

    type: str
    value: Any
    offset: float
    height: float
    label: str | None
    font: dict | None


def _track_type(track: dict) -> str:
    """Return the type key of a resolved track dictionary."""
    for key in TRACK_TYPES:
        if key in track:
            return key
    raise ValueError(
        f"Track dictionary {track!r} has no type key. "
        f"Expected one of: {', '.join(TRACK_TYPES)}."
    )


def _as_list(value) -> list:
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def _default_label(track_type: str, value) -> str | None:
    if track_type == "gap":
        return None
    if track_type == "annotations":
        return ", ".join(annotation.name for annotation in value)
    if track_type == "profile":
        title = value.cmap.title
        return title if title else value.metric
    return track_type


class TrackStack:
    """The tracks drawn along one nucleotide axis, and where each band goes.

    Track dictionaries are stacked in list order, farthest from the nucleotide axis
    first. The shorthand tracks follow, nearest the axis: one track per annotation,
    then one domain track, then the sequence track. Tracks touch; gap tracks add empty
    space.

    Parameters
    ----------
    tracks : list of dict
        Resolved track dictionaries. Each has one type key ("profile", "domains",
        "annotations", "sequence", or "gap") whose value is resolved data, and may
        set "height" (track height units), "label", "font", and "shared". A gap's
        value is its height.
    seqbar : rnavigate.data.Sequence, str, or False, defaults to False
        The plotting sequence, drawn as a sequence track, or False for none.
    domains : list of rnavigate.data.Spans, optional
        Domains drawn as one domain track. None for no domain track.
    annotations : list of rnavigate.data.Annotation, optional
        Annotations drawn as one annotation track each.

    Attributes
    ----------
    bands : list of Band
        Every track, farthest from the nucleotide axis first.
    total_units : float
        The stack's height in track height units.
    """

    def __init__(
        self,
        tracks: list[dict] | None,
        seqbar: data.Sequence | str | bool = False,
        domains: list[data.Annotation] | None = None,
        annotations: list[data.Annotation] | None = None,
    ) -> None:
        """Fill default heights and labels, and place every band."""
        tracks = list(tracks or [])
        for annotation in annotations or []:
            tracks.append({"annotations": annotation})
        if domains is not None:
            tracks.append({"domains": domains})
        if seqbar is not False and seqbar is not None:
            tracks.append({"sequence": seqbar})

        placed = []
        offset = 0
        for track in reversed(tracks):
            track_type = _track_type(track)
            value = track[track_type]
            if track_type == "gap":
                height, value = value, None
            else:
                height = track.get("height", DEFAULT_HEIGHTS[track_type])
            if track_type in ("annotations", "domains"):
                value = _as_list(value)
            if "label" in track:
                label = track["label"] or None
            else:
                label = _default_label(track_type, value)
            placed.append(
                Band(track_type, value, offset, height, label, track.get("font"))
            )
            offset += height
        self.bands = placed[::-1]
        self.total_units = offset

    def draw_linear(
        self,
        ax: Axes,
        anchor: str,
        track_labels: bool = True,
        region: tuple[int, int] | str = "all",
    ) -> list[Artist]:
        """Draw the stack along the x-axis, 1/16 in per track height unit.

        Bands are drawn on live transforms, so they keep their size in inches when
        the axes limits or the figure size change.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes to draw the stack on.
        anchor : "baseline" or "below_axes"
            Where the stack goes. "baseline" draws up from y = 0 (arc plots), with
            the nucleotide axis below the stack. "below_axes" draws down from the
            axes' bottom edge (profile plots), with the nucleotide axis below the
            stack, `total_units` under that edge.
        track_labels : bool, defaults to True
            Whether to draw track labels: a tick and right-aligned text at the axes'
            left edge, centered on each labelled track, in the y-tick font size.
        region : tuple of 2 int, defaults to "all"
            Start and end positions of the region to draw.

        Returns
        -------
        list of matplotlib.artist.Artist
            The label texts and tick marks drawn.

        Raises
        ------
        ValueError
            If `anchor` is not "baseline" or "below_axes".
        """
        if anchor == "baseline":
            transform = track_transform(ax, 0, coords="data", unit="inch")
            base = 0
        elif anchor == "below_axes":
            transform = track_transform(ax, 0, coords="axes", unit="inch")
            base = -self.total_units * TRACK_HEIGHT_UNIT_IN
        else:
            raise ValueError(
                f'anchor must be "baseline" or "below_axes", got {anchor!r}'
            )
        label_artists = []
        for band in self.bands:
            offset = base + band.offset * TRACK_HEIGHT_UNIT_IN
            height = band.height * TRACK_HEIGHT_UNIT_IN
            if band.type == "sequence":
                plot_sequence_track(
                    ax, band.value, transform, offset, height, region, band.font
                )
            elif band.type == "domains":
                for spans in band.value:
                    plot_domain_track(
                        ax, spans, transform, offset, height, region, band.font
                    )
            elif band.type == "annotations":
                for annotation in band.value:
                    plot_annotation_track(
                        ax, annotation, transform, offset, height, region
                    )
            elif band.type == "profile":
                plot_profile_track(ax, band.value, transform, offset, height, region)
            if track_labels and band.label is not None:
                label_artists.extend(
                    _draw_label(ax, band.label, transform, offset + height / 2)
                )
        return label_artists


def _draw_label(
    ax: Axes, label: str, transform: mp_transforms.Transform, y: float
) -> list[Artist]:
    """Draw a y-tick-style label at the axes' left edge, at y in `transform` units."""
    rcparams = mp.rcParams
    edge_transform = mp_transforms.blended_transform_factory(ax.transAxes, transform)
    tick = mp_lines.Line2D(
        [0],
        [y],
        marker=mp_markers.TICKLEFT,
        markersize=rcparams["ytick.major.size"],
        markeredgewidth=rcparams["ytick.major.width"],
        color=rcparams["ytick.color"],
        linestyle="none",
        transform=edge_transform,
        clip_on=False,
    )
    ax.add_line(tick)
    shift_in = (rcparams["ytick.major.size"] + rcparams["ytick.major.pad"]) / 72
    color = rcparams["ytick.labelcolor"]
    text = ax.text(
        0,
        y,
        label,
        horizontalalignment="right",
        verticalalignment="center",
        fontsize=rcparams["ytick.labelsize"],
        color=rcparams["ytick.color"] if color == "inherit" else color,
        clip_on=False,
        transform=edge_transform
        + mp_transforms.ScaledTranslation(-shift_in, 0, ax.figure.dpi_scale_trans),
    )
    return [tick, text]
