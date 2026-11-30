"""TrackStack: track stack layout, linear and circular drawing."""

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
from rnavigate.plots.functions.circle import (
    circle_track_transform,
    plot_annotation_track_circle,
    plot_domain_track_circle,
    plot_profile_track_circle,
    plot_sequence_track_circle,
)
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
GROUP_BY = ("track", "sample")
# On circle plots, the space between the ring's centreline and the nearest track,
# and between the outermost track and the spine, in track height units.
CIRCLE_SPACE_UNITS = 1
# Brackets stop short of their group's outer band edges, so that the brackets of
# adjacent groups do not join into one line.
_BRACKET_INSET_UNITS = 0.25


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


@dataclass(frozen=True)
class Bracket:
    """A track group's bracket and group label, placed in track height units.

    Attributes
    ----------
    label : str or None
        The group label, drawn left of the bracket, or None for no label.
    offset : float
        The bracket's end nearest the nucleotide axis: the near edge of the group's
        last non-gap track, in track height units from the axis.
    height : float
        The bracket's span in track height units, from the far edge of the group's
        first non-gap track to the near edge of its last.
    """

    label: str | None
    offset: float
    height: float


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


def _is_gap(track: dict) -> bool:
    return _track_type(track) == "gap"


def _is_shared(track: dict) -> bool:
    return bool(track.get("shared", False))


def _track_label(track: dict) -> str | None:
    """Return a resolved track dictionary's label, or None if it has none."""
    if "label" in track:
        return track["label"] or None
    track_type = _track_type(track)
    value = track[track_type]
    if track_type in ("annotations", "domains"):
        value = _as_list(value)
    return _default_label(track_type, value)


def _join_labels(group_label: str | None, inner_label: str | None) -> str | bool:
    """Label a one-member group "<group label>: <inner label>" (False if neither)."""
    return ": ".join(label for label in (group_label, inner_label) if label) or False


def _default_label(track_type: str, value) -> str | None:
    if track_type == "gap":
        return None
    if track_type == "annotations":
        return ", ".join(annotation.name for annotation in value)
    if track_type == "profile":
        title = value.cmap.title
        return title if title else value.metric
    return track_type


def _group_by_track(
    columns: list[list[dict]], labels: list[str]
) -> tuple[list[dict], list[tuple[str | None, int, int]]]:
    """Order tracks one group per track dictionary; plan each group's bracket.

    Returns the tracks to stack, with labels set, and (group label, index of the
    first bracketed track, index of the last) for each bracket.
    """
    placed, plans = [], []
    for column in columns:
        first = column[0]
        if _is_gap(first) or _is_shared(first):
            placed.append(first)
            continue
        group_label = _track_label(first)
        if len(column) == 1:
            placed.append(first | {"label": _join_labels(group_label, labels[0])})
            continue
        start = len(placed)
        for track, sample_label in zip(column, labels):
            placed.append(track | {"label": sample_label or False})
        plans.append((group_label, start, len(placed) - 1))
    return placed, plans


def _group_by_sample(
    columns: list[list[dict]], labels: list[str]
) -> tuple[list[dict], list[tuple[str | None, int, int]]]:
    """Order tracks one group per sample; plan each group's bracket.

    Returns the tracks to stack, with labels set, and (group label, index of the
    first bracketed track, index of the last) for each bracket.
    """
    per_sample = [
        i
        for i, column in enumerate(columns)
        if not (_is_gap(column[0]) or _is_shared(column[0]))
    ]
    first_per_sample = per_sample[0] if per_sample else len(columns)
    shared = [i for i, column in enumerate(columns) if _is_shared(column[0])]
    above = [columns[i][0] for i in shared if i < first_per_sample]
    below = [columns[i][0] for i in shared if i > first_per_sample]
    sample_columns = [column for column in columns if not _is_shared(column[0])]

    placed, plans = list(above), []
    for sample, sample_label in enumerate(labels):
        group = [column[sample] for column in sample_columns]
        members = [k for k, track in enumerate(group) if not _is_gap(track)]
        start = len(placed)
        for k, track in enumerate(group):
            if k not in members:
                placed.append(track)
            elif len(members) == 1:
                label = _join_labels(sample_label, _track_label(track))
                placed.append(track | {"label": label})
            else:
                placed.append(track | {"label": _track_label(track) or False})
        if len(members) > 1:
            plans.append(
                (sample_label or None, start + members[0], start + members[-1])
            )
    placed.extend(below)
    return placed, plans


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
    brackets : list of Bracket
        Track group brackets, farthest from the nucleotide axis first. Empty unless
        the stack was made by `TrackStack.grouped`.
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
            placed.append(
                Band(
                    track_type,
                    value,
                    offset,
                    height,
                    _track_label(track),
                    track.get("font"),
                )
            )
            offset += height
        self.bands = placed[::-1]
        self.total_units = offset
        self.brackets = []

    @classmethod
    def grouped(
        cls,
        sample_tracks: list[list[dict]],
        labels: list[str],
        group_by: str = "track",
        seqbar: data.Sequence | str | bool = False,
        domains: list[data.Annotation] | None = None,
        annotations: list[data.Annotation] | None = None,
    ) -> TrackStack:
        """Stack every sample's tracks on one axes, in track groups with brackets.

        Every sample has the same track dictionaries, resolved from its own data
        (a shared track is the same for every sample). The shorthand tracks go
        below every track dictionary, as in the constructor.

        With ``group_by="track"``, each track dictionary is one group, in list
        order: a per-sample track is a block of every sample's track, labelled by
        sample, under a bracket with the track's label. A shared track or a gap is
        drawn once.

        With ``group_by="sample"``, each sample's per-sample tracks and gaps form
        one group, in list order, labelled by track, under a bracket with the
        sample's label. Shared tracks listed before the first per-sample track go
        above every sample group, the rest below.

        A bracket spans its group's non-gap tracks, so leading and trailing gaps
        sit outside it. A group with one non-gap track has no bracket; that track
        is labelled "<group label>: <inner label>". A shared track keeps its plain
        label. A hidden track label under ``group_by="track"`` blanks the group
        label and keeps the bracket.

        Parameters
        ----------
        sample_tracks : list of list of dict
            Each sample's resolved track dictionaries, in the same order for every
            sample. See the constructor.
        labels : list of str
            The sample labels, one per sample.
        group_by : "track" or "sample", defaults to "track"
            How tracks are grouped.
        seqbar : rnavigate.data.Sequence, str, or False, defaults to False
            The plotting sequence, drawn as a sequence track, or False for none.
        domains : list of rnavigate.data.Spans, optional
            Domains drawn as one domain track. None for no domain track.
        annotations : list of rnavigate.data.Annotation, optional
            Annotations drawn as one annotation track each.

        Returns
        -------
        TrackStack
            The stack, with its band labels set to the inner labels and its
            `brackets` planned.

        Raises
        ------
        ValueError
            If `group_by` is not "track" or "sample", if `labels` and
            `sample_tracks` differ in length, or if the samples have different
            numbers of track dictionaries.
        """
        if group_by not in GROUP_BY:
            raise ValueError(f'group_by must be "track" or "sample", got {group_by!r}.')
        if len(labels) != len(sample_tracks):
            raise ValueError(
                f"Expected one label per sample ({len(sample_tracks)}), got "
                f"{len(labels)}."
            )
        lengths = {len(tracks) for tracks in sample_tracks}
        if len(lengths) > 1:
            raise ValueError(
                "Every sample must have the same track dictionaries, got "
                f"{sorted(lengths)} tracks."
            )
        # each column is one track dictionary, resolved for every sample
        columns = [list(column) for column in zip(*sample_tracks)]
        if group_by == "track":
            placed, plans = _group_by_track(columns, labels)
        else:
            placed, plans = _group_by_sample(columns, labels)
        stack = cls(placed, seqbar=seqbar, domains=domains, annotations=annotations)
        for label, first, last in plans:
            top = stack.bands[first].offset + stack.bands[first].height
            bottom = stack.bands[last].offset
            stack.brackets.append(Bracket(label, bottom, top - bottom))
        return stack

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
            Brackets are drawn left of the labels, each with its group label left
            of it. False hides labels and brackets.
        region : tuple of 2 int, defaults to "all"
            Start and end positions of the region to draw.

        Returns
        -------
        list of matplotlib.artist.Artist
            The label texts, tick marks, brackets, and group labels drawn.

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
        bracketed_texts = []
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
                tick, text = _draw_label(ax, band.label, transform, offset + height / 2)
                label_artists.extend([tick, text])
                if any(_contains(bracket, band) for bracket in self.brackets):
                    bracketed_texts.append(text)
        if track_labels and self.brackets:
            label_artists.extend(
                _draw_brackets(ax, self.brackets, transform, base, bracketed_texts)
            )
        return label_artists

    @property
    def circular_units(self) -> float:
        """The stack's radial extent on a circle plot, in track height units.

        The stack total plus the fixed spaces on either side of it, or 0 for an
        empty stack.
        """
        if not self.bands:
            return 0
        return self.total_units + 2 * CIRCLE_SPACE_UNITS

    def draw_circular(
        self, ax: Axes, seq_circle: data.SequenceCircle, track_labels: bool = True
    ) -> list[Artist]:
        """Draw the stack outward from a circle plot's ring, 1/16 in per unit.

        Bands are drawn on a live radial transform (see
        ``rnavigate.plots.circle_track_transform``), so they keep their radial size in
        inches when `rmax` or the figure size change. The nearest band starts 1 unit
        out from the ring's centreline; the plot leaves 1 unit between the outermost
        band and the spine (`circular_units`).

        Parameters
        ----------
        ax : matplotlib.projections.polar.PolarAxes
            The polar axes to draw the stack on.
        seq_circle : rnavigate.data.SequenceCircle
            The nucleotide positions around the circle.
        track_labels : bool, defaults to True
            Whether to draw track labels: horizontal text in the 5'/3' opening at
            the top, centred on each labelled track's radius, in the y-tick font
            size. Drawn even when wider than the opening.

        Returns
        -------
        list of matplotlib.artist.Artist
            The label texts drawn.

        """
        transform = circle_track_transform(ax, seq_circle.radius)
        label_artists = []
        for band in self.bands:
            offset = (CIRCLE_SPACE_UNITS + band.offset) * TRACK_HEIGHT_UNIT_IN
            height = band.height * TRACK_HEIGHT_UNIT_IN
            if band.type == "sequence":
                plot_sequence_track_circle(
                    ax, seq_circle, band.value, transform, offset, height, band.font
                )
            elif band.type == "domains":
                for spans in band.value:
                    plot_domain_track_circle(
                        ax, seq_circle, spans, transform, offset, height, band.font
                    )
            elif band.type == "annotations":
                for annotation in band.value:
                    plot_annotation_track_circle(
                        ax, seq_circle, annotation, transform, offset, height
                    )
            elif band.type == "profile":
                plot_profile_track_circle(
                    ax, seq_circle, band.value, transform, offset, height
                )
            if track_labels and band.label is not None:
                label_artists.append(
                    ax.text(
                        0,
                        offset + height / 2,
                        band.label,
                        horizontalalignment="center",
                        verticalalignment="center",
                        fontsize=mp.rcParams["ytick.labelsize"],
                        clip_on=False,
                        transform=transform,
                    )
                )
        return label_artists


def _contains(bracket: Bracket, band: Band) -> bool:
    """Whether `band` lies within the span of `bracket`."""
    return (
        bracket.offset <= band.offset
        and band.offset + band.height <= bracket.offset + bracket.height
    )


def _draw_brackets(
    ax: Axes,
    brackets: list[Bracket],
    transform: mp_transforms.Transform,
    base: float,
    inner_texts: list[Artist],
) -> list[Artist]:
    """Draw each bracket left of the inner labels, and its group label left of it.

    Every bracket sits at the same distance from the axes' left edge, clear of the
    widest inner label. Each is a vertical line with short arms pointing toward the
    tracks, in the y-tick color and width.
    """
    rcparams = mp.rcParams
    renderer = ax.figure.canvas.get_renderer()
    widest_in = max(
        (text.get_window_extent(renderer).width for text in inner_texts), default=0
    )
    widest_in /= ax.figure.dpi
    pad_pt = rcparams["ytick.major.pad"]
    label_shift_in = (rcparams["ytick.major.size"] + pad_pt) / 72
    bracket_in = label_shift_in + widest_in + 2 * pad_pt / 72
    color = rcparams["ytick.color"]
    width = rcparams["ytick.major.width"]
    label_color = rcparams["ytick.labelcolor"]
    edge_transform = mp_transforms.blended_transform_factory(ax.transAxes, transform)
    artists = []
    for bracket in brackets:
        bottom = base + (bracket.offset + _BRACKET_INSET_UNITS) * TRACK_HEIGHT_UNIT_IN
        top = (
            base
            + (bracket.offset + bracket.height - _BRACKET_INSET_UNITS)
            * TRACK_HEIGHT_UNIT_IN
        )
        line = mp_lines.Line2D(
            [0, 0],
            [bottom, top],
            marker=mp_markers.TICKRIGHT,
            markersize=pad_pt,
            markeredgewidth=width,
            linewidth=width,
            color=color,
            transform=edge_transform
            + mp_transforms.ScaledTranslation(
                -bracket_in, 0, ax.figure.dpi_scale_trans
            ),
            clip_on=False,
        )
        ax.add_line(line)
        artists.append(line)
        if bracket.label is None:
            continue
        artists.append(
            ax.text(
                0,
                (bottom + top) / 2,
                bracket.label,
                horizontalalignment="right",
                verticalalignment="center",
                fontsize=rcparams["ytick.labelsize"],
                color=color if label_color == "inherit" else label_color,
                clip_on=False,
                transform=edge_transform
                + mp_transforms.ScaledTranslation(
                    -(bracket_in + pad_pt / 72), 0, ax.figure.dpi_scale_trans
                ),
            )
        )
    return artists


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
