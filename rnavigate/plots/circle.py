"""Circle plot class."""

from __future__ import annotations

import numpy as np

from rnavigate import data, plots
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN, TrackStack


class Circle(plots.Plot):
    """Create a circle plot.

    Parameters
    ----------
    num_samples : int
        Number of samples to plot.
    track_labels : bool, defaults to True
        Whether to draw track labels in the 5'/3' opening.
    **kwargs
        Keyword arguments passed to :class:`rnavigate.plots.Plot`.

    Attributes
    ----------
    track_labels : bool
        Whether to draw track labels in the 5'/3' opening.
    zorder : dict
        Dictionary of zorder values for each plot element.
    fig : matplotlib.figure.Figure
        Figure object.
    ax : numpy.ndarray of matplotlib.axes.Axes
        Array of axes objects.
    i : int
        Index of current axes object. Increments with each call to
        :meth:`rnavigate.plots.Circle.plot_data`.
    """

    def __init__(self, num_samples, track_labels=True, **kwargs):
        """Initialize Circle object."""
        self.track_labels = track_labels
        # per axes: (ring radius, radial limits as autoscaled before tracks, stack)
        self._rings = {}
        try:
            kwargs["subplot_kw"].update({"projection": "polar"})
        except KeyError:
            kwargs["subplot_kw"] = {"projection": "polar"}
        super().__init__(num_samples, **kwargs)
        self.zorder = {
            "annotations": 0,
            "data": 5,
            "nucleotide": 10,
            "sequence": 15,
            "position": 20,
        }

    def set_figure_size(
        self,
        height_ax_rel=0.035,
        width_ax_rel=0.035,
        width_ax_in=None,
        height_ax_in=None,
        height_gap_in=1,
        width_gap_in=1,
        top_in=1,
        bottom_in=0.5,
        left_in=0.5,
        right_in=0.5,
    ):
        """Set figure size.

        Axes are square. At the default (relative) size, each ring keeps its radius
        and the axes grow by the track stack and its spaces. With `width_ax_in` or
        `height_ax_in`, the axes include the stack and the ring shrinks to fit.
        `rmax` and the margin for wide track labels are recomputed on every call.

        Parameters
        ----------
        height_ax_rel : float, defaults to 0.035
            Inches per data unit of the radius. The smaller of `height_ax_rel` and
            `width_ax_rel` is used.
        width_ax_rel : float, defaults to 0.035
            Inches per data unit of the radius. The smaller of `height_ax_rel` and
            `width_ax_rel` is used.
        width_ax_in : float, defaults to None
            Width (and height) of axes in inches. Overrides the relative sizes. If
            both are given, the smaller is used.
        height_ax_in : float, defaults to None
            Height (and width) of axes in inches. Overrides the relative sizes.
        height_gap_in : float, defaults to 1
            Height of gap between axes in inches.
        width_gap_in : float, defaults to 1
            Width of gap between axes in inches.
        top_in : float, defaults to 1
            Height of top margin in inches.
        bottom_in : float, defaults to 0.5
            Height of bottom margin in inches.
        left_in : float, defaults to 0.5
            Width of left margin in inches.
        right_in : float, defaults to 0.5
            Width of right margin in inches.

        Raises
        ------
        ValueError
            If `width_ax_in` or `height_ax_in` leaves no room for the ring inside
            the track stack.
        """
        if width_ax_in is None and height_ax_in is None:
            radius_in = self._radius_in(
                data_per_inch=1 / min(width_ax_rel, height_ax_rel)
            )
        else:
            radius_in = min(
                size for size in (width_ax_in, height_ax_in) if size is not None
            )
            radius_in /= 2
        self._set_rmax(radius_in)
        super().set_figure_size(
            width_ax_in=2 * radius_in,
            height_ax_in=2 * radius_in,
            height_gap_in=height_gap_in,
            width_gap_in=width_gap_in,
            top_in=top_in,
            bottom_in=bottom_in,
            left_in=left_in + self._track_label_width_in(),
            right_in=right_in,
        )

    def _stack_in(self, stack: TrackStack | None) -> float:
        """Radial inches from the ring to the spine taken by a stack and its spaces."""
        if stack is None:
            return 0
        return stack.circular_units * TRACK_HEIGHT_UNIT_IN

    def _radius_in(self, data_per_inch: float) -> float:
        """The axes radius in inches that keeps every ring at its default size.

        Without tracks, the spine is where autoscaling put it; with tracks, it is
        the stack and its spaces beyond the ring.
        """
        radii = [0.0]
        for ring, (_, base_rmax), stack in self._rings.values():
            if self._stack_in(stack):
                radii.append(ring / data_per_inch + self._stack_in(stack))
            else:
                radii.append(base_rmax / data_per_inch)
        return max(radii)

    def _set_rmax(self, radius_in: float) -> None:
        """Set each axes' radial limits so its stack fits between ring and spine.

        Track artists are not part of the autoscaled limits: rmin and, without
        tracks, rmax are as autoscaled before the tracks were drawn.
        """
        for ax, (ring, (base_rmin, base_rmax), stack) in self._rings.items():
            stack_in = self._stack_in(stack)
            if not stack_in:
                ax.set_ylim(base_rmin, base_rmax)
                continue
            ring_in = radius_in - stack_in
            if ring_in <= 0:
                raise ValueError(
                    f"The axes radius ({radius_in:.3g} in) leaves no room for the "
                    f"ring inside the track stack ({stack_in:.3g} in); use a larger "
                    "width_ax_in or height_ax_in."
                )
            ax.set_ylim(base_rmin, ring * radius_in / ring_in)

    def plot_data(
        self,
        sequence,
        structure=None,
        structure2=None,
        interactions=None,
        interactions2=None,
        profile=None,
        annotations=None,
        tracks=None,
        label=None,
        colors=None,
        gap=30,
        nt_ticks=(20, 5),
    ):
        """Plot data on the current (or specified) axes.

        Parameters
        ----------
        sequence : rnavigate.data.Sequence
            Sequence object to plot around the circle.
        structure : rnavigate.data.Structure, defaults to None
            Structure object to plot as lines within the circle.
        structure2 : rnavigate.data.Structure, defaults to None
            Structure object to compare to `structure`.
        interactions : rnavigate.data.Interactions, defaults to None
            Interactions object to plot as lines within the circle.
        interactions2 : rnavigate.data.Interactions, defaults to None
            Interactions object to plot as lines within the circle.
        profile : rnavigate.data.Profile, defaults to None
            Profile object used to color the sequence.
        annotations : list of rnavigate.data.Annotation, defaults to None
            Annotations drawn as one annotation track each, outside the ring, the
            first nearest the ring.
        tracks : list of dict, defaults to None
            Resolved track dictionaries (see ``rnavigate.plots.track_stack.TrackStack``),
            drawn outside the ring, the first dictionary farthest from it and the
            `annotations` tracks nearest it.
        label : str, defaults to None
            Label for the plot title.
        colors : dict, defaults to None
            Dictionary of colors for each plot element.
        gap : float, defaults to 30
            Gap between the start and end of the sequence in degrees.
        nt_ticks : tuple of int, defaults to (20, 5)
            Gap between major and minor nucleotide ticks in degrees.
        """
        if annotations is None:
            annotations = []
        seq_circle = data.SequenceCircle(sequence, gap=gap)
        ax = self.get_ax()
        if colors is None:
            colors = {}
        colors = {
            "sequence": None,
            "nucleotides": "sequence",
        } | colors
        for key in ["nucleotides", "sequence"]:
            if isinstance(colors[key], str) and colors[key] == "contrast":
                continue
            elif colors[key] is None:
                continue
            colors[key], colormap = seq_circle.get_colors(
                colors[key],
                profile=profile,
                structure=structure,
                annotations=annotations,
            )
            self.add_colorbar_args(colormap)
        if isinstance(colors["sequence"], np.ndarray):
            colors["nucleotides"], _ = sequence.get_colors("white")
        elif colors["sequence"] == "contrast":
            colors["sequence"] = plots.get_contrasting_colors(colors["nucleotides"])
        if structure is not None:
            structure = structure.as_interactions(structure2)
        if colors["sequence"] is not None:
            plots.plot_sequence_ss(ax, seq_circle, colors["sequence"])
        if colors["nucleotides"] is not None:
            plots.plot_nucleotides_ss(ax, seq_circle, colors["nucleotides"])
        if structure is not None:
            plots.plot_interactions_circle(ax, seq_circle, structure)
            self.add_colorbar_args(structure.cmap)
        if interactions is not None:
            plots.plot_interactions_circle(ax, seq_circle, interactions)
            self.add_colorbar_args(interactions.cmap)
        if interactions2 is not None:
            plots.plot_interactions_circle(ax, seq_circle, interactions2)
            self.add_colorbar_args(interactions2.cmap)
        # radial limits as autoscaled to the ring and chords, before tracks are drawn
        base_rlim = ax.get_ylim()
        # the stack puts its last annotation nearest the nucleotide axis
        stack = TrackStack(tracks, annotations=annotations[::-1])
        if stack.bands:
            label_artists = stack.draw_circular(
                ax, seq_circle, track_labels=self.track_labels
            )
            self._add_track_stack(stack, label_artists)
        self._rings[ax] = (seq_circle.radius, base_rlim, stack if stack.bands else None)
        self.set_axis(
            ax=ax, label=label, seq_circle=seq_circle, gap=gap, nt_ticks=nt_ticks
        )

    def set_axis(self, ax, label, seq_circle, gap, nt_ticks):
        """Set axis limits and ticks.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object to modify.
        label : str
            Label for the plot title.
        seq_circle : rnavigate.data.SequenceCircle
            SequenceCircle object.
        gap : float
            Gap between the start and end of the sequence in degrees.
        nt_ticks : tuple of 2 integers
            Gap between major and minor nucleotide ticks in degrees.
        """
        ax.set_title(label)
        ticks, labels = plots.get_nt_ticks(
            sequence=seq_circle.sequence, region=(1, seq_circle.length), gap=nt_ticks[0]
        )
        tick_idx = seq_circle.data["Nucleotide"].isin(ticks)
        ticks = seq_circle.data.loc[tick_idx, "Theta"]
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels)
        minor_ticks, _ = plots.get_nt_ticks(
            sequence=seq_circle.sequence,
            region=(1, seq_circle.length),
            gap=nt_ticks[1],
        )
        tick_idx = seq_circle.data["Nucleotide"].isin(minor_ticks)
        minor_ticks = seq_circle.data.loc[tick_idx, "Theta"]
        ax.set_xticks(minor=True, ticks=minor_ticks)
        ax.set(yticks=[], theta_zero_location="N", theta_direction=-1)
        ax.spines["polar"].set_bounds(np.pi * gap / 360, np.pi * (2 - gap / 360))
        ax.grid(False)
        # tick marks on the outer spine (the theta axis's "top"), pointing outward
        ax.tick_params(axis="x", which="both", top=True, bottom=False, direction="out")
        self.i += 1
