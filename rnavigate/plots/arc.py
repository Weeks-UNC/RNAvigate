"""Module for plotting arc plots."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager

import matplotlib.transforms as mp_transforms
from matplotlib.axes import Axes

from rnavigate import data, plots, styles
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN, TrackStack


@contextmanager
def _lift_if_top_panel(
    ax: Axes, panel: str, top_transform: mp_transforms.Transform
) -> Iterator[None]:
    """Move artists drawn inside this block to `top_transform` if `panel` is "top".

    Every artist added to `ax` in the block is moved, so the block must only draw
    artists in data coordinates.
    """
    before = set(ax.get_children())
    yield
    if panel == "top":
        for artist in set(ax.get_children()) - before:
            artist.set_transform(top_transform)


class AP(plots.Plot):
    """Class for plotting arc plots

    Parameters
    ----------
    num_samples : int
        Number of samples to plot
    nt_length : int
        Length of the sequence
    region : tuple of 2 integers, optional
        starting and ending positions of the region to plot.
        Default is "all", which plots the entire sequence.
    track_labels : bool, optional
        Whether to plot track labels. Default is True.
    max_arc_height : float, optional
        Maximum arc height in nucleotides. If None (default), arcs are semicircles.
        Otherwise, arcs are flat-top pill shapes, good for long RNAs.
        See ``rnavigate.plots.get_arc_shape``.
    **kwargs
        Additional keyword arguments are passed to plots.Plot

    Attributes
    ----------
    nt_length : int
        Length of the sequence
    region : tuple of 2 integers
        starting and ending positions of the region to plot.
    track_labels : bool
        Whether to plot track labels.
    max_arc_height : float or None
        Maximum arc height in nucleotides, or None for semicircles.
    fig : matplotlib.figure.Figure
        Figure object containing the plot
    axes : numpy.ndarray of matplotlib.axes.Axes
        Array of axes objects containing the plots
    i : int
        Index of the current plot
    """

    def __init__(
        self,
        num_samples,
        nt_length,
        region="all",
        track_labels=True,
        max_arc_height=None,
        **kwargs,
    ):
        """Initialize AP object."""
        self.track_labels = track_labels
        self.max_arc_height = max_arc_height
        self._arcs_ylim = None
        if region == "all":
            self.nt_length = nt_length
            self.region = (1, nt_length)
        else:
            self.nt_length = region[1] - region[0] + 1
            self.region = region
        super().__init__(num_samples, **kwargs)

    def plot_data(
        self,
        sequence: data.Sequence,
        structure: data.SecondaryStructure | None = None,
        structure2: data.SecondaryStructure | None = None,
        interactions: data.Interactions | None = None,
        interactions2: data.Interactions | None = None,
        profile: data.Profile | None = None,
        profile2: data.Profile | None = None,
        annotations: list[data.Annotation] | None = None,
        domains: list[data.Annotation] | None = None,
        tracks: list[dict] | None = None,
        label: str = "",
        ax: int | None = None,
        seqbar: bool = True,
        title: bool = True,
        panels: dict[str, str] | None = None,
        annotation_mode: str = "track",
        profile_scale_factor: float = 1,
        profile2_scale_factor: float = 1,
        plot_error: bool = False,
        nt_ticks: tuple[int, int] = (20, 5),
    ) -> None:
        """Add data to the next (or specified) plot axes.

        This function assumes data has already been aligned to a common sequence.
        ``rnavigate.plot_*`` functions can be used to automatically align data.

        Parameters
        ----------
        sequence : rnavigate.data.Sequence
            Sequence object containing the sequence to plot
        structure : rnavigate.data.Structure, optional
            Structure object containing a structure to plot
        structure2 : rnavigate.data.Structure, optional
            Structure object containing a structure to compare to the first
        interactions : rnavigate.data.Interactions, optional
            Interactions object containing inter-nucleotide data to plot
        interactions2 : rnavigate.data.Interactions, optional
            Interactions object containing other inter-nucleotide data to plot
        profile : rnavigate.data.Profile, optional
            Profile object containing per-nucleotide data to plot
        profile2 : rnavigate.data.Profile, optional
            Second profile object to overlay on the arc plot.
        annotations : list of rnavigate.data.Annotation, optional
            List of Annotation objects containing annotations to plot
        domains : list of rnavigate.data.Spans, optional
            List of Spans objects containing domains to plot
        tracks : list of dict, optional
            Resolved track dictionaries, drawn above the `annotations`, `domains`,
            and `seqbar` tracks. See ``rnavigate.plots.track_stack.TrackStack``.
        label : str, defaults to ""
            Label for the title of the plot.
        ax : matplotlib.axes.Axes, optional
            Axes object to plot on. If None, the next axes in the figure will be used.
        seqbar : bool, Defaults to True
            Whether to plot the sequence track.
        title : bool, defaults to True
            Whether to show the title.
        panels : dict, optional
            Dictionary of panels to plot, with keys being the panel name and values
            being the panel location. Default is {"interactions": "bottom",
            "interactions2": "bottom", "structure": "top", "profile": "top",
            "profile2": "bottom"}
        annotation_mode : "track" or "bar", defaults to "track"
            Mode for plotting annotations. Bar-mode annotations add nothing to the
            track stack.
        profile_scale_factor : float, defaults to 1
            Scale factor for the profile track.
        profile2_scale_factor : float, defaults to 1
            Scale factor for the profile2 track.
        plot_error : bool, defaults to False
            Whether to plot the error bars for the profile track.
        nt_ticks : tuple of 2 ints, optional
            Major and minor tick spacing for the nucleotide axis. Default is (20, 5).
        """
        ax = self.get_ax(ax)
        if panels is None:
            panels = {}
        panels = {
            "interactions": "bottom",
            "interactions2": "bottom",
            "structure": "top",
            "profile": "top",
            "profile2": "bottom",
        } | panels
        if annotations is None:
            annotations = []
        if annotations and annotation_mode not in ("track", "bar"):
            raise ValueError(
                f'annotation_mode must be "track" or "bar", got {annotation_mode!r}'
            )
        stack = TrackStack(
            tracks,
            seqbar=sequence.sequence if seqbar else False,
            domains=domains,
            annotations=annotations if annotation_mode == "track" else [],
        )
        top_transform = ax.transData + mp_transforms.ScaledTranslation(
            0, stack.total_units * TRACK_HEIGHT_UNIT_IN, self.fig.dpi_scale_trans
        )

        if structure is not None:
            structure = structure.as_interactions(structure2)
            with _lift_if_top_panel(ax, panels["structure"], top_transform):
                plots.plot_interactions_arcs(
                    ax=ax,
                    interactions=structure,
                    panel=panels["structure"],
                    region=self.region,
                    max_arc_height=self.max_arc_height,
                )
            self.add_colorbar_args(structure.cmap)
        for key, value in [
            ("interactions", interactions),
            ("interactions2", interactions2),
        ]:
            if value is None:
                continue
            with _lift_if_top_panel(ax, panels[key], top_transform):
                plots.plot_interactions_arcs(
                    ax=ax,
                    interactions=value,
                    panel=panels[key],
                    region=self.region,
                    max_arc_height=self.max_arc_height,
                )
            self.add_colorbar_args(value.cmap)
        for key, value, scale_factor in [
            ("profile", profile, profile_scale_factor),
            ("profile2", profile2, profile2_scale_factor),
        ]:
            if value is None:
                continue
            if panels[key] == "bottom":
                scale_factor *= -1
            with _lift_if_top_panel(ax, panels[key], top_transform):
                plots.plot_profile_bars(
                    ax=ax,
                    profile=value,
                    scale_factor=scale_factor,
                    plot_error=plot_error,
                    region=self.region,
                )
            self.add_colorbar_args(value.cmap)

        if annotation_mode == "bar":
            for annotation in annotations:
                plots.plot_annotation_bars(ax, annotation, region=self.region)
        label_artists = stack.draw_linear(
            ax, "baseline", track_labels=self.track_labels, region=self.region
        )
        self._add_track_stack(stack, label_artists)
        if any(band.type == "sequence" for band in stack.bands):
            self.add_colorbar_args(styles.get_nt_cmap())
        for band in stack.bands:
            if band.type == "profile":
                self.add_colorbar_args(band.value.cmap)
        self.set_axis(ax=ax, sequence=sequence.sequence, nt_ticks=nt_ticks)
        if title:
            ax.set_title(label)
        self.i += 1

    def set_axis(
        self,
        ax: Axes,
        sequence: str,
        nt_ticks: tuple[int, int] = (20, 5),
        max_height: float = 300,
    ) -> None:
        """Set up the plotting axis settings for an aesthetic arc plot.

        Sets the following properties of the given axis:
        1. spine positions
        2. x-axis and y-axis limits
        3. x-axis tick labels and positions according to `sequence`
        4. background boxes for x-axis tick labels

        The y-limits fit the arcs. ``set_figure_size`` extends them to make room for
        the track stack.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object to set up.
        sequence : str
            Sequence to plot.
        nt_ticks : tuple of 2 ints, optional
            Major and minor tick spacing for the nucleotide axis. Default is (20, 5).
        max_height : int, optional
            Maximum height of the plot. Default is 300.
        """
        ax.spines["left"].set_color("none")
        ax.spines["right"].set_color("none")
        ax.spines["bottom"].set(position=("data", 0), visible=False)
        ax.spines["top"].set_color("none")
        height = min(
            max_height, plots.get_arc_height(self.nt_length, self.max_arc_height)
        )
        mn, mx = self.region
        self._arcs_ylim = (-height - 1, height + 1)
        ax.set(
            xlim=(mn - 0.5, mx + 0.5),
            ylim=self._arcs_ylim,
            yticks=[],
            axisbelow=False,
        )
        plots.set_nt_ticks(
            ax=ax,
            sequence=sequence,
            region=self.region,
            major=nt_ticks[0],
            minor=nt_ticks[1],
        )
        for label in ax.get_xticklabels():
            label.set_bbox(
                {
                    "facecolor": "white",
                    "edgecolor": "None",
                    "alpha": 0.5,
                    "boxstyle": "round,pad=0.1,rounding_size=0.2",
                }
            )

    def set_figure_size(
        self,
        height_ax_rel: float = 0.03,
        width_ax_rel: float = 0.03,
        width_ax_in: float | None = None,
        height_ax_in: float | None = None,
        height_gap_in: float = 0.5,
        width_gap_in: float = 0.5,
        top_in: float = 1,
        bottom_in: float = 1,
        left_in: float = 1,
        right_in: float = 1,
    ) -> None:
        """Set the figure size for an arc plot.

        Room for the track stack is added above the bottom panel at 1/16 in per track
        height unit, and the left margin and the gap between columns grow to fit the
        widest track label. Both are recomputed on every call.

        Parameters
        ----------
        height_ax_rel : float, Default is 0.03.
            Relative height of each axes.
        width_ax_rel : float, Default is 0.03.
            Relative width of each axes.
        width_ax_in : float, optional
            Absolute width of each axes in inches. If None, the width is automatically
            determined.
        height_ax_in : float, optional
            Absolute height of each axes in inches, including the track stack. If
            None, the arcs are sized by `height_ax_rel` and the stack is added.
        height_gap_in : float, Default is 0.5.
            Absolute height of the gap between axes in inches.
        width_gap_in : float, Default is 0.5.
            Absolute width of the gap between axes in inches.
        top_in : float, Default is 1.
            Absolute top margin in inches.
        bottom_in : float, Default is 1.
            Absolute bottom margin in inches.
        left_in : float, Default is 1.
            Absolute left margin in inches.
        right_in : float, Default is 1.
            Absolute right margin in inches.

        Raises
        ------
        ValueError
            If `height_ax_in` leaves no room for the arcs above the track stack.
        """
        stack_in = self._track_stack_in()
        label_in = self._track_label_width_in()
        if self._arcs_ylim is None:
            bottom, top = self.axes[0, 0].get_ylim()
        else:
            bottom, top = self._arcs_ylim
        if height_ax_in is None:
            arcs_in = (top - bottom) * height_ax_rel
        else:
            arcs_in = height_ax_in - stack_in
            if arcs_in <= 0:
                raise ValueError(
                    f"height_ax_in must be greater than the track stack height "
                    f"({stack_in:g} in), got {height_ax_in}"
                )
        if self._arcs_ylim is not None:
            for ax in self.axes.flat:
                ax.set_ylim(bottom, top + stack_in * (top - bottom) / arcs_in)
        super().set_figure_size(
            height_ax_rel=height_ax_rel,
            width_ax_rel=width_ax_rel,
            width_ax_in=width_ax_in,
            height_ax_in=arcs_in + stack_in,
            height_gap_in=height_gap_in,
            width_gap_in=width_gap_in + label_in,
            top_in=top_in,
            bottom_in=bottom_in,
            left_in=left_in + label_in,
            right_in=right_in,
        )
