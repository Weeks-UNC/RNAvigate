from __future__ import annotations

import seaborn as sns

from rnavigate import data, plots
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN, TrackStack


class Skyline(plots.Plot):
    """Plot per-nucleotide measurements as stepped line graphs (skyline plots).

    Parameters
    ----------
    num_samples : int
        Number of samples to plot.
    nt_length : int
        Length of the nucleotide sequence.
    region : tuple of int, defaults to "all" (entire sequence)
        start and end position of the region to plot. If "all", plot the entire
        sequence.
    track_labels : bool, defaults to True
        Whether to draw track labels, brackets, and group labels.
    **kwargs
        Keyword arguments passed to `rnavigate.plots.Plot`.

    Attributes
    ----------
    nt_length : int
        Length of the nucleotide sequence.
    region : tuple of int
        start and end position of the region to plot.
    track_labels : bool
        Whether to draw track labels, brackets, and group labels.
    fig : matplotlib.figure.Figure
        Figure object.
    ax : matplotlib.axes.Axes
        Axes object.
    axes : numpy.ndarray of matplotlib.axes.Axes
        Array of axes objects.
    i : int
        Index of the current plot.
    """

    def __init__(
        self, num_samples, nt_length, region="all", track_labels=True, **kwargs
    ):
        """Initialize the plot."""
        self.track_labels = track_labels
        if region == "all":
            self.nt_length = nt_length
            self.region = (1, nt_length)
        else:
            self.nt_length = region[1] - region[0] + 1
            self.region = region
        super().__init__(num_samples=num_samples, **kwargs)
        self.ax = self.axes[0, 0]

    def set_figure_size(
        self,
        height_ax_rel=None,
        width_ax_rel=0.03,
        width_ax_in=None,
        height_ax_in=2,
        height_gap_in=1,
        width_gap_in=0.5,
        top_in=1,
        bottom_in=1,
        left_in=1,
        right_in=1,
    ):
        """Set the figure size.

        The bottom margin grows by the track stack's height, at 1/16 in per track
        height unit, and the left margin grows to fit the widest track label,
        bracket, and group label. Both are recomputed on every call.

        Parameters
        ----------
        height_ax_rel : float
            Height of the axes relative to the y-axis limits.
        width_ax_rel : float
            Width of the axes relative to the x-axis limits.
        width_ax_in : float
            Width of the axes in inches.
        height_ax_in : float
            Height of the axes in inches.
        height_gap_in : float
            Height of the gap between axes in inches.
        width_gap_in : float
            Width of the gap between axes in inches.
        top_in : float
            Height of the top margin in inches.
        bottom_in : float
            Height of the bottom margin in inches.
        left_in : float
            Width of the left margin in inches.
        right_in : float
            Width of the right margin in inches.
        """

        super().set_figure_size(
            height_ax_rel=height_ax_rel,
            width_ax_rel=width_ax_rel,
            width_ax_in=width_ax_in,
            height_ax_in=height_ax_in,
            height_gap_in=height_gap_in,
            width_gap_in=width_gap_in,
            top_in=top_in,
            bottom_in=bottom_in + self._track_stack_in(),
            left_in=left_in + self._track_label_width_in(),
            right_in=right_in,
        )

    def get_rows_columns(self, rows=None, cols=None):
        """Get the number of rows and columns.

        Parameters
        ----------
        rows : int
            Number of rows. This is ignored.
        cols : int
            Number of columns. This is ignored.

        Returns
        -------
        rows : int
            Number of rows. This is always 1.
        cols : int
            Number of columns. This is always 1.
        """
        return (1, 1)

    def get_ax(self, i=None):
        """Get the current axes object.

        Parameters
        ----------
        i : int, optional
            Index of the axes object. This is ignored.

        Returns
        -------
        ax : matplotlib.axes.Axes
            Axes object.
        """
        return self.ax

    def plot_data(
        self,
        profile: data.Profile,
        label: str | None = None,
        columns: str | list[str] | None = None,
        errors: str | list[str] | None = None,
        nt_ticks: tuple[int, int] = (20, 5),
    ) -> None:
        """Draw one sample's lines. Tracks are drawn by `plot_tracks`.

        Parameters
        ----------
        profile : rnavigate.profile.Profile
            Profile object.
        label : str, optional
            Sample name.
        columns : str or list of str, optional
            Which columns to plot. If None, plot the metric column.
        errors : str, optional
            Which error columns to plot. If None, do not plot errors.
        nt_ticks : tuple of int, defaults to (20, 5)
            Major and minor tick frequency for nucleotide positions.
        """
        if columns is None:
            columns = profile.metric
        ax = self.get_ax()
        plots.plot_profile_skyline(ax, profile, label, columns, errors)
        if self.i == 0:
            self.set_axis(ax=ax, sequence=profile, nt_ticks=nt_ticks)
        self.i += 1
        if self.i == self.length:
            if isinstance(columns, list):
                ylabel = [column.replace("_", " ") for column in columns]
                ylabel = ", ".join(ylabel)
            else:
                ylabel = columns.replace("_", " ")
            self.set_labels(ax=ax, ylabel=ylabel, axis_title=None, legend_title=None)

    def plot_tracks(
        self,
        sample_tracks: list[list[dict]],
        labels: list[str],
        sequence: data.Sequence | str | None = None,
        domains: list[data.Annotation] | None = None,
        annotations: list[data.Annotation] | None = None,
        seqbar: bool = True,
        group_by: str = "track",
        annotations_mode: str = "track",
    ) -> None:
        """Draw every sample's tracks, grouped, below the lines.

        Called once, after `plot_data` has drawn every sample. The stack goes down
        from the axes' bottom edge, and the nucleotide axis moves below it. See
        ``rnavigate.plots.track_stack.TrackStack.grouped`` for track groups.

        Parameters
        ----------
        sample_tracks : list of list of dict
            Each sample's resolved track dictionaries, in the same order for every
            sample. See ``rnavigate.plots.track_stack.TrackStack``.
        labels : list of str
            Sample labels, one per sample.
        sequence : rnavigate.data.Sequence or str, optional
            The plotting sequence, drawn as the bottom track if `seqbar`.
        domains : list of rnavigate.data.Annotation, optional
            Domains drawn as one shared domain track, below every track
            dictionary.
        annotations : list of rnavigate.data.Annotation, optional
            Annotations drawn as one shared track each, below every track
            dictionary, or as vertical bars over the lines.
        seqbar : bool, defaults to True
            Whether to draw `sequence` as the bottom track.
        group_by : "track" or "sample", defaults to "track"
            How tracks are grouped. See ``TrackStack.grouped``.
        annotations_mode : "track" or "bar", defaults to "track"
            Whether to draw annotations as tracks or as vertical bars. Bar-mode
            annotations add nothing to the track stack.

        Raises
        ------
        ValueError
            If `group_by` is not "track" or "sample", if there are annotations and
            `annotations_mode` is not "track" or "bar", or if `seqbar` is True with
            no `sequence`.
        """
        annotations = annotations or []
        if annotations and annotations_mode not in ("track", "bar"):
            raise ValueError(
                f'annotations_mode must be "track" or "bar", got {annotations_mode!r}'
            )
        if seqbar and sequence is None:
            raise ValueError("seqbar=True needs the plotting sequence, got None.")
        if isinstance(sequence, data.Sequence):
            sequence = sequence.sequence
        ax = self.get_ax()
        if annotations_mode == "bar":
            for annotation in annotations:
                plots.plot_annotation_bars(ax, annotation, region=self.region)
        stack = TrackStack.grouped(
            sample_tracks,
            labels,
            group_by=group_by,
            seqbar=sequence if seqbar else False,
            domains=domains,
            annotations=annotations if annotations_mode == "track" else [],
        )
        label_artists = stack.draw_linear(
            ax, "below_axes", track_labels=self.track_labels, region=self.region
        )
        self._add_track_stack(stack, label_artists)
        stack_in = stack.total_units * TRACK_HEIGHT_UNIT_IN
        ax.spines["bottom"].set_position(("outward", stack_in * 72))

    def set_axis(self, ax, sequence, nt_ticks):
        """Set the axis limits and ticks.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object.
        sequence : rnavigate.data.Sequence
            The sequence on which position labels are based. Dashes are ignored.
        nt_ticks : tuple of int
            Major and minor tick frequency for nucleotide positions.
        """
        xlim = self.region
        ax.set_xlim([xlim[0] - 0.5, xlim[1] + 0.5])
        plots.set_nt_ticks(
            ax=ax,
            sequence=sequence,
            region=self.region,
            major=nt_ticks[0],
            minor=nt_ticks[1],
        )
        ax.spines["bottom"].set_visible(False)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="y", visible=True)
        ax.tick_params(axis="y", length=0, grid_alpha=0.4)
        sns.despine(ax=ax, bottom=True, left=True)

    def set_labels(
        self,
        ax,
        axis_title="Raw Reactivity Profile",
        legend_title="Samples",
        xlabel="Nucleotide Position",
        ylabel="Profile",
    ):
        """Set the axis labels and legend.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object.
        axis_title : str, optional
            Title of the axes.
        legend_title : str, optional
            Title of the legend.
        xlabel : str, optional
            Label of the x-axis.
        ylabel : str, optional
            Label of the y-axis.
        """
        ax.set_title(axis_title, loc="left")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.legend(
            title=legend_title, labelcolor="linecolor", frameon=False, handlelength=0
        )
