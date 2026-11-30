from __future__ import annotations

import seaborn as sns
from matplotlib.axes import Axes

from rnavigate import data, plots
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN, TrackStack


class Profile(plots.Plot):
    """Plot per-nucleotide measurements as colored bars.

    Parameters
    ----------
    num_samples : int
        Number of samples to plot.
    nt_length : int
        Length of the nucleotide sequence.
    region : tuple of int, optional
        Region of the nucleotide sequence to plot.
    track_labels : bool, defaults to True
        Whether to plot track labels.
    **kwargs
        Keyword arguments passed to the plot function.

    Attributes
    ----------
    track_labels : bool
        Whether to plot track labels.
    fig : matplotlib.figure.Figure
        Figure object.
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
        super().__init__(num_samples, sharey=True, **kwargs)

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
        """Set the size of the figure.

        The bottom margin and the gap between rows grow by the track stack's height,
        at 1/16 in per track height unit, and the left margin grows to fit the widest
        track label. Both are recomputed on every call.

        Parameters
        ----------
        height_ax_rel : float, optional
            Height of the axes relative to the y-axis limits.
        width_ax_rel : float, defaults to 0.03
            Width of the axes relative to the x-axis limits.
        width_ax_in : float, optional
            Width of the axes in inches.
        height_ax_in : float, defaults to 2
            Height of the axes in inches.
        height_gap_in : float, defaults to 1
            Height of the gap between axes in inches.
        width_gap_in : float, defaults to 0.5
            Width of the gap between axes in inches.
        top_in : float, defaults to 1
            Height of the top margin in inches.
        bottom_in : float, defaults to 1
            Height of the bottom margin in inches.
        left_in : float, defaults to 1
            Width of the left margin in inches.
        right_in : float, defaults to 1
            Width of the right margin in inches.
        """
        stack_in = self._track_stack_in()
        super().set_figure_size(
            height_ax_rel=height_ax_rel,
            width_ax_rel=width_ax_rel,
            width_ax_in=width_ax_in,
            height_ax_in=height_ax_in,
            height_gap_in=height_gap_in + stack_in,
            width_gap_in=width_gap_in,
            top_in=top_in,
            bottom_in=bottom_in + stack_in,
            left_in=left_in + self._track_label_width_in(),
            right_in=right_in,
        )

    def get_rows_columns(self, rows=None, cols=None):
        """Get the number of rows and columns in the plot.

        Parameters
        ----------
        rows : int, optional
            Number of rows in the plot.
        cols : int, optional
            Number of columns in the plot. This is ignored and set to 1.

        Returns
        -------
        rows : int
            Number of rows in the plot.
        cols : int
            Number of columns in the plot.
        """
        return super().get_rows_columns(rows=rows, cols=1)

    def plot_data(
        self,
        profile: data.Profile,
        annotations: list[data.Annotation],
        domains: list[data.Annotation] | None,
        label: str,
        tracks: list[dict] | None = None,
        plot_error: bool = True,
        column: str | None = None,
        seqbar: bool = True,
        annotations_mode: str = "track",
        nt_ticks: tuple[int, int] = (20, 5),
    ) -> None:
        """Plot data to the current (or specified) axes.

        Parameters
        ----------
        profile : rnavigate.profile.Profile
            Profile object.
        annotations : list of rnavigate.data.Annotation
            List of annotation objects to plot along the sequence.
        domains : list of rnavigate.data.Annotation, optional
            List of domains to plot along the sequence.
        label : str
            label for the y-axis.
        tracks : list of dict, optional
            Resolved track dictionaries, drawn directly below the bars, above the
            `annotations`, `domains`, and `seqbar` tracks. See
            ``rnavigate.plots.track_stack.TrackStack``.
        plot_error : bool, optional
            Whether to plot the error bars.
        column : str, optional
            Column of `profile` to plot.
        seqbar : bool, optional
            Whether to plot the sequence track.
        annotations_mode : "track" or "bar", defaults to "track"
            Mode of the annotations track. Bar-mode annotations add nothing to the
            track stack.
        nt_ticks : tuple of int, optional
            Major and minor tick interval for the nucleotide axis.

        Raises
        ------
        ValueError
            If there are annotations and `annotations_mode` is not "track" or "bar".
        """
        if annotations and annotations_mode not in ("track", "bar"):
            raise ValueError(
                f'annotations_mode must be "track" or "bar", got {annotations_mode!r}'
            )
        ax = self.get_ax()
        if column is not None:
            profile.metric = column
        column = profile.metric
        plots.plot_profile_bars(
            ax=ax, profile=profile, plot_error=plot_error, region=self.region
        )
        self.add_colorbar_args(profile.cmap)
        if annotations_mode == "bar":
            for annotation in annotations:
                plots.plot_annotation_bars(ax, annotation, region=self.region)
        stack = TrackStack(
            tracks,
            seqbar=profile.sequence if seqbar else False,
            domains=domains,
            annotations=annotations if annotations_mode == "track" else [],
        )
        label_artists = stack.draw_linear(
            ax, "below_axes", track_labels=self.track_labels, region=self.region
        )
        self._add_track_stack(stack, label_artists)

        self.i += 1
        ylabel = column.replace("_", " ")
        self.set_labels(ax=ax, ylabel=ylabel, axis_title=label)
        self.set_axis(
            ax=ax,
            sequence=profile.sequence,
            nt_ticks=nt_ticks,
            track_stack_in=stack.total_units * TRACK_HEIGHT_UNIT_IN,
        )

    def set_axis(
        self,
        ax: Axes,
        sequence: str,
        nt_ticks: tuple[int, int] = (20, 5),
        track_stack_in: float = 0,
    ) -> None:
        """Set up axis properties for aesthetics.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object.
        sequence : str
            Nucleotide sequence.
        nt_ticks : tuple of int, optional
            Major and minor tick interval for the nucleotide axis.
        track_stack_in : float, defaults to 0
            Height of the track stack below the axes, in inches. The nucleotide
            axis (ticks and x-axis label) sits below it.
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
        ax.spines["bottom"].set(
            position=("outward", track_stack_in * 72), visible=False
        )
        ax.spines["left"].set_visible(False)
        ax.grid(axis="y", visible=True)
        ax.tick_params(axis="y", length=0, grid_alpha=0.4)
        sns.despine(ax=ax, bottom=True, left=True)

    def set_labels(
        self,
        ax,
        axis_title="Reactivity Profile",
        xlabel="Nucleotide Position",
        ylabel="Reactivity",
    ):
        """Set the labels of the plot.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object.
        axis_title : str, optional
            Title of the axis.
        xlabel : str, optional
            Label of the x-axis.
        ylabel : str, optional
            Label of the y-axis.
        """
        ax.set_title(axis_title, loc="left")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
