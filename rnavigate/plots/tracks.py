"""Tracks: track stacks only, along one nucleotide axis, with no data area."""

from __future__ import annotations

import seaborn as sns

from rnavigate import data, plots
from rnavigate.plots.track_stack import TrackStack


class Tracks(plots.Plot):
    """Plot track stacks only: per-sample and shared tracks along one nucleotide axis.

    There is always one axes, holding every sample's tracks in track groups (see
    ``rnavigate.plots.track_stack.TrackStack.grouped``), with the nucleotide axis
    below the whole stack. The axes is exactly as tall as the stack, at 1/16 in per
    track height unit.

    Parameters
    ----------
    num_samples : int
        Number of samples whose tracks are plotted.
    nt_length : int
        Length of the plotting sequence.
    region : tuple of 2 int, defaults to "all"
        Start and end positions of the region to plot. 1-indexed, inclusive.
    track_labels : bool, defaults to True
        Whether to draw track labels, brackets, and group labels.
    **kwargs
        Keyword arguments passed to matplotlib.pyplot.subplots.

    Attributes
    ----------
    track_labels : bool
        Whether to draw track labels, brackets, and group labels.
    fig : matplotlib.figure.Figure
        Figure object.
    axes : numpy.ndarray of matplotlib.axes.Axes
        Array holding the one axes.

    Raises
    ------
    ValueError
        If `rows` or `cols` is given: this plot always has one axes.
    """

    def __init__(
        self,
        num_samples: int,
        nt_length: int,
        region: tuple[int, int] | str = "all",
        track_labels: bool = True,
        **kwargs,
    ) -> None:
        """Initialize the plot."""
        for key in ("rows", "cols"):
            if key in kwargs:
                raise ValueError(
                    f"plots.Tracks always draws one axes; {key!r} is not allowed, "
                    f"got {key}={kwargs[key]!r}."
                )
        self.num_samples = num_samples
        self.track_labels = track_labels
        if region == "all":
            self.nt_length = nt_length
            self.region = (1, nt_length)
        else:
            self.nt_length = region[1] - region[0] + 1
            self.region = region
        super().__init__(1, **kwargs)

    def get_rows_columns(self, rows=None, cols=None):
        """Return one row and one column: this plot always has one axes.

        Returns
        -------
        rows : int
            1
        cols : int
            1
        """
        return 1, 1

    def plot_data(
        self,
        sample_tracks: list[list[dict]],
        labels: list[str],
        sequence: data.Sequence,
        domains: list[data.Annotation] | None = None,
        annotations: list[data.Annotation] | None = None,
        seqbar: bool = True,
        group_by: str = "track",
        nt_ticks: tuple[int, int] = (20, 5),
    ) -> None:
        """Draw every sample's tracks, grouped, on the one axes.

        Called once, with every sample's resolved tracks.

        Parameters
        ----------
        sample_tracks : list of list of dict
            Each sample's resolved track dictionaries, in the same order for every
            sample. See ``rnavigate.plots.track_stack.TrackStack``.
        labels : list of str
            Sample labels, one per sample.
        sequence : rnavigate.data.Sequence
            The plotting sequence, for the nucleotide axis and the sequence track.
        domains : list of rnavigate.data.Annotation, optional
            Domains drawn as one shared domain track, below every track dictionary.
        annotations : list of rnavigate.data.Annotation, optional
            Annotations drawn as one shared track each, below every track
            dictionary.
        seqbar : bool, defaults to True
            Whether to draw the plotting sequence as the bottom track.
        group_by : "track" or "sample", defaults to "track"
            How tracks are grouped. See ``TrackStack.grouped``.
        nt_ticks : tuple of 2 int, defaults to (20, 5)
            Major and minor tick interval for the nucleotide axis.

        Raises
        ------
        ValueError
            If `group_by` is not "track" or "sample".
        """
        ax = self.get_ax(0)
        stack = TrackStack.grouped(
            sample_tracks,
            labels,
            group_by=group_by,
            seqbar=sequence.sequence if seqbar else False,
            domains=domains,
            annotations=annotations,
        )
        # The axes is the stack: y = 0 is the axes' bottom edge, where the stack's
        # nucleotide edge sits, and the axes height is set to the stack's height.
        ax.set_ylim(0, 1)
        label_artists = stack.draw_linear(
            ax, "baseline", track_labels=self.track_labels, region=self.region
        )
        self._add_track_stack(stack, label_artists)
        self.set_axis(ax, sequence.sequence, nt_ticks)

    def set_axis(self, ax, sequence: str, nt_ticks: tuple[int, int] = (20, 5)) -> None:
        """Set up the nucleotide axis below the stack, and hide the rest.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            Axes object.
        sequence : str
            The plotting sequence.
        nt_ticks : tuple of 2 int, defaults to (20, 5)
            Major and minor tick interval for the nucleotide axis.
        """
        ax.set_xlim(self.region[0] - 0.5, self.region[1] + 0.5)
        plots.set_nt_ticks(
            ax=ax,
            sequence=sequence,
            region=self.region,
            major=nt_ticks[0],
            minor=nt_ticks[1],
        )
        ax.set_yticks([])
        ax.set_xlabel("Nucleotide Position")
        sns.despine(ax=ax, bottom=True, left=True)

    def set_figure_size(
        self,
        width_ax_rel: float = 0.03,
        width_ax_in: float | None = None,
        top_in: float = 0.5,
        bottom_in: float = 1,
        left_in: float = 0.5,
        right_in: float = 0.5,
    ) -> None:
        """Set the size of the figure.

        The axes is as tall as the track stack, at 1/16 in per track height unit,
        so its height cannot be set. The left margin grows to fit the widest track
        label, bracket, and group label, recomputed on every call.

        Parameters
        ----------
        width_ax_rel : float, defaults to 0.03
            Width of the axes in inches per nucleotide in the region.
        width_ax_in : float, optional
            Width of the axes in inches. Overrides `width_ax_rel`.
        top_in : float, defaults to 0.5
            Height of the top margin in inches.
        bottom_in : float, defaults to 1
            Height of the bottom margin in inches, which holds the nucleotide axis.
        left_in : float, defaults to 0.5
            Width of the left margin in inches, before it grows to fit the labels.
        right_in : float, defaults to 0.5
            Width of the right margin in inches.
        """
        super().set_figure_size(
            width_ax_rel=width_ax_rel,
            width_ax_in=width_ax_in,
            height_ax_in=self._track_stack_in(),
            top_in=top_in,
            bottom_in=bottom_in,
            left_in=left_in + self._track_label_width_in(),
            right_in=right_in,
        )
