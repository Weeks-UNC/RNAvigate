import math
from abc import ABC, abstractmethod

import matplotlib.pyplot as plt

from rnavigate import styles
from rnavigate.plots.track_stack import TRACK_HEIGHT_UNIT_IN


class Plot(ABC):
    """Abstract base class for plots.

    Parameters
    ----------
    num_samples : int
        Number of samples to plot.
    rows : int, optional
        Number of rows in the plot.
    cols : int, optional
        Number of columns in the plot.
    **kwargs
        Keyword arguments passed to matplotlib.pyplot.subplots.

    Attributes
    ----------
    fig : matplotlib.figure.Figure
        Figure object.
    axes : numpy.ndarray of matplotlib.axes.Axes
        Array of axes objects.
    i : int
        Index of the current plot.
    """

    def __init__(self, num_samples, rows=None, cols=None, **kwargs):
        """Initialize the plot."""
        self.length = num_samples
        self.rows, self.columns = self.get_rows_columns(rows, cols)
        self.fig, self.axes = plt.subplots(
            self.rows, self.columns, squeeze=False, **kwargs
        )
        self.i = 0
        self.colorbars = []
        self._track_stacks = []

    def get_ax(self, i=None):
        """Get the current axes object.

        Parameters
        ----------
        i : int, optional
            Index of the axes object to return. If None, return the current
            axes object.

        Returns
        -------
        matplotlib.axes.Axes
            Axes object.
        """
        if i is None:
            i = self.i
        row = i // self.columns
        col = i % self.columns
        return self.axes[row, col]

    def add_colorbar_args(self, cmap):
        """Add colorbar arguments to the plot.

        Parameters
        ----------
        cmap : rnavigate.data.ScalarMappable
            Colormap object.
        """
        if cmap is None:
            return
        for colorbar in self.colorbars:
            if cmap.is_equivalent_to(colorbar):
                break
        else:
            self.colorbars.append(cmap)

    def _add_track_stack(self, stack, label_artists):
        """Record a drawn track stack and its labels for figure sizing.

        Also adds the stack's colorbars: the nucleotide colors if it has a sequence
        track, then each profile track's colormap.
        """
        self._track_stacks.append((stack, label_artists))
        if any(band.type == "sequence" for band in stack.bands):
            self.add_colorbar_args(styles.get_nt_cmap())
        for band in stack.bands:
            if band.type == "profile":
                self.add_colorbar_args(band.value.cmap)

    def _track_stack_in(self):
        """Return the tallest track stack drawn on any axes, in inches."""
        units = max((stack.total_units for stack, _ in self._track_stacks), default=0)
        return units * TRACK_HEIGHT_UNIT_IN

    def _track_label_width_in(self):
        """Return how far the widest track label reaches left of its axes, in inches.

        Measured with the figure's renderer, so it follows the label font.
        """
        renderer = self.fig.canvas.get_renderer()
        widest = 0
        for _, label_artists in self._track_stacks:
            for artist in label_artists:
                left = artist.get_window_extent(renderer).x0
                widest = max(widest, artist.axes.bbox.x0 - left)
        return widest / self.fig.dpi

    def plot_colorbars(self):
        """Plot colorbars.

        Returns
        -------
        ColorBar
            ColorBar plot object.
        """
        rows = len(self.colorbars)
        if rows == 0:
            return (None, None)
        plot = ColorBar(rows, rows=rows)
        for colorbar in self.colorbars:
            plot.plot_data(colorbar)
        plot.set_figure_size()
        return plot

    def get_rows_columns(self, rows=None, cols=None):
        """Get the number of rows and columns in the plot.

        Parameters
        ----------
        rows : int, optional
            Number of rows in the plot. If None, the number of rows is
            determined automatically.
        cols : int, optional
            Number of columns in the plot. If None, the number of columns is
            determined automatically.

        Returns
        -------
        rows : int
            Number of rows in the plot.
        cols : int
            Number of columns in the plot.
        """
        has_rows = isinstance(rows, int)
        has_cols = isinstance(cols, int)
        if has_rows and has_cols:
            return rows, cols
        elif has_rows:
            cols = math.ceil(self.length / rows)
        elif has_cols:
            rows = math.ceil(self.length / cols)
        elif self.length < 10:
            rows, cols = [
                (0, 0),
                (1, 1),
                (1, 2),
                (1, 3),
                (2, 2),
                (2, 3),
                (2, 3),
                (3, 3),
                (3, 3),
                (3, 3),
            ][self.length]
        else:
            cols = 4
            rows = math.ceil(self.length / cols)
        return rows, cols

    @abstractmethod
    def plot_data(self):
        pass

    def save(self, filename, **kwargs):
        """Saves the figure to a file

        Parameters
        ----------
            filename : string
                A file path to write to. The file format is provided by this
                file extension (svg, pdf, or png).
            **kwargs
                Additional keyword arguments passed to matplotlib.pyplot.savefig.
        """
        self.fig.savefig(filename, **kwargs)

    def set_figure_size(
        self,
        height_ax_rel=None,
        width_ax_rel=None,
        width_ax_in=None,
        height_ax_in=None,
        height_gap_in=None,
        width_gap_in=None,
        top_in=None,
        bottom_in=None,
        left_in=None,
        right_in=None,
    ):
        """Sets figure size so that axes sizes are always consistent.

        Parameters
        ----------
        height_ax_rel : float, optional
            Height of the axes relative to the y-axis limits.
        width_ax_rel : float, optional
            Width of the axes relative to the x-axis limits.
        width_ax_in : float, optional
            Width of the axes in inches.
        height_ax_in : float, optional
            Height of the axes in inches.
        height_gap_in : float, optional
            Height of the gap between axes in inches.
        width_gap_in : float, optional
            Width of the gap between axes in inches.
        top_in : float, optional
            Top margin in inches.
        bottom_in : float, optional
            Bottom margin in inches.
        left_in : float, optional
            Left margin in inches.
        right_in : float, optional
            Right margin in inches.
        """
        fig = self.fig
        ax = self.axes[0, 0]
        rows = self.rows
        cols = self.columns

        try:
            right_ax = ax.get_rmax()
            top_ax = right_ax
            left_ax = right_ax * -1
            bottom_ax = left_ax
        except AttributeError:
            left_ax, right_ax = ax.get_xlim()
            bottom_ax, top_ax = ax.get_ylim()

        if width_ax_in is None:
            # width of axes in inches
            width_ax_in = (right_ax - left_ax) * width_ax_rel
        if width_gap_in is None:
            # get width from relative width * ax width
            width_gap_in = fig.subplotpars.wspace * width_ax_in
        else:
            # set relative width to gap:ax ratio
            fig.subplots_adjust(wspace=width_gap_in / width_ax_in)
        # comput subplot width
        width_subplot_in = width_gap_in * (cols - 1) + width_ax_in * cols
        if right_in is not None and left_in is not None:
            width_fig_in = left_in + width_subplot_in + right_in
            fig.subplots_adjust(
                right=(1 - (right_in / width_fig_in)), left=(left_in / width_fig_in)
            )
        elif right_in is None and left_in is None:
            right_rel = fig.subplotpars.right
            left_rel = fig.subplotpars.left
            width_fig_in = width_subplot_in / (right_rel - left_rel)
        else:
            raise ValueError("Must provide both right and left margins or neither")

        # repeat the process for figure height
        if height_ax_in is None:
            height_ax_in = (top_ax - bottom_ax) * height_ax_rel
        if height_gap_in is None:
            height_gap_in = fig.subplotpars.hspace * height_ax_in
        else:
            fig.subplots_adjust(hspace=height_gap_in / height_ax_in)
        height_subplot_in = height_gap_in * (rows - 1) + height_ax_in * rows
        if top_in is not None and bottom_in is not None:
            height_fig_in = bottom_in + height_subplot_in + top_in
            fig.subplots_adjust(
                top=(1 - (top_in / height_fig_in)), bottom=(bottom_in / height_fig_in)
            )
        elif top_in is None and bottom_in is None:
            top_rel = fig.subplotpars.top
            bottom_rel = fig.subplotpars.bottom
            height_fig_in = height_subplot_in / (top_rel - bottom_rel)
        else:
            raise ValueError("Must provide both top and bottom margins or neither")

        fig.set_size_inches(width_fig_in, height_fig_in)


class ColorBar(Plot):
    """Plot a colorbar.

    Parameters
    ----------
    rows : int, optional
        Number of rows in the plot.
    **kwargs
        Keyword arguments passed to matplotlib.pyplot.subplots.

    Attributes
    ----------
    fig : matplotlib.figure.Figure
        Figure object.
    axes : numpy.ndarray of matplotlib.axes.Axes
        Array of axes objects.
    i : int
        Index of the current plot.
    """

    def plot_data(self, colorbar):
        """Add a colorbar to the current axes.

        Parameters
        ----------
        colorbar : rnavigate.data.ScalarMappable
            Colormap object.
        """
        ax = self.get_ax(self.i)
        cax = plt.colorbar(
            colorbar,
            cax=ax,
            orientation="horizontal",
            aspect=40,
            spacing="proportional",
            **colorbar.cbar_args,
        )
        if colorbar.tick_labels is not None:
            ax.set_xticklabels(colorbar.tick_labels)
        ax.set_title(colorbar.title)
        cax.outline.set_visible(False)
        cax.solids.set_alpha(1)
        self.i += 1
        return (2, self.rows / 2)

    def set_figure_size(
        self,
        height_ax_rel=None,
        width_ax_rel=None,
        width_ax_in=3,
        height_ax_in=0.1,
        height_gap_in=0.75,
        width_gap_in=0.5,
        top_in=0.5,
        bottom_in=0.5,
        left_in=0.5,
        right_in=0.5,
    ):
        """Set the figure size.

        Parameters
        ----------
        height_ax_rel : float, optional
            Height of the axes relative to the y-axis limits.
        width_ax_rel : float, optional
            Width of the axes relative to the x-axis limits.
        width_ax_in : float, defaults to 3
            Width of the axes in inches.
        height_ax_in : float, defaults to 0.1
            Height of the axes in inches.
        height_gap_in : float, defaults to 0.75
            Height of the gap between axes in inches.
        width_gap_in : float, defaults to 0.5
            Width of the gap between axes in inches.
        top_in : float, optional
            Top margin in inches.
        bottom_in : float, optional
            Bottom margin in inches.
        left_in : float, optional
            Left margin in inches.
        right_in : float, optional
            Right margin in inches.
        """
        return super().set_figure_size(
            height_ax_rel,
            width_ax_rel,
            width_ax_in,
            height_ax_in,
            height_gap_in,
            width_gap_in,
            top_in,
            bottom_in,
            left_in,
            right_in,
        )
