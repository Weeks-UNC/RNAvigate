"""RNAvigate

RNA visualization and graphical analysis toolset

A Jupyter-compatible toolset for visually exploring RNA structure and chemical
probing data.
"""

from rnavigate.rnavigate import Sample
from rnavigate.helper_functions import resolve_data
from rnavigate.plotting_functions import (
    plot_options,
    plot_alignment,
    plot_arcs,
    plot_arcs_compare,
    plot_circle,
    plot_disthist,
    plot_heatmap,
    plot_linreg,
    plot_mol,
    plot_ntdist,
    plot_profile,
    plot_qc,
    plot_roc,
    plot_shapemapper,
    plot_skyline,
    plot_ss,
    plot_tracks,
)
from rnavigate import analysis
from rnavigate import data
from rnavigate import plots
from rnavigate import styles
from rnavigate import transcriptomics

from importlib.metadata import version

__version__ = version("rnavigate")

__all__ = [
    "Sample",
    "resolve_data",
    # plotting functions
    "plot_options",
    "plot_alignment",
    "plot_arcs",
    "plot_arcs_compare",
    "plot_circle",
    "plot_disthist",
    "plot_heatmap",
    "plot_linreg",
    "plot_mol",
    "plot_ntdist",
    "plot_profile",
    "plot_qc",
    "plot_roc",
    "plot_shapemapper",
    "plot_skyline",
    "plot_ss",
    "plot_tracks",
    # modules
    "analysis",
    "data",
    "plots",
    "styles",
    "transcriptomics",
]
