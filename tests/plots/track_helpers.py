"""Helpers for finding track artists and measuring them in display coordinates.

Shared by the track tests for every plot. Each test module converts display
coordinates to inches from its own reference: up from the arc baseline on arc plots,
down from the axes' bottom edge on profile plots.
"""

from __future__ import annotations

import matplotlib.colors as mp_colors
import matplotlib.markers as mp_markers
from matplotlib.collections import QuadMesh


def sequence_letters(ax):
    """Sequence letters drawn on `ax`."""
    return [t for t in ax.texts if len(t.get_text()) == 1 and t.get_text() in "ACGU"]


def text_y(text):
    """Display y of a text's anchor."""
    return text.get_transform().transform(text.get_position())[1]


def line_y(ax, color):
    """Display y of the annotation track lines drawn in `color`."""
    ys = set()
    for line in ax.lines:
        if line.get_linewidth() == 5 and mp_colors.same_color(line.get_color(), color):
            ys.update(line.get_transform().transform(line.get_xydata())[:, 1])
    return sorted(ys)


def meshes(ax):
    """Profile tracks drawn on `ax`: one QuadMesh each."""
    return [c for c in ax.collections if isinstance(c, QuadMesh)]


def mesh_y_extent(mesh):
    """Display y of the bottom and top of a profile track's cells."""
    coordinates = mesh.get_coordinates().reshape(-1, 2)
    ys = mesh.get_transform().transform(coordinates)[:, 1]
    return [ys.min(), ys.max()]


def label_texts(ax):
    """Strings of the texts longer than one character: track labels, domain names."""
    return [t.get_text() for t in ax.texts if len(t.get_text()) > 1]


def find_label(ax, text):
    """The one text on `ax` whose string is `text`."""
    (found,) = [t for t in ax.texts if t.get_text() == text]
    return found


def label_ticks(ax):
    """Track-label tick marks drawn on `ax`."""
    return [line for line in ax.lines if line.get_marker() == mp_markers.TICKLEFT]


def brackets(ax):
    """Track-group brackets drawn on `ax`: lines with arms pointing at the tracks."""
    return [line for line in ax.lines if line.get_marker() == mp_markers.TICKRIGHT]
