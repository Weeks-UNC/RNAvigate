"""Unit tests for rnavigate.data.colors."""

from __future__ import annotations

import numpy as np

from rnavigate.data.colors import ScalarMappable


def test_unnormalized_float_classes_index_the_colormap():
    """Classes become floats when alignment adds gaps; they must not be rescaled."""
    cmap = ScalarMappable(["#000000", "#ff0000", "#00ff00"], "none", values=None)
    floats = cmap.values_to_hexcolors(np.array([0.0, 1.0, 2.0]))
    integers = cmap.values_to_hexcolors(np.array([0, 1, 2]))
    assert list(floats) == list(integers)
