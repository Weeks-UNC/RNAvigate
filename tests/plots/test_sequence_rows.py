"""The SM and alignment plots draw their sequence rows in the sequence-track look:
letters centered vertically in their row."""

from __future__ import annotations

import numpy as np
import pytest

import rnavigate as rnav


def _letters(fig):
    return [
        text
        for ax in fig.axes
        for text in ax.texts
        if len(text.get_text()) == 1 and text.get_text() in "ACGU"
    ]


def _display_y(text):
    return text.get_transform().transform(text.get_position())[1]


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 8}])
def test_shapemapper_letters_are_centered_in_a_two_unit_band_inside_the_axes(
    rnasep_1, resize
):
    plot = rnav.plot_shapemapper(rnasep_1, profile="shapemap")
    if resize is not None:
        plot.set_figure_size(**resize)
    letters = _letters(plot.fig)
    ax = letters[0].axes

    letter_y = np.array([_display_y(t) for t in letters])
    above_axes_bottom_in = (letter_y - ax.bbox.y0) / plot.fig.dpi

    assert {t.get_verticalalignment() for t in letters} == {"center"}
    # a 2-unit (1/8-in) band on the axes' bottom edge, clear of the x tick marks
    np.testing.assert_allclose(above_axes_bottom_in, 1 / 16, atol=1e-6)


def test_alignment_letters_are_centered_in_their_rows(rnasep_1, tpp):
    plot = rnav.plot_alignment(data1=(rnasep_1, "ss_pdb"), data2=(tpp, "ss"))
    letters = _letters(plot.fig)
    ax = plot.axes[0, 0]

    rows = sorted(
        {
            round(ax.transData.inverted().transform((0, _display_y(t)))[1], 6)
            for t in letters
        }
    )

    assert {t.get_verticalalignment() for t in letters} == {"center"}
    # the band runs from -5 to 5 in data units, in three equal rows
    np.testing.assert_allclose(rows, [-5 + 5 / 3, 5 - 5 / 3], atol=1e-6)
