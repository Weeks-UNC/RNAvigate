"""Arc-plot track stacks: 1/16-in track units, the top-panel lift, and labels.

Positions are measured in inches through the figure's transforms, up from the arc
baseline (y = 0), and checked again after the figure is resized.
"""

from __future__ import annotations

import inspect

import matplotlib.colors as mp_colors
import numpy as np
import pytest

import rnavigate as rnav
from rnavigate import examples, plots

UNIT = 1 / 16
LABELS = ["spans", "sites", "domains", "sequence"]


@pytest.fixture(scope="module")
def annotated():
    """TPP sample with a span annotation, a site annotation, and two domains."""
    return rnav.Sample(
        sample="annotated",
        inherit=examples.tpp,
        spans={
            "spans": [[5, 15], [40, 52]],
            "sequence": "dmsmap",
            "name": "spans",
            "color": "red",
        },
        sites={
            "sites": [20, 25, 61],
            "sequence": "dmsmap",
            "name": "sites",
            "color": "blue",
        },
        domains={
            "domains": [[1, 35], [36, 80]],
            "names": ["P1", "P2"],
            "colors": ["pink", "lightblue"],
            "sequence": "dmsmap",
        },
    )


def _arcs(sample, **kwargs):
    return rnav.plot_arcs(
        samples=[sample],
        sequence="dmsmap",
        structure="ss",
        annotations=["spans", "sites"],
        domains="domains",
        colorbars=False,
        **kwargs,
    )


def _inches_above_baseline(ax, display_y):
    baseline = ax.transData.transform((0, 0))[1]
    return (np.asarray(display_y) - baseline) / ax.figure.dpi


def _letters(ax):
    return [t for t in ax.texts if len(t.get_text()) == 1 and t.get_text() in "ACGU"]


def _text_y(text):
    return text.get_transform().transform(text.get_position())[1]


def _line_y(ax, color):
    """Display y of the annotation track lines drawn in `color`."""
    ys = set()
    for line in ax.lines:
        if line.get_linewidth() == 5 and mp_colors.same_color(line.get_color(), color):
            ys.update(line.get_transform().transform(line.get_xydata())[:, 1])
    return sorted(ys)


def _band_edges(ax):
    """Measured positions, in inches above the baseline, of each track's artists."""
    domain = next(
        p for p in ax.patches if mp_colors.same_color(p.get_facecolor(), "pink")
    )
    extent = domain.get_window_extent()
    return {
        "letter centres": _inches_above_baseline(
            ax, sorted({_text_y(t) for t in _letters(ax)})
        ),
        "domain box": _inches_above_baseline(ax, [extent.y0, extent.y1]),
        "sites line": _inches_above_baseline(ax, _line_y(ax, "blue")),
        "spans line": _inches_above_baseline(ax, _line_y(ax, "red")),
    }


def _lowest_top_arc_in(ax):
    collection = ax.collections[0]
    transform = collection.get_transform()
    ys = np.concatenate(
        [transform.transform(path.vertices)[:, 1] for path in collection.get_paths()]
    )
    return _inches_above_baseline(ax, ys.min())


# sequence 2 units, domains 3, then one 2-unit track per annotation
EXPECTED_EDGES = {
    "letter centres": [1 * UNIT],
    "domain box": [2 * UNIT, 5 * UNIT],
    "sites line": [6 * UNIT],
    "spans line": [8 * UNIT],
}


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 3}, {"width_ax_rel": 0.06}])
def test_tracks_keep_their_size_in_inches(annotated, resize):
    plot = _arcs(annotated)
    if resize is not None:
        plot.set_figure_size(**resize)
    ax = plot.axes[0, 0]

    edges = _band_edges(ax)

    for name, expected in EXPECTED_EDGES.items():
        np.testing.assert_allclose(edges[name], expected, atol=1e-6, err_msg=name)


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 3}, {"height_ax_in": 4}])
def test_top_panel_arcs_start_above_the_stack(annotated, resize):
    plot = _arcs(annotated)
    if resize is not None:
        plot.set_figure_size(**resize)

    ax = plot.axes[0, 0]
    assert _lowest_top_arc_in(ax) == pytest.approx(9 * UNIT)
    collection = ax.collections[0]
    highest = max(
        collection.get_transform().transform(path.vertices)[:, 1].max()
        for path in collection.get_paths()
    )
    assert highest <= ax.bbox.y1 + 1e-6
    # the top panel has as much room above the stack as the bottom panel below it
    top_panel_in = _inches_above_baseline(ax, ax.bbox.y1) - 9 * UNIT
    bottom_panel_in = -_inches_above_baseline(ax, ax.bbox.y0)
    assert top_panel_in == pytest.approx(bottom_panel_in)


def _label_texts(ax):
    return [t for t in ax.texts if t.get_text() in LABELS]


def test_track_labels_are_text_at_the_left_edge_not_y_ticks(annotated):
    plot = _arcs(annotated)
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()

    labels = _label_texts(ax)

    assert [t.get_text() for t in ax.get_yticklabels()] == []
    assert sorted(t.get_text() for t in labels) == sorted(LABELS)
    for text in labels:
        assert text.get_horizontalalignment() == "right"
        assert text.get_window_extent().x1 < ax.bbox.x0
    centres = {t.get_text(): _text_y(t) for t in labels}
    np.testing.assert_allclose(
        [_inches_above_baseline(ax, centres[name]) for name in LABELS],
        [8 * UNIT, 6 * UNIT, 3.5 * UNIT, 1 * UNIT],
        atol=1e-6,
    )


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 3}])
def test_left_margin_grows_to_fit_the_widest_label(annotated, resize):
    plot = _arcs(annotated)
    if resize is not None:
        plot.set_figure_size(**resize)
    plot.fig.canvas.draw()

    leftmost_in = (
        min(t.get_window_extent().x0 for t in _label_texts(plot.axes[0, 0]))
        / plot.fig.dpi
    )

    assert leftmost_in == pytest.approx(1.0, abs=1e-3)


def test_track_labels_false_removes_labels_and_their_margin(annotated):
    plot = _arcs(annotated, plot_kwargs={"track_labels": False})
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()

    assert _label_texts(ax) == []
    assert ax.bbox.x0 / plot.fig.dpi == pytest.approx(1.0)


def test_bar_mode_annotations_draw_bars_and_add_nothing_to_the_stack(annotated):
    plot = _arcs(annotated, annotation_mode="bar")
    ax = plot.axes[0, 0]

    site_lines = [
        line
        for line in ax.lines
        if line.get_linestyle() == ":"
        and mp_colors.same_color(line.get_color(), "blue")
    ]
    span_shades = [
        patch
        for patch in ax.patches
        if mp_colors.same_color(patch.get_facecolor()[:3], "red")
    ]
    assert len(site_lines) == 3
    assert len(span_shades) == 2
    assert _line_y(ax, "red") == [] and _line_y(ax, "blue") == []
    # sequence (2 units) and domains (3 units) only
    assert _lowest_top_arc_in(ax) == pytest.approx(5 * UNIT)


def test_ap_plot_data_has_no_track_height():
    assert "track_height" not in inspect.signature(plots.AP.plot_data).parameters


def _arcs_compare():
    return rnav.plot_arcs_compare(
        samples=[examples.rnasep_1, examples.rnasep_2],
        sequence="ss_pdb",
        structure="ss_pdb",
        colorbars=False,
    )


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 5}])
def test_arcs_compare_draws_its_alignment_in_a_three_eighths_inch_band(resize):
    plot = _arcs_compare()
    if resize is not None:
        plot.set_figure_size(**resize)
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()

    letter_rows = sorted({round(_text_y(t), 6) for t in _letters(ax)})
    (second_axis,) = [
        other for other in [*plot.fig.axes, *ax.child_axes] if other is not ax
    ]
    tick_marks = {
        tick.tick2line.get_transform().transform(tick.tick2line.get_xydata())[0, 1]
        for tick in second_axis.xaxis.get_major_ticks()
        if tick.tick2line.get_visible()
    }

    assert _lowest_top_arc_in(ax) == pytest.approx(6 * UNIT)
    np.testing.assert_allclose(
        _inches_above_baseline(ax, letter_rows), [1 * UNIT, 5 * UNIT], atol=1e-6
    )
    np.testing.assert_allclose(
        _inches_above_baseline(ax, sorted(tick_marks)), [6 * UNIT], atol=1e-6
    )
