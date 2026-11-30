"""Profile-plot track stacks: `plot_profile(tracks=[...])` and the shorthand tracks.

Positions are measured in inches through the figure's transforms, down from the axes'
bottom edge, and checked again after the figure is resized.
"""

from __future__ import annotations

import numpy as np
import pytest

import rnavigate as rnav
from rnavigate import examples, styles
from tests.plots.track_helpers import (
    find_label,
    label_texts,
    label_ticks,
    line_y,
    mesh_y_extent,
    meshes,
    sequence_letters,
    text_y,
)

UNIT = 1 / 16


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


def _profile(sample, **kwargs):
    return rnav.plot_profile(
        [sample],
        profile="dmsmap",
        annotations=["spans", "sites"],
        domains="domains",
        colorbars=False,
        **kwargs,
    )


def _inches_below_axes(ax, display_y):
    return (ax.bbox.y0 - np.asarray(display_y)) / ax.figure.dpi


def _band_edges(ax):
    """Measured positions, in inches below the axes, of each track's artists."""
    (mesh,) = meshes(ax)
    domain = find_label(ax, "P1")
    return {
        "profile cells": sorted(_inches_below_axes(ax, mesh_y_extent(mesh))),
        "spans line": _inches_below_axes(ax, line_y(ax, "red")),
        "sites line": _inches_below_axes(ax, line_y(ax, "blue")),
        "domain names": [_inches_below_axes(ax, text_y(domain))],
        "letter centres": _inches_below_axes(
            ax, sorted({text_y(t) for t in sequence_letters(ax)})
        ),
    }


# Below the axes: the profile track (3 units), then one 2-unit track per annotation,
# domains (3), and sequence (2).
EXPECTED_EDGES = {
    "profile cells": [0, 3 * UNIT],
    "spans line": [4 * UNIT],
    "sites line": [6 * UNIT],
    "domain names": [8.5 * UNIT],
    "letter centres": [11 * UNIT],
}
STACK_IN = 12 * UNIT


@pytest.mark.parametrize(
    "resize", [None, {"height_ax_in": 4}, {"height_ax_in": 1, "width_ax_in": 3}]
)
def test_tracks_sit_under_the_bars_and_keep_their_size_in_inches(annotated, resize):
    plot = _profile(annotated, tracks=[{"profile": "dmsmap"}])
    if resize is not None:
        plot.set_figure_size(**resize)
    ax = plot.axes[0, 0]

    edges = _band_edges(ax)

    for name, expected in EXPECTED_EDGES.items():
        np.testing.assert_allclose(edges[name], expected, atol=1e-6, err_msg=name)


def test_a_profile_track_is_labelled_at_the_axes_left_edge(annotated):
    plot = _profile(annotated, tracks=[{"profile": "dmsmap"}])
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()

    label = find_label(ax, "SHAPE Reactivity")
    tick = next(
        t for t in label_ticks(ax) if t.get_ydata()[0] == label.get_position()[1]
    )
    assert _inches_below_axes(ax, text_y(label)) == pytest.approx(1.5 * UNIT)
    assert label.get_horizontalalignment() == "right"
    tick_x = tick.get_transform().transform(tick.get_xydata())[0, 0]
    assert tick_x == pytest.approx(ax.bbox.x0)
    assert label.get_window_extent().x1 < ax.bbox.x0


def test_shorthand_tracks_are_labelled_by_default(annotated):
    ax = _profile(annotated).axes[0, 0]

    assert _track_labels(ax) == ["spans", "sites", "domains", "sequence"]
    assert len(label_ticks(ax)) == 4


def test_track_labels_false_hides_every_label(annotated):
    plot = _profile(
        annotated,
        tracks=[{"profile": "dmsmap"}],
        plot_kwargs={"track_labels": False},
    )
    ax = plot.axes[0, 0]

    assert label_texts(ax) == ["P1", "P2"]
    assert label_ticks(ax) == []


def _track_labels(ax):
    return [text for text in label_texts(ax) if text not in ("P1", "P2")]


def _xtick_label_tops_in(ax):
    labels = [t for t in ax.get_xticklabels() if t.get_text()]
    return _inches_below_axes(ax, [t.get_window_extent().y1 for t in labels])


@pytest.mark.parametrize("resize", [None, {"height_ax_in": 4}])
def test_the_nucleotide_axis_sits_below_the_stack_and_the_stack_fits(annotated, resize):
    plot = rnav.plot_profile(
        [annotated, annotated],
        profile="dmsmap",
        annotations=["spans", "sites"],
        domains="domains",
        tracks=[{"profile": "dmsmap"}],
        colorbars=False,
    )
    if resize is not None:
        plot.set_figure_size(**resize)
    plot.fig.canvas.draw()
    top_ax, bottom_ax = plot.axes[:, 0]

    for ax in (top_ax, bottom_ax):
        assert min(_xtick_label_tops_in(ax)) > STACK_IN
    # the stack and nucleotide axis of the top row clear the next row's title
    top_axis = top_ax.xaxis.get_tightbbox(plot.fig.canvas.get_renderer())
    assert top_axis.y0 > bottom_ax.title.get_window_extent().y1
    # the bottom row's stack is inside the figure
    assert bottom_ax.bbox.y0 - STACK_IN * plot.fig.dpi > 0


def test_the_bars_profile_as_a_track_adds_no_second_colorbar(annotated):
    plot = _profile(annotated, tracks=[{"profile": "dmsmap"}])

    cmaps = [examples.tpp.data["dmsmap"].cmap, styles.get_nt_cmap()]
    assert len(plot.colorbars) == 2
    for cmap in cmaps:
        assert any(cmap.is_equivalent_to(colorbar) for colorbar in plot.colorbars)


def _cell_colors(plot):
    plot.fig.canvas.draw()
    return [meshes(ax)[0].get_facecolor() for ax in plot.axes.flat]


def _two_samples(rnasep_1, rnasep_2, tracks):
    return rnav.plot_profile(
        [rnasep_1, rnasep_2],
        profile="shapemap",
        tracks=tracks,
        colorbars=False,
    )


def test_per_sample_track_differs_per_axes_and_shared_track_does_not(
    rnasep_1, rnasep_2
):
    per_sample = _cell_colors(
        _two_samples(rnasep_1, rnasep_2, [{"profile": "shapemap"}])
    )
    shared = _cell_colors(
        _two_samples(rnasep_1, rnasep_2, [{"profile": "shapemap", "shared": True}])
    )

    assert not np.array_equal(per_sample[0], per_sample[1])
    np.testing.assert_array_equal(shared[0], per_sample[0])
    np.testing.assert_array_equal(shared[1], per_sample[0])


def test_without_tracks_the_shorthand_draws_the_same_data(annotated):
    ax = _profile(annotated).axes[0, 0]

    sequence = annotated.data["dmsmap"].sequence
    letters = [t.get_text() for t in ax.texts if len(t.get_text()) == 1]
    assert "".join(letters) == sequence
    assert len(line_y(ax, "red")) == 1
    assert len(line_y(ax, "blue")) == 1
    assert {"P1", "P2"} <= set(label_texts(ax))
    assert meshes(ax) == []


def test_bar_mode_annotations_add_nothing_to_the_stack(annotated):
    plot = _profile(annotated, annotations_mode="bar")
    ax = plot.axes[0, 0]

    assert _track_labels(ax) == ["domains", "sequence"]
    assert plot._track_stack_in() == pytest.approx(5 * UNIT)
    assert line_y(ax, "red") == []
