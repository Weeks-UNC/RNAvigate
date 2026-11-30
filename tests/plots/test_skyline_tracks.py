"""Skyline-plot track stacks: `plot_skyline(tracks=[...], group_by=...)`.

Every sample's tracks are drawn once, grouped as on `plot_tracks`, below the
overlaid lines. Positions are measured in inches through the figure's transforms,
down from the axes' bottom edge, and checked again after the figure is resized.
"""

from __future__ import annotations

import inspect

import matplotlib.pyplot as plt
import numpy as np
import pytest

import rnavigate as rnav
from rnavigate import examples, plots
from tests.plots.track_helpers import (
    brackets,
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


def _skyline(samples, **kwargs):
    kwargs = {
        "profile": "dmsmap",
        "annotations": ["spans", "sites"],
        "domains": "domains",
        "colorbars": False,
    } | kwargs
    return rnav.plot_skyline(samples, **kwargs)


def _inches_below_axes(ax, display_y):
    return (ax.bbox.y0 - np.asarray(display_y)) / ax.figure.dpi


def _x(artist):
    """Display x of the left and right edges of an artist."""
    extent = artist.get_window_extent(artist.figure.canvas.get_renderer())
    return extent.x0, extent.x1


def _two_sample_plot(annotated, **kwargs):
    return _skyline(
        [annotated, annotated],
        labels=["S1", "S2"],
        tracks=[{"profile": "dmsmap"}],
        **kwargs,
    )


def test_one_profile_track_per_sample_under_one_bracket(annotated):
    plot = _two_sample_plot(annotated)
    ax = plot.axes[0, 0]

    assert isinstance(plot, plots.Skyline)
    profile_tracks = sorted(
        (sorted(_inches_below_axes(ax, mesh_y_extent(mesh))) for mesh in meshes(ax))
    )
    np.testing.assert_allclose(profile_tracks, [[0, 3 * UNIT], [3 * UNIT, 6 * UNIT]])
    assert len(brackets(ax)) == 1
    # sample labels in plain text, then the shorthand, then the group label
    assert [t for t in label_texts(ax) if t not in ("P1", "P2")] == [
        "S1",
        "S2",
        "spans",
        "sites",
        "domains",
        "sequence",
        "SHAPE Reactivity",
    ]
    # plain text, not line-colored
    for sample_label in ("S1", "S2"):
        color = find_label(ax, sample_label).get_color()
        assert color == plt.rcParams["text.color"]
        legend_colors = [t.get_color() for t in ax.get_legend().get_texts()]
        assert color not in legend_colors
    # the shorthand tracks are drawn once, below the profile tracks
    assert _inches_below_axes(ax, line_y(ax, "red")) == pytest.approx([7 * UNIT])
    assert _inches_below_axes(ax, line_y(ax, "blue")) == pytest.approx([9 * UNIT])
    letters = {round(text_y(t), 6) for t in sequence_letters(ax)}
    assert _inches_below_axes(ax, list(letters)) == pytest.approx([14 * UNIT])


def test_group_label_sits_left_of_the_bracket_and_the_margin_fits_it(annotated):
    plot = _two_sample_plot(annotated)
    ax = plot.axes[0, 0]
    (bracket,) = brackets(ax)
    bracket_x = bracket.get_transform().transform(bracket.get_xydata())[0, 0]

    for sample_label in ("S1", "S2"):
        left, right = _x(find_label(ax, sample_label))
        assert bracket_x < left
        assert right < ax.bbox.x0
    group_label = find_label(ax, "SHAPE Reactivity")
    assert _x(group_label)[1] < bracket_x
    assert _x(group_label)[0] >= 0


def test_group_by_sample_regroups_by_sample(annotated):
    plot = _skyline(
        [annotated, annotated],
        labels=["S1", "S2"],
        tracks=[{"profile": "dmsmap"}, {"sequence": True, "label": "seq"}],
        group_by="sample",
    )
    ax = plot.axes[0, 0]

    assert len(brackets(ax)) == 2
    texts = label_texts(ax)
    assert texts.count("SHAPE Reactivity") == 2
    assert texts.count("seq") == 2
    for group_label, line in zip(["S1", "S2"], brackets(ax)):
        bracket_x = line.get_transform().transform(line.get_xydata())[0, 0]
        assert _x(find_label(ax, group_label))[1] < bracket_x


def test_an_unknown_group_by_raises(annotated):
    with pytest.raises(ValueError, match="group_by"):
        _two_sample_plot(annotated, group_by="nucleotide")


STACK_IN = 15 * UNIT  # 2 profile tracks, 2 annotations, domains, sequence


@pytest.mark.parametrize(
    "resize", [None, {"height_ax_in": 4}, {"height_ax_in": 1, "width_ax_in": 3}]
)
def test_tracks_keep_their_size_and_fit_in_the_bottom_margin(annotated, resize):
    plot = _two_sample_plot(annotated)
    plot.set_figure_size()
    if resize is not None:
        plot.set_figure_size(**resize)
    plot.fig.canvas.draw()
    ax = plot.axes[0, 0]

    for mesh in meshes(ax):
        bottom, top = sorted(_inches_below_axes(ax, mesh_y_extent(mesh)))
        assert top - bottom == pytest.approx(3 * UNIT)
    assert plot._track_stack_in() == pytest.approx(STACK_IN)
    # the nucleotide axis is below the stack, and the stack is inside the figure
    tick_labels = [t for t in ax.get_xticklabels() if t.get_text()]
    tops = _inches_below_axes(ax, [t.get_window_extent().y1 for t in tick_labels])
    assert min(tops) > STACK_IN
    assert ax.bbox.y0 / plot.fig.dpi > STACK_IN
    assert ax.xaxis.get_tightbbox(plot.fig.canvas.get_renderer()).y0 >= 0


def test_without_tracks_the_shorthand_draws_the_same_data_with_labels(annotated):
    ax = _skyline([annotated, annotated]).axes[0, 0]

    sequence = annotated.data["dmsmap"].sequence
    letters = [t.get_text() for t in ax.texts if len(t.get_text()) == 1]
    assert "".join(letters) == sequence
    assert len(line_y(ax, "red")) == 1
    assert len(line_y(ax, "blue")) == 1
    assert meshes(ax) == []
    assert brackets(ax) == []
    labels = [t for t in label_texts(ax) if t not in ("P1", "P2")]
    assert labels == ["spans", "sites", "domains", "sequence"]
    assert len(label_ticks(ax)) == 4


def test_track_labels_false_hides_labels_and_brackets(annotated):
    plot = _two_sample_plot(annotated, plot_kwargs={"track_labels": False})
    ax = plot.axes[0, 0]

    assert label_texts(ax) == ["P1", "P2"]
    assert label_ticks(ax) == []
    assert brackets(ax) == []


def test_bar_mode_annotations_add_nothing_to_the_stack(annotated):
    plot = _skyline([annotated], annotations_mode="bar")
    ax = plot.axes[0, 0]

    assert [t for t in label_texts(ax) if t not in ("P1", "P2")] == [
        "domains",
        "sequence",
    ]
    assert plot._track_stack_in() == pytest.approx(5 * UNIT)
    assert line_y(ax, "red") == []
    assert len(ax.patches) > 0


def test_plot_data_draws_lines_only_and_plot_tracks_draws_the_stack(annotated):
    parameters = inspect.signature(plots.Skyline.plot_data).parameters
    for argument in ("annotations", "domains", "tracks", "seqbar", "annotations_mode"):
        assert argument not in parameters

    profile = annotated.data["dmsmap"]
    plot = plots.Skyline(num_samples=1, nt_length=profile.length)
    plot.plot_data(profile=profile, label="S1")
    ax = plot.axes[0, 0]
    assert len(ax.texts) == 0
    assert plot._track_stack_in() == 0

    plot.plot_tracks([[]], ["S1"], sequence=profile.sequence)
    assert label_texts(ax) == ["sequence"]
    assert plot._track_stack_in() == pytest.approx(2 * UNIT)
