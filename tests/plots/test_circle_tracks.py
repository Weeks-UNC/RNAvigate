"""Circle-plot track stacks: `plot_circle(annotations=[...])` as annotation tracks.

Radii are measured in inches through the figure's transforms, out from the ring's
centreline, and checked again after the figure is resized.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest

import rnavigate as rnav
from rnavigate import data, examples, plots
from rnavigate.plots.track_stack import TrackStack
from tests.plots.track_helpers import line_y

UNIT = 1 / 16


@pytest.fixture(scope="module")
def annotated():
    """TPP sample with one annotation of each type."""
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
        group={
            "group": [30, 33, 37],
            "sequence": "dmsmap",
            "name": "group",
            "color": "green",
        },
        primers={
            "primers": [[3, 18], [70, 56]],
            "sequence": "dmsmap",
            "name": "primers",
            "color": "orange",
        },
    )


def _circle(sample, **kwargs):
    return rnav.plot_circle(
        [sample], sequence="dmsmap", structure="ss", colorbars=False, **kwargs
    )


def _ring_radius(sample):
    return data.SequenceCircle(sample.data["dmsmap"], gap=30).radius


def _radius_in(ax, display_points):
    """Distance of display points from the circle's centre, in inches."""
    centre = ax.transData.transform((0, 0))
    points = np.atleast_2d(display_points)
    return np.hypot(*(points - centre).T) / ax.figure.dpi


def _ring_in(ax, ring):
    return _radius_in(ax, ax.transData.transform((0, ring)))[0]


def _line_radii_in(ax, color, ring):
    """Radii of the annotation track lines in `color`, in inches out from the ring."""
    radii = set()
    for line in ax.lines:
        if line.get_linewidth() == 5 and line.get_color() == color:
            path = line.get_transform().transform(line.get_xydata())
            radii.update(np.round(_radius_in(ax, path) - _ring_in(ax, ring), 9))
    return sorted(radii)


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 3, "height_ax_in": 3}])
def test_span_and_group_annotations_are_tracks_outside_the_ring(annotated, resize):
    plot = _circle(annotated, annotations=["spans", "group"])
    if resize is not None:
        plot.set_figure_size(**resize)
    plot.fig.canvas.draw()
    ax = plot.axes[0, 0]
    ring = _ring_radius(annotated)

    # 1 unit of space, then spans (2 units), then group (2 units): track centres
    np.testing.assert_allclose(_line_radii_in(ax, "red", ring), [2 * UNIT])
    np.testing.assert_allclose(_line_radii_in(ax, "green", ring), [4 * UNIT])
    # 1 unit of space between the outermost track and the spine
    spine_in = _radius_in(ax, ax.transData.transform((0, ax.get_rmax())))[0]
    assert spine_in - _ring_in(ax, ring) == pytest.approx(6 * UNIT)


def test_tracks_keep_their_radial_size_across_resizes(annotated):
    plot = _circle(annotated, annotations=["spans", "group"])
    ax = plot.axes[0, 0]
    ring = _ring_radius(annotated)
    sizes = []
    for width in (3, 6):
        plot.set_figure_size(width_ax_in=width, height_ax_in=width)
        plot.fig.canvas.draw()
        sizes.append(
            _line_radii_in(ax, "green", ring)[0] - _line_radii_in(ax, "red", ring)[0]
        )
    np.testing.assert_allclose(sizes, [2 * UNIT, 2 * UNIT])


def test_the_ring_keeps_its_default_radius_and_the_axes_grow(annotated):
    plain = _circle(annotated)
    tracked = _circle(annotated, annotations=["spans", "group"])
    ring = _ring_radius(annotated)

    plain_ring = _ring_in(plain.axes[0, 0], ring)
    assert _ring_in(tracked.axes[0, 0], ring) == pytest.approx(plain_ring)
    assert plain_ring == pytest.approx(ring * 0.035)
    plain_width = plain.axes[0, 0].bbox.width / plain.fig.dpi
    tracked_width = tracked.axes[0, 0].bbox.width / tracked.fig.dpi
    expected = 2 * (ring * 0.035 + 6 * UNIT)
    assert tracked_width == pytest.approx(expected)
    assert plain_width == pytest.approx(2 * plain.axes[0, 0].get_rmax() * 0.035)


def test_every_annotation_type_draws(annotated):
    plot = _circle(annotated, annotations=["spans", "sites", "group", "primers"])
    ax = plot.axes[0, 0]
    ring = _ring_radius(annotated)

    for color, units in [("red", 2), ("blue", 4), ("green", 6)]:
        np.testing.assert_allclose(_line_radii_in(ax, color, ring), [units * UNIT])
    assert len(ax.patches) == 2  # one arrowhead per primer


def _chords_and_ring(ax):
    (chords,) = [c for c in ax.collections if len(c.get_paths()) > 1 and c.get_paths()]
    nucleotides = [c for c in ax.collections if c is not chords]
    return (
        [path.vertices for path in chords.get_paths()],
        [c.get_offsets() for c in nucleotides],
    )


def test_chords_and_ring_are_unchanged_by_tracks(annotated):
    plain = _chords_and_ring(_circle(annotated).axes[0, 0])
    tracked = _chords_and_ring(
        _circle(annotated, annotations=["spans", "group"]).axes[0, 0]
    )

    for before, after in zip(plain, tracked):
        assert len(before) == len(after)
        for a, b in zip(before, after):
            np.testing.assert_array_equal(a, b)


def test_labels_sit_in_the_opening_and_can_be_hidden(annotated):
    plot = _circle(annotated, annotations=["spans", "group"])
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()
    ring = _ring_radius(annotated)
    centre_x = ax.transData.transform((0, 0))[0]

    for name, units in [("spans", 2), ("group", 4)]:
        (label,) = [t for t in ax.texts if t.get_text() == name]
        x, y = label.get_transform().transform(label.get_position())
        assert x == pytest.approx(centre_x)
        assert y > ax.transData.transform((0, 0))[1]
        assert _radius_in(ax, (x, y))[0] - _ring_in(ax, ring) == pytest.approx(
            units * UNIT
        )
        assert label.get_rotation() == 0
        assert label.get_horizontalalignment() == "center"

    hidden = _circle(
        annotated,
        annotations=["spans", "group"],
        plot_kwargs={"track_labels": False},
    )
    assert [t.get_text() for t in hidden.axes[0, 0].texts] == []


def test_outward_tick_marks_at_nt_ticks(tpp):
    plot = rnav.plot_circle([tpp], sequence="ss", structure="ss", nt_ticks=(20, 5))
    ax = plot.axes[0, 0]
    plot.fig.canvas.draw()
    seq_circle = data.SequenceCircle(tpp.data["ss"], gap=30)
    theta = seq_circle.data.set_index("Nucleotide")["Theta"]

    def expected(gap):
        return theta[[n for n in theta.index if n == 1 or n % gap == 0]].to_numpy()

    major = ax.xaxis.get_ticklocs()
    minor = ax.xaxis.get_ticklocs(minor=True)
    np.testing.assert_allclose(sorted(major), sorted(expected(20)))
    # matplotlib leaves out minor ticks where there is a major tick
    np.testing.assert_allclose(
        sorted(np.concatenate([major, minor])), sorted(expected(5))
    )
    for which, ticks, locations in [
        ("major", ax.xaxis.get_major_ticks(), major),
        ("minor", ax.xaxis.get_minor_ticks(), minor),
    ]:
        for tick in ticks[: len(locations)]:
            assert tick.tick2line.get_visible()
            assert not tick.tick1line.get_visible()
            assert tick._tickdir == "out"
            size = plt.rcParams[f"xtick.{which}.size"]
            assert tick.tick2line.get_markersize() == size


def test_plot_annotation_circle_is_gone():
    assert not hasattr(plots, "plot_annotation_circle")
    assert hasattr(plots, "plot_annotation_track_circle")


def test_a_too_small_axes_raises(annotated):
    plot = _circle(annotated, annotations=["spans", "group"])
    with pytest.raises(ValueError, match="no room for the ring"):
        plot.set_figure_size(width_ax_in=0.5, height_ax_in=0.5)


# ---------------------------------------------------------------------------
# TrackStack.draw_circular
# ---------------------------------------------------------------------------


def _polar_ax():
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    return ax


def test_draw_circular_radial_order_and_spaces(annotated):
    sequence = annotated.data["dmsmap"]
    seq_circle = data.SequenceCircle(sequence, gap=30)
    ax = _polar_ax()
    ax.set_rmax(seq_circle.radius * 2)
    stack = TrackStack(
        [{"annotations": annotated.data["group"]}, {"gap": 3}],
        annotations=[annotated.data["spans"]],
    )

    labels = stack.draw_circular(ax, seq_circle)
    ax.figure.canvas.draw()

    ring = seq_circle.radius
    # shorthand nearest the ring, after 1 unit; then the gap; then the dictionary
    np.testing.assert_allclose(_line_radii_in(ax, "red", ring), [2 * UNIT])
    np.testing.assert_allclose(_line_radii_in(ax, "green", ring), [7 * UNIT])
    assert [label.get_text() for label in labels] == ["group", "spans"]
    assert stack.circular_units == stack.total_units + 2 == 9
    assert TrackStack(None).circular_units == 0
    assert line_y(ax, "red")  # the helper finds the lines too
    plt.close(ax.figure)


def test_draw_circular_draws_every_track_type(annotated):
    seq_circle = data.SequenceCircle(annotated.data["dmsmap"], gap=30)
    ax = _polar_ax()
    stack = TrackStack(
        [
            {"profile": annotated.data["dmsmap"]},
            {"domains": annotated.data["spans"]},
            {"sequence": annotated.data["dmsmap"].sequence},
        ]
    )

    labels = stack.draw_circular(ax, seq_circle)
    ax.figure.canvas.draw()

    assert len(ax.collections) == 1 and len(ax.patches) == 2
    assert [label.get_text() for label in labels][-1] == "sequence"
    plt.close(ax.figure)
