"""Track-stack-only plots: `rnav.plot_tracks(samples, tracks)` and `plots.Tracks`.

Positions are measured in inches through the figure's transforms, and sizes are
checked again after the figure is resized.
"""

from __future__ import annotations

import pytest

import rnavigate as rnav
from rnavigate import examples, plots, styles
from tests.plots.track_helpers import (
    brackets,
    find_label,
    label_texts,
    mesh_y_extent,
    meshes,
    sequence_letters,
    text_y,
)

UNIT = 1 / 16


@pytest.fixture(scope="module")
def annotated():
    """TPP sample with a span annotation (which the plain TPP sample lacks)."""
    return rnav.Sample(
        sample="annotated",
        inherit=examples.tpp,
        spans={
            "spans": [[5, 15], [40, 52]],
            "sequence": "dmsmap",
            "name": "spans",
            "color": "red",
        },
    )


def _ax_height_in(plot):
    ax = plot.axes[0, 0]
    return ax.bbox.height / plot.fig.dpi


def _ax_width_in(plot):
    ax = plot.axes[0, 0]
    return ax.bbox.width / plot.fig.dpi


def _x(artist):
    """Display x of the left and right edges of an artist."""
    extent = artist.get_window_extent(artist.figure.canvas.get_renderer())
    return extent.x0, extent.x1


def test_two_samples_profile_tracks_sit_under_one_bracket(rnasep_1, rnasep_2):
    plot = rnav.plot_tracks([rnasep_1, rnasep_2], [{"profile": "shapemap"}])
    ax = plot.axes[0, 0]
    dpi = plot.fig.dpi

    assert isinstance(plot, plots.Tracks)
    assert plot.axes.shape == (1, 1)
    profile_tracks = sorted((mesh_y_extent(mesh) for mesh in meshes(ax)), reverse=True)
    assert len(profile_tracks) == 2
    for bottom, top in profile_tracks:
        assert (top - bottom) / dpi == pytest.approx(3 * UNIT)
    # the second sample's track directly below the first, the sequence below both
    assert profile_tracks[0][0] == pytest.approx(profile_tracks[1][1])
    letters = {text_y(letter) for letter in sequence_letters(ax)}
    (letter_y,) = {round(y, 6) for y in letters}
    assert (letter_y - ax.bbox.y0) / dpi == pytest.approx(UNIT)
    assert len(brackets(ax)) == 1
    assert label_texts(ax) == ["Example 1", "Example 2", "sequence", "SHAPE Reactivity"]
    # one colorbar for both samples' profiles, besides the sequence track's
    shape_cmaps = [
        cmap
        for cmap in plot.colorbars
        if cmap.is_equivalent_to(rnasep_1.data["shapemap"].cmap)
    ]
    assert len(shape_cmaps) == 1
    assert rnasep_2.data["shapemap"].cmap.is_equivalent_to(shape_cmaps[0])
    assert len(plot.colorbars) == 2
    assert any(cmap.is_equivalent_to(styles.get_nt_cmap()) for cmap in plot.colorbars)


def test_labels_sit_between_bracket_and_tracks_group_label_left_of_it(
    rnasep_1, rnasep_2
):
    plot = rnav.plot_tracks(
        [rnasep_1, rnasep_2], [{"profile": "shapemap"}], labels=["S1", "S2"]
    )
    ax = plot.axes[0, 0]
    (bracket,) = brackets(ax)
    bracket_x = bracket.get_transform().transform(bracket.get_xydata())[0, 0]
    bracket_ys = bracket.get_transform().transform(bracket.get_xydata())[:, 1]

    for sample_label in ("S1", "S2"):
        left, right = _x(find_label(ax, sample_label))
        assert bracket_x < left
        assert right < ax.bbox.x0
    group_label = find_label(ax, "SHAPE Reactivity")
    assert _x(group_label)[1] < bracket_x
    assert text_y(group_label) == pytest.approx(bracket_ys.mean())
    # the left margin fits the group label
    assert _x(group_label)[0] >= 0


def test_axes_is_as_tall_as_the_stack_and_0_03_in_per_nucleotide(rnasep_1, rnasep_2):
    plot = rnav.plot_tracks(
        [rnasep_1, rnasep_2], [{"profile": "shapemap"}, {"gap": 1.5}]
    )
    stack_in = (3 + 3 + 1.5 + 2) * UNIT

    assert _ax_height_in(plot) == pytest.approx(stack_in)
    assert _ax_width_in(plot) == pytest.approx(0.03 * 325)

    plot.set_figure_size(width_ax_in=4, top_in=2, bottom_in=2)

    assert _ax_height_in(plot) == pytest.approx(stack_in)
    assert _ax_width_in(plot) == pytest.approx(4)
    (bottom, top) = sorted(mesh_y_extent(meshes(plot.axes[0, 0])[0]))
    assert (top - bottom) / plot.fig.dpi == pytest.approx(3 * UNIT)


def test_width_follows_the_region(rnasep_1):
    plot = rnav.plot_tracks([rnasep_1], [{"profile": "shapemap"}], region=[11, 110])

    assert _ax_width_in(plot) == pytest.approx(0.03 * 100)


def test_group_by_sample_labels_groups_by_sample(rnasep_1, rnasep_2):
    plot = rnav.plot_tracks(
        [rnasep_1, rnasep_2],
        [{"profile": "shapemap"}, {"sequence": True, "label": "seq"}],
        labels=["S1", "S2"],
        group_by="sample",
        seqbar=False,
    )
    ax = plot.axes[0, 0]

    assert len(brackets(ax)) == 2
    texts = label_texts(ax)
    assert texts.count("SHAPE Reactivity") == 2
    assert texts.count("seq") == 2
    lines = brackets(ax)
    for group_label, line in zip(["S1", "S2"], lines):
        bracket_x = line.get_transform().transform(line.get_xydata())[0, 0]
        assert _x(find_label(ax, group_label))[1] < bracket_x


def test_one_sample_has_no_bracket_and_joined_labels(rnasep_1):
    plot = rnav.plot_tracks([rnasep_1], [{"profile": "shapemap"}], labels=["S1"])
    ax = plot.axes[0, 0]

    assert brackets(ax) == []
    assert label_texts(ax) == ["SHAPE Reactivity: S1", "sequence"]


def test_track_labels_false_hides_labels_and_brackets(rnasep_1, rnasep_2):
    plot = rnav.plot_tracks(
        [rnasep_1, rnasep_2],
        [{"profile": "shapemap"}],
        plot_kwargs={"track_labels": False},
    )
    ax = plot.axes[0, 0]

    assert label_texts(ax) == []
    assert brackets(ax) == []


def test_sequence_defaults_to_the_first_profile_track(rnasep_1):
    plot = rnav.plot_tracks(
        [rnasep_1],
        [{"sequence": True}, {"profile": {"profile": "shapemap"}}],
        seqbar=False,
    )
    ax = plot.axes[0, 0]

    drawn = "".join(letter.get_text() for letter in sequence_letters(ax))
    sequence = rnasep_1.data["shapemap"].sequence
    assert drawn == "".join(nt for nt in sequence if nt in "ACGU")


def test_shorthand_tracks_come_from_the_first_sample_only(annotated, tpp):
    plot = rnav.plot_tracks(
        [annotated, tpp], [{"profile": "dmsmap"}], annotations=["spans"]
    )

    texts = label_texts(plot.axes[0, 0])
    assert texts.count("spans") == 1
    assert texts.index("spans") == texts.index("sequence") - 1


@pytest.mark.parametrize("tracks", [[], None, {"profile": "shapemap"}])
def test_tracks_must_be_a_non_empty_list(rnasep_1, tracks):
    with pytest.raises(ValueError, match="non-empty list of track dictionaries"):
        rnav.plot_tracks([rnasep_1], tracks)


@pytest.mark.parametrize("key", ["rows", "cols"])
def test_rows_and_cols_are_not_allowed(rnasep_1, key):
    with pytest.raises(ValueError, match=f"{key!r} is not allowed"):
        rnav.plot_tracks([rnasep_1], [{"profile": "shapemap"}], plot_kwargs={key: 1})


def test_an_unknown_group_by_raises(rnasep_1):
    with pytest.raises(ValueError, match='group_by must be "track" or "sample"'):
        rnav.plot_tracks([rnasep_1], [{"profile": "shapemap"}], group_by="tracks")


def test_no_profile_track_and_no_sequence_raises(rnasep_1):
    with pytest.raises(ValueError, match="needs a plotting sequence"):
        rnav.plot_tracks([rnasep_1], [{"sequence": True}])


def test_an_explicit_sequence_needs_no_profile_track(rnasep_1):
    plot = rnav.plot_tracks([rnasep_1], [{"sequence": True}], sequence="shapemap")

    assert isinstance(plot, plots.Tracks)
