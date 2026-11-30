"""Track dictionaries on arc plots: `plot_arcs(tracks=[...])`.

Positions are measured in inches through the figure's transforms, up from the arc
baseline (y = 0).
"""

from __future__ import annotations

import matplotlib.colors as mp_colors
import matplotlib.markers as mp_markers
import matplotlib.patches as mp_patches
import numpy as np
import pytest
from matplotlib.collections import QuadMesh

import rnavigate as rnav
from rnavigate import data, examples, styles
from tests.plots.test_arc_tracks import (
    _inches_above_baseline,
    _letters,
    _line_y,
    _text_y,
)

UNIT = 1 / 16


def _meshes(ax):
    return [c for c in ax.collections if isinstance(c, QuadMesh)]


def _mesh_edges_in(ax, mesh):
    """The bottom and top of a profile track's cells, in inches above the baseline."""
    coordinates = mesh.get_coordinates().reshape(-1, 2)
    ys = mesh.get_transform().transform(coordinates)[:, 1]
    return _inches_above_baseline(ax, [ys.min(), ys.max()])


def _label(ax, text):
    (label,) = [t for t in ax.texts if t.get_text() == text]
    return label


def test_profile_track_sits_on_the_sequence_track_with_its_colorbar(tpp):
    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        structure="ss",
        tracks=[{"profile": "dmsmap"}],
        colorbars=False,
    )
    ax = plot.axes[0, 0]

    (mesh,) = _meshes(ax)
    np.testing.assert_allclose(
        _mesh_edges_in(ax, mesh), [2 * UNIT, 5 * UNIT], atol=1e-6
    )
    label = _label(ax, "SHAPE Reactivity")
    assert _inches_above_baseline(ax, _text_y(label)) == pytest.approx(3.5 * UNIT)
    assert any(
        tpp.data["dmsmap"].cmap.is_equivalent_to(cmap) for cmap in plot.colorbars
    )


def _blank_positions(plot):
    """Nucleotide positions whose profile-track cell is transparent, after drawing."""
    plot.fig.canvas.draw()
    (mesh,) = _meshes(plot.axes[0, 0])
    alpha = mesh.get_facecolor()[:, 3]
    assert set(alpha) <= {0, 1}
    return set(np.flatnonzero(alpha == 0) + 1)


@pytest.mark.parametrize(
    "profile, excluded",
    [
        ("dmsmap", set()),
        ({"profile": "dmsmap", "exclude_nts": [(10, 20)]}, set(range(10, 21))),
    ],
)
def test_profile_track_cells_are_blank_exactly_where_values_are_missing(
    tpp, profile, excluded
):
    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        tracks=[{"profile": profile}],
        colorbars=False,
    )

    raw = tpp.data["dmsmap"].data
    missing = set(raw.loc[raw["Norm_profile"].isna(), "Nucleotide"])
    assert missing
    assert _blank_positions(plot) == missing | excluded


@pytest.mark.parametrize(
    "tracks, message",
    [
        ({"profile": "dmsmap"}, "list of track dictionaries"),
        ("dmsmap", "list of track dictionaries"),
        (["dmsmap"], "list of track dictionaries"),
        ([{}], "exactly one type key"),
        ([{"profile": "dmsmap", "domains": "domains"}], "exactly one type key"),
        ([{"profile": "dmsmap", "cmap": "viridis"}], "Unknown key 'cmap'"),
        ([{"profile": "dmsmap", "height": 0}], "'height' must be a positive"),
        ([{"profile": "dmsmap", "height": -1}], "'height' must be a positive"),
        ([{"profile": "dmsmap", "height": True}], "'height' must be a positive"),
        ([{"profile": "dmsmap", "height": "2"}], "'height' must be a positive"),
        ([{"profile": "dmsmap", "shared": "yes"}], '"shared" must be True or False'),
        ([{"profile": "dmsmap", "font": {"size": 6}}], '"font" is not allowed'),
        ([{"annotations": "x", "font": {"size": 6}}], '"font" is not allowed'),
        ([{"sequence": True, "font": {"color": "red"}}], "font property 'color'"),
        ([{"sequence": True, "font": "bold"}], '"font" must be a dictionary'),
        ([{"gap": 1, "label": "space"}], "gap track takes only its height"),
        ([{"gap": 0}], "'gap' must be a positive"),
        ([{"gap": False}], "'gap' must be a positive"),
        ([{"sequence": "not_a_keyword"}], "did not resolve as a sequence"),
        ([{"sequence": 5}], "must be True \\(the plotting sequence\\)"),
        ([{"sequence": False}], "must be True \\(the plotting sequence\\)"),
        ([{"sequence": None}], "must be True \\(the plotting sequence\\)"),
        ([{"profile": None}], "got None"),
        ([{"profile": "ss"}], "ss is not"),
        ([{"profile": ["dmsmap"]}], "did not resolve to profile data"),
        ([{"annotations": []}], "did not resolve to annotations data"),
        ([{"profile": "dmsmap", "label": 5}], '"label" must be a string'),
        # shape errors are raised before any data keyword is resolved
        ([{"profile": "not_a_keyword", "cmap": "viridis"}], "Unknown key 'cmap'"),
        ([{"profile": "not_a_keyword"}, {"gap": 0}], "'gap' must be a positive"),
    ],
)
def test_invalid_tracks_raise_naming_the_problem(tpp, tracks, message):
    with pytest.raises(ValueError, match=message):
        rnav.plot_arcs(samples=[tpp], sequence="dmsmap", tracks=tracks)


def _cell_colors(plot):
    plot.fig.canvas.draw()
    return [_meshes(ax)[0].get_facecolor() for ax in plot.axes.flat]


def _two_samples(rnasep_1, rnasep_2, tracks):
    return rnav.plot_arcs(
        samples=[rnasep_1, rnasep_2],
        sequence="shapemap",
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


@pytest.fixture(scope="module")
def motif_sample(rnasep_1):
    """rnasep_1 with a "motif" annotation that rnasep_2 does not have."""
    return rnav.Sample(
        sample="motif_sample",
        inherit=rnasep_1,
        motif={
            "motif": "GNRA",
            "sequence": "shapemap",
            "name": "GNRA",
            "color": "red",
        },
    )


def test_missing_keyword_raises_only_for_samples_a_track_resolves_from(
    motif_sample, rnasep_2
):
    with pytest.raises(ValueError, match="motif not in"):
        _two_samples(motif_sample, rnasep_2, [{"annotations": "motif"}])

    plot = _two_samples(
        motif_sample, rnasep_2, [{"annotations": "motif", "shared": True}]
    )

    for ax in plot.axes.flat:
        assert [t.get_text() for t in ax.texts].count("GNRA") == 1


@pytest.fixture(scope="module")
def annotated():
    """TPP sample with a span annotation and a site annotation."""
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
    )


def _texts(ax):
    return [t.get_text() for t in ax.texts if len(t.get_text()) > 1]


@pytest.mark.parametrize(
    "kwargs, labels, centres",
    [
        ({"tracks": [{"annotations": ["spans", "sites"]}]}, ["spans, sites"], [1, 1]),
        ({"annotations": ["spans", "sites"]}, ["spans", "sites"], [3, 1]),
    ],
)
def test_an_annotations_dict_overlays_its_list_in_one_track(
    annotated, kwargs, labels, centres
):
    plot = rnav.plot_arcs(
        samples=[annotated],
        sequence="dmsmap",
        seqbar=False,
        colorbars=False,
        **kwargs,
    )
    ax = plot.axes[0, 0]

    assert _texts(ax) == labels
    np.testing.assert_allclose(
        _inches_above_baseline(ax, _line_y(ax, "red") + _line_y(ax, "blue")),
        np.array(centres) * UNIT,
        atol=1e-6,
    )


def test_a_sequence_dict_adds_a_second_sequence_track(tpp):
    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        tracks=[{"sequence": True}],
        colorbars=False,
    )
    ax = plot.axes[0, 0]

    rows = sorted({round(_text_y(t), 6) for t in _letters(ax)})
    np.testing.assert_allclose(
        _inches_above_baseline(ax, rows), [1 * UNIT, 3 * UNIT], atol=1e-6
    )
    letters_per_row = [
        "".join(t.get_text() for t in _letters(ax) if round(_text_y(t), 6) == row)
        for row in rows
    ]
    assert letters_per_row[0] == letters_per_row[1]
    assert _texts(ax) == ["sequence", "sequence"]


def _label_ticks(ax):
    return [line for line in ax.lines if line.get_marker() == mp_markers.TICKLEFT]


@pytest.mark.parametrize(
    "track, plot_kwargs, labels",
    [
        ({"profile": "dmsmap", "label": "DMS"}, None, ["DMS", "sequence"]),
        ({"profile": "dmsmap", "label": False}, None, ["sequence"]),
        ({"profile": "dmsmap", "label": None}, None, ["sequence"]),
        ({"profile": "dmsmap", "label": ""}, None, ["sequence"]),
        ({"profile": "dmsmap", "label": "DMS"}, {"track_labels": False}, []),
    ],
)
def test_labels_can_be_set_or_hidden(tpp, track, plot_kwargs, labels):
    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        tracks=[track],
        colorbars=False,
        plot_kwargs=plot_kwargs,
    )
    ax = plot.axes[0, 0]

    assert _texts(ax) == labels
    assert len(_label_ticks(ax)) == len(labels)


@pytest.mark.parametrize(
    "tracks, edges",
    [
        ([{"profile": "dmsmap", "height": 1.5}], [2, 3.5]),
        ([{"profile": "dmsmap"}, {"gap": 4}], [6, 9]),
        ([{"profile": "dmsmap"}, {"gap": 0.5}], [2.5, 5.5]),
        ([{"profile": "dmsmap", "height": np.int64(4)}], [2, 6]),
    ],
)
def test_height_and_gaps_are_in_track_height_units(tpp, tracks, edges):
    plot = rnav.plot_arcs(
        samples=[tpp], sequence="dmsmap", tracks=tracks, colorbars=False
    )
    plot.set_figure_size(width_ax_in=3)
    ax = plot.axes[0, 0]

    (mesh,) = _meshes(ax)
    np.testing.assert_allclose(
        _mesh_edges_in(ax, mesh), np.array(edges) * UNIT, atol=1e-6
    )


def test_font_styles_a_sequence_tracks_letters(tpp):
    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        seqbar=False,
        tracks=[{"sequence": True, "font": {"size": 8, "family": "serif"}}],
        colorbars=False,
    )

    letters = _letters(plot.axes[0, 0])
    assert letters
    assert {t.get_fontsize() for t in letters} == {8}
    assert {t.get_fontfamily()[0] for t in letters} == {"serif"}


def test_font_on_a_sequence_track_is_accepted_when_sequences_are_bars(tpp, monkeypatch):
    monkeypatch.setitem(styles.settings, "sequence_bar", "bars")

    plot = rnav.plot_arcs(
        samples=[tpp],
        sequence="dmsmap",
        seqbar=False,
        tracks=[{"sequence": True, "font": {"size": 8}}],
        colorbars=False,
    )

    assert _letters(plot.axes[0, 0]) == []


def test_every_axes_in_a_samples_row_gets_that_samples_stack(rnasep_1, rnasep_2):
    plot = rnav.plot_arcs(
        samples=[rnasep_1, rnasep_2],
        sequence="shapemap",
        interactions=[{"interactions": "ringmap"}, {"interactions": "pairmap"}],
        tracks=[{"profile": "shapemap"}],
        colorbars=False,
    )
    plot.fig.canvas.draw()

    colors = [[_meshes(ax)[0].get_facecolor() for ax in row] for row in plot.axes]
    for row in colors:
        np.testing.assert_array_equal(row[0], row[1])
    assert not np.array_equal(colors[0][0], colors[1][0])


@pytest.fixture(scope="module")
def mutant_sample(rnasep_1):
    """rnasep_1 with "mutant": ss_lit's sequence (266 nt, inside shapemap's 325 nt)
    with one substitution, at ss_lit position 51."""
    source = rnasep_1.data["ss_lit"].sequence
    mutant = source[:50] + ("A" if source[50] != "A" else "G") + source[51:]
    return rnav.Sample(
        sample="mutant_sample", inherit=rnasep_1, mutant=data.Sequence(mutant)
    )


def _expected_projection(source, target):
    """{plotting position: source nucleotide} for aligned positions, read column by
    column from the pairwise alignment strings."""
    alignment = data.SequenceAlignment(source, target)
    expected, position = {}, 0
    for nt1, nt2 in zip(alignment.alignment1, alignment.alignment2):
        if nt2 == "-":
            continue
        position += 1
        if nt1 != "-":
            expected[position] = nt1
    return expected


def _sequence_track_letters(ax):
    """{position: (letter, color)} of every sequence letter drawn on `ax`."""
    return {
        round(t.get_position()[0]): (t.get_text(), mp_colors.to_hex(t.get_color()))
        for t in _letters(ax)
    }


def _projected_plot(sample, value, **track_keys):
    return rnav.plot_arcs(
        samples=[sample],
        sequence="shapemap",
        seqbar=False,
        tracks=[{"sequence": value, **track_keys}],
        colorbars=False,
    )


def test_a_projected_sequence_track_shows_the_source_through_the_alignment(
    mutant_sample,
):
    plot = _projected_plot(mutant_sample, "mutant")

    mutant = mutant_sample.data["mutant"].sequence
    target = mutant_sample.data["shapemap"].sequence
    expected = _expected_projection(mutant, target)
    # the source is shorter: some plotting positions are unaligned
    assert 0 < len(expected) < len(target)
    # the substitution is aligned and differs from the plotting sequence
    mismatches = [i for i, nt in expected.items() if nt != target[i - 1]]
    assert len(mismatches) == 1
    ax = plot.axes[0, 0]
    assert _sequence_track_letters(ax) == {
        i: (nt, mp_colors.to_hex(styles.get_nt_color(nt))) for i, nt in expected.items()
    }
    # unaligned positions draw nothing: no placeholder characters either
    assert [t.get_text() for t in ax.texts if len(t.get_text()) == 1] == [
        letter for letter, _ in _sequence_track_letters(ax).values()
    ]


def test_a_string_and_a_data_object_project_like_the_keyword(mutant_sample):
    mutant = mutant_sample.data["mutant"]

    by_keyword, by_string, by_object = (
        _sequence_track_letters(_projected_plot(mutant_sample, value).axes[0, 0])
        for value in ("mutant", mutant.sequence, mutant)
    )

    assert by_keyword == by_string == by_object


@pytest.mark.parametrize(
    "value, track_keys, labels",
    [
        ("mutant", {}, ["mutant"]),
        ("string", {}, ["sequence"]),
        ("object", {}, ["sequence"]),
        ("mutant", {"label": "variant"}, ["variant"]),
        ("mutant", {"label": False}, []),
    ],
)
def test_a_projected_sequence_track_is_labelled_with_its_keyword(
    mutant_sample, value, track_keys, labels
):
    mutant = mutant_sample.data["mutant"]
    value = {"string": mutant.sequence, "object": mutant}.get(value, value)

    plot = _projected_plot(mutant_sample, value, **track_keys)

    assert _texts(plot.axes[0, 0]) == labels


def test_unaligned_positions_draw_no_bars(mutant_sample, monkeypatch):
    monkeypatch.setitem(styles.settings, "sequence_bar", "bars")

    plot = _projected_plot(mutant_sample, "mutant")

    expected = _expected_projection(
        mutant_sample.data["mutant"].sequence, mutant_sample.data["shapemap"].sequence
    )
    drawn = {
        round(bar.get_x() + bar.get_width() / 2)
        for bar in plot.axes[0, 0].patches
        if isinstance(bar, mp_patches.Rectangle) and bar.get_height() > 0
    }
    assert drawn == set(expected)
