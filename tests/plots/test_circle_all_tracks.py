"""`plot_circle(tracks=[...])`: every track type drawn around the ring.

Radii are measured in inches through the figure's transforms, out from the ring's
centreline, and checked again after the figure is resized.
"""

from __future__ import annotations

import matplotlib.colors as mp_colors
import matplotlib.pyplot as plt
import numpy as np
import pytest

import rnavigate as rnav
from rnavigate import data, examples, plots, styles
from tests.plots.track_helpers import find_label, sequence_letters

UNIT = 1 / 16


@pytest.fixture(scope="module")
def tpp_domains():
    """TPP sample with two domains."""
    return rnav.Sample(
        sample="tpp_domains",
        inherit=examples.tpp,
        domains={
            "domains": [[1, 35], [36, 80]],
            "names": ["P1", "P2"],
            "colors": ["pink", "lightblue"],
            "sequence": "dmsmap",
        },
    )


def _circle(samples, **kwargs):
    if not isinstance(samples, list):
        samples = [samples]
    kwargs = {"colorbars": False} | kwargs
    return rnav.plot_circle(samples, sequence="dmsmap", structure="ss", **kwargs)


def _ring(sample):
    return data.SequenceCircle(sample.data["dmsmap"], gap=30).radius


def _radii_in(ax, ring, vertices, transform):
    """Radii of (theta, r) vertices, in inches out from the ring's centreline."""
    centre = ax.transData.transform((0, 0))
    points = transform.transform(vertices)
    ring_in = np.hypot(*(ax.transData.transform((0, ring)) - centre))
    return (np.hypot(*(points - centre).T) - ring_in) / ax.figure.dpi


def _cell_collection(ax):
    (collection,) = [c for c in ax.collections if type(c).__name__ == "PolyCollection"]
    return collection


def _extent_in(ax, ring, collection):
    vertices = np.concatenate([p.vertices for p in collection.get_paths()])
    radii = _radii_in(ax, ring, vertices, collection.get_transform())
    return radii.min(), radii.max()


TRACKS = [
    {"profile": "dmsmap"},
    {"sequence": True},
    {"domains": "domains"},
    {"gap": 2},
]


@pytest.mark.parametrize("resize", [None, {"width_ax_in": 3, "height_ax_in": 3}])
def test_tracks_draw_outside_the_ring_first_dictionary_farthest(tpp_domains, resize):
    plot = _circle(tpp_domains, tracks=TRACKS[:3])
    if resize is not None:
        plot.set_figure_size(**resize)
    plot.fig.canvas.draw()
    ax = plot.axes[0, 0]
    ring = _ring(tpp_domains)

    # nearest the ring is the last dictionary: 1 unit of space, then domains (3),
    # sequence (2) and profile (3)
    domain_patch = next(
        p for p in ax.patches if mp_colors.same_color(p.get_facecolor(), "pink")
    )
    vertices = domain_patch.get_path().vertices
    radii = _radii_in(ax, ring, vertices, domain_patch.get_transform())
    np.testing.assert_allclose(
        [radii.min(), radii.max()], [1 * UNIT, 4 * UNIT], atol=1e-6
    )
    letters = sequence_letters(ax)
    # sequence_letters skips lowercase nucleotides
    assert len(letters) == sum(
        nt in "ACGU" for nt in tpp_domains.data["dmsmap"].sequence
    )
    letter_radius = _radii_in(
        ax, ring, np.array([letters[0].get_position()]), letters[0].get_transform()
    )
    assert letter_radius[0] == pytest.approx(5 * UNIT)
    low, high = _extent_in(ax, ring, _cell_collection(ax))
    np.testing.assert_allclose([low, high], [6 * UNIT, 9 * UNIT], atol=1e-6)
    # 1 unit of space between the outermost track and the spine
    spine_in = _radii_in(ax, ring, np.array([[0, ax.get_rmax()]]), ax.transData)[0]
    assert spine_in == pytest.approx(10 * UNIT)


def test_a_gap_track_adds_radial_space(tpp_domains):
    plot = _circle(tpp_domains, tracks=[{"profile": "dmsmap"}, {"gap": 2}])
    plot.fig.canvas.draw()
    ax = plot.axes[0, 0]
    low, high = _extent_in(ax, _ring(tpp_domains), _cell_collection(ax))
    np.testing.assert_allclose([low, high], [3 * UNIT, 6 * UNIT], atol=1e-6)
    spine_in = _radii_in(
        ax, _ring(tpp_domains), np.array([[0, ax.get_rmax()]]), ax.transData
    )[0]
    assert spine_in == pytest.approx(7 * UNIT)


def test_annotations_are_nearest_the_ring(tpp_domains):
    plot = _circle(
        rnav.Sample(
            sample="a",
            inherit=tpp_domains,
            spans={
                "spans": [[5, 15]],
                "sequence": "dmsmap",
                "name": "spans",
                "color": "red",
            },
        ),
        tracks=[{"profile": "dmsmap"}],
        annotations=["spans"],
    )
    plot.fig.canvas.draw()
    ax = plot.axes[0, 0]
    ring = _ring(tpp_domains)
    (line,) = [ln for ln in ax.lines if ln.get_linewidth() == 5]
    path = line.get_transform().transform(line.get_xydata())
    centre = ax.transData.transform((0, 0))
    ring_in = np.hypot(*(ax.transData.transform((0, ring)) - centre))
    annotation_in = (np.hypot(*(path - centre).T) - ring_in) / plot.fig.dpi
    np.testing.assert_allclose(annotation_in, 2 * UNIT, atol=1e-6)
    low, _ = _extent_in(ax, ring, _cell_collection(ax))
    assert low == pytest.approx(3 * UNIT)


def test_track_thickness_is_unchanged_across_resizes(tpp_domains):
    plot = _circle(tpp_domains, tracks=[{"profile": "dmsmap", "height": 4}])
    ax = plot.axes[0, 0]
    ring = _ring(tpp_domains)
    for width in (3, 6, 3):
        plot.set_figure_size(width_ax_in=width, height_ax_in=width)
        plot.fig.canvas.draw()
        low, high = _extent_in(ax, ring, _cell_collection(ax))
        assert high - low == pytest.approx(4 * UNIT)


def test_profile_cells_are_blank_exactly_where_values_are_nan(tpp_domains):
    profile = tpp_domains.data["dmsmap"]
    plot = _circle(tpp_domains, tracks=[{"profile": "dmsmap"}], colorbars=True)
    plot.fig.canvas.draw()
    colors = _cell_collection(plot.axes[0, 0]).get_facecolor()

    nan = profile.get_plotting_dataframe()["Values"].isna().to_numpy()
    assert nan.any() and not nan.all()
    np.testing.assert_array_equal(colors[:, 3] == 0, nan)
    assert any(profile.cmap.is_equivalent_to(cmap) for cmap in plot.colorbars)


def _rotation_matches_circle(text, theta):
    return np.isclose(np.mod(text.get_rotation(), 360), np.mod(-np.degrees(theta), 360))


def test_sequence_letters_follow_the_circle_and_are_never_flipped(tpp_domains):
    plot = _circle(tpp_domains, tracks=[{"sequence": True}])
    ax = plot.axes[0, 0]
    letters = sequence_letters(ax)

    assert len(letters) > 0
    for letter in letters:
        theta = letter.get_position()[0]
        assert _rotation_matches_circle(letter, theta)
    # the bottom half is upside down: not flipped to read upright
    assert any(np.cos(np.radians(letter.get_rotation())) < 0 for letter in letters)


def test_domain_names_are_flipped_on_the_bottom_half(tpp_domains):
    plot = _circle(tpp_domains, tracks=[{"domains": "domains"}], gap=30)
    ax = plot.axes[0, 0]

    for name in ("P1", "P2"):
        text = find_label(ax, name)
        theta = np.mod(text.get_position()[0], 2 * np.pi)
        upright = np.cos(np.radians(text.get_rotation())) > 0
        assert upright
        in_bottom_half = np.pi / 2 < theta < 3 * np.pi / 2
        if not in_bottom_half:
            assert _rotation_matches_circle(text, theta)
    # P2 spans nucleotides 36-80 of 80: its middle is past 6 o'clock
    p2 = find_label(ax, "P2")
    assert np.pi / 2 < p2.get_position()[0] < 3 * np.pi / 2
    assert not _rotation_matches_circle(p2, p2.get_position()[0])


def test_font_applies_to_circular_sequence_and_domain_text(tpp_domains):
    plot = _circle(
        tpp_domains,
        tracks=[
            {"sequence": True, "font": {"size": 7}},
            {"domains": "domains", "font": {"size": 12}},
        ],
    )
    ax = plot.axes[0, 0]

    assert {t.get_fontsize() for t in sequence_letters(ax)} == {7}
    assert find_label(ax, "P1").get_fontsize() == 12


@pytest.fixture(scope="module")
def mutant_sample(rnasep_1):
    """rnasep_1 with "mutant": ss_lit's sequence (266 nt, inside shapemap's 325 nt)
    with one substitution."""
    source = rnasep_1.data["ss_lit"].sequence
    mutant = source[:50] + ("A" if source[50] != "A" else "G") + source[51:]
    return rnav.Sample(
        sample="mutant_sample", inherit=rnasep_1, mutant=data.Sequence(mutant)
    )


def test_a_projected_sequence_track_blanks_unaligned_positions(mutant_sample):
    plot = rnav.plot_circle(
        [mutant_sample],
        sequence="shapemap",
        tracks=[{"sequence": "mutant"}],
        colorbars=False,
    )
    ax = plot.axes[0, 0]

    target = mutant_sample.data["shapemap"].sequence
    alignment = data.SequenceAlignment(mutant_sample.data["mutant"], target)
    expected, position = {}, 0
    for nt1, nt2 in zip(alignment.alignment1, alignment.alignment2):
        if nt2 == "-":
            continue
        position += 1
        if nt1 != "-":
            expected[position] = nt1
    theta = data.SequenceCircle(mutant_sample.data["shapemap"], gap=30).data["Theta"]
    drawn = {
        int(np.argmin(np.abs(theta.to_numpy() - t.get_position()[0]))) + 1: (
            t.get_text(),
            mp_colors.to_hex(t.get_color()),
        )
        for t in sequence_letters(ax)
    }
    assert 0 < len(expected) < len(target)
    assert drawn == {
        i: (nt, mp_colors.to_hex(styles.get_nt_color(nt))) for i, nt in expected.items()
    }


def test_per_sample_tracks_differ_and_shared_tracks_match(rnasep_1, rnasep_2):
    def cell_colors(tracks):
        plot = rnav.plot_circle(
            [rnasep_1, rnasep_2],
            sequence="shapemap",
            tracks=tracks,
            colorbars=False,
        )
        plot.fig.canvas.draw()
        return [_cell_collection(ax).get_facecolor() for ax in plot.axes.flat]

    per_sample = cell_colors([{"profile": "shapemap"}])
    shared = cell_colors([{"profile": "shapemap", "shared": True}])

    assert not np.array_equal(per_sample[0], per_sample[1])
    np.testing.assert_array_equal(shared[0], per_sample[0])
    np.testing.assert_array_equal(shared[1], per_sample[0])


@pytest.mark.parametrize(
    "tracks, message",
    [
        ("shapemap", "must be a list of track dictionaries"),
        ([{}], "exactly one type key"),
        ([{"profile": "dmsmap", "cmap": "viridis"}], "Unknown key 'cmap'"),
        ([{"profile": "dmsmap", "height": 0}], "'height' must be a positive"),
        ([{"gap": 1, "label": "space"}], "gap track takes only its height"),
        ([{"sequence": "not_a_keyword"}], "did not resolve as a sequence"),
        ([{"profile": None}], "got None"),
    ],
)
def test_invalid_tracks_raise_like_plot_arcs(tpp, tracks, message):
    with pytest.raises(ValueError, match=message):
        rnav.plot_circle([tpp], sequence="dmsmap", tracks=tracks)


def test_the_stack_label_and_colors_option_are_independent(tpp):
    plot = _circle(
        tpp,
        tracks=[{"profile": "dmsmap"}],
        colors={"nucleotides": "sequence"},
    )
    assert isinstance(plot, plots.Circle)
    plt.close(plot.fig)
