"""Tests for the track stack model, with no figure."""

from __future__ import annotations

import pytest

import rnavigate as rnav
from rnavigate import examples
from rnavigate.plots.track_stack import Bracket, TrackStack


@pytest.fixture(scope="module")
def annotated():
    """TPP sample with two span annotations and two domains."""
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


def _layout(stack):
    """(type, label, offset, height) of every band, top to bottom."""
    return [(b.type, b.label, b.offset, b.height) for b in stack.bands]


def test_shorthand_stacks_annotations_domains_sequence_down_to_the_axis(annotated):
    stack = TrackStack(
        [],
        seqbar=annotated.data["dmsmap"].sequence,
        domains=annotated.data["domains"],
        annotations=[annotated.data["spans"], annotated.data["sites"]],
    )

    assert _layout(stack) == [
        ("annotations", "spans", 7, 2),
        ("annotations", "sites", 5, 2),
        ("domains", "domains", 2, 3),
        ("sequence", "sequence", 0, 2),
    ]
    assert stack.total_units == 9


def test_no_shorthand_gives_an_empty_stack():
    stack = TrackStack([], seqbar=False, domains=None, annotations=[])

    assert stack.bands == []
    assert stack.total_units == 0


def test_track_dictionaries_sit_above_the_shorthand_in_list_order(annotated):
    stack = TrackStack(
        [
            {"domains": annotated.data["domains"], "height": 1.5, "label": "parts"},
            {"gap": 4},
            {"annotations": [annotated.data["spans"], annotated.data["sites"]]},
        ],
        seqbar=annotated.data["dmsmap"].sequence,
    )

    assert _layout(stack) == [
        ("domains", "parts", 8, 1.5),
        ("gap", None, 4, 4),
        ("annotations", "spans, sites", 2, 2),
        ("sequence", "sequence", 0, 2),
    ]
    assert stack.total_units == 9.5


def test_a_single_annotation_overlay_holds_one_annotation(annotated):
    stack = TrackStack([{"annotations": annotated.data["sites"]}])

    (band,) = stack.bands
    assert band.value == [annotated.data["sites"]]
    assert band.label == "sites"


@pytest.mark.parametrize("hidden", [False, None, ""])
def test_a_hidden_label_has_no_text(annotated, hidden):
    stack = TrackStack([{"domains": annotated.data["domains"], "label": hidden}])

    assert stack.bands[0].label is None


def test_sequence_font_is_kept_on_its_band(annotated):
    font = {"size": 6}
    stack = TrackStack([{"sequence": annotated.data["dmsmap"].sequence, "font": font}])

    assert stack.bands[0].font == font


# TrackStack.grouped: every sample's tracks on one axes, in track groups


@pytest.fixture(scope="module")
def other():
    """TPP sample with three domains of its own."""
    return rnav.Sample(
        sample="other",
        inherit=examples.tpp,
        domains={
            "domains": [[1, 20], [21, 50], [51, 80]],
            "names": ["A", "B", "C"],
            "colors": ["pink", "lightblue", "orange"],
            "sequence": "dmsmap",
        },
    )


def _per_sample(sample):
    """The spec's example tracks resolved for `sample`: [seq(shared), P, D, domains
    (shared)], with the shared tracks the same objects for every sample."""
    return [
        _SHARED_SEQUENCE,
        {"profile": sample.data["dmsmap"]},
        {"domains": sample.data["domains"]},
        _SHARED_DOMAINS,
    ]


_SHARED_SEQUENCE = {"sequence": examples.tpp.data["dmsmap"].sequence, "shared": True}
_SHARED_DOMAINS = {"domains": [], "shared": True, "label": "map"}
PROFILE_LABEL = "SHAPE Reactivity"  # the dmsmap colorbar title


def test_group_by_sample_puts_each_samples_tracks_together(annotated, other):
    stack = TrackStack.grouped(
        [_per_sample(annotated), _per_sample(other)], ["S1", "S2"], group_by="sample"
    )

    assert _layout(stack) == [
        ("sequence", "sequence", 15, 2),
        ("profile", PROFILE_LABEL, 12, 3),
        ("domains", "domains", 9, 3),
        ("profile", PROFILE_LABEL, 6, 3),
        ("domains", "domains", 3, 3),
        ("domains", "map", 0, 3),
    ]
    assert stack.bands[1].value is annotated.data["dmsmap"]
    assert stack.bands[4].value == other.data["domains"]
    assert stack.brackets == [Bracket("S1", 9, 6), Bracket("S2", 3, 6)]
    assert stack.total_units == 17


def test_group_by_track_puts_each_tracks_samples_together(annotated, other):
    stack = TrackStack.grouped(
        [_per_sample(annotated), _per_sample(other)], ["S1", "S2"], group_by="track"
    )

    assert _layout(stack) == [
        ("sequence", "sequence", 15, 2),
        ("profile", "S1", 12, 3),
        ("profile", "S2", 9, 3),
        ("domains", "S1", 6, 3),
        ("domains", "S2", 3, 3),
        ("domains", "map", 0, 3),
    ]
    assert stack.bands[2].value is other.data["dmsmap"]
    assert stack.brackets == [
        Bracket(PROFILE_LABEL, 9, 6),
        Bracket("domains", 3, 6),
    ]


def test_group_by_is_track_by_default(annotated, other):
    tracks = [_per_sample(annotated), _per_sample(other)]

    default = TrackStack.grouped(tracks, ["S1", "S2"])
    by_track = TrackStack.grouped(tracks, ["S1", "S2"], group_by="track")

    assert _layout(default) == _layout(by_track)
    assert default.brackets == by_track.brackets


def test_shared_tracks_after_the_first_per_sample_track_go_below(annotated, other):
    def tracks(sample):
        return [
            {"profile": sample.data["dmsmap"]},
            _SHARED_SEQUENCE,
            {"domains": sample.data["domains"]},
        ]

    stack = TrackStack.grouped(
        [tracks(annotated), tracks(other)], ["S1", "S2"], group_by="sample"
    )

    assert [(b.type, b.label) for b in stack.bands] == [
        ("profile", PROFILE_LABEL),
        ("domains", "domains"),
        ("profile", PROFILE_LABEL),
        ("domains", "domains"),
        ("sequence", "sequence"),
    ]


def _gapped(sample):
    return [
        {"gap": 1},
        {"profile": sample.data["dmsmap"]},
        {"gap": 2},
        {"domains": sample.data["domains"]},
        {"gap": 0.5},
    ]


def test_group_by_sample_repeats_gaps_with_end_gaps_outside_the_bracket(
    annotated, other
):
    stack = TrackStack.grouped(
        [_gapped(annotated), _gapped(other)], ["S1", "S2"], group_by="sample"
    )

    assert _layout(stack) == [
        ("gap", None, 18, 1),
        ("profile", PROFILE_LABEL, 15, 3),
        ("gap", None, 13, 2),
        ("domains", "domains", 10, 3),
        ("gap", None, 9.5, 0.5),
        ("gap", None, 8.5, 1),
        ("profile", PROFILE_LABEL, 5.5, 3),
        ("gap", None, 3.5, 2),
        ("domains", "domains", 0.5, 3),
        ("gap", None, 0, 0.5),
    ]
    assert stack.brackets == [Bracket("S1", 10, 8), Bracket("S2", 0.5, 8)]


def test_group_by_track_draws_each_gap_once(annotated, other):
    stack = TrackStack.grouped(
        [_gapped(annotated), _gapped(other)], ["S1", "S2"], group_by="track"
    )

    assert _layout(stack) == [
        ("gap", None, 14.5, 1),
        ("profile", "S1", 11.5, 3),
        ("profile", "S2", 8.5, 3),
        ("gap", None, 6.5, 2),
        ("domains", "S1", 3.5, 3),
        ("domains", "S2", 0.5, 3),
        ("gap", None, 0, 0.5),
    ]
    assert stack.total_units == 15.5
    assert stack.brackets == [
        Bracket(PROFILE_LABEL, 8.5, 6),
        Bracket("domains", 0.5, 6),
    ]


def test_a_one_sample_group_has_no_bracket_and_a_joined_label(annotated):
    stack = TrackStack.grouped([_per_sample(annotated)], ["S1"], group_by="track")

    assert [b.label for b in stack.bands] == [
        "sequence",
        f"{PROFILE_LABEL}: S1",
        "domains: S1",
        "map",
    ]
    assert stack.brackets == []


def test_a_one_track_sample_group_has_no_bracket_and_a_joined_label(annotated, other):
    def tracks(sample):
        return [{"gap": 1}, {"profile": sample.data["dmsmap"]}, _SHARED_DOMAINS]

    stack = TrackStack.grouped(
        [tracks(annotated), tracks(other)], ["S1", "S2"], group_by="sample"
    )

    assert [(b.type, b.label) for b in stack.bands] == [
        ("gap", None),
        ("profile", f"S1: {PROFILE_LABEL}"),
        ("gap", None),
        ("profile", f"S2: {PROFILE_LABEL}"),
        ("domains", "map"),
    ]
    assert stack.brackets == []


@pytest.mark.parametrize("hidden", [False, None, ""])
def test_a_hidden_label_by_track_blanks_the_group_label_and_keeps_the_bracket(
    annotated, other, hidden
):
    def tracks(sample):
        return [{"profile": sample.data["dmsmap"], "label": hidden}]

    stack = TrackStack.grouped(
        [tracks(annotated), tracks(other)], ["S1", "S2"], group_by="track"
    )

    assert [b.label for b in stack.bands] == ["S1", "S2"]
    assert stack.brackets == [Bracket(None, 0, 6)]


def test_a_hidden_label_in_a_one_sample_group_keeps_the_sample_label(annotated):
    stack = TrackStack.grouped(
        [[{"profile": annotated.data["dmsmap"], "label": False}]], ["S1"]
    )

    assert [b.label for b in stack.bands] == ["S1"]


def test_a_hidden_label_by_sample_hides_that_tracks_inner_label(annotated, other):
    def tracks(sample):
        return [
            {"profile": sample.data["dmsmap"], "label": False},
            {"domains": sample.data["domains"]},
        ]

    stack = TrackStack.grouped(
        [tracks(annotated), tracks(other)], ["S1", "S2"], group_by="sample"
    )

    assert [b.label for b in stack.bands] == [None, "domains", None, "domains"]
    assert stack.brackets == [Bracket("S1", 6, 6), Bracket("S2", 0, 6)]


def test_grouped_puts_the_shorthand_below_every_track(annotated, other):
    stack = TrackStack.grouped(
        [_per_sample(annotated), _per_sample(other)],
        ["S1", "S2"],
        group_by="sample",
        seqbar=annotated.data["dmsmap"].sequence,
        domains=annotated.data["domains"],
        annotations=[annotated.data["spans"]],
    )

    assert [(b.type, b.label, b.offset) for b in stack.bands[-4:]] == [
        ("domains", "map", 7),
        ("annotations", "spans", 5),
        ("domains", "domains", 2),
        ("sequence", "sequence", 0),
    ]
    assert stack.brackets == [Bracket("S1", 16, 6), Bracket("S2", 10, 6)]


def test_an_unknown_group_by_raises(annotated):
    with pytest.raises(ValueError, match='group_by must be "track" or "sample"'):
        TrackStack.grouped([_per_sample(annotated)], ["S1"], group_by="samples")


def test_grouped_needs_one_label_per_sample(annotated, other):
    with pytest.raises(ValueError, match="one label per sample"):
        TrackStack.grouped([_per_sample(annotated), _per_sample(other)], ["S1"])


def test_grouped_needs_the_same_tracks_for_every_sample(annotated, other):
    with pytest.raises(ValueError, match="same track dictionaries"):
        TrackStack.grouped(
            [_per_sample(annotated), _per_sample(other)[:2]], ["S1", "S2"]
        )


def test_an_ungrouped_stack_has_no_brackets(annotated):
    assert TrackStack([{"domains": annotated.data["domains"]}]).brackets == []
