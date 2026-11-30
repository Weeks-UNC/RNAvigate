"""Tests for the track stack model, with no figure."""

from __future__ import annotations

import pytest

import rnavigate as rnav
from rnavigate import examples
from rnavigate.plots.track_stack import TrackStack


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
