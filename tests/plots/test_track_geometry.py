"""Track geometry snapshot: plots draw their tracks where they did when recorded.

Each case draws a plot that uses the track primitives and records every artist's
geometry in display coordinates (pixels at the figure's dpi), with text strings,
font sizes, and y-tick labels, for every axes and inset axes.

The snapshot was first recorded from the code before the primitives moved to the band
form, with two intended changes applied first: bar-mode annotation spans cover each
nucleotide i from i - 0.5 to i + 0.5, and the alignment's second sequence sits on the
bottom edge of its row. It was re-recorded for each later intended change:

- arc-plot tracks drawn by the track stack in 1/16-in units, with labels drawn as text
  and tick marks (not y ticks), the top panel lifted above the stack, sequence letters
  centered in their band (every plot), the SM sequence in a 2-unit band inside the
  axes' bottom edge, and the `plot_arcs_compare` alignment in a 6-unit band with the
  second sequence's numbers on an inset axes
- profile-plot tracks drawn by the track stack: 1/16-in units down from the axes'
  bottom edge, in stack order, with track labels, and the nucleotide axis moved
  outward below the stack
- the skyline cases the same way, with the stack drawn once below the overlaid lines

The snapshot goes stale when a later change moves track geometry on purpose.
`record_snapshot()` writes a new one from the current code.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import rnavigate as rnav  # noqa: E402
from rnavigate import examples, styles  # noqa: E402

SNAPSHOT = Path(__file__).with_name("track_geometry_snapshot.json.gz")
DECIMALS = 2
# Matplotlib releases shift the whole layout by a pixel or two (3.11 moves every artist
# 2 px relative to 3.10). Coordinates match to within PIXEL_TOLERANCE; everything else
# (text, font sizes, tick labels, artist counts) must match exactly. A track unit is
# 1/16 in, several pixels at any dpi used here, so moved tracks still fail.
PIXEL_TOLERANCE = 3.0
COORDINATE_KEYS = ["xy", "paths"]
# Matplotlib changed which class some calls return: axvspan/axhspan return a Polygon
# before 3.9 and a Rectangle after, and fill_between returns a PolyCollection before
# 3.10 and a FillBetweenPolyCollection after. The snapshot has the newer names.
KIND_ALIASES = {"Polygon": "Rectangle", "PolyCollection": "FillBetweenPolyCollection"}


def _annotated_tpp():
    """TPP sample with one annotation of each type and two domains."""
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
        domains={
            "domains": [[1, 35], [36, 80]],
            "names": ["P1", "P2"],
            "colors": ["pink", "lightblue"],
            "sequence": "dmsmap",
        },
    )


ANNOTATIONS = ["spans", "sites", "group", "primers"]


def _arcs(mode):
    return rnav.plot_arcs(
        samples=[_annotated_tpp()],
        sequence="dmsmap",
        structure="ss",
        profile="dmsmap",
        annotations=ANNOTATIONS,
        domains="domains",
        annotation_mode=mode,
    )


def _profile(seqbar=True, mode="track"):
    return rnav.plot_profile(
        [_annotated_tpp()],
        profile="dmsmap",
        annotations=ANNOTATIONS,
        domains="domains",
        seqbar=seqbar,
        annotations_mode=mode,
    )


def _skyline(seqbar=True, mode="track"):
    sample = _annotated_tpp()
    return rnav.plot_skyline(
        [sample, sample],
        profile="dmsmap",
        annotations=ANNOTATIONS,
        domains="domains",
        seqbar=seqbar,
        annotations_mode=mode,
    )


def _sequence_bars(make_plot):
    """Draw with the "bars" sequence style, then restore the previous style."""
    previous = styles.settings["sequence_bar"]
    styles.settings["sequence_bar"] = "bars"
    try:
        return make_plot()
    finally:
        styles.settings["sequence_bar"] = previous


def _alignment():
    return rnav.plot_alignment(
        data1=(examples.rnasep_1, "ss_pdb"), data2=(examples.tpp, "ss")
    )


CASES = {
    "arcs_track": lambda: _arcs("track"),
    "arcs_bar": lambda: _arcs("bar"),
    "profile": lambda: _profile(),
    "profile_no_seqbar": lambda: _profile(seqbar=False),
    "profile_bar": lambda: _profile(mode="bar"),
    "skyline": lambda: _skyline(),
    "skyline_no_seqbar": lambda: _skyline(seqbar=False),
    "skyline_bar": lambda: _skyline(mode="bar"),
    "shapemapper": lambda: rnav.plot_shapemapper(examples.rnasep_1, "shapemap"),
    "alignment": _alignment,
    "arcs_compare": lambda: rnav.plot_arcs_compare(
        samples=[examples.rnasep_1, examples.rnasep_2],
        sequence="ss_pdb",
        structure="ss_pdb",
    ),
    "arcs_track_sequence_bars": lambda: _sequence_bars(lambda: _arcs("track")),
    "profile_sequence_bars": lambda: _sequence_bars(_profile),
    "shapemapper_sequence_bars": lambda: _sequence_bars(
        lambda: rnav.plot_shapemapper(examples.rnasep_1, "shapemap")
    ),
    "alignment_sequence_bars": lambda: _sequence_bars(_alignment),
}


def _points(transform, xy):
    xy = np.asarray(xy, dtype=float).reshape(-1, 2)
    return np.round(transform.transform(xy), DECIMALS).tolist()


def _artist_geometry(artist):
    kind = type(artist).__name__
    if isinstance(artist, matplotlib.text.Text):
        return {
            "kind": kind,
            "text": artist.get_text(),
            "xy": _points(artist.get_transform(), artist.get_position()),
            "size": artist.get_fontsize(),
            "ha": artist.get_horizontalalignment(),
            "va": artist.get_verticalalignment(),
        }
    if isinstance(artist, matplotlib.lines.Line2D):
        return {
            "kind": kind,
            "xy": _points(artist.get_transform(), artist.get_xydata()),
            "lw": artist.get_linewidth(),
        }
    if isinstance(artist, matplotlib.patches.Patch):
        vertices = artist.get_path().vertices
        return {"kind": kind, "xy": _points(artist.get_transform(), vertices)}
    if isinstance(artist, matplotlib.collections.Collection):
        transform = artist.get_transform()
        paths = [_points(transform, path.vertices) for path in artist.get_paths()]
        return {"kind": kind, "paths": paths}
    return {"kind": kind}


def _axes_geometry(ax):
    artists = [*ax.texts, *ax.lines, *ax.patches, *ax.collections]
    return {
        "artists": [_artist_geometry(artist) for artist in artists],
        "yticks": np.round(ax.get_yticks(), DECIMALS).tolist(),
        "yticklabels": [label.get_text() for label in ax.get_yticklabels()],
        "ylim": np.round(ax.get_ylim(), DECIMALS + 4).tolist(),
    }


def track_geometry(plot):
    """Every artist's display geometry, per axes and inset axes, after drawing."""
    plot.fig.canvas.draw()
    axes = [each for ax in plot.fig.axes for each in (ax, *ax.child_axes)]
    return [_axes_geometry(ax) for ax in axes]


def _load_snapshot():
    with gzip.open(SNAPSHOT, "rt") as snapshot_file:
        return json.load(snapshot_file)


def _extent(points):
    """Lower-left and upper-right corners of a list of points."""
    points = np.asarray(points)
    return [points.min(axis=0).tolist(), points.max(axis=0).tolist()]


@pytest.mark.parametrize("case", CASES)
def test_track_geometry_matches_snapshot(case):
    expected = _load_snapshot()[case]

    actual = json.loads(json.dumps(track_geometry(CASES[case]())))

    assert len(actual) == len(expected), "number of axes changed"
    for ax_index, (actual_ax, expected_ax) in enumerate(zip(actual, expected)):
        for key in ["yticks", "yticklabels", "ylim"]:
            assert actual_ax[key] == expected_ax[key], f"axes {ax_index}: {key}"
        assert len(actual_ax["artists"]) == len(expected_ax["artists"]), (
            f"axes {ax_index}: number of artists changed"
        )
        for index, (got, want) in enumerate(
            zip(actual_ax["artists"], expected_ax["artists"])
        ):
            where = f"axes {ax_index}, artist {index}"
            assert got.keys() == want.keys(), where
            assert KIND_ALIASES.get(got["kind"], got["kind"]) == want["kind"], where
            for key in got:
                if key == "kind":
                    continue
                if key in COORDINATE_KEYS:
                    got_xy, want_xy = got[key], want[key]
                    if want["kind"] == "Rectangle":
                        # Polygon and Rectangle list the corners in a different order
                        got_xy, want_xy = _extent(got_xy), _extent(want_xy)
                    assert np.shape(got_xy) == np.shape(want_xy), f"{where}: {key}"
                    np.testing.assert_allclose(
                        got_xy, want_xy, rtol=0, atol=PIXEL_TOLERANCE, err_msg=where
                    )
                else:
                    assert got[key] == want[key], f"{where}: {key}"
