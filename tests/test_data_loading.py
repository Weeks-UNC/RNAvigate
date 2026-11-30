"""Tests for data_loading.get_sequence and the bundled examples."""

from __future__ import annotations

import subprocess
import sys

import rnavigate as rnav
from rnavigate import data_loading


def test_get_sequence_without_sample_string():
    seq = data_loading.get_sequence("GAUC")
    assert isinstance(seq, rnav.data.Sequence)
    assert seq.sequence == "GAUC"


def test_get_sequence_without_sample_object():
    seq = rnav.data.Sequence("GAUC")
    assert data_loading.get_sequence(seq) is seq


def test_get_sequence_default_without_sample():
    assert data_loading.get_sequence(None, default="GAUC").sequence == "GAUC"


def test_quinaxoline_loads_first():
    code = (
        "import rnavigate.examples as ex; "
        "s = ex.quinaxoline; "
        "assert s.get_data('pdb') is not None"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr


def test_arcs_compare_region_limits(rnasep_1, rnasep_2):
    import matplotlib

    matplotlib.use("Agg")
    plot = rnav.plot_arcs_compare(
        [rnasep_1, rnasep_2], sequence="ss_ct", structure="ss_ct", region=[1, 120]
    )
    assert plot.axes[0, 0].get_xlim() == (0.5, 120.5)
