"""Runs every tools/*.py --selftest (audit 2026-11-19: they existed but nothing ran them). `pixi run test-py`."""
import os, subprocess, sys
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ["gtf_ptc", "gtf_exclude_bed", "read_provenance", "tie_table", "read_class", "transcript_proteins", "em_filter", "recurrence_test", "pool_bam", "psv_labels", "frac_rescue", "family_read_classes", "capg", "graph_compare", "xlift", "plant", "protein_bridge", "protein_families", "protein_members", "hap_phase", "ren_trees", "panel_psv", "family_members", "partial_copies"]

@pytest.mark.parametrize("tool", TOOLS)
def test_selftest(tool):
    r = subprocess.run([sys.executable, os.path.join(HERE, tool + ".py"), "--selftest"], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, f"{tool}: rc {r.returncode}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}"
