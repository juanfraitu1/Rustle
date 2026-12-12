"""Runs every tools/*.py --selftest (audit 2026-11-19: they existed but nothing ran them). `pixi run test-py`."""
import os, subprocess, sys
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ["locus_reps", "piece_merge", "piece_attach", "reps_table", "gtf_ptc", "oneread", "check_reads", "gtf_exclude_bed",
         "copy_table_check", "multicopy_rescue", "o2_family_report", "read_provenance", "empty_place_bam", "polish_rules", "tie_table", "cluster_verdict", "read_class",
         # audit 2026-12-03: these had a selftest that nothing ran
         "member_discovery", "one_read_loci", "end_choice", "placed_sequences", "partial_counts", "unspliced_relatives", "copy_verdicts",
         "relative_links", "orient_reads", "unspliced_members",
         "merged_counts", "copy_label", "transcript_proteins", "ranked_list", "env_switches",      # audit 2026-12-07: default products, selftests ran nowhere
         # the steps of stage `o2` that live under bench/ (audit 2026-12-03: default steps of `all`, their selftests ran nowhere)
         "../bench/o2_families/em_filter", "../bench/o2_families/support_tier", "../bench/o2_families/recurrence_test",
         "../bench/o2_families/pool_bam", "../bench/o2_truth/psv_labels",
         "../bench/o2_families/locus_sequences",
         "frac_rescue", "end_rescue", "oneread_cut", "family_read_classes"]      # audit 2026-12-12: new helpers, selftests ran nowhere      # the detector of stage `placed`; its selftest ran nowhere (2026-12-05)

@pytest.mark.parametrize("tool", TOOLS)
def test_selftest(tool):
    r = subprocess.run([sys.executable, os.path.join(HERE, tool + ".py"), "--selftest"], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, f"{tool}: rc {r.returncode}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}"
