"""Runs every tools/*.py --selftest (audit 2026-11-19: they existed but nothing ran them). `pixi run test-py`."""
import os, subprocess, sys
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = ["gtf_ptc", "gtf_nmd", "oneread", "gtf_exclude_bed",
         "multicopy_rescue", "read_provenance", "empty_place_bam", "tie_table", "cluster_verdict", "read_class",
         # audit 2026-12-03: these had a selftest that nothing ran
         "member_discovery", "one_read_loci", "end_choice", "placed_sequences", "partial_counts", "unspliced_relatives", "copy_verdicts",
         "transcript_proteins", "ranked_list", "env_switches",      # audit 2026-12-07: default products, selftests ran nowhere
         # the steps of stage `copies` that live under bench/ (audit 2026-12-03: default steps of `all`, their selftests ran nowhere)
         "em_filter", "recurrence_test",
         "pool_bam", "psv_labels",
         "locus_sequences",
         "frac_rescue", "family_read_classes",
         # audit 2026-12-17: driver steps whose selftests ran nowhere
         "capg", "family_relations_gtf", "graph_compare", "xlift", "pan_junctions", "plant", "protein_bridge", "protein_families", "protein_members",
         "pseudogene_places", "relative_link_rule", "hap_phase", "second_individual",
         "sd_context", "ren_trees", "guitart", "graph_aggregate", "graph_tree", "panel_psv", "family_members", "partial_copies"]                 # row 2480: opt-in stage sdcontext      # audit 2026-12-12: new helpers, selftests ran nowhere      # the detector of stage `placed`; its selftest ran nowhere (2026-12-05)

@pytest.mark.parametrize("tool", TOOLS)
def test_selftest(tool):
    r = subprocess.run([sys.executable, os.path.join(HERE, tool + ".py"), "--selftest"], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, f"{tool}: rc {r.returncode}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}"
