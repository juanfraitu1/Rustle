"""The haplotype report orders contigs by length, then by NAME (audit 2026-12-12, rows 2380 / 2381): with the length alone, contigs
of one length (the SIRV spike-ins, 8,000 bases each) came out in a set's order, and PREFIX.hap.genes.tsv, .hap.vcf and
.hap.callable.bed changed their row order from run to run. The order is built inside report(), so the line itself is held."""
import os, re

def test_contigs_of_one_length_have_a_fixed_order():
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench", "o2_families", "hap_phase.py")).read()
    line = [l for l in src.split("\n") if re.match(r"\s*chroms = sorted\(", l)]
    assert len(line) == 1 and "key=lambda c: (-B.get_reference_length(c), c)" in line[0], line
    length = {"SIRV1": 8000, "SIRV2": 8000, "chr1": 9000, "SIRV10": 8000}
    orders = {tuple(sorted(s, key=lambda c: (-length[c], c))) for s in (set(length), list(length)[::-1])}
    assert orders == {("chr1", "SIRV1", "SIRV10", "SIRV2")}
