"""The haplotype report orders contigs as the BAM header (= the FASTA) does (audit 2026-12-12, rows 2380 / 2381): the contigs came
from a set, so contigs of one length (the SIRV spike-ins) changed place from run to run, and with them the rows of
PREFIX.hap.genes.tsv, .hap.vcf and .hap.callable.bed. The order is built inside report(), so the line itself is held."""
import os, re

def test_contigs_keep_the_header_order():
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench", "copies_families", "hap_phase.py")).read()
    line = [l for l in src.split("\n") if re.match(r"\s*chroms = sorted\(", l)]
    assert len(line) == 1 and "key=B.references.index)" in line[0], line
    refs = ("chr2", "chr1", "SIRV2", "SIRV10")
    assert {tuple(sorted(s, key=refs.index)) for s in (set(refs), list(refs)[::-1])} == {refs}
