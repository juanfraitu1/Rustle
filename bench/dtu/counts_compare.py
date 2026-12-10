#!/usr/bin/env python3
"""Rustle's per-sample transcript counts (1/k split) against an EM quantifier's on the same transcripts
(docs/PREREG_differential_usage_2026-12-10.md, row 2307).

    counts_compare.py COUNTS.tsv FAM_COPIES.tsv SAMPLE=OARFISH.quant [SAMPLE=...] [--merge OUT.tsv]

C1: Spearman of the two counts over transcripts with >= 10 reads by either. C2: among transcripts of genes with >= 2
transcripts and >= 20 reads by both methods, the share whose share of the gene differs by more than 0.1; single-copy
genes and multi-copy families (gene_id in FAM_COPIES.tsv) apart. --merge writes the quantifier's counts in COUNTS.tsv's form."""
import collections, sys
from scipy import stats

def main():
    args = [a for a in sys.argv[1:] if a != "--merge"]
    merge = sys.argv[sys.argv.index("--merge") + 1] if "--merge" in sys.argv else None
    if merge: args.remove(merge)
    lines = open(args[0]).read().splitlines(); h = lines[0].split("\t")
    rows = [l.split("\t") for l in lines[1:]]
    fl = open(args[1]).read().splitlines(); fam = {l.split("\t")[fl[0].split("\t").index("gene_id")] for l in fl[1:]}
    cols = {}
    for a in args[2:]:
        s, path = a.split("=")
        q = open(path).read().splitlines(); qh = q[0].split("\t")
        em = {l.split("\t")[qh.index("tname")]: float(l.split("\t")[qh.index("num_reads")]) for l in q[1:]}
        ours = {r[0]: float(r[h.index(s)]) for r in rows}
        cols[s] = em
        keep = [t for t in ours if max(ours[t], em.get(t, 0)) >= 10]
        rho = stats.spearmanr([ours[t] for t in keep], [em.get(t, 0) for t in keep])[0]
        g_o, g_e, n = collections.Counter(), collections.Counter(), collections.Counter()
        for r in rows:
            g_o[r[1]] += ours[r[0]]; g_e[r[1]] += em.get(r[0], 0); n[r[1]] += 1
        res = {}
        for name, inside in (("single-copy", False), ("multi-copy", True)):
            t = [r for r in rows if n[r[1]] >= 2 and min(g_o[r[1]], g_e[r[1]]) >= 20 and (r[1] in fam) == inside]
            bad = sum(abs(ours[r[0]] / g_o[r[1]] - em.get(r[0], 0) / g_e[r[1]]) > 0.1 for r in t)
            res[name] = f"{bad} of {len(t)} = {bad / max(len(t), 1):.3f}"
        print(f"{s}: reads counted ours {sum(ours.values()):.0f}, EM {sum(em.values()):.0f}; C1 Spearman {rho:.3f} over {len(keep)} transcripts;"
              f" C2 share differing by > 0.1: single-copy {res['single-copy']}, multi-copy {res['multi-copy']}")
    if merge:
        with open(merge, "w") as f:
            f.write("transcript_id\tgene_id\t" + "\t".join(cols) + "\n")
            for r in rows:
                f.write(f"{r[0]}\t{r[1]}\t" + "\t".join(f"{cols[s].get(r[0], 0):g}" for s in cols) + "\n")

if __name__ == "__main__":
    main()
