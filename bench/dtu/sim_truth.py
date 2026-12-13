#!/usr/bin/env python3
"""A planted truth for transcript counts (docs/PREREG_counts_em_2026-12-10.md).

    sim_truth.py pick GTF OUT.copies.tsv [--genes 3000] [--seed 1]
        genes with >= 3 multi-exon transcripts of distinct intron chains, drawn by a hash of seed + gene id, written in
        groups of ten as the "families" bench/copies_families/plant.py --from-run wants (the grouping only sets read depth:
        scenario D gives one gene of a group ten times the reads, the others a third). plant.py then gives reads to
        TWO isoforms per gene, 2 : 1; the gene's other transcripts in GTF stay without reads.
    sim_truth.py score SC.truth.tsv GTF NAME=COUNTS.tsv[:COLUMN] ...
        per method, over the planted genes and ALL their transcripts in GTF:
        counted   reads the method puts on the planted genes / reads planted
        leak      share of those reads on transcripts that got no planted read
        share_err mean |estimated - true share of the gene| over the planted isoforms
        within_25 planted isoforms whose count is within 25 % of the truth
        spearman  over all transcripts of the planted genes (unplanted ones have truth 0)"""
import collections, hashlib, re, sys
from scipy import stats

def gtf_tx(path):
    ex = collections.defaultdict(list); gene = {}
    for l in open(path):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); gene[t] = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            ex[t].append((int(f[3]), int(f[4])))
    return ex, gene

def pick(a):
    n = int(a[a.index("--genes") + 1]) if "--genes" in a else 3000
    seed = a[a.index("--seed") + 1] if "--seed" in a else "1"
    ex, gene = gtf_tx(a[0]); chains = collections.defaultdict(set)
    for t, e in ex.items():
        e.sort()
        if len(e) > 1: chains[gene[t]].add(tuple((x[1], y[0]) for x, y in zip(e, e[1:])))
    ok = sorted((g for g, c in chains.items() if len(c) >= 3), key=lambda g: hashlib.md5((seed + g).encode()).hexdigest())[:n]
    with open(a[1], "w") as f:
        f.write("family_id\tgene_id\n")
        for i, g in enumerate(ok): f.write(f"S{i // 10}\t{g}\n")
    print(f"pick: {len(ok)} genes of {len(chains)} multi-exon genes ({sum(len(c) >= 3 for c in chains.values())} with >= 3 chains)")

def score(a):
    truth = collections.Counter(l.rstrip("\n").split("\t")[2] for l in open(a[0]).read().splitlines()[1:])
    _, gene = gtf_tx(a[1]); genes = {gene[t] for t in truth if t in gene}
    assert len([t for t in truth if t not in gene]) == 0, "planted transcripts missing from the GTF"
    tx = [t for t in gene if gene[t] in genes]; gt = collections.Counter()
    for t in tx: gt[gene[t]] += truth[t]
    print(f"truth: {sum(truth.values())} reads on {len(truth)} isoforms of {len(genes)} genes; {len(tx)} transcripts of these genes in the GTF")
    for m in a[2:]:
        name, path = m.split("="); col = None
        if ":" in path: path, col = path.rsplit(":", 1)
        lines = open(path).read().splitlines(); h = lines[0].split("\t")
        if "tname" in h: est = {l.split("\t")[h.index("tname")]: float(l.split("\t")[h.index("num_reads")]) for l in lines[1:]}
        else: est = {l.split("\t")[0]: float(l.split("\t")[h.index(col) if col else 2]) for l in lines[1:]}
        ge = collections.Counter()
        for t in tx: ge[gene[t]] += est.get(t, 0)
        tot = sum(ge.values()); leak = sum(est.get(t, 0) for t in tx if truth[t] == 0)
        p = [t for t in tx if truth[t] > 0]
        err = sum(abs(est.get(t, 0) / ge[gene[t]] - truth[t] / gt[gene[t]]) if ge[gene[t]] else truth[t] / gt[gene[t]] for t in p) / len(p)
        w25 = sum(abs(est.get(t, 0) - truth[t]) <= 0.25 * truth[t] for t in p) / len(p)
        rho = stats.spearmanr([truth[t] for t in tx], [est.get(t, 0) for t in tx])[0]
        print(f"    {name}: counted {tot / sum(truth.values()):.3f}, leak {leak / max(tot, 1e-9):.3f}, share_err {err:.3f}, within_25 {w25:.3f}, spearman {rho:.3f}")

if __name__ == "__main__":
    {"pick": pick, "score": score}[sys.argv[1]](sys.argv[2:])
