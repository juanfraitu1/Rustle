#!/usr/bin/env python3
"""Follow-up on the tandem sites of step0.py.
  pick  PREFIX BAM            -> PREFIX.site_reads.tsv (read, site, kind, len) + PREFIX.site_reads.fa (transcript orientation), <= 30 reads a site
  prov  PREFIX PROVENANCE.gz  -> what the assembler did with those reads
  hap   PREFIX MAT.bam PAT.bam GFF -> per site: is the length change in the animal's own haplotypes
Sites: flank_share >= 0.5, >= 5 reads, not simple (distinct >= 0.3), kinds N non-canonical / D / I."""
import sys, collections, gzip
sys.path.insert(0, __import__("os").path.dirname(__file__))

def sites(pre):
    out = {}
    for l in list(open(pre + ".events.tsv"))[1:]:
        f = l.split("\t")
        if float(f[8]) >= 0.5 and int(f[4]) >= 5 and float(f[9]) >= 0.3 and not (f[1] == "N" and f[7] == "1"):
            out[(f[0], f[1], int(f[2]), int(f[3]))] = (int(f[4]), int(f[5]))
    return out

def gaps(r):
    p, q = r.reference_start, 0
    for op, L in r.cigartuples:
        if op in (1, 2, 3) and L >= 25:
            yield "NDI"[(3, 2, 1).index(op)], p, L
        if op in (0, 2, 3, 7, 8):
            p += L

def pick(pre, bam):
    import pysam
    b, n = pysam.AlignmentFile(bam), 0
    with open(pre + ".site_reads.tsv", "w") as ft, open(pre + ".site_reads.fa", "w") as fa:
        seen = set()
        for (c, kind, p, L), _ in sorted(sites(pre).items()):
            k = 0
            for r in b.fetch(c, max(0, p - 1), p + 1):
                if r.is_secondary or r.is_supplementary or (kind, p, L) not in set(gaps(r)):
                    continue
                ft.write(f"{r.query_name}\t{c}:{kind}:{p}:{L}\n")
                k += 1
                if k <= 30 and r.query_name not in seen:
                    seen.add(r.query_name)
                    fa.write(f">{r.query_name}\n{r.get_forward_sequence()}\n")

def prov(pre, table):
    mine = collections.defaultdict(set)
    for l in open(pre + ".site_reads.tsv"):
        r, s = l.split()
        mine[r].add(s)
    rel, per_site = collections.Counter(), collections.defaultdict(collections.Counter)
    for l in gzip.open(table, "rt"):
        f = l.rstrip("\n").split("\t")
        if f[0] in mine:
            key = f[6] if f[6] != "none" else "none: " + f[14]
            rel[key] += 1
            for s in mine[f[0]]:
                per_site[s]["carried" if f[6] != "none" else "not"] += 1
    print(f"reads with a tandem gap (sites >= 5 reads): {len(mine)}; in the provenance table: {sum(rel.values())}")
    for k, n in rel.most_common():
        print(f"  {k}\t{n}\t{n / sum(rel.values()):.3f}")
    lost = sum(1 for s, c in per_site.items() if c["carried"] == 0)
    print(f"sites: {len(per_site)}; no read of the site carried by any transcript: {lost}; some carried: {len(per_site) - lost}")

def hap(pre, mat, pat, gff):
    import pysam, analyse
    cds, _ = analyse.load_gff(gff)
    want = collections.defaultdict(list)
    for l in open(pre + ".site_reads.tsv"):
        r, s = l.split()
        want[r].append(s)
    clean = collections.defaultdict(lambda: [False, False])  # (read, site) -> clean on mat / pat
    for i, path in enumerate((mat, pat)):
        for r in pysam.AlignmentFile(path):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            clipped = sum(L for op, L in (r.cigartuples[0], r.cigartuples[-1]) if op in (4, 5))
            g = [(k, L) for k, _, L in gaps(r)]
            for s in want.get(r.query_name, ()):
                kind, L = s.split(":")[1], int(s.split(":")[3])
                same = [x for x in g if (x[0] == "I") == (kind == "I") and abs(x[1] - L) <= max(3, L // 10)]
                clean[(r.query_name, s)][i] = not same and clipped < 100
    per = collections.defaultdict(lambda: [0, 0, 0, 0])  # reads judged, clean on mat, on pat, on either
    for (r, s), (m, p) in clean.items():
        v = per[s]
        v[0] += 1; v[1] += m; v[2] += p; v[3] += m or p
    st, tab = sites(pre), collections.Counter()
    with open(pre + ".hap_sites.tsv", "w") as f:
        f.write("site\treads\tspanning\tjudged\tclean_mat\tclean_pat\tverdict\tin_cds\tlen_mod3\n")
        for s, (n, m, p, e) in sorted(per.items()):
            c, kind, pos, L = s.split(":")
            share = e / n
            verdict = "in the genome" if share >= 0.8 else "in neither haplotype" if share <= 0.2 else "mixed"
            if verdict == "in the genome":
                verdict += " (both)" if min(m, p) / n >= 0.8 else " (one haplotype)"
            g = analyse.inside(cds.get(c, []), int(pos), int(pos) + (0 if kind == "I" else int(L)))
            sup, span = st[(c, kind, int(pos), int(L))]
            frac = "support >= 0.2" if span and sup / span >= 0.2 else "support < 0.2"
            tab[("all", kind, verdict)] += 1
            tab[(frac, kind, verdict)] += 1
            if g:
                tab[("in CDS, len%3 " + ("== 0" if int(L) % 3 == 0 else "!= 0"), kind, verdict)] += 1
            f.write(f"{s}\t{sup}\t{span}\t{n}\t{m}\t{p}\t{verdict}\t{g or '-'}\t{int(L) % 3}\n")
    for k, n in sorted(tab.items()):
        print("\t".join(k), n, sep="\t")

if __name__ == "__main__":
    {"pick": pick, "prov": prov, "hap": hap}[sys.argv[1]](*sys.argv[2:])
