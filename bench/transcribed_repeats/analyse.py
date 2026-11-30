#!/usr/bin/env python3
"""Read step0.py's tables. usage: analyse.py PREFIX GFF NAME=GTF [NAME=GTF ...]"""
import sys, collections, gzip, bisect, re

BIN, MINREADS = 20000, 5


def load_gff(path):
    cds, genes = collections.defaultdict(list), collections.defaultdict(list)
    for l in open(path):
        if l[0] == "#":
            continue
        f = l.split("\t", 9)
        if f[2] == "CDS":
            m = re.search(r"gene=([^;\n]+)", f[8])
            cds[f[0]].append((int(f[3]) - 1, int(f[4]), m.group(1) if m else "?"))
        elif f[2] in ("gene", "pseudogene"):
            m = re.search(r"Name=([^;\n]+)", f[8])
            genes[f[0]].append((int(f[3]) - 1, int(f[4]), (m.group(1) if m else "?") + ("(ps)" if f[2] == "pseudogene" or "pseudo=true" in f[8] else "")))
    for d in (cds, genes):
        for c in d:
            d[c].sort()
    return cds, genes


def hits(iv, a, b, cap=3):
    """names of intervals overlapping [a, b) (linear from a bisect; genes are short against contigs)."""
    out, i = [], bisect.bisect_left(iv, (a - 3_000_000,))
    while i < len(iv) and iv[i][0] < b:
        if iv[i][1] > a and iv[i][2] not in out:
            out.append(iv[i][2])
        i += 1
    return out[:cap]


def inside(iv, a, b):
    i = bisect.bisect_left(iv, (a - 100_000,))
    while i < len(iv) and iv[i][0] <= a:
        if iv[i][1] >= b:
            return iv[i][2]
        i += 1
    return None


def load_gtf(path):
    tx = collections.defaultdict(list)
    for l in open(path):
        if l[0] != "#":
            f = l.split("\t", 9)
            if f[2] == "exon":
                tx[(f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))].append((int(f[3]) - 1, int(f[4])))
    introns, by_contig = set(), collections.defaultdict(list)
    for (c, s, t), ex in tx.items():
        ex.sort()
        introns.update((c, a[1], b[0]) for a, b in zip(ex, ex[1:]))
        by_contig[c].append((ex[0][0], ex[-1][1], tuple(e[1] - e[0] for e in ex[1:-1]), ex))
    for c in by_contig:
        by_contig[c].sort()
    return introns, by_contig


def sigs(by_contig, c, a, b):
    """(transcripts overlapping [a, b), internal-exon-length signatures of those with >= 3 exons)."""
    n, out = 0, set()
    for s, e, sig, _ in by_contig.get(c, ()):
        if s < b and e > a:
            n += 1
            if sig:
                out.add(sig)
    return n, out


def part_a(pre, cds, genes, gtfs):
    ev = [l.rstrip("\n").split("\t") for l in open(pre + ".events.tsv")][1:]
    ctrl = [l.split("\t") for l in open(pre + ".control.tsv") if l[0] != "#"]
    tot = sum(int(f[2]) for f in ctrl)
    print(open(pre + ".control.tsv").readline().strip())
    print(f"CONTROL canonical introns (>=2 reads, <=10 kb): {tot}; flank_share >= 0.5: {sum(int(f[2]) for f in ctrl if float(f[0]) >= 0.5)}"
          f" ({sum(int(f[2]) for f in ctrl if float(f[0]) >= 0.5) / max(tot, 1):.4f}); of them < 200 bp: {sum(int(f[2]) for f in ctrl if float(f[0]) >= 0.5 and f[1] == 'short')}")
    print("\nA. gaps that copy their flanks (tandem-repeat length change); sites with >= 2 reads, <= 10 kb")
    print("kind\tsites\ttandem(>=0.5)\tof those: >=5 reads\tsimple(distinct<0.3)\tin CDS\tin CDS & len%3==0\treads at tandem sites")
    top = []
    for kind, name in (("Nn", "N non-canonical"), ("D", "deletion >= 30"), ("I", "insertion >= 30"), ("Nc", "N canonical (>=0.5 only)")):
        rows = [f for f in ev if (f[1] + ("" if f[1] != "N" else "c" if f[7] == "1" else "n")) == kind]
        t = [f for f in rows if float(f[8]) >= 0.5]
        ncds = nfr = 0
        for f in t:
            p, L = int(f[2]), int(f[3])
            g = inside(cds.get(f[0], []), p, p + (0 if f[1] == "I" else L))
            ncds += g is not None
            nfr += g is not None and L % 3 == 0
            top.append((int(f[4]), name, f, g))
        print(f"{name}\t{len(rows)}\t{len(t)}\t{sum(int(f[4]) >= 5 for f in t)}\t{sum(float(f[9]) < 0.3 for f in t)}\t{ncds}\t{nfr}\t{sum(int(f[4]) for f in t)}")
    for gname, (introns, by_contig) in gtfs.items():
        t = [x for x in top if x[2][1] != "I" and x[1] != "N canonical (>=0.5 only)" and x[0] >= MINREADS]
        asintron = sum((x[2][0], int(x[2][2]), int(x[2][2]) + int(x[2][3])) in introns for x in t)
        cov = sum(any(any(a <= int(x[2][2]) < b for a, b in ex) for s, e, _, ex in by_contig.get(x[2][0], ()) if s <= int(x[2][2]) < e) for x in t)
        print(f"assembly {gname}: tandem N-noncanonical / D sites with >= {MINREADS} reads: {len(t)}; written as an intron: {asintron}; site inside an exon of some transcript: {cov}")
    print(f"\ntop tandem sites by reads (non-canonical N, D, I; non-simple)\ngene\tin_CDS\tkind\tcontig:pos\tlen\tlen%3\treads\tspanning\tmotif\tflank_share\tshift")
    real = sorted((x for x in top if "canonical (" not in x[1] and float(x[2][9]) >= 0.3), key=lambda x: -x[0])
    for n, name, f, g in real[:40]:
        gn = g or ",".join(hits(genes.get(f[0], []), int(f[2]), int(f[2]) + 1)) or "-"
        print(f"{gn}\t{'CDS' if g else '-'}\t{f[1]}\t{f[0]}:{f[2]}\t{f[3]}\t{int(f[3]) % 3}\t{f[4]}\t{f[5]}\t{f[6]}\t{f[8]}\t{f[10]}")
    strong = [x for x in real if x[0] >= MINREADS and int(x[2][5]) and x[0] / int(x[2][5]) >= 0.2]
    print(f"non-simple tandem sites with >= {MINREADS} reads and >= 20% of the spanning reads: {len(strong)}; in CDS {sum(x[3] is not None for x in strong)}; "
          f"genes: {len({x[3] for x in strong if x[3]})}")


def part_b(pre, genes, gtfs):
    by = collections.defaultdict(list)
    for l in gzip.open(pre + ".ties.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t")
        if f[0] != "read":
            by[f[0]].append((f[1], int(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7])))
    cls, clusters = collections.Counter(), collections.defaultdict(lambda: [set(), 0, [10**12, 0, 10**12, 0]])
    for read, recs in by.items():
        if len(recs) < 2:
            cls["one record in band (partner not in BAM band)"] += 1
            continue
        recs.sort(key=lambda r: (-r[5], r[4]))
        a, kinds = recs[0], set()
        for b in recs[1:]:
            if b[0] != a[0]:
                kinds.add("other contig")
                continue
            if b[1] < a[2] and a[1] < b[2]:
                kinds.add("same place")
                continue
            d = max(b[1] - a[2], a[1] - b[2])
            k = ("inverted" if a[3] != b[3] else "direct") + (" < 100 kb" if d < 1e5 else " < 1 Mb" if d < 1e6 else " < 10 Mb" if d < 1e7 else " >= 10 Mb")
            kinds.add(k)
            x, y = sorted((a, b), key=lambda r: r[1])
            c = clusters[(a[0], k.split()[0], x[1] // BIN, y[1] // BIN)]
            c[0].add(read)
            c[1] += a[5] == b[5]
            c[2] = [min(c[2][0], x[1]), max(c[2][1], x[2]), min(c[2][2], y[1]), max(c[2][3], y[2])]
        for k in kinds:
            cls[k] += 1
        cls["spliced anchor" if a[6] else "unspliced anchor"] += 1
    print(f"\nB. near-tied molecules with records in the band: {len(by)}; a read counts once in every class it has a partner in")
    for k, n in sorted(cls.items()):
        print(f"{k}\t{n}\t{n / len(by):.3f}")
    for orient in ("inverted", "direct"):
        cl = [(k, v) for k, v in clusters.items() if k[1] == orient and len(v[0]) >= MINREADS]
        print(f"\n{orient} pairs of places (20 kb bins) with >= {MINREADS} near-tied reads: {len(cl)}; reads {sum(len(v[0]) for _, v in cl)}")
        for gname, sub, (_, by_contig) in [(g, sub, v) for g, v in gtfs.items() for sub in ("all", "exact")]:
            both = one = none = mirrored = union = 0
            gname += " / " + ("all pairs" if sub == "all" else "pairs with >= 90% exact ties")
            for (c, _, _, _), (reads, _, (a0, a1, b0, b1)) in [x for x in cl if sub == "all" or x[1][1] >= 0.9 * len(x[1][0])]:
                na, sa = sigs(by_contig, c, a0, a1)
                nb, sb = sigs(by_contig, c, b0, b1)
                if orient == "inverted":
                    sb = {s[::-1] for s in sb}
                both += na > 0 and nb > 0
                one += (na > 0) != (nb > 0)
                none += na == 0 and nb == 0
                if na and nb:
                    mirrored += len(sa & sb)
                    union += len(sa | sb)
            print(f"  assembly {gname}: transcripts at both places {both}, at one only {one}, at neither {none}; "
                  f"isoforms (>= 3 exons, internal exon lengths) present at both places {mirrored} of {union} ({mirrored / max(union, 1):.2f})")
        print("  contig\tA\tB\tdistance\treads\texact_ties\tgenes A\tgenes B")
        for (c, _, _, _), (reads, ex, (a0, a1, b0, b1)) in sorted(cl, key=lambda x: -len(x[1][0]))[:25]:
            print(f"  {c}\t{a0}-{a1}\t{b0}-{b1}\t{b0 - a1}\t{len(reads)}\t{ex}\t{','.join(hits(genes.get(c, []), a0, a1)) or '-'}\t{','.join(hits(genes.get(c, []), b0, b1)) or '-'}")


if __name__ == "__main__":
    pre, gff = sys.argv[1:3]
    cds, genes = load_gff(gff)
    gtfs = {a.split("=")[0]: load_gtf(a.split("=")[1]) for a in sys.argv[3:]}
    part_a(pre, cds, genes, gtfs)
    part_b(pre, genes, gtfs)
