#!/usr/bin/env python3
"""Trees from shared gene models (register row 2563; opt-in, changes no pipeline product).

  tree.py select UNION.gtf OUT.gtf PREFIX...      one model per locus among those lifted whole to every PREFIX (xlift lift output)
  tree.py seqs PREFIX CHOSEN.gtf GENOME.fa OUT.fa spliced sequence of the chosen models at their lifted place
  tree.py split DIR --need A,B TAXON=FA...        one FASTA per model (taxa in --need required; length within 0.9-1.1 of the first)
  tree.py species DIR OUT TAXON...                concatenate DIR/*.aln -> OUT.concat.fa, OUT.dist.tsv, OUT.patterns.tsv
  tree.py panel DIR OUT [--threads N]             pairwise differences over DIR/*.aln -> OUT.dist.tsv (differences per compared base)
  tree.py selftest
"""
import sys, os, re, glob, subprocess, collections, multiprocessing
import numpy as np

TID = re.compile(r'transcript_id "([^"]+)"')


def lift_ok(prefix, cov=0.95):
    ok = set()
    with open(prefix + ".lift.tsv") as f:
        col = {k: n for n, k in enumerate(f.readline().rstrip("\n").split("\t"))}
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[col["chain_kept"]] == "1" and c[col["gene_coverage"]] and float(c[col["gene_coverage"]]) >= cov:
                ok.add(c[0])
    return ok


def pick_loci(models):
    """models: id -> (contig, start, end, n_exons, bp). One model per group of overlapping models: most exons, then longest."""
    out, best, reach, last = [], None, -1, None
    for tid, (ctg, s, e, n, bp) in sorted(models.items(), key=lambda kv: (kv[1][0], kv[1][1])):
        if ctg != last or s > reach:
            if best: out.append(best[1])
            best, reach, last = None, -1, ctg
        reach = max(reach, e)
        if best is None or (n, bp, tid) > best[0]: best = ((n, bp, tid), tid)
    if best: out.append(best[1])
    return out


def select(union, out, prefixes):
    ok = set.intersection(*[lift_ok(p) for p in prefixes])
    lines, ex = collections.defaultdict(list), collections.defaultdict(list)
    for line in open(union):
        m = TID.search(line)
        if not m or m.group(1) not in ok: continue
        lines[m.group(1)].append(line)
        c = line.split("\t", 6)
        if c[2] == "exon": ex[m.group(1)].append((c[0], int(c[3]), int(c[4])))
    models = {t: (e[0][0], min(x[1] for x in e), max(x[2] for x in e), len(e), sum(x[2] - x[1] + 1 for x in e)) for t, e in ex.items()}
    chosen = pick_loci(models)
    with open(out, "w") as f:
        for t in chosen: f.writelines(lines[t])
    print(f"lifted whole to all {len(prefixes)}: {len(ok)} models; loci chosen: {len(chosen)}; bp {sum(models[t][4] for t in chosen)}")


def seqs(prefix, chosen, genome, out):
    want = {m.group(1) for m in map(TID.search, open(chosen)) if m} & lift_ok(prefix)
    tmp = out + ".gtf"
    with open(tmp, "w") as f:
        for line in open(prefix + ".lifted.gtf"):
            m = TID.search(line)
            if m and m.group(1) in want: f.write(line)
    subprocess.run(["gffread", "-w", out, "-g", genome, tmp], check=True)
    os.remove(tmp)
    print(f"{out}: {len(want)} models")


def read_fa(path):
    name, seq = None, {}
    for line in open(path):
        if line[0] == ">": name = line[1:].split()[0]; seq[name] = []
        else: seq[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seq.items()}


def split(outdir, need, pairs):
    os.makedirs(outdir, exist_ok=True)
    taxa = [p.split("=", 1) for p in pairs]
    first = read_fa(taxa[0][1])
    loci = {t: [(taxa[0][0], s)] for t, s in first.items()}
    for name, path in taxa[1:]:
        for t, s in read_fa(path).items():
            if t in loci and 0.9 <= len(s) / len(first[t]) <= 1.1: loci[t].append((name, s))
    n = 0
    for t, rows in loci.items():
        if not set(need) <= {r[0] for r in rows}: continue
        n += 1
        with open(f"{outdir}/{t}.fa", "w") as f:
            for name, s in rows: f.write(f">{name}\n{s}\n")
    print(f"{outdir}: {n} models with {','.join(need)}")


def codes(aln, taxa):
    """Alignment dict -> uint8 matrix taxa x columns; 0 = gap / N / absent, 1-4 = A C G T."""
    length = len(next(iter(aln.values())))
    m = np.zeros((len(taxa), length), np.uint8)
    lut = np.zeros(256, np.uint8); lut[[65, 67, 71, 84]] = [1, 2, 3, 4]
    for i, t in enumerate(taxa):
        if t in aln: m[i] = lut[np.frombuffer(aln[t].encode(), np.uint8)]
    return m


def patterns(m, trio, out2):
    """Sites where both outgroups agree and exactly two of the trio share another base: counts for the pairs (0,1), (0,2), (1,2)."""
    a, b, c = (m[i] for i in trio); anc = m[out2[0]]
    good = (anc > 0) & (m[out2[1]] == anc) & (a > 0) & (b > 0) & (c > 0)
    return [int((good & (x == y) & (x != anc) & (z == anc)).sum()) for x, y, z in ((a, b, c), (a, c, b), (b, c, a))]


def pair_counts(m):
    """Differences and compared bases for every pair of rows."""
    valid = (m > 0).astype(np.float32)
    same = sum((m == b).astype(np.float32) @ (m == b).astype(np.float32).T for b in (1, 2, 3, 4))
    comp = valid @ valid.T
    return comp - same, comp


def species(indir, out, taxa):
    cat, n = {t: [] for t in taxa}, 0
    for path in sorted(glob.glob(indir + "/*.aln")):
        aln = read_fa(path)
        if not aln: continue
        n += 1; length = len(next(iter(aln.values())))
        for t in taxa: cat[t].append(aln.get(t, "-" * length))
    cat = {t: "".join(v) for t, v in cat.items()}
    with open(out + ".concat.fa", "w") as f:
        for t in taxa: f.write(f">{t}\n{cat[t]}\n")
    m = codes(cat, taxa)
    with open(out + ".dist.tsv", "w") as f:
        f.write("a\tb\tcompared\tdifferences\tdistance\n")
        for i in range(len(taxa)):
            for j in range(i + 1, len(taxa)):
                both = (m[i] > 0) & (m[j] > 0); d = int((both & (m[i] != m[j])).sum()); c = int(both.sum())
                f.write(f"{taxa[i]}\t{taxa[j]}\t{c}\t{d}\t{d / max(c, 1):.6f}\n")
    ix = {t: i for i, t in enumerate(taxa)}
    if all(t in ix for t in ("HSA", "PTR", "GGO", "PPY", "PAB")):
        hc, hg, cg = patterns(m, [ix["HSA"], ix["PTR"], ix["GGO"]], [ix["PPY"], ix["PAB"]])
        open(out + ".patterns.tsv", "w").write(f"HSA+PTR\tHSA+GGO\tPTR+GGO\n{hc}\t{hg}\t{cg}\n")
    print(f"{out}: {n} models, {m.shape[1]} columns")


def _panel_part(arg):
    paths, taxa = arg
    ix = {t: i for i, t in enumerate(taxa)}
    diff = np.zeros((len(taxa), len(taxa))); comp = np.zeros_like(diff)
    for path in paths:
        aln = read_fa(path)
        if not aln: continue
        d, c = pair_counts(codes(aln, taxa))
        diff += d; comp += c
    return diff, comp


def panel(indir, out, threads):
    paths = sorted(glob.glob(indir + "/*.aln"))
    taxa = sorted({line[1:].strip() for p in paths[::50] for line in open(p) if line[0] == ">"})
    parts = [(paths[i::threads], taxa) for i in range(threads)]
    with multiprocessing.Pool(threads) as pool: res = pool.map(_panel_part, parts)
    diff = sum(r[0] for r in res); comp = sum(r[1] for r in res)
    dist = diff / np.maximum(comp, 1)
    with open(out + ".dist.tsv", "w") as f:
        f.write("\t".join([""] + taxa) + "\n")
        for t, row in zip(taxa, dist): f.write(t + "\t" + "\t".join(f"{x:.7f}" for x in row) + "\n")
    np.save(out + ".compared.npy", comp)
    print(f"{out}: {len(paths)} models, {len(taxa)} sequences, compared bases per pair median {np.median(comp):.0f}")


def selftest():
    assert pick_loci({"a": ("c", 1, 10, 2, 8), "b": ("c", 5, 20, 3, 9), "d": ("c", 30, 40, 1, 11), "e": ("k", 1, 5, 1, 5)}) == ["b", "d", "e"]
    taxa = ["H", "C", "G", "O1", "O2"]
    m = codes({"H": "AACGTA-", "C": "AACTTAA", "G": "ATGTTAA", "O1": "ATGGTAA", "O2": "ATGGTCA"}, taxa)
    assert m[0].tolist() == [1, 1, 2, 3, 4, 1, 0]
    # column 1: H and C share A against T; column 2: H and C share C; column 3: C and G share T; column 5 outgroups disagree
    assert patterns(m, [0, 1, 2], [3, 4]) == [2, 0, 1]
    d, c = pair_counts(m)
    assert d[0, 1] == 1 and c[0, 1] == 6 and d[0, 2] == 3 and c[3, 4] == 7 and d[3, 4] == 1
    print("tree.py selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or a[0] in ("-h", "--help"): print(__doc__)
    elif a[0] in ("selftest", "--selftest"): selftest()
    elif a[0] == "select": select(a[1], a[2], a[3:])
    elif a[0] == "seqs": seqs(*a[1:5])
    elif a[0] == "split": split(a[1], a[3].split(","), a[4:])
    elif a[0] == "species": species(a[1], a[2], a[3:])
    elif a[0] == "panel": panel(a[1], a[2], int(a[4]) if len(a) > 4 else 8)
    else: sys.exit(__doc__)
