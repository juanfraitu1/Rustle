#!/usr/bin/env python3
"""Row 2012 (docs/PREREG_tandem_gap_repair_2026-11-30.md): reads whose "intron" is a tandem-repeat length difference.

  tandem_gaps.py repair BAM FASTA OUT_BAM OUT_PREFIX [THREADS]
  tandem_gaps.py score NAME BASE.gtf REPAIRED.gtf TRUTH.gtf OUT_PREFIX.sites.tsv
  tandem_gaps.py --selftest

Where the sample has fewer units of a tandem repeat than the reference, the spliced aligner writes the missing units as an
N operation without splice sites and the strict junction gate drops the read. Rule (frozen): an N of <= 10 kb whose ends
are not GT-AG / GC-AG / AT-AC on either strand and whose 11-mers are found in its own flanks (each flank as long as the gap,
100 to 2,000 bases) for a share >= 0.5 is rewritten as a deletion, so the exon runs through. Every record is tested on its
own (no read count). OUT_BAM = BAM with those CIGARs rewritten (same order); OUT_PREFIX.sites.tsv and .reads.tsv say what
was changed. Canonical introns are never touched."""
import sys, os, collections, multiprocessing

K, MAXGAP, SHARE = 11, 10000, 0.5
CANON = {"GTAG", "GCAG", "ATAC", "CTAC", "CTGC", "GTAT"}  # both strands


def flank_share(seg, left, right):
    """share of seg's k-mer positions that occur in the flanks."""
    n = len(seg) - K + 1
    if n < 1:
        return 0.0
    fl = {f[i:i + K] for f in (left, right) for i in range(len(f) - K + 1)}
    return sum(seg[i:i + K] in fl for i in range(n)) / n


def is_tandem_gap(ref, p, L, cache=None):
    """(rewrite?, motif, share) for an N of length L at 0-based p of the contig sequence ref."""
    if cache is not None and (p, L) in cache:
        return cache[(p, L)]
    motif = ref[p:p + 2] + ref[p + L - 2:p + L]
    if motif in CANON or L > MAXGAP:
        out = (False, motif, 0.0)
    else:
        w = min(max(L, 100), 2000)
        s = flank_share(ref[p:p + L], ref[max(0, p - w):p], ref[p + L:p + L + w])
        out = (s >= SHARE, motif, s)
    if cache is not None:
        cache[(p, L)] = out
    return out


def fix(cigar, start, ref, cache):
    """(new cigar, [(pos, len)]) with the tandem-gap N operations turned into D."""
    p, out, done = start, [], []
    for op, L in cigar:
        if op == 3 and is_tandem_gap(ref, p, L, cache)[0]:
            out.append((2, L))
            done.append((p, L))
        else:
            out.append((op, L))
        if op in (0, 2, 3, 7, 8):
            p += L
    return out, done


def rewrite(job):
    bam, fa, contig, tmp = job
    import pysam
    ref, src, cache, log = pysam.FastaFile(fa).fetch(contig).upper(), pysam.AlignmentFile(bam), {}, []
    with pysam.AlignmentFile(tmp, "wb", template=src) as dst:
        for r in src.fetch(contig):
            if r.cigartuples and any(op == 3 for op, _ in r.cigartuples):
                cig, done = fix(r.cigartuples, r.reference_start, ref, cache)
                if done:
                    r.cigartuples = cig
                    for t in ("NM", "MD", "cs"):  # stale after the rewrite (the assembler reads AS only)
                        if r.has_tag(t):
                            r.set_tag(t, None)
                    log.append((r.query_name, contig, r.reference_start, int(r.is_secondary), ";".join(f"{p}:{L}" for p, L in done)))
            dst.write(r)
    return contig, log, {k: v for k, v in cache.items() if v[0]}


def repair(bam, fa, out, pre, thr=16):
    import pysam
    refs = pysam.AlignmentFile(bam).references
    tmps = [f"{out}.{i}.tmp.{os.getpid()}.bam" for i in range(len(refs))]
    with multiprocessing.Pool(int(thr)) as pool:
        res = pool.map(rewrite, [(bam, fa, c, t) for c, t in zip(refs, tmps)], chunksize=1)
    pysam.cat("-o", out, *tmps)
    pysam.index(out)
    for t in tmps:
        os.remove(t)
    n, sites = 0, 0
    with open(pre + ".reads.tsv", "w") as fr, open(pre + ".sites.tsv", "w") as fs:
        fr.write("read\tcontig\tstart\tsecondary\tgaps\n")
        fs.write("contig\tpos\tlen\tmotif\tflank_share\trecords\n")
        for contig, log, cache in res:
            cnt = collections.Counter(g for l in log for g in l[4].split(";"))
            for l in log:
                fr.write("\t".join(map(str, l)) + "\n")
                n += 1
            for (p, L), (_, motif, s) in sorted(cache.items()):
                fs.write(f"{contig}\t{p}\t{L}\t{motif}\t{s:.3f}\t{cnt[f'{p}:{L}']}\n")
                sites += 1
    print(f"{sites} tandem-gap sites, {n} records rewritten")


def chains(path):
    """{(contig, strand, intron chain)} -> exons of one transcript with that chain (1-based closed, as in the GTF)."""
    import re
    ex = collections.defaultdict(list)
    for l in open(path):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            ex[(f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))].append((int(f[3]), int(f[4])))
    out = {}
    for (c, s, _), e in ex.items():
        e.sort()
        if len(e) > 1:
            out[(c, s, tuple((a[1], b[0]) for a, b in zip(e, e[1:])))] = e
    return out


def score(name, base, rep, truth, sites):
    A, B, T = chains(base), chains(rep), set(chains(truth))
    st = collections.defaultdict(list)
    for l in list(open(sites))[1:]:
        f = l.split("\t")
        st[f[0]].append((int(f[1]) + 1, int(f[1]) + int(f[2])))  # 1-based closed
    at_site = lambda k, ex: any(a <= x and y <= b for x, y in st.get(k[0], ()) for a, b in ex)
    new, lost = set(B) - set(A), set(A) - set(B)
    ca, cb = len(set(A) & T), len(set(B) & T)
    print(f"{name}\tbase {len(A)} / {ca} / {ca / len(A):.4f}\trepaired {len(B)} / {cb} / {cb / len(B):.4f}"
          f"\tnew {len(new)} ({len(new & T)} annotated; {sum(at_site(k, B[k]) for k in new)} with a repaired site in an exon, "
          f"{sum(at_site(k, B[k]) for k in new & T)} of them annotated)"
          f"\tlost {len(lost)} ({len(lost & T)} annotated)"
          f"\tG1 {'holds' if len(new & T) >= 10 else 'fails'}\tG2 {'holds' if 3 * len(lost & T) <= len(new & T) else 'fails'}"
          f"\tG3 {'holds' if new and len(new & T) / len(new) >= ca / len(A) - 0.05 else 'fails'}")


def selftest():
    u = "ACGTTGCAAGGCTTACGGATCCATGCAAT"  # 29-base unit, 6 copies; a read lacking two of them
    ref = "T" * 120 + "GATTACAGATCCGGTTAACCATG" * 4 + u * 6 + "C" * 150 + "GT" + "ACGATCGGATTCAGGCTAGCTAGGATCTTTAGCAAGCTTCGA" * 3 + "AG" + "G" * 50
    p = ref.index(u) + len(u)
    assert is_tandem_gap(ref, p, 2 * len(u))[0]
    intron = ref.index("C" * 150) + 150
    assert not is_tandem_gap(ref, intron, 2 + 42 * 3 + 2)[0] and is_tandem_gap(ref, intron, 130)[1] == "GTAG"  # canonical: untouched
    cig, done = fix([(7, p - 100), (3, 58), (7, 40)], 100, ref, {})
    assert cig == [(7, p - 100), (2, 58), (7, 40)] and done == [(p, 58)]
    cig, done = fix([(7, intron - 100), (3, 130), (7, 20)], 100, ref, {})
    assert not done and cig[1] == (3, 130)
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        {"repair": repair, "score": score}[sys.argv[1]](*sys.argv[2:])
