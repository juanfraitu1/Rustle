#!/usr/bin/env python3
"""Step 0 (descriptive): transcribed tandem repeats and palindromes in one BAM.

A. Tandem-repeat length changes inside transcripts: every gap of a primary alignment (N of any motif, D >= 30, I >= 30)
   is tested for being a copy of the sequence next to it (share of the gap's 11-mers found in the flanks). Canonical
   introns are the control: they should almost never look like their flanks.
B. Near-tied placements (ms within 10 of the read's best, from the as_table) sorted into inverted pairs on one contig
   (palindrome arms), direct pairs (tandem) and other contigs.

usage: step0.py scan BAM FASTA AS_TABLE OUT_PREFIX [THREADS]
"""
import sys, collections, multiprocessing, gzip

K, MINGAP, MAXGAP, BAND = 11, 30, 10000, 10
CANON = {"GTAG", "GCAG", "ATAC", "CTAC", "CTGC", "GTAT"}  # both strands


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def tandem_score(seg, left, right):
    """(share of seg's k-mer positions present in the flanks, distinct k-mer ratio of seg)."""
    n = len(seg) - K + 1
    if n < 1:
        return 0.0, 1.0
    fl = kmers(left) | kmers(right)
    ks = [seg[i:i + K] for i in range(n)]
    return sum(k in fl for k in ks) / n, len(set(ks)) / n


def shift(ref, p, L):
    """bases a deletion [p, p+L) can slide left + right without changing the result (>= L: whole exact unit)."""
    r = 0
    while p + L + r < len(ref) and ref[p + r] == ref[p + L + r] and r < 3 * L:
        r += 1
    l = 0
    while p - l - 1 >= 0 and ref[p - l - 1] == ref[p + L - l - 1] and l < 3 * L:
        l += 1
    return l + r


def scan(contig):
    import pysam
    bam, ref = pysam.AlignmentFile(G_BAM), pysam.FastaFile(G_FA).fetch(contig).upper()
    ev, ins_seq, ties, n_pri = collections.Counter(), {}, [], 0
    for r in bam.fetch(contig):
        if r.is_unmapped or r.is_supplementary:
            continue
        best = G_TIES.get(r.query_name)
        if best is not None and r.has_tag("ms") and r.get_tag("ms") >= best - BAND:
            ties.append((r.query_name, contig, r.reference_start, r.reference_end, int(r.is_reverse), int(r.is_secondary),
                         r.get_tag("ms"), sum(1 for op, _ in r.cigartuples if op == 3)))
        if r.is_secondary:
            continue
        n_pri += 1
        p, q, seq = r.reference_start, 0, None
        for op, L in r.cigartuples:
            if op == 3 or (op == 2 and L >= MINGAP):
                ev[("N" if op == 3 else "D", p, L)] += 1
            elif op == 1 and L >= MINGAP:
                ev[("I", p, L)] += 1
                if ("I", p, L) not in ins_seq:
                    seq = seq or r.query_sequence
                    ins_seq[("I", p, L)] = seq[q:q + L].upper()
            if op in (0, 2, 3, 7, 8):
                p += L
            if op in (0, 1, 4, 7, 8):
                q += L
    rows, ctrl = [], collections.Counter()
    for (kind, p, L), n in ev.items():
        motif = ref[p:p + 2] + ref[p + L - 2:p + L] if kind != "I" else "."
        canon = kind == "N" and motif in CANON
        if n < 2 or L > MAXGAP:
            continue
        W = min(max(L, 100), 2000)
        seg = ins_seq[(kind, p, L)] if kind == "I" else ref[p:p + L]
        right = ref[p:p + W] if kind == "I" else ref[p + L:p + L + W]
        c, d = tandem_score(seg, ref[max(0, p - W):p], right)
        if canon:  # control: keep only the distribution
            ctrl[(min(int(c * 10), 9), L < 200)] += 1
            if c < 0.5:
                continue
        span = sum(1 for r in bam.fetch(contig, p, p + 1) if not (r.is_secondary or r.is_supplementary)
                   and r.reference_start < p - 10 and r.reference_end > p + (0 if kind == "I" else L) + 10) if n >= 3 else 0
        rows.append((contig, kind, p, L, n, span, motif, int(canon), round(c, 3), round(d, 3), shift(ref, p, L) if kind != "I" else -1))
    return contig, n_pri, rows, ctrl, ties


def main():
    global G_BAM, G_FA, G_TIES
    import pysam
    _, _, G_BAM, G_FA, tab, out = sys.argv[:6]
    threads = int(sys.argv[6]) if len(sys.argv) > 6 else 16
    G_TIES = {}
    for l in open(tab):  # near-tied molecules: second_ms >= best_ms - BAND
        if l[0] != "#":
            f = l.split("\t", 9)
            if f[7] != "-1" and int(f[6]) > 0 and int(f[7]) >= int(f[6]) - BAND:
                G_TIES[f[0]] = int(f[6])
    contigs = sorted(pysam.AlignmentFile(G_BAM).references, key=lambda c: -pysam.AlignmentFile(G_BAM).get_reference_length(c))
    n_pri, ctrl = 0, collections.Counter()
    with multiprocessing.Pool(threads) as pool, open(out + ".events.tsv", "w") as fe, gzip.open(out + ".ties.tsv.gz", "wt") as ft:
        fe.write("contig\tkind\tpos\tlen\treads\tspanning\tmotif\tcanonical\tflank_share\tdistinct\tshift\n")
        ft.write("read\tcontig\tstart\tend\treverse\tsecondary\tms\tintrons\n")
        for contig, n, rows, c, ties in pool.imap_unordered(scan, contigs):
            n_pri += n
            ctrl.update(c)
            for r in rows:
                fe.write("\t".join(map(str, r)) + "\n")
            for t in ties:
                ft.write("\t".join(map(str, t)) + "\n")
    with open(out + ".control.tsv", "w") as f:
        f.write(f"#primaries\t{n_pri}\tnear_tied_molecules\t{len(G_TIES)}\n#canonical introns (>= 2 reads, <= {MAXGAP} bp) by flank_share decile and length < 200\n")
        for (dec, short), n in sorted(ctrl.items()):
            f.write(f"{dec / 10:.1f}\t{'short' if short else 'long'}\t{n}\n")


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        u = "ACGTTGCAAGGCTTACGGATCCATGCAAT"  # 29-base unit
        ref = "T" * 50 + "GATTACAGATTACACCGGTTAACC" * 3 + u * 4 + "C" * 60
        p = ref.index(u) + len(u)
        assert shift(ref, p, len(u)) >= len(u)
        assert tandem_score(u, ref[p - 100:p], ref[p + 29:p + 129])[0] == 1.0
        assert tandem_score("ACGATCGGATTCAGGCTAGCTAGGATCTTTAGC", ref[:100], ref[-60:])[0] == 0.0
        print("ok")
    else:
        main()
