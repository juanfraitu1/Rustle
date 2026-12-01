#!/usr/bin/env python3
"""Read support for the length tail of cat_length.py (2026-12-01; rules in docs/CAT_LONGER_MODELS_2026-12-01.md,
section "Read support for the tail", written before the run).

E: for 'past the ends' genes with the extra mostly at the 3' end (both directions): where do same-strand primary reads end,
   at the long model's 3' end or at the short model's?
I: for CAT-longer 'inside' genes: do reads keep the intron sequence the long CAT model covers, or splice over it?
Strand: reads are oriented FLNC aligned with -uf, so the alignment strand is the transcript strand.
usage: cat_length_reads.py CAT.bed REFSEQ.gff CHROM_MAP.tsv TAIL.tsv BAM LABEL OUTPREFIX
writes OUTPREFIX.LABEL.ends.tsv, OUTPREFIX.LABEL.inside.tsv, OUTPREFIX.LABEL.summary.txt"""
import collections
import os
import statistics as st
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cat_length as cl  # noqa: E402

W, MIN_READS, MIN_SUPPORT, MIN_GAP, MIN_RET = 200, 5, 2, 500, 50


def read_strand_ok(r, strand):
    return (r.is_reverse and strand == '-') or (not r.is_reverse and strand == '+')


def primaries(bam, chrom, lo, hi, strand):
    for r in bam.fetch(chrom, max(0, lo), hi):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or not read_strand_ok(r, strand):
            continue
        yield r


def ends_test(bam, long_t, short_t):
    """3' end positions of reads around the short model's last exon and the long model's end."""
    plus = long_t['str'] == '+'
    s_end = short_t['hi'] if plus else short_t['lo']
    l_end = long_t['hi'] if plus else long_t['lo']
    if abs(l_end - s_end) < MIN_GAP:
        return None
    last = short_t['ex'][-1] if plus else short_t['ex'][0]
    lo, hi = (last[0], l_end + W) if plus else (l_end - W, last[1])
    lo, hi = min(lo, hi), max(lo, hi)
    n = at_long = at_short = past = 0
    for r in primaries(bam, long_t['chr'], lo, hi, long_t['str']):
        e = r.reference_end if plus else r.reference_start
        if not (lo <= e <= hi):
            continue
        n += 1
        at_long += abs(e - l_end) <= W
        at_short += abs(e - s_end) <= W
        past += (e - s_end > W) if plus else (s_end - e > W)
    return dict(n=n, at_long=at_long, at_short=at_short, past=past, gap=abs(l_end - s_end))


def intron_bases(long_t, short_t):
    """bases of long_t's exons that fall inside short_t's introns, as merged intervals."""
    out = []
    for a, b in short_t['introns']:
        for s, e in long_t['ex']:
            x, y = max(s, a), min(e, b)
            if y > x:
                out.append((x, y))
    return out


def other_introns(long_t, short_t):
    """post hoc control: short_t's introns that long_t's exons do not touch."""
    return [(a, b) for a, b in short_t['introns'] if not any(s < b and a < e for s, e in long_t['ex'])]


def inside_test(bam, long_t, short_t, R=None):
    R = intron_bases(long_t, short_t) if R is None else R
    if not R:
        return None
    lo, hi = min(a for a, _ in R), max(b for _, b in R)
    ret = spl = 0
    for r in primaries(bam, long_t['chr'], lo, hi, long_t['str']):
        aligned = skipped = span_in_R = 0
        pos = r.reference_start
        for op, ln in r.cigartuples:
            if op in (0, 7, 8, 2, 3):  # M = X D N consume reference
                seg = (pos, pos + ln)
                ov = sum(max(0, min(seg[1], b) - max(seg[0], a)) for a, b in R)
                if op in (0, 7, 8):
                    aligned += ov
                elif op == 3:
                    skipped += ov
                span_in_R += ov
                pos += ln
        if aligned >= MIN_RET:
            ret += 1
        elif span_in_R and skipped >= 0.5 * span_in_R:
            spl += 1
    return dict(n=ret + spl, retain=ret, splice=spl, R_bp=sum(b - a for a, b in R))


def main():
    cat_bed, rs_gff, mapf, tail_tsv, bam_path, label, out = sys.argv[1:8]
    cmap = {}
    for l in open(mapf):
        f = l.rstrip('\n').split('\t')
        if len(f) >= 2 and f[1] != '-':
            cmap[f[0]] = f[1]
    cat, rs = cl.load_cat(cat_bed, cmap), cl.load_refseq(rs_gff)
    G = {'CAT': collections.defaultdict(list), 'RefSeq': collections.defaultdict(list)}
    for name, d in (('CAT', cat), ('RefSeq', rs)):
        for t in d.values():
            cl.finish(t)
            G[name][t['gene']].append(t)
    bam = pysam.AlignmentFile(bam_path)
    ends_rows, inside_rows, control_rows = [], [], []
    for l in list(open(tail_tsv))[1:]:
        f = l.rstrip('\n').split('\t')
        direction, klass, gene, note = f[0], f[1], f[2], f[-1]
        A, B = (G['CAT'], G['RefSeq']) if direction == 'CAT longer' else (G['RefSeq'], G['CAT'])
        long_t = max(A[gene], key=lambda t: t['L'])
        same = [t for t in B[gene] if cl.overlaps(t, long_t)]
        if not same:
            continue
        short_t = max(same, key=lambda t: t['L'])
        if klass == 'past the ends':
            o5, o3 = (int(x.split('=')[1]) for x in note.split(';'))
            if o3 <= o5:
                continue
            r = ends_test(bam, long_t, short_t)
            if r:
                ends_rows.append((direction, gene, r))
        elif klass == 'inside' and direction == 'CAT longer':
            r = inside_test(bam, long_t, short_t)
            if r:
                inside_rows.append((gene, r))
                c = other_introns(long_t, short_t)
                rc = inside_test(bam, long_t, short_t, c) if c else None
                if rc:
                    control_rows.append((gene, rc))
    lines = [f'{label}: {bam_path}']
    for direction in ('CAT longer', 'RefSeq longer'):
        rows = [r for d, _, r in ends_rows if d == direction]
        ev = [r for r in rows if r['n'] >= MIN_READS]
        if not ev:
            lines.append(f'E {direction}: no evaluable gene ({len(rows)} tested)')
            continue
        lines.append(f"E {direction}: tested {len(rows)}, evaluable (>= {MIN_READS} reads) {len(ev)}; "
                     f"long end supported {sum(r['at_long'] >= MIN_SUPPORT for r in ev) / len(ev):.3f}, "
                     f"short end supported {sum(r['at_short'] >= MIN_SUPPORT for r in ev) / len(ev):.3f}, "
                     f"both {sum(r['at_long'] >= MIN_SUPPORT and r['at_short'] >= MIN_SUPPORT for r in ev) / len(ev):.3f}, "
                     f"neither {sum(r['at_long'] < MIN_SUPPORT and r['at_short'] < MIN_SUPPORT for r in ev) / len(ev):.3f}; "
                     f"median share of reads ending > {W} bp past the short end {st.median(r['past'] / r['n'] for r in ev):.3f}; "
                     f"median gap {st.median(r['gap'] for r in ev):.0f} bp")
    ev = [r for _, r in inside_rows if r['n'] >= MIN_READS]
    if ev:
        shares = [r['retain'] / r['n'] for r in ev]
        lines.append(f"I CAT longer inside: tested {len(inside_rows)}, evaluable {len(ev)}; median retained share {st.median(shares):.3f}; "
                     f"share of genes with >= {MIN_SUPPORT} retaining reads {sum(r['retain'] >= MIN_SUPPORT for r in ev) / len(ev):.3f}; "
                     f"retained share >= 0.5 in {sum(s >= 0.5 for s in shares) / len(ev):.3f} of genes")
    else:
        lines.append(f'I: no evaluable gene ({len(inside_rows)} tested)')
    evc = [r for _, r in control_rows if r['n'] >= MIN_READS]
    if evc:
        sc = [r['retain'] / r['n'] for r in evc]
        lines.append(f"I control (POST HOC, same genes, RefSeq introns the CAT model does not touch): evaluable {len(evc)}; median retained share {st.median(sc):.3f}; "
                     f">= {MIN_SUPPORT} retaining reads {sum(r['retain'] >= MIN_SUPPORT for r in evc) / len(evc):.3f}; retained share >= 0.5 in {sum(s >= 0.5 for s in sc) / len(evc):.3f}")
    with open(f'{out}.{label}.ends.tsv', 'w') as fh:
        fh.write('direction\tgene\treads\tat_long_end\tat_short_end\tpast_short_end\tgap_bp\n')
        for d, g, r in ends_rows:
            fh.write(f"{d}\t{g}\t{r['n']}\t{r['at_long']}\t{r['at_short']}\t{r['past']}\t{r['gap']}\n")
    with open(f'{out}.{label}.inside.tsv', 'w') as fh:
        fh.write('gene\treads\tretain\tsplice\tR_bp\n')
        for g, r in inside_rows:
            fh.write(f"{g}\t{r['n']}\t{r['retain']}\t{r['splice']}\t{r['R_bp']}\n")
    open(f'{out}.{label}.summary.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
