#!/usr/bin/env python3
"""Spare chains from the sub-chain and retained-intron rules when their read ends show an isoform of its own
(register 2255; driver step final_end_rescue, RUSTLE_END_RESCUE).

    end_rescue.py PREFIX.gtf PREFIX.polish_reasons.tsv BAM PREFIX.final.gtf OUT.gtf [THREADS] [--fasta GENOME.fa]   |   end_rescue.py --selftest

Rule A (dropped as a sub-chain, `ism`): against the strongest kept chain that contains it, the chain's end on a side
where it is shorter lies >= 20 bp inside any intron of that chain on that side (register 2276) (so it is not a truncation), it has >= 5 exact primary
reads, and >= 0.8 of them end within 10 bp of the commonest end on every side where it is shorter. With --fasta, a chain
whose 3' end is the one inside the intron and is followed by >= 12 A in the next 20 genome nt is not kept (internal
priming, register 2262).
Rule B (dropped as a retained intron, `ret`): >= 8 exact primary reads (register 2276; 20 before), >= 0.9 of them start AND end within 10 bp of
the commonest start and end.
A chain that passes and is not in PREFIX.final.gtf is written to OUT.gtf with its commonest read start / end as ends
(rescued "ends_ism" | "ends_ret"). Nothing else changes. Last stdout line = summary."""
import sys, re, os, collections

INTO, A_READS, A_TIGHT, B_READS, B_TIGHT, WIN = 20, 5, 0.8, 8, 0.9, 10
PA_WIN, PA_MIN = 20, 12

def reach(ch, L, R, containers):
    """-> (bp the left end lies inside an intron of the strongest container, same for the right end, exons before, after) or None."""
    cs = [(n, k) for n, k in containers if k != ch and part(ch, k)]
    if not cs: return None
    _, k = max(cs); i = k.index(ch[0]); bef = i; aft = len(k) - i - len(ch)
    # register 2276: any intron of the container on that side, not only the nearest (an end that runs through whole introns)
    inl = max([b - L for a, b in k[:i] if a < L < b], default=0); inr = max([R - a for a, b in k[i + len(ch):] if a < R < b], default=0)
    return inl, inr, bef, aft

def primed(fa, c, strand, L, R, inl, inr):
    """3' end inside the intron and A-rich genome after it."""
    if strand == '+' and inr >= INTO: return fa.fetch(c, R, R + PA_WIN).upper().count('A') >= PA_MIN
    if strand == '-' and inl >= INTO: return fa.fetch(c, max(L - 1 - PA_WIN, 0), L - 1).upper().count('T') >= PA_MIN
    return False

def chain(e): return tuple((a[1], b[0]) for a, b in zip(e, e[1:]))
def part(a, b): return len(a) <= len(b) and a[0] in b and b[b.index(a[0]):b.index(a[0]) + len(a)] == a

def decide(rule, ch, ends, containers):
    """ends = [(start, end)] of the exact primary reads; containers = [(reads, chain)] kept chains sharing ch[0].
    -> (start, end) to emit, or None."""
    if not ends: return None
    L = collections.Counter(x[0] for x in ends).most_common(1)[0][0]; R = collections.Counter(x[1] for x in ends).most_common(1)[0][0]
    tl = sum(abs(x[0] - L) <= WIN for x in ends) / len(ends); tr = sum(abs(x[1] - R) <= WIN for x in ends) / len(ends)
    if rule == 'ret': return (L, R) if len(ends) >= B_READS and min(tl, tr) >= B_TIGHT else None
    q = reach(ch, L, R, containers)
    if not q or len(ends) < A_READS: return None
    inl, inr, bef, aft = q
    sides = [tl] * (bef > 0) + [tr] * (aft > 0)
    return (L, R) if max(inl, inr) >= INTO and sides and min(sides) >= A_TIGHT else None

def work(job):
    import pysam
    bam, c, drops, kept, fasta = job; fa = pysam.FastaFile(fasta) if fasta else None; want = {d[0] for d in drops}; E = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam).fetch(c):
        if r.is_secondary or r.is_supplementary: continue
        pos = r.reference_start; ch = []
        for op, n in r.cigartuples:
            if op == 3: ch.append((pos, pos + n + 1))            # GTF convention: (exon end, next exon start)
            if op in (0, 2, 3, 7, 8): pos += n
        ch = tuple(ch)
        if ch in want: E[ch].append((r.reference_start + 1, pos))
    by0 = collections.defaultdict(list)
    for n, k in kept:
        for j in k: by0[j].append((n, k))
    out = []
    for ch, rule, reads, strand, ex in drops:
        se = decide(rule, ch, E.get(ch, []), by0.get(ch[0], ()))
        if se and fa and rule == 'ism' and primed(fa, c, strand, *se, *reach(ch, *se, by0.get(ch[0], ()))[:2]): continue
        if se and se[0] <= ex[0][1] and ex[-1][0] <= se[1]: out.append((c, strand, rule, reads, [(se[0], ex[0][1])] + ex[1:-1] + [(ex[-1][0], se[1])]))
    return out

def selftest():
    big = ((100, 200), (300, 400), (500, 600)); sub = ((300, 400), (500, 600))
    e = [(150, 900)] * 5                                           # start 50 bp inside the container's first intron (100-200), tight
    assert decide('ism', sub, e, [(50, big)]) == (150, 900)
    assert decide('ism', sub, [(195, 900)] * 5, [(50, big)]) is None          # 5 bp inside: could be a truncation
    assert decide('ism', sub, [(250, 900)] * 5, [(50, big)]) is None          # starts in the container's exon
    assert decide('ism', sub, e[:4], [(50, big)]) is None                     # four reads
    assert decide('ism', sub, [(150, 900), (150, 900), (150, 900), (120, 900), (110, 900)], [(50, big)]) is None   # ragged
    assert decide('ret', sub, [(10, 900)] * 8, []) == (10, 900) and decide('ret', sub, [(10, 900)] * 7, []) is None
    assert reach(sub, 150, 900, [(50, big)]) == (50, 0, 1, 0)
    assert reach(((100, 200),), 50, 560, [(50, big)]) == (0, 60, 0, 2)                 # end inside the second next intron
    class F:
        def fetch(self, c, a, b): return 'AAAAAAAAAAAAAACGCGCG' if a == 900 else 'TTTTTTTTTTTTTTCGCGCG' if b == 149 else 'ACGT' * 5
    assert primed(F(), 'c', '+', 150, 900, 0, 30) and not primed(F(), 'c', '+', 150, 900, 50, 0)     # only when the 3' end is the intronic one
    assert primed(F(), 'c', '-', 150, 900, 50, 0) and not primed(F(), 'c', '+', 150, 901, 0, 30)
    print('end_rescue selftest ok')

def main():
    a = sys.argv[1:]
    if '--selftest' in a: return selftest()
    fasta = a.pop(a.index('--fasta') + 1) if '--fasta' in a else None
    if fasta: a.remove('--fasta')
    base, reasons, bam, final, out = a[:5]; thr = int(a[5]) if len(a) > 5 else 16
    import multiprocessing
    def gtf(p):
        ex = collections.defaultdict(list); rd = {}
        for l in open(p):
            f = l.split('\t')
            if len(f) < 9 or f[2] not in ('exon', 'transcript'): continue
            t = (f[0], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))
            if f[2] == 'exon': ex[t].append((int(f[3]), int(f[4])))
            else:
                q = re.search(r'reads "(\d+)"', f[8]); rd[t] = int(q.group(1)) if q else 0
        return {t: sorted(e) for t, e in ex.items() if len(e) > 1}, rd
    K, rd = gtf(base); kept = collections.defaultdict(list)
    for t, e in K.items(): kept[t[0]].append((rd.get(t, 0), chain(e)))
    have = {(t[0], chain(e)) for t, e in gtf(final)[0].items()}
    drops = collections.defaultdict(list); seen = set()
    for l in list(open(reasons))[1:]:
        f = l.rstrip('\n').split('\t')
        if f[5] not in ('ism', 'ret'): continue
        ex = [tuple(map(int, x.split('-'))) for x in f[3].split(',')]; ch = chain(ex)
        if not ch or (f[1], ch) in seen or (f[1], ch) in have: continue
        seen.add((f[1], ch)); drops[f[1]].append((ch, f[5], int(f[4]), f[2], ex))
    jobs = [(bam, c, d, kept.get(c, []), fasta) for c, d in sorted(drops.items(), key=lambda x: -len(x[1]))]
    n = collections.Counter()
    with multiprocessing.Pool(thr) as pool, open(out + '.tmp', 'w') as w:
        for rows in pool.imap(work, jobs):
            for c, st, rule, reads, ex in rows:
                n[rule] += 1; t = f'ER_{c}_{ex[0][0]}_{n["ism"] + n["ret"]}'
                at = f'gene_id "{t}"; transcript_id "{t}"; reads "{reads}"; rescued "ends_{rule}";'
                w.write(f'{c}\tRustle\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t{st}\t.\t{at}\n' + ''.join(f'{c}\tRustle\texon\t{x}\t{y}\t.\t{st}\t.\t{at}\n' for x, y in ex))
    os.replace(out + '.tmp', out)
    print(f'{n["ism"]} sub-chain and {n["ret"]} retained-intron drops kept by their read ends')

if __name__ == '__main__':
    main()
