#!/usr/bin/env python3
"""Which members of a multi-copy family are COPIES (definition adopted by the user 2026-12-06).

    copy_label.py PREFIX OUT.tsv [--cover 0.8] [--identity 0.90] [--threads 4]     (minimap2 on PATH)
    copy_label.py --selftest

A family of stage `families` (the multi-copy family) holds true copies beside fusion partners, host genes and diverged
members. A member is a COPY when another member of its family is very similar to it: alignments cover >= --cover of the
shorter of the two sequences at >= --identity matching columns. The label says on what the likeness rests:
  copy              as a locus (introns included) AND as a transcript
  copy_locus        as a locus only (e.g. the two loci were assembled with different isoforms)
  copy_transcript   as a transcript only (e.g. a processed copy, or loci of very different extent)
  member            no such partner: in the family, not called a copy
Locus likeness is read from PREFIX.fam.loci.gated.paf (the all-vs-all of locus spans the stage already made), transcript
likeness from minimap2 asm20 of the representative transcripts PREFIX.fam.copies.fa. Extra representatives of one locus
(GENE.pK) are not partners of each other. A label, nothing is removed.
The bars are the description's of 2026-12-06 (workspace copy_definition_2026-12-06), not a tested rule: on WTC11 r2 and
mouse testis 0.76 / 0.92 of the members alike as loci are alike as transcripts, and shared reads sit in that class.
OUT.tsv: gene_id, family_id, copy_label, partner (the most similar member by the evidence of the label), locus_cover,
locus_identity, transcript_cover, transcript_identity (of the best partner on each; 0 = no alignment), tandem_gap (bases from
the locus to the nearest other member of its family on the contig, 0 = they overlap, `.` = none there; row 2385: read
"tandem" off this column, within 500 kb finds 0.92 of the annotated tandem genes; a coordinate, no model)."""
import sys, os, re, subprocess, collections, itertools, argparse

def pairs(lines, key):
    """PAF lines -> {(a, b) sorted: (coverage of the shorter sequence, identity)} over every record of the pair"""
    P = collections.defaultdict(list); L = {}
    for l in lines:
        f = l.split('\t', 11); a, b = key(f[0]), key(f[5])      # the 11 fixed columns; the CIGAR is not split
        if a is None or b is None or a == b: continue
        L[a] = int(f[1]); L[b] = int(f[6])
        P[tuple(sorted((a, b)))].append(((int(f[2]), int(f[3])) if int(f[1]) <= int(f[6]) else (int(f[7]), int(f[8])), int(f[9]), int(f[10])))
    out = {}
    for k, recs in P.items():
        c = 0; end = -1
        for s, e in sorted(r[0] for r in recs):
            if e > end: c += e - max(s, end); end = e
        out[k] = (min(1.0, c / min(L[k[0]], L[k[1]])), sum(r[1] for r in recs) / max(1, sum(r[2] for r in recs)))
    return out

def label(members, G, T, cover, identity):
    """members {gene: family}; G, T from pairs() -> {gene: (label, partner, (gc, gi), (tc, ti))}"""
    base = lambda g: re.sub(r'\.p\d+$', '', g); fam = collections.defaultdict(list); out = {}
    for g, f in members.items(): fam[f].append(g)
    like = lambda v: v[0] >= cover and v[1] >= identity
    for f, m in fam.items():
        for g in m:
            best = {}
            for D, k in ((G, 'g'), (T, 't')):
                c = [(D.get(tuple(sorted((g, o))), (0.0, 0.0)), o) for o in m if base(o) != base(g)]
                best[k] = max(c, key=lambda x: (like(x[0]), x[0][0] * x[0][1], x[1])) if c else ((0.0, 0.0), '.')
            lg, lt = like(best['g'][0]), like(best['t'][0])
            out[g] = (('copy' if lt else 'copy_locus') if lg else ('copy_transcript' if lt else 'member'), best['g'][1] if lg else best['t'][1] if lt else '.', best['g'][0], best['t'][0])
    return out

def gaps(loci):
    """loci [(gene, family, chrom, start, end)] -> {gene: bases to the nearest other member of its family on the contig, '.' = none}"""
    base = lambda g: re.sub(r'\.p\d+$', '', g); by = collections.defaultdict(list); out = {}
    for g, f, c, s, e in loci: by[(f, c)].append((s, e, g))
    for m in by.values():   # shortcut: every pair of one family on one contig, quadratic; sort by start if a family ever holds 100,000 loci on a contig
        for s, e, g in m:
            d = [max(0, max(s, s2) - min(e, e2)) for s2, e2, o in m if base(o) != base(g)]
            out[g] = min(d) if d else '.'
    return out

def main(p, out, cover, identity, threads):
    R = [l.rstrip('\n').split('\t') for l in open(p + '.fam.copies.tsv')]; h = {c: i for i, c in enumerate(R[0])}; R = R[1:]
    members = {r[h['gene_id']]: r[h['family_id']] for r in R}; span = {}
    for r in R:
        for s in (int(r[h['locus_start']]), int(r[h['locus_start']]) + 1): span.setdefault(f"{r[h['chrom']]}:{s}-{r[h['locus_end']]}", r[h['gene_id']])
    tx = {f"{r[h['family_id']]}|{r[h['copy_idx']]}": r[h['gene_id']] for r in R}
    # minimap2 runs while the loci PAF (100 MB and more) is read (speed audit 2026-12-07); a thread drains its pipe, no file is written
    import threading
    m = subprocess.Popen(['minimap2', '-x', 'asm20', '-c', '-X', '--eqx', '-t', str(threads), p + '.fam.copies.fa', p + '.fam.copies.fa'], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    got = []; th = threading.Thread(target=lambda: got.append(m.communicate())); th.start()
    try: G = pairs(open(p + '.fam.loci.gated.paf'), span.get) if os.path.exists(p + '.fam.loci.gated.paf') else {}
    finally: th.join()
    if m.returncode or not got: sys.exit(f'copy_label: minimap2 failed: {got[0][1][-300:] if got else ""}')
    T = pairs(got[0][0].splitlines(), lambda n: tx.get('|'.join(n.split('|')[:2])))
    L = label(members, G, T, cover, identity); gap = gaps([(r[h['gene_id']], r[h['family_id']], r[h['chrom']], int(r[h['locus_start']]), int(r[h['locus_end']])) for r in R])
    with open(out + '.tmp', 'w') as w:
        w.write('gene_id\tfamily_id\tcopy_label\tpartner\tlocus_cover\tlocus_identity\ttranscript_cover\ttranscript_identity\ttandem_gap\n')
        for r in R:
            g = r[h['gene_id']]; l, o, a, b = L[g]; w.write(f'{g}\t{members[g]}\t{l}\t{o}\t{a[0]:.3f}\t{a[1]:.4f}\t{b[0]:.3f}\t{b[1]:.4f}\t{gap[g]}\n')
    os.replace(out + '.tmp', out); n = collections.Counter(v[0] for v in L.values())
    print(f'copy_label: {len(L)} members of {len(set(members.values()))} families: copy {n["copy"]}, copy_locus {n["copy_locus"]}, copy_transcript {n["copy_transcript"]}, member {n["member"]} '
          f'(a partner covering >= {cover} of the shorter at identity >= {identity})' + ('' if G else '; no locus alignments found, transcript evidence only') + f' -> {out}')

def selftest():
    paf = lambda q, ql, qs, qe, t, tl, ts, te, m, a: f'{q}\t{ql}\t{qs}\t{qe}\t+\t{t}\t{tl}\t{ts}\t{te}\t{m}\t{a}\t60'
    G = pairs([paf('A', 1000, 0, 500, 'B', 2000, 0, 500, 495, 500), paf('A', 1000, 400, 1000, 'B', 2000, 900, 1500, 590, 600), paf('C', 300, 0, 100, 'A', 1000, 0, 100, 99, 100)], lambda x: x)
    assert G[('A', 'B')] == (1.0, 1085 / 1100) and abs(G[('A', 'C')][0] - 100 / 300) < 1e-9          # overlapping pieces counted once; the shorter is the base
    mem = {'A': 'f', 'B': 'f', 'C': 'f', 'D': 'f', 'E.p1': 'f', 'E.p2': 'f'}
    T = {('A', 'B'): (0.9, 0.95), ('C', 'D'): (0.95, 0.99), ('E.p1', 'E.p2'): (1.0, 1.0)}
    L = label(mem, G, T, 0.8, 0.90)
    assert L['A'][:2] == ('copy', 'B') and L['B'][0] == 'copy' and L['C'][:2] == ('copy_transcript', 'D') and L['E.p1'][0] == 'member', L   # pieces of one locus are not partners
    assert label(mem, G, {}, 0.8, 0.90)['A'][0] == 'copy_locus' and label(mem, G, T, 0.8, 0.99)['A'][0] == 'member'
    assert gaps([('A', 'f', 'c1', 100, 200), ('B', 'f', 'c1', 700, 900), ('B.p1', 'f', 'c1', 150, 180), ('C', 'f', 'c2', 1, 9), ('D', 'g', 'c1', 201, 300), ('E.p1', 'f', 'c2', 5, 20), ('E.p2', 'f', 'c2', 30, 40)]) == \
        {'A': 0, 'B': 500, 'B.p1': 0, 'C': 0, 'D': '.', 'E.p1': 0, 'E.p2': 21}   # another family or contig does not count, nor a piece of the same locus
    print('copy_label selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else:
        ap = argparse.ArgumentParser(); ap.add_argument('prefix'); ap.add_argument('out'); ap.add_argument('--cover', type=float, default=0.8); ap.add_argument('--identity', type=float, default=0.90); ap.add_argument('--threads', type=int, default=4)
        a = ap.parse_args(); main(a.prefix, a.out, a.cover, a.identity, a.threads)
