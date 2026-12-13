#!/usr/bin/env python3
"""Drop the ECHO transcripts of an assembly (register 2242, docs/PREREG_false_copy_causes_2026-12-09.md). Not a default.

    echo_filter.py IN.gtf IN.bam AS_TABLE OUT.gtf [--gap 3] [--min 2] [--share 0.5] [--threads N] [--fragments]

IN.bam is the full BAM (not the seeding pool).
  PREFERRING  (per gene of the GTF) a primary whose read has no second place within --gap ms (the read sits here by more
              than a tie) and that has an intron of one of the gene's transcripts
  TIED        (per multi-exon transcript, records with exactly its intron chain) any record within --gap ms of its read's
              best, of a read that has a second place within --gap
A transcript is an echo when no read prefers its gene and at least --share of its tied reads are also tied reads of ONE
transcript at another place whose gene at least --min reads prefer: every read that tells the two places apart chose
the other one. Echoes are written to OUT.gtf.echo.tsv and left out of OUT.gtf; one-exon transcripts are never dropped.
--fragments (row 2243, amendment 1) drops TIED FRAGMENTS instead of echoes: a transcript whose intron chain is a contiguous
part of a longer transcript's chain at the same place, when no preferring primary has exactly its chain and at least --min
preferring primaries have exactly the longer one. (Without the near-tie band the assembler's own fragment rule, `ism`,
compares against a smaller read count and lets these through.)
The seeding rule (row 2241) drops preferring primaries with mapping quality < 20; this reads them as votes, not seeds."""
import sys, os, re, argparse, collections, multiprocessing
G = {}

def load_gtf(path):
    ex = collections.defaultdict(list); chrom = {}; gene = {}
    for l in open(path):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]) - 1, int(f[4]))); chrom[t] = f[0]; gene[t] = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
    return {t: (chrom[t], tuple((a[1], b[0]) for a, b in zip(sorted(e), sorted(e)[1:])), min(e)[0], max(e)[1], gene[t]) for t, e in ex.items()}

def work(contig):
    import pysam
    want = G['want'].get(contig, ()); imap = G['imap'].get(contig, {}); best = G['best']; gap = G['gap']; pref = collections.Counter(); tied = collections.defaultdict(set); pc = collections.Counter()
    for r in pysam.AlignmentFile(G['bam']).fetch(contig):
        if r.is_unmapped or r.is_supplementary or not r.has_tag('ms'): continue
        ch = []; p = r.reference_start
        for op, n in r.cigartuples:
            if op == 3: ch.append((p, p + n))
            if op in (0, 2, 3, 7, 8): p += n
        ch = tuple(ch)
        b, s = best.get(r.query_name, (None, None)); contested = b is not None and s is not None and s >= b - gap
        if not contested:
            if not r.is_secondary:
                for g in {g for i in ch for g in imap.get(i, ())}: pref[g] += 1
                if ch in want: pc[ch] += 1
        elif ch in want and r.get_tag('ms') >= b - gap: tied[ch].add(r.query_name)
    return contig, pref, tied, pc

def echoes(T, pref, tied, minpref=2, share=0.5):
    """T {tid: (chrom, chain, start, end)}; pref {(chrom, chain): n}; tied {(chrom, chain): names} -> {tid: (partner, shared, tied)}"""
    strong = collections.defaultdict(list)
    for t, (c, ch, a, b, *_) in T.items():
        if ch and pref.get((c, ch), 0) >= minpref:
            for n in tied.get((c, ch), ()): strong[n].append(t)
    out = {}
    for t, (c, ch, a, b, *_) in T.items():
        names = tied.get((c, ch), ())
        if not ch or not names or pref.get((c, ch), 0): continue
        cnt = collections.Counter(u for n in names for u in strong.get(n, ()) if T[u][0] != c or T[u][3] <= a or b <= T[u][2])
        if cnt and cnt.most_common(1)[0][1] >= share * len(names): u, k = cnt.most_common(1)[0]; out[t] = (u, k, len(names))
    return out

def fragments(T, pc, tied, minpref=2):
    """T as in echoes; pc {(chrom, chain): preferring primaries with exactly this chain} -> {tid: (container, tied reads, tied reads)}"""
    has = collections.defaultdict(list)
    for t, (c, ch, *_) in T.items():
        if pc.get((c, ch), 0) >= minpref:
            for i in ch: has[(c, i)].append(t)
    out = {}
    for t, (c, ch, *_) in T.items():
        if not ch or pc.get((c, ch), 0) or not tied.get((c, ch)): continue
        for u in has.get((c, ch[0]), ()):
            cu = T[u][1]; j = cu.index(ch[0])
            if len(cu) > len(ch) and cu[j:j + len(ch)] == ch: out[t] = (u, len(tied[(c, ch)]), len(tied[(c, ch)])); break
    return out

def run(gtf, bam, tab, out, gap=3, minpref=2, share=0.5, threads=1, frag=False):
    import pysam
    T = load_gtf(gtf); want = collections.defaultdict(set); best = {}; imap = collections.defaultdict(lambda: collections.defaultdict(set))
    for c, ch, _, _, g in T.values():
        if ch: want[c].add(ch)
        for i in ch: imap[c][i].add(g)
    for l in open(tab):
        if l[0] != '#': f = l.split('\t', 9); best[f[0]] = (int(f[6]), int(f[7]) if f[3] != '1' and f[7].lstrip('-').isdigit() else None)
    G.update(bam=bam, want=want, imap=imap, best=best, gap=gap); gp = collections.Counter(); tied = {}; pc = {}
    with multiprocessing.get_context('fork').Pool(threads) as pool:
        for c, p, t, q in pool.imap_unordered(work, [c for c in pysam.AlignmentFile(bam).references if c in imap]):
            gp.update(p); pc.update({(c, k): v for k, v in q.items()}); tied.update({(c, k): v for k, v in t.items()})
    pref = collections.Counter()
    for c, ch, _, _, g in T.values(): pref[(c, ch)] = max(pref[(c, ch)], gp[g])
    E = fragments(T, pc, tied, minpref) if frag else echoes(T, pref, tied, minpref, share)
    if frag: pref = pc
    with open(out + '.tmp', 'w') as o:
        for l in open(gtf):
            m = re.search(r'transcript_id "([^"]+)"', l)
            if not (m and m.group(1) in E): o.write(l)
    os.replace(out + '.tmp', out)
    with open(out + '.echo.tsv', 'w') as o:
        o.write('transcript\tpartner\tshared_tied_reads\ttied_reads\tpartner_preferring_reads\n')
        for t, (u, k, n) in sorted(E.items()): o.write(f'{t}\t{u}\t{k}\t{n}\t{pref[(T[u][0], T[u][1])]}\n')
    print(f'echo_filter (gap {gap}, min {minpref}, share {share}): {len(E)} of {len(T)} transcripts are {'tied fragments' if frag else 'echoes'} -> {out}')
    return E

def selftest():
    T = {'a': ('c', ((10, 20),), 0, 30), 'b': ('c', ((110, 120),), 100, 130), 'd': ('c', ((210, 220),), 200, 230), 'o': ('c', ((12, 20),), 0, 30), 's': ('c', (), 300, 400)}
    pref = {('c', ((10, 20),)): 2, ('c', ((210, 220),)): 1}
    tied = {('c', ((10, 20),)): {'r1', 'r2', 'r3'}, ('c', ((110, 120),)): {'r1', 'r2', 'x'}, ('c', ((210, 220),)): {'r1', 'r2'}, ('c', ((12, 20),)): {'r1', 'r2'}}
    assert echoes(T, pref, tied) == {'b': ('a', 2, 3)}, echoes(T, pref, tied)   # d has its own preferring read; o overlaps a
    assert echoes(T, {('c', ((10, 20),)): 1}, tied) == {} and echoes(T, pref, tied, share=0.9) == {}
    T['f'] = ('c', ((10, 20), (40, 50)), 0, 80); T['h'] = ('c', ((40, 50),), 30, 80)
    assert fragments(T, {('c', ((10, 20), (40, 50))): 2}, {('c', ((40, 50),)): {'r'}, ('c', ((10, 20),)): {'r'}}) == {'a': ('f', 1, 1), 'h': ('f', 1, 1)}
    assert fragments(T, {('c', ((10, 20), (40, 50))): 2, ('c', ((40, 50),)): 1}, {('c', ((40, 50),)): {'r'}}) == {}
    print('echo_filter selftest ok')

if __name__ == '__main__':
    if '--selftest' in sys.argv: selftest(); sys.exit()
    ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ('gtf', 'bam', 'tab', 'out')]
    ap.add_argument('--gap', type=int, default=3); ap.add_argument('--min', type=int, default=2); ap.add_argument('--share', type=float, default=0.5); ap.add_argument('--threads', type=int, default=1); ap.add_argument('--fragments', action='store_true')
    a = ap.parse_args(); run(a.gtf, a.bam, a.tab, a.out, a.gap, a.min, a.share, a.threads, a.fragments)
