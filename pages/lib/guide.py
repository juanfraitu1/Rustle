#!/usr/bin/env python3
"""Guided assembly scored on hidden transcripts: 5/16 of the annotation is taken out of the guide, then looked for in each tool's output.

  guide.py split REF_GTF PREFIX            -> PREFIX.guide.gtf, PREFIX.guide_decoy.gtf, PREFIX.decoys.tsv
  guide.py support BAM GUIDE_GTF OUT_TSV   -> full-chain primary / secondary records per multi-exon guide chain
  guide.py score REF_GTF PREFIX SUPPORT_TSV NAME=GTF ...   (first NAME = our de novo GTF)
  guide.py union REF_GTF PREFIX GTF ...    -> hidden chains, and how many of them at least one of the GTFs has
Hidden = md5(transcript id) ends in a hex digit < 5. Python, because the decoys come from its random generator: another one would
give other guide files than the published runs used. (Two one-off modes, tile and floor: tag python-2026-12-23.)
"""
import sys, re, gzip, hashlib, random, collections
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def load(path):  # transcript -> (chrom, strand, gene, sorted exons 1-based inclusive)
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]*)"', f[8]).group(1); g = re.search(r'gene_id "([^"]*)"', f[8])
        T.setdefault(t, (f[0], f[6], (g.group(1) if g and g.group(1) else t), []))[3].append((int(f[3]), int(f[4])))
    for v in T.values(): v[3].sort()
    return T
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))  # introns 0-based half-open
hidden = lambda t: int(hashlib.md5(t.encode()).hexdigest()[-1], 16) < 5
cs = lambda T: {(c, s, chain(e)) for c, s, g, e in T.values() if len(e) > 1}   # intron chains of the spliced transcripts
def hidden_chains(ref, gui): return {(c, s, chain(e)) for t, (c, s, g, e) in ref.items() if len(e) > 1 and hidden(t)} - gui   # one that a guide transcript also has is not hidden
def write(w, t, c, s, g, ex):
    w.write(f'{c}\tguide\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t{s}\t.\ttranscript_id "{t}"; gene_id "{g}";\n')
    for a, b in ex: w.write(f'{c}\tguide\texon\t{a}\t{b}\t.\t{s}\t.\ttranscript_id "{t}"; gene_id "{g}";\n')
mode = sys.argv[1] if __name__ == '__main__' else None
if mode == 'split':
    T = load(sys.argv[2]); pre = sys.argv[3]; rnd = random.Random(1622)
    introns = {(c, i) for c, s, g, e in T.values() for i in chain(e)}
    n = k = 0
    with open(pre + '.guide.gtf', 'w') as w, open(pre + '.guide_decoy.gtf', 'w') as wd, open(pre + '.decoys.tsv', 'w') as dl:
        for t, (c, s, g, e) in sorted(T.items()):
            if hidden(t): continue
            write(w, t, c, s, g, e); write(wd, t, c, s, g, e)
            if len(e) >= 3:
                n += 1
                if n % 20: continue
                for _ in range(20):  # move the genomic right end of one intron 4-10 bp; the new intron must be in no RefSeq transcript
                    j = rnd.randrange(1, len(e)); d = rnd.choice([-1, 1]) * rnd.randint(4, 10); a, b = e[j]
                    if not (e[j - 1][1] + 20 < a + d < b - 10): continue
                    e2 = e[:j] + [(a + d, b)] + e[j + 1:]
                    if (c, chain(e2)[j - 1]) in introns: continue
                    write(wd, 'DECOY_' + t, c, s, g, e2); dl.write(f'DECOY_{t}\t{c}\t{s}\t{j}\t{d}\n'); k += 1; break
    print(f'transcripts {len(T)}; hidden {sum(map(hidden, T))}; decoys {k}', file=sys.stderr)
elif mode == 'support':
    import pysam
    want = collections.defaultdict(set)
    for c, s, g, e in load(sys.argv[3]).values():
        if len(e) > 1: want[c].add(chain(e))
    prim = collections.Counter(); sec = collections.Counter()
    for a in pysam.AlignmentFile(sys.argv[2]):
        if a.is_unmapped or a.is_supplementary or 'N' not in a.cigarstring: continue
        ch = []; p = a.reference_start
        for o, n in a.cigartuples:
            if o == 3: ch.append((p, p + n))
            if o in (0, 2, 3, 7, 8): p += n
        ch = tuple(ch); c = a.reference_name
        if ch in want[c]: (sec if a.is_secondary else prim)[(c, ch)] += 1
    with open(sys.argv[4], 'w') as w:
        for c, v in want.items():
            for ch in v: w.write(f"{c}\t{','.join(f'{a}-{b}' for a, b in ch)}\t{prim[(c, ch)]}\t{sec[(c, ch)]}\n")
elif mode == 'score':
    ref = load(sys.argv[2]); pre = sys.argv[3]
    sup = {}
    for l in open(sys.argv[4]):
        c, ch, p, s = l.rstrip('\n').split('\t'); sup[(c, tuple(tuple(map(int, x.split('-'))) for x in ch.split(',')))] = int(p)
    G = load(pre + '.guide_decoy.gtf'); dec = cs({t: v for t, v in G.items() if t.startswith('DECOY_')}); gui = cs({t: v for t, v in G.items() if not t.startswith('DECOY_')})
    hid = hidden_chains(ref, gui)
    supported = {x for x in gui if sup.get((x[0], x[2]), 0) >= 1}
    print(f'guide chains {len(gui)} (with >= 1 full-chain primary alignment {len(supported)}); hidden chains {len(hid)}; decoys {len(dec)} (with a full-chain primary alignment {sum(sup.get((c, ch), 0) >= 1 for c, s, ch in dec)})')
    arms = [a.split('=', 1) for a in sys.argv[5:]]; ours = cs(load(arms[0][1]))
    g1 = ours | supported
    rows = [(n, cs(load(p))) for n, p in arms]; rows.insert(1, ('ours G1 (prototype)', g1))
    print('arm\tchains\tguide chains found\tof supported\thidden found\tnon-guide chains\tnon-guide precision\tdecoys emitted')
    for n, S in rows:
        ng = S - gui - dec
        print(n, len(S), len(S & gui), f'{len(S & supported) / max(1, len(supported)):.3f}', len(S & hid), len(ng), f'{len(ng & hid) / max(1, len(ng)):.3f}', len(S & dec), sep='\t')
    print(f'G1: de novo chains missing from G1 {len(ours - g1)}; rescued {len(g1 - ours)} by primary alignments: ' + str(sorted(collections.Counter(min(sup.get((c, ch), 0), 5) for c, s, ch in g1 - ours).items())))
elif mode == 'union':
    hid = hidden_chains(load(sys.argv[2]), cs(load(sys.argv[3] + '.guide.gtf'))); found = set()
    for p in sys.argv[4:]:
        f = cs(load(p)) & hid; found |= f; print(len(f), p, file=sys.stderr)
    print(len(hid), len(found))
