#!/usr/bin/env python3
"""Sequence judge of the unspliced members (register 2013): is the spliced locus an unspliced locus joined the best gene?

    retro_judge.py ANNOTATION.gtf GENOME.fa PREFIX WORK_PREFIX [THREADS]

PREFIX = the output prefix of tools/unspliced_members.py (PREFIX.fam.unspliced.tsv, PREFIX.fam.unspliced.d/x.loci.tsv).
Each joined unspliced locus U is aligned (minimap2 -x asm20 -c -N 50) to every SPLICED annotated transcript that does not
overlap it; a gene's score = most matching bases over its transcripts, B = the best gene; gS = the annotated gene with
most exon overlap with U's spliced locus. RIGHT = gS is B or scores >= 0.98 of B. A gene = gene_id, else gene_name, else
the transcript. `orphan` = U lies on a pseudogene with no `pseudogene_parent` (annotations that carry the attribute)."""
import sys, os, re, bisect, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))   # shared with the pipeline's own scripts
import retro_edges as R
TIE = 0.98

def verdict(scores, gs):
    """scores: {gene: matching bases}; -> (right, strict, best gene)."""
    if not scores: return None
    b = max(scores, key=scores.get); return (gs == b or scores.get(gs, 0) >= TIE * scores[b], gs == b, b)

def main(gtf, fasta, pre, work, threads='16'):
    import pysam
    tx = collections.defaultdict(list); meta = {}; orphan = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        if f[2] == 'gene' and 'pseudogene' in (re.search(r'gene_biotype "([^"]+)"', f[8]) or ['', ''])[1] and 'pseudogene_parent "' not in f[8]: orphan[f[0]].append((int(f[3]) - 1, int(f[4])))
        if f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); g = re.search(r'gene_id "([^"]+)"', f[8]) or re.search(r'gene_name "([^"]+)"', f[8])
        tx[t].append((int(f[3]) - 1, int(f[4]))); meta[t] = (f[0], g.group(1) if g and g.group(1) else t)
    fa = pysam.FastaFile(fasta); junc = {}; span = {}; ex = collections.defaultdict(list)
    with open(work + '.t.fa', 'w') as w:
        for t, e in tx.items():
            e.sort(); c, g = meta[t]
            for a, b in e: ex[c].append((a, b, g))
            if len(e) < 2 or c not in fa.references: continue
            w.write(f'>{t}\n' + ''.join(fa.fetch(c, a, b) for a, b in e) + '\n'); x = 0; j = []
            for a, b in e[:-1]: x += b - a; j.append(x)
            junc[t] = j; span[t] = (c, e[0][0], e[-1][1])
    longest = {}
    for c in ex: ex[c].sort(); longest[c] = max(b - a for a, b, _ in ex[c])
    def gene_at(c, exons):
        ov = collections.Counter(); E = ex.get(c, [])
        for a, b in exons:
            i = bisect.bisect_left(E, (a - longest.get(c, 0),))
            while i < len(E) and E[i][0] < b:
                o = min(b, E[i][1]) - max(a, E[i][0])
                if o > 0: ov[E[i][2]] += o
                i += 1
        return ov.most_common(1)[0][0] if ov else None
    loci = {}
    for l in open(pre + '.fam.unspliced.d/x.loci.tsv'):
        g, k, c, st, a, b, j, e = l.rstrip('\n').split('\t'); loci[g] = (c, int(a), int(b), [tuple(map(int, x.split('-'))) for x in e.split(',')])
    rows = [l.rstrip('\n').split('\t') for l in list(open(pre + '.fam.unspliced.tsv'))[1:]]
    with open(work + '.u.fa', 'w') as w:
        for r in rows: w.write(f'>{r[0]}\n{fa.fetch(r[1], int(r[2]), int(r[3]))}\n')
    with open(work + '.paf', 'w') as w: subprocess.run(['minimap2', '-x', 'asm20', '-c', '-N', '50', '-t', str(threads), work + '.t.fa', work + '.u.fa'], stdout=w, stderr=open(work + '.mm.log', 'w'), check=True)
    os.remove(work + '.t.fa')
    sc = collections.defaultdict(dict); nj = collections.defaultdict(dict)
    for l in open(work + '.paf'):
        f = l.split('\t', 12); u, t = f[0], f[5]; c, a, b = span[t]; U = loci[u]
        if U[0] == c and U[1] < b and U[2] > a: continue
        g = meta[t][1]; m = int(f[9])
        if m > sc[u].get(g, 0): sc[u][g] = m; nj[u][g] = R.spanned(int(f[7]), int(f[8]), re.search(r'\tcg:Z:(\S+)', l).group(1), junc[t])
    C = collections.Counter()
    with open(work + '.judged.tsv', 'w') as w:
        w.write('unspliced_locus\tspliced_locus\tstatus\tgene_of_spliced\tbest_gene\tscore_spliced_gene\tscore_best\tjunctions_at_best\torphan\tverdict\n')
        for r in rows:
            u, s, status = r[0], r[4], r[8]; gs = gene_at(loci[s][0], loci[s][3]); v = verdict(sc.get(u, {}), gs)
            orp = any(a < int(r[3]) and b > int(r[2]) for a, b in orphan.get(r[1], ()))
            k = 'S unannotated' if gs is None else 'no alignment to a spliced annotated transcript' if v is None else 'right' if v[0] else 'wrong'
            C[k] += 1
            if k in ('right', 'wrong'):
                C[('strict', v[1])] += 1; C[('retro', nj[u][v[2]] >= 2)] += 1
                if status == 'moved': C[('moved', k)] += 1
                if orp: C[('orphan', k)] += 1
            w.write('\t'.join(map(str, (u, s, status, gs, v[2] if v else '.', sc.get(u, {}).get(gs, 0), sc[u][v[2]] if v else 0, nj[u][v[2]] if v else 0, int(orp), k))) + '\n')
    j = C['right'] + C['wrong']; sh = lambda a, b: f'{a} of {a + b} ({a / max(1, a + b):.3f})'
    print(f'joined {len(rows)}; S unannotated {C["S unannotated"]}; no alignment {C["no alignment to a spliced annotated transcript"]}; judged {j}')
    print(f'RIGHT {sh(C["right"], C["wrong"])}; strict (the best gene itself) {sh(C[("strict", True)], C[("strict", False)])}; alignment to the best gene spans >= 2 junctions {sh(C[("retro", True)], C[("retro", False)])}')
    print(f'moved loci RIGHT {sh(C[("moved", "right")], C[("moved", "wrong")])}; on a pseudogene with no parent in the truth RIGHT {sh(C[("orphan", "right")], C[("orphan", "wrong")])}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert verdict({'A': 100, 'B': 99}, 'B') == (True, False, 'A') and verdict({'A': 100, 'B': 90}, 'B') == (False, False, 'A') and verdict({'A': 100}, 'A') == (True, True, 'A') and verdict({}, 'A') is None
        assert verdict({'A': 100}, None)[0] is False; print('retro_judge selftest ok')
    else: main(*sys.argv[1:6])
