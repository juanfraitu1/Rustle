#!/usr/bin/env python3
"""Row 2103 follow-up: what are the isoform arm's candidate places (called records on no annotated exon)?

    candidate_check.py SPECIES.tsv AGE OUT TAG=SECOND_ANNOTATION[,TAG=...] > OUT/candidates.checked.tsv
    candidate_check.py --selftest

OUT = graph_places.py's output (candidates.tsv, I.TAG.paf). SECOND_ANNOTATION: a GFF3 or GTF with exon lines.
Per place of arm I: its called records without a RefSeq exon; the best one (most matching bases); second-annotation
exons on its blocks; the RefSeq gene whose span holds it; the assembled transcripts (4th column of SPECIES.tsv) on
its blocks and whether one shares an intron with a family record. Classes: see the pre-registration's follow-up."""
import sys, os, re, pickle, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_places import Index, gene_index, blocks, merged, HALF

def introns(bl): bl = sorted(bl); return {(a[1], b[0]) for a, b in zip(bl, bl[1:])}

def exon_lines(path):                                           # GFF3 or GTF -> [(contig, s0, e, transcript, attributes)]
    out = []
    for l in open(path):
        c = l.rstrip('\n').split('\t')
        if len(c) > 8 and c[2] == 'exon':
            t = re.search(r'transcript_id "([^"]+)"|Parent=([^;]+)', c[8]); out.append((c[0], int(c[3]) - 1, int(c[4]), (t.group(1) or t.group(2)) if t else '.', c[8]))
    return out

def klass(shared, tx_cov, best_len, n_blocks):
    if shared or (n_blocks == 1 and tx_cov >= HALF * best_len): return 'expressed, family-spliced'
    return 'transcript, other structure' if tx_cov else 'no transcript'

def main(sp, age, out, second):
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); P = collections.defaultdict(list)
    for l in list(open(os.path.join(out, 'candidates.tsv')))[1:]:
        c = l.rstrip('\n').split('\t')
        if c[0] == 'I': P[c[2]].append((c[1], c[3], int(c[4]), int(c[5]), c[7]))
    print('family\tspecies\tcontig\tstart\tend\trecords\tbest_source\tisoform_covered\tidentity\texon_blocks\tsecond_annotation\tinside_refseq_gene\tassembled_tx\tbest_tx_reads\tshared_introns\tclass')
    for tag, _, _, asm in sp:
        if tag not in P: continue
        ix, _, span = gene_index(A[tag]); spans = Index([(c, a, b, g) for g, (c, a, b) in span.items()])
        sec = Index([(c, a, b, t) for c, a, b, t, _ in exon_lines(second[tag])]) if tag in second else None
        T, reads = collections.defaultdict(list), {}
        for c, a, b, t, at in exon_lines(asm):
            T[t].append((c, a, b))
        for l in open(asm):
            c = l.split('\t')
            if len(c) > 8 and c[2] == 'transcript': reads[re.search(r'transcript_id "([^"]+)"', c[8]).group(1)] = int(re.search(r'reads "(\d+)"', c[8]).group(1))
        ev = Index([(c, a, b, t) for t, v in T.items() for c, a, b in v]); ti = {t: introns([(a, b) for _, a, b in v]) for t, v in T.items()}
        recs = collections.defaultdict(list)
        for l in open(os.path.join(out, f'I.{tag}.paf')):
            c = l.rstrip('\n').split('\t')
            if int(c[3]) - int(c[2]) < HALF * int(c[1]): continue
            bl = blocks(int(c[7]), next(x[5:] for x in c[12:] if x.startswith('cg:Z:')))
            if not ix.cover(c[5], bl): recs[c[0].split('@')[0], c[5]].append((int(c[9]), c[0].split('@', 1)[1], (int(c[3]) - int(c[2])) / int(c[1]), int(c[9]) / int(c[10]), bl))
        for fam, ctg, s, e, _ in sorted(P[tag]):
            R = [r for r in recs[fam, ctg] if r[4][0][0] >= s and r[4][-1][1] <= e]; best = max(R); bl = best[4]
            txc = ev.cover(ctg, bl); bt = max(txc, key=txc.get) if txc else None
            sh = set().union(*[introns(r[4]) for r in R]) & set().union(*[ti[t] for r in R for t in ev.cover(ctg, r[4])] or [set()])
            inside = spans.cover(ctg, [(bl[0][0], bl[-1][1])]); g = max(inside, key=inside.get) if inside else None
            gname = (A[tag][g]['symbol'] if not A[tag][g]['symbol'].startswith('LOC') else A[tag][g]['desc'] or A[tag][g]['symbol']) if g else '.'
            sc = sec.cover(ctg, bl) if sec else None
            print('\t'.join(map(str, [fam, tag, ctg, s, e, len(R), best[1], f'{best[2]:.2f}', f'{best[3]:.3f}', len(bl), '.' if sc is None else (max(sc, key=sc.get) if sc else 'none'), gname,
                                      len(txc), reads.get(bt, 0), len(sh), klass(len(sh), txc[bt] if bt else 0, sum(b - a for a, b in bl), len(bl))])))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert introns([(30, 40), (0, 10)]) == {(10, 30)} and klass(1, 5, 100, 3) == 'expressed, family-spliced' and klass(0, 60, 100, 1) == 'expressed, family-spliced'
        assert klass(0, 60, 100, 2) == 'transcript, other structure' and klass(0, 0, 100, 1) == 'no transcript'; print('candidate_check selftest ok'); sys.exit()
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
    main(sp, sys.argv[2], sys.argv[3], dict(x.split('=', 1) for x in sys.argv[4].split(',')))
