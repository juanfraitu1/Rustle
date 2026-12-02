#!/usr/bin/env python3
"""Row 2064: repeat filter + local four-haplotype tree test on the shared sites of row 2060.

Repeat filter: a shared site is dropped when any 20-mer of the human CDS covering it occurs more than once in that CDS
(repeated coding blocks: mucins, DSPP, AHNAK2 misalign unit by unit).
Tree test: for a kept site of pair X-Y, a +-HALF bp genomic window is cut from each of the four haplotypes around the
site's aligned position; the windows of X2, Y1, Y2 are aligned (minimap2 asm20) to X1's and projected onto it. Every
other column where the four bases split 2:2 supports one of three groupings: by species {X1 X2 | Y1 Y2}, by allele
{Xa Ya | Xb Yb} (a, b = the alleles at the site), or the third {Xa Yb | Xb Ya} (noise baseline). PASS = allele >= 1
and species == 0.

  tsp_trees.py run SHARED_SITES SPECIES_IN GENOMES CDS.fa OUTDIR THREADS
     GENOMES: label (SPECIES.hap as in SPECIES_IN) -> FASTA with .fai
  tsp_trees.py test
"""
import os, subprocess, sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tsp_scan import read_paf, read_fasta, walk, MHC

K, HALF = 20, 300
REPEAT_GENES = {'MUC4', 'C17orf97', 'MUC2', 'MUC21', 'DSPP', 'AHNAK2'}


def repeated(seq, i):
    kmers = Counter(seq[j:j + K] for j in range(len(seq) - K + 1))
    return any(kmers[seq[j:j + K]] > 1 for j in range(max(0, i - K + 1), min(i, len(seq) - K) + 1))


def topology(cols, focal):
    """cols: list of (b_X1, b_X2, b_Y1, b_Y2); focal: index of the site. Returns species, allele, other counts."""
    f = cols[focal]
    a = f[0]  # allele carried by X1
    ya = 2 if f[2] == a else 3  # Y haplotype that carries X1's allele
    allele_pairs = {frozenset((0, ya)), frozenset((1, 5 - ya))}
    out = Counter()
    for k, c in enumerate(cols):
        if k == focal or any(b not in 'ACGT' for b in c):
            continue
        al = set(c)
        if len(al) != 2:
            continue
        grp = frozenset(i for i in range(4) if c[i] == c[0])
        if len(grp) != 2:
            continue
        if grp == frozenset((0, 1)):
            out['species'] += 1
        elif grp in allele_pairs:
            out['allele'] += 1
        else:
            out['other'] += 1
    return out['species'], out['allele'], out['other']


def run(sites_tsv, species_in, genomes_tsv, cds_fa, outdir, threads):
    import pysam
    seqs = read_fasta(cds_fa)
    rows = [l.rstrip('\n').split('\t') for l in open(sites_tsv)][1:]
    genes = {r[3] for r in rows}
    labels = defaultdict(list)
    paf = {}
    for l in open(species_in):
        s, h, p = l.split()
        labels[s].append(f'{s}.{h}')
        paf[f'{s}.{h}'] = read_paf(p, only=genes)
    fa = {l.split()[0]: pysam.FastaFile(l.split()[1]) for l in open(genomes_tsv) if l.strip()}
    res = []  # pair kind gene tx pos alleles status species allele other
    tq, tt = open(f'{outdir}/q.fa', 'w'), open(f'{outdir}/t.fa', 'w')
    for n, (pair, kind, gene, tx, pos, alleles, _) in enumerate(rows):
        pos = int(pos)
        rec = [pair, kind, gene, tx, pos, alleles]
        if repeated(seqs[tx], pos):
            res.append(rec + ['repeat', '', '', '']); continue
        x, y = pair.split('-')
        haps = labels[x] + labels[y]
        win = []
        for h in haps:
            hit = paf[h].get(tx)
            t = hit[2][pos] if hit else None
            if t is None:
                break
            ln = fa[h].get_reference_length(hit[0])
            win.append(fa[h].fetch(hit[0], max(0, t - HALF), min(ln, t + HALF + 1)).upper())
            if t - HALF < 0 or t + HALF + 1 > ln:
                win = []; break
        if len(win) != 4:
            res.append(rec + ['no_window', '', '', '']); continue
        tq.write(f'>{n}\n{win[0]}\n')
        for j, w in enumerate(win[1:], 1):
            tt.write(f'>{n}|{j}\n{w}\n')
        res.append(rec + ['pending', '', '', ''])
    tq.close(); tt.close()
    with open(f'{outdir}/win.paf', 'w') as o:
        subprocess.run(['minimap2', '-x', 'asm20', '-c', '--cs=long', '-N', '100', '-p', '0.01', '-t', str(threads),
                        f'{outdir}/t.fa', f'{outdir}/q.fa'], stdout=o, stderr=subprocess.DEVNULL, check=True)
    best = {}
    for l in open(f'{outdir}/win.paf'):
        f = l.rstrip('\n').split('\t')
        q, (tn, j) = f[0], f[5].split('|')
        if tn != q:
            continue
        a = int(next(x[5:] for x in f[12:] if x.startswith('AS:i:')))
        if a > best.get((q, j), (-1,))[0]:
            best[(q, j)] = (a, f)
    qseq = read_fasta(f'{outdir}/q.fa')
    for n, r in enumerate(res):
        if r[6] != 'pending':
            continue
        cols = [list(qseq[str(n)])]  # X1 = the query window itself
        for j in '123':
            hit = best.get((str(n), j))
            f = hit[1] if hit else None
            if not f or (int(f[3]) - int(f[2])) / int(f[1]) < 0.9:
                break
            cs = next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))
            # query = X1 window, target = haplotype j window: base of haplotype j at every X1 column
            cols.append(walk(int(f[1]), f[4], int(f[2]), int(f[3]), int(f[7]), cs)[0])
        if len(cols) != 4:
            r[6] = 'no_alignment'; continue
        site = list(zip(*cols))
        c = site[HALF]
        if not (c[0] != c[1] and c[2] != c[3] and set(c[:2]) == set(c[2:]) and set(c) <= set('ACGT')):
            r[6] = 'focal_mismatch'; continue
        sp, al, ot = topology(site, HALF)
        r[6:10] = ['PASS' if al >= 1 and sp == 0 else 'fail', sp, al, ot]
    with open(f'{outdir}/sites_tree.tsv', 'w') as o:
        o.write('pair\tkind\tgene\ttranscript\tcds_pos\talleles\tstatus\tspecies\tallele\tother\n')
        for r in res:
            o.write('\t'.join(map(str, r)) + '\n')
    summary(res, outdir)


def summary(res, outdir):
    with open(f'{outdir}/summary.txt', 'w') as o:
        rep = [r for r in res if r[2] in REPEAT_GENES]
        mhc = [r for r in res if r[2] in MHC]
        o.write(f'F0 repeat genes: {sum(r[6] == "repeat" for r in rep)} of {len(rep)} sites dropped; '
                f'MHC: {sum(r[6] == "repeat" for r in mhc)} of {len(mhc)} dropped\n')
        for pair in sorted({r[0] for r in res}):
            rs = [r for r in res if r[0] == pair]
            st = Counter(r[6] for r in rs)
            hp = [r for r in rs if r[2] in MHC and r[6] in ('PASS', 'fail')]
            nm = [r for r in rs if r[2] not in MHC and r[6] == 'PASS']
            tot = Counter()
            for r in rs:
                if r[6] in ('PASS', 'fail'):
                    tot.update(species=r[7], allele=r[8], other=r[9])
            o.write(f'{pair}\t{rs[0][1]}\t' + ' '.join(f'{k}={v}' for k, v in sorted(st.items())) +
                    f'\tMHC pass {sum(r[6] == "PASS" for r in hp)}/{len(hp)}\tnonMHC pass genes '
                    f'{",".join(sorted({r[2] for r in nm})) or "-"}\tcolumns species={tot["species"]} '
                    f'allele={tot["allele"]} other={tot["other"]}\n')


def realign(prev, outdir, pairs):
    """Row 2065: the sites of a previous run, windows re-aligned with a global aligner (Biopython, end gaps free, both
    strands) that tolerates divergent MHC windows. Aligned = >= 0.90 of X1's window, identity >= 0.75."""
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner(mode='global', match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    al.end_insertion_score = al.end_deletion_score = 0
    q, t = read_fasta(f'{prev}/q.fa'), read_fasta(f'{prev}/t.fa')
    rows = [l.rstrip('\n').split('\t') for l in open(f'{prev}/sites_tree.tsv')][1:]
    out = open(f'{outdir}/realign.tsv', 'w')
    out.write('pair\tkind\tgene\ttranscript\tcds_pos\talleles\tstatus_asm20\tstatus\tspecies\tallele\tother\tmin_cover\tmin_identity\n')
    for n, r in enumerate(rows):
        if r[0] not in pairs or str(n) not in q:
            continue
        a = q[str(n)]
        cols, cov, ide = [list(a)], [], []
        for j in '123':
            b = t[f'{n}|{j}']
            best = max((al.align(a, s)[0] for s in (b, b.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1])),
                       key=lambda x: x.score)
            bases, m, k = ['N'] * len(a), 0, 0
            bs = best.sequences[1]
            for (s1, e1), (s2, e2) in zip(*best.aligned):
                for d in range(e1 - s1):
                    bases[s1 + d] = bs[s2 + d]
                    m += a[s1 + d] == bs[s2 + d]; k += 1
            cols.append(bases); cov.append(k / len(a)); ide.append(m / max(k, 1))
        rec = r[:7]
        if min(cov) < 0.9 or min(ide) < 0.75:
            out.write('\t'.join(rec + ['no_alignment', '', '', '', f'{min(cov):.3f}', f'{min(ide):.3f}']) + '\n'); continue
        site = list(zip(*cols)); c = site[HALF]
        if not (c[0] != c[1] and c[2] != c[3] and set(c[:2]) == set(c[2:]) and set(c) <= set('ACGT')):
            st, sp, alc, ot = 'focal_mismatch', '', '', ''
        else:
            sp, alc, ot = topology(site, HALF)
            st = 'PASS' if alc >= 1 and sp == 0 else 'fail'
        out.write('\t'.join(map(str, rec + [st, sp, alc, ot, f'{min(cov):.3f}', f'{min(ide):.3f}'])) + '\n')
    out.close()


def test():
    assert repeated('ACGT' * 20, 30) and not repeated('ACGTTGCAAGCTTCGATCGGATCCATGCAAGGCTTAAC', 10)
    # X1 X2 Y1 Y2; focal column 1: X1=A X2=G Y1=G Y2=A -> allele grouping {X1,Y2 | X2,Y1}
    cols = [('C', 'C', 'T', 'T'), ('A', 'G', 'G', 'A'), ('T', 'C', 'C', 'T'), ('G', 'G', 'G', 'A'), ('A', 'C', 'A', 'C')]
    assert topology(cols, 1) == (1, 1, 1), topology(cols, 1)
    print('self-test ok')


if __name__ == '__main__':
    {'run': lambda: run(*sys.argv[2:8]), 'test': test,
     'realign': lambda: realign(sys.argv[2], sys.argv[3], set(sys.argv[4].split(',')))}[sys.argv[1]]()
