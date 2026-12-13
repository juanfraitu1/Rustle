#!/usr/bin/env python3
"""Row 2073: transcript models on placed sequences, scored against the removed copy's own models.

    placed_models.py CALLS.tsv REPS.tsv HIDDEN.tsv MOVED_ORIG.bam MODELS.gtf CONTIGS.fa FULL_RUN.gtf FULL_GENOME.fa OUT_PREFIX

Removal experiment (register 2004 / 2020): MODELS.gtf = the assembler run on the reads aligned to the placed contigs
(CONTIGS.fa, REPS.tsv of place_reassign.py reps). A contig belongs to a removed copy when >= 80% of its cluster's reads come
from that copy (origin as place_reassign.py). TRUTH = the transcripts the pipeline assembled at the copy on the full genome
(FULL_RUN.gtf, gene_id = the copy), its MAIN transcript = the one with most reads. Sequences by gffread, compared with
minimap2 (asm20, --eqx). A truth transcript is REPRODUCED by a model on a contig of its copy with the same number of exons
that covers >= 95% of it and is covered >= 95% by it; its differences per kb are compared with those of the best transcript
of the ABSORBING locus (the locus the contig was cut at) under the same test: what the reads were counted into before.
Needs gffread (env GFFREAD or PATH) and minimap2. Writes OUT_PREFIX.copies.tsv and prints the counts."""
import sys, os, re, csv, subprocess, statistics, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 40)

def read_gtf(p, keep):
    """-> {transcript: (contig, strand, n exons, gene, reads)} and the kept lines; keep(contig, gene) says which transcripts"""
    tx = {}; ex = collections.Counter(); lines = []
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if not keep(f[0], g): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); lines.append(l)
        if f[2] == 'exon': ex[t] += 1
        else: m = re.search(r'reads "(\d+)"', f[8]); tx[t] = (f[0], f[6], g, int(m.group(1)) if m else 0)
    return {t: (c, s, ex[t], g, n) for t, (c, s, g, n) in tx.items() if ex[t]}, lines

def best(rows, t, among, tx, n_exon):
    """rows {(query, target): (cover, differences per kb)}: the query of `among` with n_exon exons, cover >= 0.95, fewest differences"""
    v = [(rows[(q, t)][1], q) for q in among if (q, t) in rows and tx[q][2] == n_exon and rows[(q, t)][0] >= 0.95]
    return min(v) if v else None
assert best({('a', 't'): (0.99, 2.0), ('b', 't'): (0.97, 1.0), ('c', 't'): (0.5, 0.0)}, 't', ['a', 'b', 'c'], {'a': (0, 0, 3), 'b': (0, 0, 3), 'c': (0, 0, 3)}, 3) == (1.0, 'b')

def main():
    import pysam
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools')); from place_reassign import owner
    calls, reps, hidden, orig, models, contigs, full, genome, out = sys.argv[1:]
    C = list(csv.DictReader(open(calls), delimiter='\t')); R = {r['contig']: r for r in csv.DictReader(open(reps), delimiter='\t')}
    spans = collections.defaultdict(list)
    for r in csv.DictReader(open(hidden), delimiter='\t'): spans[r['chrom']].append((int(r['start']) - 1, int(r['end']), r['copy']))
    origin = {}
    for r in pysam.AlignmentFile(orig):
        if r.is_unmapped or r.is_supplementary or r.is_secondary: continue
        c = owner(r.get_blocks(), spans.get(r.reference_name, ()))
        if c: origin[r.query_name] = c
    of = collections.defaultdict(list)          # removed copy -> [(contig, absorbing locus)]
    for i, r in enumerate(C):
        k = f'PLACED_{i}'; S = r['read_names'].split(','); top, n = (collections.Counter(origin[q] for q in S if q in origin).most_common(1) or [(None, 0)])[0]
        if k in R and n >= 0.8 * len(S): of[top].append((k, r['locus']))
    kc = {k for v in of.values() for k, _ in v}; loci = {l for v in of.values() for _, l in v}
    M, ml = read_gtf(models, lambda c, g: c in kc); T, tl = read_gtf(full, lambda c, g: g in of); A, al = read_gtf(full, lambda c, g: g in loci and g not in of)
    gff = os.environ.get('GFFREAD', 'gffread')
    for name, lines, fa in (('truth', tl, genome), ('absorber', al, genome), ('model', ml, contigs)):
        open(f'{out}.{name}.gtf', 'w').writelines(lines)
        if lines: subprocess.run([gff, '-w', f'{out}.{name}.fa', '-g', fa, f'{out}.{name}.gtf'], check=True)
        else: open(f'{out}.{name}.fa', 'w').close()
    with open(out + '.query.fa', 'w') as w:
        for name in ('absorber', 'model'):
            for l in open(f'{out}.{name}.fa'): w.write(('>' + name[0] + ':' + l[1:].split()[0] + '\n') if l[0] == '>' else l)
    paf = subprocess.run(['minimap2', '-c', '--eqx', '-x', 'asm20', '-N', '50', '-t', '8', out + '.truth.fa', out + '.query.fa'], capture_output=True, text=True, check=True).stdout
    rows = {}
    for l in paf.splitlines():
        f = l.split('\t'); nm = int(next(x for x in f[12:] if x.startswith('NM:i:'))[5:]); cov = min((int(f[3]) - int(f[2])) / int(f[1]), (int(f[8]) - int(f[7])) / int(f[6]))
        k = (f[0], f[5]); v = (cov, 1000 * nm / max(1, int(f[10])))
        if k not in rows or (v[0] >= 0.95, -v[1]) > (rows[k][0] >= 0.95, -rows[k][1]): rows[k] = v
    QT = {**{'m:' + t: v for t, v in M.items()}, **{'a:' + t: v for t, v in A.items()}}
    n = collections.Counter(); dm, da = [], []
    with open(out + '.copies.tsv', 'w') as w:
        w.write('copy\tcontigs\tmodels_on_them\ttruth_transcripts\tmain\tmain_reads\tmain_exons\tmodel\tmodel_diff_per_kb\tabsorber_transcript\tabsorber_diff_per_kb\ttruth_reproduced\n')
        for c in sorted(of):
            ks = {k for k, _ in of[c]}; ls = {l for _, l in of[c]}; ms = ['m:' + t for t, v in M.items() if v[0] in ks]; ab = ['a:' + t for t, v in A.items() if v[3] in ls]
            ts = sorted((t for t, v in T.items() if v[3] == c), key=lambda t: (-T[t][4], t)); n['copies'] += 1; n['with_model'] += bool(ms)
            if not ts: n['no_truth'] += 1; continue
            main = ts[0]; bm = best(rows, main, ms, QT, T[main][2]); ba = best(rows, main, ab, QT, T[main][2]); rep = sum(best(rows, t, ms, QT, T[t][2]) is not None for t in ts)
            n['judged'] += 1; n['main'] += bm is not None; n['truth'] += len(ts); n['rep'] += rep
            if bm:
                n['closer'] += ba is None or bm[0] < ba[0]; n['no_absorber'] += ba is None; n['tie'] += ba is not None and bm[0] == ba[0]; dm.append(bm[0])
                if ba: da.append(ba[0])
            w.write('\t'.join(str(x) for x in (c, ','.join(sorted(ks)), len(ms), len(ts), main, T[main][4], T[main][2], bm[1][2:] if bm else '.', f'{bm[0]:.2f}' if bm else '.', ba[1][2:] if ba else '.', f'{ba[0]:.2f}' if ba else '.', rep)) + '\n')
    med = lambda v: f'{statistics.median(v):.2f}' if v else 'NA'
    print(f"removed copies with a contig of their own {n['copies']}: with a model on it {n['with_model']}; judged (the full run has a transcript at the copy) {n['judged']}")
    print(f"main transcript reproduced {n['main']} of {n['judged']}; all truth transcripts reproduced {n['rep']} of {n['truth']}")
    print(f"of the {n['main']} reproduced main transcripts: closer to the copy than the absorbing locus's best transcript {n['closer']} (no absorber transcript passes the test {n['no_absorber']}), equal {n['tie']}; median differences per kb model {med(dm)}, absorber {med(da)}")

if __name__ == '__main__': main()
