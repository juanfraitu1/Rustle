#!/usr/bin/env python3
"""Places that hold spliced-mRNA sequence in one piece: processed copies read off the reads (register 1995, step 0).

    processed_places.py AS_TABLE BAM ASSEMBLY.gtf ANNOTATION.gtf OUT.tsv [THREADS]

Reads = unspliced primary, spliced best rival (score table). Signature read = one of its spliced records has an intron of
an assembled multi-exon transcript. Places = the reads' primaries merged by overlap."""
import sys, os, bisect, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools'))
import oneread
import unspliced_relatives as PC
index, hits, classify, load = PC.index, PC.hits, PC.classify, PC.load   # the rule lives in tools/unspliced_relatives.py

def main(table, bam, asm, annot, out, thr=32):
    import pysam
    lead = PC.candidates(table); names = set(lead)
    am, ae, introns = load(asm); nm, ne, _ = load(annot); R = PC.scan(bam, names, introns, thr)
    sig = {q for q, k, *_ in R if k == 'S'}; prim = sorted((c, a, b, q) for q, k, c, a, b, _s in R if k == 'P')
    places = []
    for c, a, b, q in prim:
        if places and places[-1][0] == c and a < places[-1][2]: places[-1][2] = max(places[-1][2], b); places[-1][3].append(q)
        else: places.append([c, a, b, [q]])
    T = collections.defaultdict(lambda: [0, 0, 0, 0, 0])
    with open(out, 'w') as o:
        o.write('contig\tstart\tend\treads\tsignature_reads\tclear_lead_reads\tassembly\tannotation\n')
        for c, a, b, qs in places:
            ns = sum(q in sig for q in qs); cl = sum(lead[q] > 10 for q in qs); k = classify(am, ae, c, a, b); an = classify(nm, ne, c, a, b)
            o.write(f'{c}\t{a}\t{b}\t{len(qs)}\t{ns}\t{cl}\t{k}\t{an}\n')
            if ns >= 2: t = T[k]; t[0] += 1; t[1] += len(qs); t[2] += an == 'single-exon model'; t[3] += an != 'nothing'; t[4] += len(qs) >= 5
    print(f'reads {len(names)}; with a primary found {len(prim)}; with the signature {len(sig)}; places {len(places)}; places with >= 2 signature reads {sum(v[0] for v in T.values())}')
    print('assembly at the place\tplaces\treads\tannotated as a single-exon gene\tany annotation\tplaces with >= 5 reads')
    for k, (n, r, m, anyann, big) in sorted(T.items(), key=lambda x: -x[1][0]): print(k, n, r, f'{m} ({m / n:.3f})', f'{anyann} ({anyann / n:.3f})', big, sep='\t')
    mono = [(c, v2) for c, (v, st, mx) in am.items() for v2 in v]
    ok = sum(classify(nm, ne, c, a, b) == 'single-exon model' for c, (a, b, _) in mono); anyk = sum(classify(nm, ne, c, a, b) != 'nothing' for c, (a, b, _) in mono)
    print(f'for comparison, every single-exon model of the assembly: {len(mono)}; annotated as a single-exon gene {ok} ({ok / max(1, len(mono)):.3f}); any annotation {anyk} ({anyk / max(1, len(mono)):.3f})')

if __name__ == '__main__': main(*sys.argv[1:])
