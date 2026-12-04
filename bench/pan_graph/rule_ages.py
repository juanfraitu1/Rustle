#!/usr/bin/env python3
"""Row 2125: are the families of the protein rule older than those of the RNA rule? DNA identity between member pairs.

    rule_ages.py PREFIX PFAM.no_open.tsv GENOME.fa ANNOTATION.gff3[.gz] OUT [THREADS]
    rule_ages.py rescore OUT.pairs.tsv PFAM.no_open.tsv NEW_PFAM.units.tsv      (amendment 1)
    (PREFIX.gtf / .tsv of tools/transcript_proteins.py, PFAM of protein_families.py; minimap2 on PATH, python with pysam)

Unit = a locus of an RNA family or a gene outside them (protein_families.py). Its sequence = the spliced transcript
that carries its protein, else its longest transcript. Up to 20 pairs per family (RNA families and protein families,
random, seed 0). Groups of pairs:
  both          same RNA family and same protein family
  protein_only  same protein family, not the same RNA family
  rna_unlinked  same RNA family, both with a protein, not the same protein family
  rna_noprot    same RNA family, at least one locus without a protein
Identity of a pair = matches / alignment columns of its alignment with the most matches (minimap2 -x asm20, both
directions, at least 200 columns); no such alignment = `none` (too diverged for a DNA aligner = old).
A locus is `coding` when it overlaps an annotated protein_coding gene."""
import sys, os, re, gzip, random, subprocess, collections

def main(prefix, pfam, genome, ann, out, threads='8'):
    import pysam
    G = pysam.FastaFile(genome); comp = str.maketrans('ACGT', 'TGCA')
    ex, strand, ctg = collections.defaultdict(list), {}, {}
    for l in open(prefix + '.gtf'):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]) - 1, int(f[4]))); strand[t] = f[6]; ctg[t] = f[0]
    tlen = {t: sum(e - s for s, e in v) for t, v in ex.items()}
    rep, pf = {}, {}                                            # unit -> transcript; unit -> protein family
    for l in list(open(pfam))[1:]:
        u, p, t = l.split('\t')[:3]; rep[u] = t; pf[u] = p
    rna = collections.defaultdict(set)
    for l in list(open(prefix + '.tsv'))[1:]:
        x = l.split('\t'); u = x[1] + '|' + x[2]; rna[x[1]].add(u)
        if u not in pf and tlen[x[0]] > tlen.get(rep.get(u), 0): rep[u] = x[0]
    pfams = collections.defaultdict(set)
    for u, p in pf.items(): pfams[p].add(u)
    rnd = random.Random(0); pairs = set()
    for fam in list(rna.values()) + list(pfams.values()):
        U = sorted(fam)
        if len(U) < 2: continue
        allp = [(a, b) for i, a in enumerate(U) for b in U[i + 1:]] if len(U) <= 60 else list({tuple(sorted(rnd.sample(U, 2))) for _ in range(400)})
        pairs |= set(rnd.sample(allp, min(20, len(allp))))
    rf = {u: u.split('|')[0] for u in rep}
    def group(a, b):
        same_r = rf[a] == rf[b] != 'gene'; same_p = a in pf and b in pf and pf[a] == pf[b]
        return 'both' if same_r and same_p else 'protein_only' if same_p else 'rna_unlinked' if a in pf and b in pf else 'rna_noprot'
    need = sorted({u for p in pairs for u in p}); name = {u: f's{i}' for i, u in enumerate(need)}
    with open(out + '.fa', 'w') as o:
        for u in need:
            t = rep[u]; s = ''.join(G.fetch(ctg[t], a, b) for a, b in sorted(ex[t])).upper()
            o.write(f'>{name[u]}\n{s.translate(comp)[::-1] if strand[t] == "-" else s}\n')
    if not os.path.exists(out + '.paf'):
        with open(out + '.paf.tmp', 'w') as o: subprocess.run(['minimap2', '-c', '-x', 'asm20', '-X', '-N', '5000', '-p', '0', '-t', threads, out + '.fa', out + '.fa'], stdout=o, stderr=subprocess.DEVNULL, check=True)
        os.replace(out + '.paf.tmp', out + '.paf')
    best = {}
    for l in open(out + '.paf'):
        f = l.split('\t'); k = tuple(sorted((f[0], f[5]))); m, n = int(f[9]), int(f[10])
        if n >= 200 and m > best.get(k, (0, 0))[0]: best[k] = (m, n)
    genes = collections.defaultdict(list)
    for l in (gzip.open(ann, 'rt') if ann.endswith('.gz') else open(ann)):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene' and 'gene_biotype=protein_coding' in f[8]: genes[f[0]].append((int(f[3]) - 1, int(f[4])))
    def coding(u):
        t = rep[u]; a, b = min(s for s, _ in ex[t]), max(e for _, e in ex[t])
        return any(s < b and a < e for s, e in genes[ctg[t]])
    by = collections.defaultdict(list); loc = collections.defaultdict(set)
    with open(out + '.pairs.tsv', 'w') as o:
        o.write('group\tunit_a\tunit_b\tidentity\tcolumns\n')
        for a, b in sorted(pairs):
            g = group(a, b); m = best.get(tuple(sorted((name[a], name[b])))); by[g].append(m[0] / m[1] if m else None); loc[g] |= {a, b}
            o.write(f'{g}\t{a}\t{b}\t{m[0] / m[1]:.4f}\t{m[1]}\n' if m else f'{g}\t{a}\t{b}\tnone\t0\n')
    for g in ('both', 'protein_only', 'rna_unlinked', 'rna_noprot'):
        v = by[g]; al = sorted(x for x in v if x is not None); n = max(1, len(v))
        print(f'{g:13s} pairs {len(v):6d}  aligned {len(al) / n:.3f}  identity >= 0.90: {sum(x >= 0.9 for x in al) / n:.3f}  >= 0.95: {sum(x >= 0.95 for x in al) / n:.3f}  median of the aligned {al[len(al) // 2] if al else float("nan"):.3f}')
    for g in ('both', 'protein_only', 'rna_unlinked', 'rna_noprot'):
        U = [u for u in loc[g] if g != 'rna_noprot' or u not in pf]; c = sum(map(coding, U))
        print(f'{g:13s} loci {len(U):6d}{" (those without a protein)" if g == "rna_noprot" else ""}  overlapping an annotated protein-coding gene {c} ({c / max(1, len(U)):.3f})')

def rescore(pairs, old_pfam, units):                            # amendment 1: drop the pairs that are one gene under two gene_ids
    rep = {l.split('\t')[0]: l.split('\t')[2] for l in list(open(old_pfam))[1:]}; new = dict(l.rstrip('\n').split('\t') for l in open(units))
    by = collections.defaultdict(list); drop = collections.Counter()
    for l in list(open(pairs))[1:]:
        g, a, b, i, _ = l.rstrip('\n').split('\t'); na, nb = new.get(rep.get(a)), new.get(rep.get(b))
        if na and na == nb: drop[g] += 1; continue
        by[g].append(None if i == 'none' else float(i))
    for g in ('both', 'protein_only', 'rna_unlinked', 'rna_noprot'):
        v = by[g]; al = sorted(x for x in v if x is not None); n = max(1, len(v))
        print(f'{g:13s} pairs {len(v):6d} (dropped as one gene {drop[g]})  aligned {len(al) / n:.3f}  identity >= 0.90: {sum(x >= 0.9 for x in al) / n:.3f}  >= 0.95: {sum(x >= 0.95 for x in al) / n:.3f}  median of the aligned {al[len(al) // 2] if al else float("nan"):.3f}')
        h = [0] * 7                                             # none, <0.80, 0.80-, 0.85-, 0.90-, 0.95-, 0.99-
        for x in v: h[0 if x is None else 1 if x < 0.8 else 2 if x < 0.85 else 3 if x < 0.9 else 4 if x < 0.95 else 5 if x < 0.99 else 6] += 1
        print(f'   histogram none / <0.80 / 0.80 / 0.85 / 0.90 / 0.95 / 0.99+: {h}')

if __name__ == '__main__': (rescore if sys.argv[1] == 'rescore' else main)(*[x for x in sys.argv[1:] if x != 'rescore'])
