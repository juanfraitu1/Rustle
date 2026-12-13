#!/usr/bin/env python3
"""All places of a family in the genome, expressed or not, from its assembled isoforms aligned back (register 2038).

    family_places.py seqs   LABELS.tsv FAMILIES.gtf GENOME.fa OUT_PREFIX          -> OUT_PREFIX.fa (every isoform of the MEMBER loci)
    minimap2 -x splice:hq -c -N 500 -p 0.5 --secondary=yes GENOME.fa OUT_PREFIX.fa > OUT_PREFIX.paf
    family_places.py places OUT_PREFIX LABELS.tsv FAMILIES.gtf RELATIONS.tsv RELATED.gtf REGEX   -> OUT_PREFIX.places.tsv, OUT_PREFIX.family_places.gtf (one zero-read model per SILENT place) + the counts

LABELS.tsv = row 2030's labels (locus, ..., label): the family's members in this sample. A PLACE = alignments covering >= half
of an isoform, merged when their exon blocks overlap (not their spans: a spliced alignment's span runs over neighbouring copies); SPLICED when its best alignment has >= 2 exon blocks, INTRONLESS when
one block. A place is EXPRESSED when an assembled locus of the sample overlaps its exon blocks, else SILENT.
Judge: the annotated gene with the most exon overlap, classed named / relative / readthrough / outsider (as row 2029)."""
import sys, os, re, collections, bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_recruit import gene_classes

def members(labels):
    return {l.split('\t')[0] for l in list(open(labels))[1:] if l.split('\t')[4] == 'member'}

def seqs(labels, gtf, fasta, out):
    import pysam
    mem = members(labels); tx = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if g in mem: t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); tx[t].append((int(f[3]) - 1, int(f[4]))); meta[t] = (g, f[0])
    fa = pysam.FastaFile(fasta)
    with open(out + '.fa', 'w') as w:
        for t, e in tx.items(): w.write(f'>{meta[t][0]}::{t}\n' + ''.join(fa.fetch(meta[t][1], a, b).upper() for a, b in sorted(e)) + '\n')
    print(f'member loci {len(mem)}, isoforms {len(tx)}')

def blocks(ts, cg):
    out = []; p = ts; a = ts
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o == 'N': out.append((a, p)); p += n; a = p
        elif o in 'MD=X': p += n
    out.append((a, p)); return [b for b in out if b[1] > b[0]]

def gtf_lines(c, bl, fam, src, sstrand, pstrand, idt, n, kind):
    """One model for a silent place: the exon blocks of its best-aligning member isoform, reads and abundance 0."""
    st = sstrand if sstrand not in '+-' else (sstrand if pstrand == '+' else '+-'[sstrand == '+']); gid = f'FP_{fam}_{c}_{bl[0][0] + 1}'
    a = f'gene_id "{gid}"; transcript_id "{gid}.1"; reads "0"; cov "0.000000"; TPM "0.000000"; expression_status "not_expressed"; evidence "family_place"; family "{fam}"; place_kind "{kind}"; source_locus "{src.split("::")[0]}"; source_transcript "{src.split("::")[1]}"; source_identity "{idt:.4f}"; alignments "{n}";'
    return f'{c}\trustle_family_place\ttranscript\t{bl[0][0] + 1}\t{bl[-1][1]}\t.\t{st}\t.\t{a}\n' + ''.join(f'{c}\trustle_family_place\texon\t{x + 1}\t{y}\t.\t{st}\t.\t{a} exon_number "{k + 1}";\n' for k, (x, y) in enumerate(bl))

def places(out, labels, gtf, rels, rgtf, regex):
    rx = re.compile(regex); cls, bio = gene_classes(rels, rgtf, rx); mem = members(labels)
    H = collections.defaultdict(list)
    for l in open(out + '.paf'):
        f = l.rstrip('\n').split('\t')
        if (int(f[3]) - int(f[2])) < 0.5 * int(f[1]): continue
        b = blocks(int(f[7]), re.search(r'cg:Z:(\S+)', l).group(1)); H[f[5]].append((int(f[7]), int(f[8]), int(f[9]), b, 1 - int(re.search(r'NM:i:(\d+)', l).group(1)) / int(f[10]), f[0], f[4]))
    P = []
    for c, v in H.items():   # alignments are one place when their EXON BLOCKS overlap (spans of spliced alignments run over neighbouring copies)
        par = list(range(len(v)))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        ev = sorted((a, e, i) for i, x in enumerate(v) for a, e in x[3]); cur_end = -1; cur = None
        for a, e, i in ev:
            if a < cur_end: par[find(i)] = find(cur); cur_end = max(cur_end, e)
            else: cur_end = e; cur = i
        grp = collections.defaultdict(list)
        for i, x in enumerate(v): grp[find(i)].append(x)
        for g in grp.values():
            bst = max(g, key=lambda x: x[2]); allb = sorted({bk for x in g for bk in x[3]}); P.append((c, min(x[0] for x in g), max(x[1] for x in g), bst[3], bst[4], len(g), allb, bst[5], bst[6]))
    ann = collections.defaultdict(list); name = {}
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) < 9: continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'gene': name[g] = re.search(r'gene_name "([^"]*)"', f[8]).group(1)
        elif f[2] == 'exon': ann[f[0]].append((int(f[3]) - 1, int(f[4]), g))
    asm = collections.defaultdict(list); tstrand = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': asm[f[0]].append((int(f[3]) - 1, int(f[4]), re.search(r'gene_id "([^"]+)"', f[8]).group(1))); tstrand[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)] = f[6]
    for d in (ann, asm):
        for c in d: d[c].sort()
    def best_fast(index, starts, c, bl):
        ov = collections.Counter(); E = index.get(c, []); S = starts.get(c, [])
        for a, b in bl:
            i = max(0, bisect.bisect_left(S, a - 200000))
            while i < len(E) and E[i][0] < b:
                if E[i][1] > a: ov[E[i][2]] += min(b, E[i][1]) - max(a, E[i][0])
                i += 1
        return ov
    sa = {c: [x[0] for x in v] for c, v in ann.items()}; ss = {c: [x[0] for x in v] for c, v in asm.items()}
    rows = []; C = collections.Counter(); found = collections.defaultdict(set); G = open(out + '.family_places.gtf', 'w'); fam = os.path.basename(out).split('.')[-1]
    for c, s, e, bl, idt, n, allb, src, pst in sorted(P):
        og = best_fast(ann, sa, c, allb); g = name[og.most_common(1)[0][0]] if og else '.'; k = cls(g) if g != '.' else 'unannotated'
        ol = best_fast(asm, ss, c, allb); loci = set(ol); st = 'expressed, a member' if loci & mem else 'expressed, not a member' if loci else 'silent'
        kind = 'spliced' if len(bl) >= 2 else 'intronless'; rows.append((c, s, e, kind, len(bl), f'{idt:.3f}', n, g, k, st, ','.join(f'{x}-{y}' for x, y in allb))); C[(st, kind, k)] += 1
        for x in og:
            if cls(name[x]) == 'named': found[name[x]].add(st)
        if st == 'silent': G.write(gtf_lines(c, bl, fam, src, tstrand.get(src.split('::')[1], '.'), pst, idt, n, kind))
    G.close()
    with open(out + '.places.tsv', 'w') as w:
        w.write('contig\tstart\tend\tkind\tblocks\tidentity\talignments\tgene\tgene_class\tstate\texon_blocks\n')
        for r in rows: w.write('\t'.join(map(str, r)) + '\n')
    named_all = {g for g in bio if rx.match(g)}; expd = {g for g, v in found.items() if 'expressed, a member' in v}
    sil = named_all - expd; hit = {g for g in sil if g in found}
    print(f'places {len(rows)}: ' + ', '.join(f'{k[0]} / {k[1]} / {k[2]}: {v}' for k, v in sorted(C.items())))
    j = lambda st: (sum(v for k, v in C.items() if k[0] == st and k[2] in ('named', 'relative', 'readthrough')), sum(v for k, v in C.items() if k[0] == st and k[2] != 'unannotated'), sum(v for k, v in C.items() if k[0] == st and k[2] == 'unannotated'))
    a, b, u = j('silent')
    print(f'annotated named genes {len(named_all)}; with a member place {len(expd)}; SILENT named genes {len(sil)}, found {len(hit)} ({len(hit) / max(1, len(sil)):.2f}); missed {sorted(sil - hit)}')
    print(f'silent places on an annotated gene {b}: family (named, relative, readthrough) {a} ({a / max(1, b):.2f}); on nothing annotated {u}; outsiders {sorted(collections.Counter(r[7] for r in rows if r[9] == "silent" and r[8] == "outsider").items(), key=lambda x: -x[1])[:10]}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert blocks(10, '5M100N7M2D3M') == [(10, 15), (115, 127)]
        g = gtf_lines('chr1', [(9, 20), (30, 40)], 'X', 'L::T', '+', '-', 0.99, 2, 'spliced').split('\n'); assert len(g) == 4 and g[0].split('\t')[3:7] == ['10', '40', '.', '-'] and 'reads "0"' in g[1] and g[2].split('\t')[3:5] == ['31', '40']
        print('family_places selftest ok')
    elif sys.argv[1] == 'seqs': seqs(*sys.argv[2:6])
    else: places(*sys.argv[2:8])
