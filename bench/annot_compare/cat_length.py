#!/usr/bin/env python3
"""Are CAT transcript models longer than RefSeq's, and where does the extra length sit? (2026-12-01, descriptive, no decision rule)

Compares a CAT annotation (BED12 + gene-name column 13, e.g. bigBedToBed of the T2T-primates CatRefConsensus .bb) with a
RefSeq GFF3 of the same assembly. Genes are matched by name. Four sections:
  identical : CAT models whose exon list equals a RefSeq model (the consensus file takes RefSeq as input)
  per gene  : medians of transcripts per gene, exons, median and longest transcript length, 5'/3' UTR (CDS = thickStart/End)
  same chain: CAT / RefSeq transcript pairs of one gene with the SAME intron chain (>= 1 intron): 5' and 3' end differences
  tail      : genes whose longest model is > 2x the other annotation's longest, in BOTH directions, classified:
              other locus   - the longest model overlaps no model of the other annotation with that name
              overlaps other gene - its exons also overlap exons of another-named gene of the other annotation (same strand):
                              true readthroughs AND long UTRs running into a neighbour (e.g. ALG11 3' UTR over UTP14C)
              past the ends - most of the extra exonic length lies outside the other's longest same-locus model
              inside        - the rest (extra or wider exons, retained introns inside the same span)
usage: cat_length.py CAT.bed REFSEQ.gff CHROM_MAP.tsv OUTPREFIX
  CHROM_MAP.tsv: CAT_name <tab> RefSeq_name (GenBank -> RefSeq accessions); '-' for none
writes OUTPREFIX.summary.txt, OUTPREFIX.tail.tsv, OUTPREFIX.chain_ends.tsv"""
import bisect
import collections
import statistics as st
import sys


def load_cat(path, cmap):
    tx = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        s = int(f[1])
        ex = [(s + int(a), s + int(a) + int(b)) for a, b in zip(f[11].strip(',').split(','), f[10].strip(',').split(','))]
        ts, te = int(f[6]), int(f[7])
        tx[f[3]] = dict(gene=f[12], chr=cmap.get(f[0], f[0]), str=f[5], ex=sorted(ex), cds=(ts, te) if te > ts else None)
    return tx


def load_refseq(path):
    tx, genes = {}, set()
    for l in open(path):
        if l[0] == '#':
            continue
        f = l.rstrip('\n').split('\t')
        if len(f) < 9:
            continue
        a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        if f[2] in ('gene', 'pseudogene'):
            genes.add(a.get('ID'))
        elif f[2] == 'exon':
            p = a.get('Parent')
            if p in tx:
                tx[p]['ex'].append((int(f[3]) - 1, int(f[4])))
            elif p in genes:  # exon hung directly on a gene (some pseudogenes): one model per gene
                tx.setdefault(p, dict(gene=a.get('gene', p), chr=f[0], str=f[6], ex=[], cds=None))['ex'].append((int(f[3]) - 1, int(f[4])))
        elif f[2] == 'CDS':
            t = tx.get(a.get('Parent'))
            if t is not None:
                s, e = int(f[3]) - 1, int(f[4])
                t['cds'] = (min(s, t['cds'][0]), max(e, t['cds'][1])) if t['cds'] else (s, e)
        elif a.get('Parent') in genes and 'ID' in a and f[2] not in ('cDNA_match', 'match', 'region'):
            tx[a['ID']] = dict(gene=a.get('gene', a['ID']), chr=f[0], str=f[6], ex=[], cds=None)
    out = {}
    for k, t in tx.items():
        if t['ex']:
            t['ex'] = sorted(set(t['ex']))
            out[k] = t
    return out


def finish(t):
    ex = t['ex']
    t['L'] = sum(e - s for s, e in ex)
    t['lo'], t['hi'] = ex[0][0], ex[-1][1]
    t['introns'] = tuple((ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1))
    t['u5'] = t['u3'] = None
    if t['cds']:
        cs, ce = t['cds']
        left = sum(max(0, min(e, cs) - s) for s, e in ex)
        right = sum(max(0, e - max(s, ce)) for s, e in ex)
        t['u5'], t['u3'] = (left, right) if t['str'] == '+' else (right, left)


class ExonIndex:
    def __init__(self, tx):
        self.by = collections.defaultdict(list)
        for k, t in tx.items():
            for s, e in t['ex']:
                self.by[(t['chr'], t['str'])].append((s, e, t['gene']))
        self.lo, self.ml = {}, {}
        for k, v in self.by.items():
            v.sort()
            self.lo[k] = [x[0] for x in v]
            self.ml[k] = max(e - s for s, e, _ in v)

    def genes(self, t):
        key = (t['chr'], t['str'])
        v = self.by.get(key, [])
        hit = set()
        for s, e in t['ex']:
            i = bisect.bisect_left(self.lo.get(key, []), s - self.ml.get(key, 0))
            while i < len(v) and v[i][0] < e:
                if v[i][1] > s:
                    hit.add(v[i][2])
                i += 1
        return hit


def med(x):
    x = [v for v in x if v is not None]
    return st.median(x) if x else float('nan')


def overlaps(a, b):
    return a['chr'] == b['chr'] and a['str'] == b['str'] and a['lo'] < b['hi'] and b['lo'] < a['hi']


def classify(long_t, other_same_name, other_idx):
    same = [t for t in other_same_name if overlaps(t, long_t)]
    if not same:
        return 'other locus', None
    hit = other_idx.genes(long_t) - {long_t['gene']}
    if hit:
        return 'overlaps other gene', ','.join(sorted(hit)[:5])
    r = max(same, key=lambda t: t['L'])
    left = sum(max(0, min(e, r['lo']) - s) for s, e in long_t['ex'])
    right = sum(max(0, e - max(s, r['hi'])) for s, e in long_t['ex'])
    o5, o3 = (left, right) if long_t['str'] == '+' else (right, left)
    return ('past the ends' if o5 + o3 > 0.5 * (long_t['L'] - r['L']) else 'inside'), f'outside5={o5};outside3={o3}'


def main():
    cat_bed, rs_gff, mapf, out = sys.argv[1:5]
    cmap = {}
    for l in open(mapf):
        f = l.rstrip('\n').split('\t')
        if len(f) >= 2 and f[1] != '-':
            cmap[f[0]] = f[1]
    cat, rs = load_cat(cat_bed, cmap), load_refseq(rs_gff)
    for t in list(cat.values()) + list(rs.values()):
        finish(t)
    C, R = collections.defaultdict(list), collections.defaultdict(list)
    for t in cat.values():
        C[t['gene']].append(t)
    for t in rs.values():
        R[t['gene']].append(t)
    common = sorted(set(C) & set(R))
    lines = []
    p = lambda s='': lines.append(s)
    p(f'CAT {cat_bed}\nRefSeq {rs_gff}')
    p(f'transcripts: CAT {len(cat)}  RefSeq {len(rs)};  gene names: CAT {len(C)}  RefSeq {len(R)}  shared {len(common)}')
    unmapped = sum(1 for t in cat.values() if t['chr'] not in set(cmap.values()))
    p(f'CAT transcripts on contigs without a RefSeq name: {unmapped}')

    rs_keys = collections.Counter((t['chr'], t['str'], tuple(t['ex'])) for t in rs.values())
    ident = sum(1 for t in cat.values() if (t['chr'], t['str'], tuple(t['ex'])) in rs_keys)
    rs_chain = {(t['chr'], t['str'], t['introns']) for t in rs.values() if t['introns']}
    same_chain = sum(1 for t in cat.values() if t['introns'] and (t['chr'], t['str'], t['introns']) in rs_chain)
    multi = sum(1 for t in cat.values() if t['introns'])
    p(f'\n## identical\nCAT models with exactly a RefSeq exon list: {ident} of {len(cat)} ({ident / len(cat):.3f})')
    p(f'CAT multi-exon models with a RefSeq intron chain: {same_chain} of {multi} ({same_chain / multi:.3f})')

    p('\n## per gene (shared names), medians over genes')
    p('| measure | CAT | RefSeq | median ratio CAT/RefSeq | share CAT > RefSeq | share CAT > 2x | share RefSeq > 2x CAT |')
    p('|---|---|---|---|---|---|---|')
    meas = [('transcripts per gene', lambda v: len(v)), ('exons, median model', lambda v: med([len(t['ex']) for t in v])),
            ('length, median model (bp)', lambda v: med([t['L'] for t in v])), ('length, longest model (bp)', lambda v: max(t['L'] for t in v)),
            ("5' UTR, median coding model (bp)", lambda v: med([t['u5'] for t in v])), ("3' UTR, median coding model (bp)", lambda v: med([t['u3'] for t in v]))]
    for name, fn in meas:
        pr = [(fn(C[g]), fn(R[g])) for g in common]
        pr = [(a, b) for a, b in pr if a == a and b == b]
        rat = [a / b for a, b in pr if b > 0]
        p(f'| {name} | {med([a for a, _ in pr]):.0f} | {med([b for _, b in pr]):.0f} | {med(rat):.2f} | '
          f'{sum(a > b for a, b in pr) / len(pr):.3f} | {sum(a > 2 * b for a, b in pr) / len(pr):.3f} | {sum(b > 2 * a for a, b in pr) / len(pr):.3f} |  (n={len(pr)})')

    # same intron chain: strand-aware end differences (positive = CAT longer)
    rs_by_chain = collections.defaultdict(list)
    for t in rs.values():
        if t['introns']:
            rs_by_chain[(t['chr'], t['str'], t['introns'])].append(t)
    d5, d3, rows = [], [], []
    for k, t in cat.items():
        if not t['introns']:
            continue
        mates = rs_by_chain.get((t['chr'], t['str'], t['introns']))
        if not mates:
            continue
        r = max(mates, key=lambda x: x['L'])  # the longest RefSeq model with that chain: biased towards "RefSeq longer" on purpose
        left, right = r['lo'] - t['lo'], t['hi'] - r['hi']
        a5, a3 = (left, right) if t['str'] == '+' else (right, left)
        d5.append(a5); d3.append(a3)
        rows.append(f"{k}\t{t['gene']}\t{t['chr']}\t{t['lo']}\t{t['hi']}\t{t['str']}\t{a5}\t{a3}")
    p(f'\n## same intron chain ({len(d5)} CAT models paired with the longest RefSeq model of that chain); positive = CAT longer')
    for name, d in (("5' end", d5), ("3' end", d3)):
        n = len(d)
        p(f"{name}: CAT longer {sum(x > 0 for x in d) / n:.3f}, equal {sum(x == 0 for x in d) / n:.3f}, RefSeq longer {sum(x < 0 for x in d) / n:.3f}; "
          f"median when CAT longer {med([x for x in d if x > 0]):.0f} bp, when RefSeq longer {med([-x for x in d if x < 0]):.0f} bp; "
          f"CAT longer by > 1 kb {sum(x > 1000 for x in d) / n:.3f}, RefSeq longer by > 1 kb {sum(x < -1000 for x in d) / n:.3f}")

    cidx, ridx = ExonIndex(cat), ExonIndex(rs)
    tail = []
    shape = collections.defaultdict(list)
    end3 = collections.Counter()
    for direction, A, B, bidx in (('CAT longer', C, R, ridx), ('RefSeq longer', R, C, cidx)):
        cnt = collections.Counter()
        ex = collections.defaultdict(list)
        for g in common:
            a = max(A[g], key=lambda t: t['L'])
            bL = max(t['L'] for t in B[g])
            if a['L'] <= 2 * bL:
                continue
            k, note = classify(a, B[g], bidx)
            cnt[k] += 1
            if k == 'past the ends':
                o5, o3 = (int(x.split('=')[1]) for x in note.split(';'))
                end3[direction] += o3 > o5
            ex[k].append(f"{g} ({a['L']}/{bL})")
            b = max(B[g], key=lambda t: t['L'])
            shape[(direction, k)].append((len(a['ex']), len(b['ex']), a['cds'] is not None))
            tail.append(f"{direction}\t{k}\t{g}\t{a['chr']}:{a['lo']}-{a['hi']}{a['str']}\t{a['L']}\t{bL}\t{len(a['ex'])}\t{len(b['ex'])}\t{int(a['cds'] is not None)}\t{note or ''}")
        p(f'\n## tail: {direction} (longest model > 2x the other longest): {sum(cnt.values())} genes of {len(common)}')
        p(f"past the ends, extra length mostly at the 3' end: {end3[direction]} of {cnt['past the ends']}")
        p('| class | genes | longest is coding | longest is single-exon | longest has fewer exons than the other | examples (longest bp / other longest bp) |\n|---|---|---|---|---|---|')
        for k, v in cnt.most_common():
            s = shape[(direction, k)]
            p(f"| {k} | {v} | {sum(c for _, _, c in s) / v:.2f} | {sum(n == 1 for n, _, _ in s) / v:.2f} | {sum(n < m for n, m, _ in s) / v:.2f} | {'; '.join(ex[k][:5])} |")
    open(out + '.summary.txt', 'w').write('\n'.join(lines) + '\n')
    open(out + '.tail.tsv', 'w').write('direction\tclass\tgene\tlocus\tlongest_bp\tother_longest_bp\tlongest_exons\tother_longest_exons\tlongest_coding\tnote\n' + '\n'.join(tail) + '\n')
    open(out + '.chain_ends.tsv', 'w').write('cat_tx\tgene\tchrom\tstart\tend\tstrand\td5_cat_minus_refseq\td3_cat_minus_refseq\n' + '\n'.join(rows) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
