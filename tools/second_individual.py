#!/usr/bin/env python3
"""Register 2183: is a linked cluster that one individual calls (rule L of register 2010) also seen, beside other reads, in
a second individual on the same reduced reference? A copy the reference lacks should be; a private allele should not.

    second_individual.py CALLS.tsv HIDDEN.tsv KB_MOVED_ORIG.bam KB_DET_MASKED.tsv OR_MOVED_ORIG.bam OR_DUMP_MASKED.tsv [--tag T]
    second_individual.py confirm CALLS.tsv SECOND_DUMP.tsv OUT.tsv [--bar 0.5,5,0]
    second_individual.py --selftest
The first form is the judged test on removed copies (prints one COUNTS line per part for pooling).
confirm = the label without any truth (opt-in, missing): CALLS.tsv from `tools/placed_sequences.py calls` on the first sample;
SECOND_DUMP.tsv from `locus_sequences.py LOCI.gtf BAM2 AS_TABLE2 GENOME.fa OUT --names --count conflicts --dump DUMP` on a
second individual with the SAME LOCI.gtf and reference. OUT.tsv = the calls with `second_reads` (its reads at the locus)
and `second_individual`: `confirmed` (a cluster of >= 5 of its reads shares >= half of the called cluster's linked sites),
`not_confirmed`, or `not_judged` (fewer than 10 reads there). Register 2186: on removed copies 15 of 19 confirmed against
5 of 16 clusters where nothing was removed. A confirmed call is seen in two individuals; it is not a proof of a copy.
The driver runs `bam_tables second-individual confirm` (src/placed.rs, same bytes; register 2570)"""
import sys, os, csv, argparse, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_families'))
csv.field_size_limit(1 << 40)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # shared with the pipeline's own scripts
from linked_divergence import merge
from missing_real import owner


def confirmed(sites, clusters, total, m=5, f=0.5, o=5):
    """clusters [(linked sites, reads)] of the second individual at the locus, total = its reads there: one of >= m reads
    shares >= f of the called cluster's linked sites (at least one) and >= o other reads are at the locus"""
    return any(len(S) >= m and len(st & sites) >= max(1, f * len(sites)) and total - len(S) >= o for st, S in clusters)


def second_clusters(dump):
    """dump of the second individual -> {locus: (merged clusters, reads at the locus)}"""
    per = collections.defaultdict(list)
    for r in csv.DictReader(open(dump), delimiter='\t'): per[r['locus']].append((set(r['alleles'].split(',')) - {'reference'}, set(r['read_names'].split(','))))
    return {l: (merge(v), len({q for _, S in v for q in S})) for l, v in per.items()}


def confirm(calls, dump, out, bar=(0.5, 5, 0)):
    cl = second_clusters(dump); f, m, o = bar; n = collections.Counter()
    with open(calls) as fh, open(out + '.tmp', 'w') as w:
        rd = csv.DictReader(fh, delimiter='\t'); w.write('\t'.join(rd.fieldnames + ['second_reads', 'second_individual']) + '\n')
        for r in rd:
            c, tot = cl.get(r['locus'], ([], 0))
            lab = 'not_judged' if tot < 10 else 'confirmed' if confirmed(set(r['sites'].split(',')) - {''}, c, tot, m, f, o) else 'not_confirmed'
            n[lab] += 1; w.write('\t'.join([r[k] for k in rd.fieldnames] + [str(tot), lab]) + '\n')
    os.replace(out + '.tmp', out); print('calls', sum(n.values()), dict(n))


def origins(bam, spans):
    import pysam
    out = {}
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary or r.is_secondary: continue
        c = owner(r.get_blocks(), spans.get(r.reference_name, ()))
        if c: out[r.query_name] = c
    return out


def main():
    if sys.argv[1:] == ['--selftest']:
        cl = [({'1SA', '2SC', '3SG'}, set('abcde')), (set(), set('xyz'))]
        assert confirmed({'1SA', '2SC'}, cl, 11) and not confirmed({'1SA', '2SC'}, cl, 8) and not confirmed({'7SA', '8SC', '1SA'}, cl, 11)
        assert not confirmed({'1SA'}, [({'1SA'}, set('abcd'))], 20)
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            open(d + '/c', 'w').write('group\tlocus\tsites\nG\tL\t1SA,2SC\nG\tM\t5SA\nG\tK\t1SA,2SC\n')
            open(d + '/d', 'w').write('locus\talleles\tread_names\nL\t1SA,2SC\ta,b,c,d,e\nL\treference\tf,g,h,i,j\nM\t5SA\ta,b\nK\t9SA\ta,b,c,d,e,f\nK\treference\tg,h,i,j\n')
            confirm(d + '/c', d + '/d', d + '/o'); assert [l.split('\t')[-1].strip() for l in open(d + '/o')][1:] == ['confirmed', 'not_judged', 'not_confirmed']
        print('second_individual selftest ok'); return
    if sys.argv[1:2] == ['confirm']:
        bar = sys.argv[sys.argv.index('--bar') + 1].split(',') if '--bar' in sys.argv else ('0.5', '5', '0')
        return confirm(sys.argv[2], sys.argv[3], sys.argv[4], (float(bar[0]), int(bar[1]), int(bar[2])))
    ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ('calls', 'hidden', 'kb_orig', 'kb_det', 'or_orig', 'or_dump')]; ap.add_argument('--tag', default=''); ap.add_argument('--bar', default='0.5,5,5', help='share of sites, cluster reads, other reads (register 2186: frozen 2026-12-06)')
    a = ap.parse_args()
    spans = collections.defaultdict(list)
    for r in csv.DictReader(open(a.hidden), delimiter='\t'): spans[r['chrom']].append((int(r['start']) - 1, int(r['end']), r['copy']))
    kb = origins(a.kb_orig, spans); orr = collections.Counter(origins(a.or_orig, spans).values())
    copies = {}          # group -> removed copies with >= 10 of the first individual's primaries
    for r in csv.DictReader(open(a.kb_det), delimiter='\t'):
        c = collections.Counter(kb[q] for q in (r['primary_names'].split(',') if r['primary_names'] else ()) if q in kb)
        copies[r['group']] = [h for h, n in c.items() if n >= 10]
    cl = second_clusters(a.or_dump); per = cl
    G = {}; f, m, o = a.bar.split(','); f, m, o = float(f), int(m), int(o)
    for r in csv.DictReader(open(a.calls), delimiter='\t'):
        g = G.setdefault(r['group'], dict(kind=r['kind'], ok=False, seen=False))
        c, tot = cl.get(r['locus'], ([], 0)); g['ok'] |= confirmed(set(r['sites'].split(',')) - {''}, c, tot, m, f, o); g['seen'] |= tot >= 10
    pos = [(n, g) for n, g in G.items() if g['kind'] == 'pos']; nul = [g for g in G.values() if g['kind'] == 'null']
    app = [g for n, g in pos if sum(orr[h] for h in copies.get(n, ())) >= 10]
    print(f"COUNTS {a.tag} null_called={len(nul)} null_confirmed={sum(g['ok'] for g in nul)} pos_called={len(pos)} pos_applicable={len(app)} "
          f"pos_applicable_confirmed={sum(g['ok'] for g in app)} pos_confirmed={sum(g['ok'] for _, g in pos)} or_loci_in_dump={len(per)} "
          f"null_seen={sum(g['seen'] for g in nul)} null_seen_confirmed={sum(g['ok'] and g['seen'] for g in nul)} pos_seen={sum(g['seen'] for _, g in pos)} pos_seen_confirmed={sum(g['ok'] and g['seen'] for _, g in pos)}")


if __name__ == '__main__': main()
