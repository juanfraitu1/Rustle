#!/usr/bin/env python3
"""The measurements of Guitart et al. 2024 (TBC1D3, Genome Research) for any named gene family, as opt-in steps.

  copies      the reference gene searched in another assembly / haplotype (tools/expansions.py), a copy = aligned
              query >= --min-bp (the paper: 6 kbp, over half the gene); each copy is placed below / above an anchor
              region of the reference (the unique sequence between two clusters), `distal`, or `other_contig`; a deletion of
              --indel bp in the copy relative to the gene (or the reverse) is reported per copy.
  equivalent  the paper's structural comparison: the cluster sequences of all haplotypes aligned all against all
              (minimap2 -x asm5); two are structurally equivalent when ONE alignment covers >= 0.90 of both.
  expression  reads per copy from a BAM (primary alignments, read >= 1000 bp) and the transcripts an assembly
              (GTF) puts on each copy.
  indel       the --indel bp difference in assembled transcripts (GTF + genome) against one reference transcript.

  guitart.py copies --ref-fasta R.fa --annot R.gtf --gene TBC1D3 --fasta HAP.fa --out PREFIX
                    [--min-bp 6000] [--anchor chr17:38100000-38200000] [--reach 5000000] [--indel 43]
  guitart.py equivalent --out PREFIX LABEL=PREFIX_OF_COPIES:HAP.fa ...       (LABEL = SAMPLE_h1 / SAMPLE_h2)
  guitart.py expression --copies PREFIX.guitart.copies.tsv --bam READS.bam [--gtf ASSEMBLY.gtf] --out PREFIX
  guitart.py indel --gtf ASSEMBLY.gtf --fasta G.fa --copies PREFIX.guitart.copies.tsv --ref-tx TX.fa --out PREFIX
"""
import argparse, os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import expansions as ex

EQUIV, FLANK, MIN_READ, TOL = 0.90, 100000, 1000, 2


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def region(s):
    m = re.fullmatch(r'(.+):(\d+)-(\d+)', s.replace(',', ''))
    if not m:
        sys.exit(f'[guitart] not a region: {s}')
    return m.group(1), int(m.group(2)), int(m.group(3))


def gaps(h, n, tol=TOL):
    """Gaps of n +- tol bp in a PAF hit: (kind, query position on the gene's strand, target position). D = the
    target (the copy) holds n bp the query lacks, I = the copy lacks n bp of the query."""
    out, q, t = [], (h['qs'] if h['st'] == '+' else h['qe']), h['ts']
    for k, op in re.findall(r'(\d+)([=XID])', h['cg']):
        k = int(k)
        if op in 'ID' and abs(k - n) <= tol:
            out.append((op, q if h['st'] == '+' or op == 'D' else q - k, t))
        if op in '=XI':
            q += k if h['st'] == '+' else -k
        if op in '=XD':
            t += k
    return out


def place(copies, anchor, reach):
    """anchor = (contig, start, end, strand) of the reference region on this assembly, or None."""
    for c in copies:
        if not anchor:
            c['cluster'] = '-'
        elif c['contig'] != anchor[0]:
            c['cluster'] = 'other_contig'             # a broken assembly: cluster or distal cannot be told
        elif min(abs(c['start'] - anchor[2]), abs(anchor[1] - c['end'])) > reach:
            c['cluster'] = 'distal'
        else:
            c['cluster'] = 'below' if (c['end'] <= anchor[1]) == (anchor[3] == '+') else 'above'


def cmd_copies(a):
    gene_min = a.min_bp
    tmp_genes = a.gene
    run([sys.executable, ex.__file__, '--fasta', a.fasta, '--ref-fasta', a.ref_fasta, '--annot', a.annot, '--genes', tmp_genes,
         '--out', a.out, '--threads', a.threads])
    glen = {r.split('\t')[1]: int(r.split('\t')[2]) for r in open(a.out + '.expansions.summary.tsv').read().splitlines()[1:]}
    hits = ex.parse_paf(open(a.out + '.expansions.paf').read().splitlines())
    genes, exons = ex.read_annot(a.annot)
    copies = []
    for ln in open(a.out + '.expansions.tsv').read().splitlines()[1:]:
        r = ln.split('\t')
        bp = float(r[7]) * glen[r[1]]
        if r[6] == 'no_exon' or bp < (gene_min if gene_min else glen[r[1]] / 2):
            continue
        c = dict(gene=r[0], query=r[1], contig=r[2], start=int(r[3]), end=int(r[4]), strand=r[5], bp=int(bp),
                 identity=r[8], exons=r[9])
        g = [h for h in hits if h['q'] == c['query'] and h['t'] == c['contig'] and h['ts'] < c['end'] and h['te'] > c['start']]
        ev = sorted({(k, q) for h in g for k, q, _ in gaps(h, a.indel)}) if a.indel else []
        c['indel'] = ','.join(f'{"extra" if k == "D" else "lacks"}@{q}' for k, q in ev) or '-'
        copies.append(c)
    anchor = None
    if a.anchor:
        ctg, s, e = region(a.anchor)
        with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
            fa = os.path.join(tmp, 'anchor.fa')
            open(fa, 'w').write(run(['samtools', 'faidx', a.ref_fasta, f'{ctg}:{s + 1}-{e}']))
            paf = [x.split('\t') for x in run(['minimap2', '-x', 'asm5', '-t', a.threads, a.fasta, fa]).splitlines()]
        paf = [x for x in paf if int(x[11]) >= 20]
        if paf:
            b = max(paf, key=lambda x: int(x[9]))
            anchor = (b[5], int(b[7]), int(b[8]), b[4])
        else:
            print(f'[guitart] WARNING: the anchor {a.anchor} has no unique place on {a.fasta}', file=sys.stderr)
    place(copies, anchor, a.reach)
    if a.anchor and not anchor:
        for c in copies:
            c['cluster'] = 'no_anchor'
    cols = ['gene', 'query', 'contig', 'start', 'end', 'strand', 'bp', 'identity', 'exons', 'cluster', 'indel']
    with open(a.out + '.guitart.copies.tsv', 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for c in sorted(copies, key=lambda c: (c['contig'], c['start'])):
            f.write('\t'.join(str(c[k]) for k in cols) + '\n')
    n = lambda k: sum(c['cluster'] == k for c in copies)
    print(f'{os.path.basename(a.out)}\tcopies={len(copies)}\tbelow={n("below")}\tabove={n("above")}\tdistal={n("distal")}'
          f'\tother={len(copies) - n("below") - n("above") - n("distal")}')


def read_copies(path):
    rows = [ln.split('\t') for ln in open(path).read().splitlines()]
    return [dict(zip(rows[0], r), start=int(r[3]), end=int(r[4])) for r in rows[1:]]


def equivalent_pairs(paf_lines, lens, cut=EQUIV):
    """Unordered pairs of sequences one alignment of which covers >= cut of both."""
    out = set()
    for ln in paf_lines:
        c = ln.split('\t')
        if c[0] != c[5] and (int(c[3]) - int(c[2])) >= cut * lens[c[0]] and (int(c[8]) - int(c[7])) >= cut * lens[c[5]]:
            out.add(tuple(sorted((c[0], c[5]))))
    return out


def cmd_equivalent(a):
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp, open(a.out + '.guitart.equivalent.tsv', 'w') as o:
        o.write('cluster\thaplotypes\tno_equivalent_partner\tshare\tsamples_with_both\tnot_equivalent\theterozygosity\n')
        for k in ('below', 'above'):
            fa, lens = os.path.join(tmp, k + '.fa'), {}
            with open(fa, 'w') as f:
                for item in a.items:
                    label, rest = item.split('=', 1)
                    pre, hap = rest.split(':', 1)
                    allc = read_copies(pre + '.guitart.copies.tsv')
                    cs = [c for c in allc if c['cluster'] == k]
                    if not cs or any(c['cluster'] in ('other_contig', 'no_anchor') for c in allc):
                        continue                      # no copy, or copies on a contig without the anchor (broken assembly)
                    clen = int(next(x.split('\t')[1] for x in open(hap + '.fai') if x.split('\t')[0] == cs[0]['contig']))
                    s, e = max(0, min(c['start'] for c in cs) - a.flank), min(clen, max(c['end'] for c in cs) + a.flank)
                    seq = ''.join(run(['samtools', 'faidx', hap, f'{cs[0]["contig"]}:{s + 1}-{e}']).split('\n')[1:])
                    f.write(f'>{label}\n{seq}\n'); lens[label] = e - s
            paf = run(['minimap2', '-x', 'asm5', '-X', '-t', a.threads, fa, fa]).splitlines()
            open(f'{a.out}.guitart.equivalent.{k}.paf', 'w').write('\n'.join(paf) + '\n')
            eq = equivalent_pairs(paf, lens)
            lone = [x for x in lens if not any(x in p for p in eq)]
            samples = sorted({x.rsplit('_', 1)[0] for x in lens if all(f'{x.rsplit("_", 1)[0]}_{h}' in lens for h in ('h1', 'h2'))})
            het = [s for s in samples if (f'{s}_h1', f'{s}_h2') not in eq]
            o.write(f'{k}\t{len(lens)}\t{len(lone)}\t{len(lone) / max(1, len(lens)):.3f}\t{len(samples)}\t{len(het)}'
                    f'\t{len(het) / max(1, len(samples)):.3f}\n')
            with open(f'{a.out}.guitart.equivalent.{k}.lengths.tsv', 'w') as f:
                f.write(''.join(f'{x}\t{n}\n' for x, n in lens.items()))
    sys.stdout.write(open(a.out + '.guitart.equivalent.tsv').read())


def gtf_transcripts(path):
    """transcript id -> [contig, strand, [(start0, end)]]"""
    tx = {}
    for ln in open(path):
        c = ln.rstrip('\n').split('\t')
        if len(c) > 8 and c[2] == 'exon':
            t = tx.setdefault(ex.attrs(c[8])['transcript_id'], [c[0], c[6], []])
            t[2].append((int(c[3]) - 1, int(c[4])))
    return tx


def cmd_expression(a):
    import pysam
    copies = read_copies(a.copies)
    n = [0] * len(copies)
    bam = pysam.AlignmentFile(a.bam)
    seen = set()
    for i, c in enumerate(copies):
        if c['contig'] not in bam.references:
            continue
        for r in bam.fetch(c['contig'], c['start'], c['end']):
            if r.is_secondary or r.is_supplementary or r.query_length < MIN_READ or (r.query_name, i) in seen:
                continue
            if sum(max(0, min(e, c['end']) - max(s, c['start'])) for s, e in r.get_blocks()) >= a.min_overlap:
                seen.add((r.query_name, i)); n[i] += 1
    tx = gtf_transcripts(a.gtf) if a.gtf else {}
    tot = sum(n)
    with open(a.out + '.guitart.expression.tsv', 'w') as f:
        f.write('contig\tstart\tend\tstrand\tcluster\tindel\tprimary_reads\tread_share\ttranscripts\tmax_exons\n')
        for c, k in zip(copies, n):
            on = [t for t in tx.values() if t[0] == c['contig'] and
                  sum(max(0, min(e, c['end']) - max(s, c['start'])) for s, e in t[2]) >= a.min_overlap]
            f.write(f'{c["contig"]}\t{c["start"]}\t{c["end"]}\t{c["strand"]}\t{c["cluster"]}\t{c["indel"]}\t{k}'
                    f'\t{k / tot if tot else 0:.4f}\t{len(on)}\t{max((len(t[2]) for t in on), default=0)}\n')
    print(f'{os.path.basename(a.out)}\treads={tot}\tcopies_with_reads={sum(k > 0 for k in n)}/{len(copies)}')


def cmd_indel(a):
    copies = read_copies(a.copies)
    tx = {i: t for i, t in gtf_transcripts(a.gtf).items() if any(
        t[0] == c['contig'] and sum(max(0, min(e, c['end']) - max(s, c['start'])) for s, e in t[2]) >= a.min_overlap for c in copies)}
    comp = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
        fa = os.path.join(tmp, 'tx.fa')
        with open(fa, 'w') as f:
            for i, (ctg, st, exs) in tx.items():
                seq = ''.join(''.join(run(['samtools', 'faidx', a.fasta, f'{ctg}:{s + 1}-{e}']).split('\n')[1:]) for s, e in sorted(exs))
                f.write(f'>{i}\n{seq.translate(comp)[::-1] if st == "-" else seq}\n')
        paf = run(['minimap2', '-x', 'asm20', '-c', '--eqx', '--secondary=no', a.ref_tx, fa]).splitlines() if tx else []
    best = {}
    for h in ex.parse_paf(paf):
        if h['q'] not in best or h['qe'] - h['qs'] > best[h['q']]['qe'] - best[h['q']]['qs']:
            best[h['q']] = h
    with open(a.out + '.guitart.indel.tsv', 'w') as f:
        f.write('transcript\tcontig\texons\taligned_bp\tidentity\tindel\n')
        for i, t in tx.items():
            h = best.get(i)
            # I = the transcript (query) holds bp the reference transcript lacks; positions on the reference transcript
            ev = ','.join(f'{"extra" if k == "I" else "lacks"}@{p}' for k, _, p in gaps(h, a.indel)) if h else ''
            f.write(f'{i}\t{t[0]}\t{len(t[2])}\t{h["qe"] - h["qs"] if h else 0}\t{h["ident"] if h else 0:.4f}\t{ev or "-"}\n')
    print(f'{os.path.basename(a.out)}\ttranscripts={len(tx)}\taligned={len(best)}')


def selftest():
    h = dict(st='+', qs=100, qe=0, ts=1000, cg='50=43D20=2I10=44I5=')
    assert gaps(h, 43) == [('D', 150, 1050), ('I', 182, 1123)], gaps(h, 43)
    hr = dict(st='-', qs=0, qe=200, ts=0, cg='50=43I10=')
    assert gaps(hr, 43) == [('I', 107, 50)], gaps(hr, 43)
    cs = [dict(contig='c', start=100, end=200), dict(contig='c', start=900, end=950), dict(contig='c', start=90000, end=90100),
          dict(contig='d', start=0, end=10)]
    place(cs, ('c', 400, 500, '+'), 1000); assert [c['cluster'] for c in cs] == ['below', 'above', 'distal', 'other_contig']
    place(cs, ('c', 400, 500, '-'), 1000); assert [c['cluster'] for c in cs][:2] == ['above', 'below']
    place(cs, None, 1000); assert cs[0]['cluster'] == '-'
    paf = ['a\t100\t0\t95\t+\tb\t100\t2\t96', 'a\t100\t0\t95\t+\tc\t200\t0\t95', 'a\t100\t0\t100\t+\ta\t100\t0\t100']
    assert equivalent_pairs(paf, dict(a=100, b=100, c=200)) == {('a', 'b')}
    assert region('chr1:1,000-2,000') == ('chr1', 1000, 2000)
    print('selftest ok')


def main():
    if '--selftest' in sys.argv:                      # the form tools/test_selftests.py calls
        return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['copies', 'equivalent', 'expression', 'indel', 'selftest'])
    ap.add_argument('items', nargs='*')
    for o in ('--ref-fasta', '--annot', '--gene', '--fasta', '--out', '--anchor', '--copies', '--bam', '--gtf', '--ref-tx'):
        ap.add_argument(o)
    ap.add_argument('--threads', default='4')
    ap.add_argument('--min-bp', type=int, default=0, help='aligned gene bp a copy needs (default: half the gene; Guitart 2024: 6000)')
    ap.add_argument('--reach', type=int, default=5000000, help='copies farther than this from the anchor are distal')
    ap.add_argument('--indel', type=int, default=0, help='report gaps of this length (+- 2 bp), e.g. 43')
    ap.add_argument('--flank', type=int, default=FLANK, help='sequence taken beside the outermost copies of a cluster')
    ap.add_argument('--min-overlap', type=int, default=200, help='exon bp a read / transcript needs on a copy')
    a = ap.parse_args()
    if a.command == 'selftest':
        return selftest()
    need = dict(copies=['ref_fasta', 'annot', 'gene', 'fasta', 'out'], equivalent=['out'], expression=['copies', 'bam', 'out'],
                indel=['gtf', 'fasta', 'copies', 'ref_tx', 'out'])[a.command]
    miss = [n for n in need if not getattr(a, n)]
    if miss or (a.command == 'equivalent' and not a.items):
        ap.error(f'{a.command} needs ' + ', '.join('--' + n.replace('_', '-') for n in miss) + (' and LABEL=PREFIX:FASTA items' if a.command == 'equivalent' else ''))
    globals()['cmd_' + a.command](a)


if __name__ == '__main__':
    main()
