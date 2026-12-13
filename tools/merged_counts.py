#!/usr/bin/env python3
"""Counts per gene and per MERGED gene, comparable between samples (mmquant's table, Zytnicki 2017; user 2026-12-06).

    merged_counts.py table copies.gtf TIES.tsv.gz READ_CLASS.tsv.gz OUT.tsv [ANNOTATION.gff|gtf]
    merged_counts.py join OUT.tsv NAME=TABLE.tsv [NAME=TABLE.tsv ...]
    merged_counts.py names copies.gtf ANNOTATION OUT.locus_names.tsv      (the naming step alone; `table` takes that file as ANNOTATION)
    merged_counts.py --selftest

A read counts for the gene of its primary alignment. Only a SHARED read is merged: one whose alignment at another locus
differs from the primary in no base, indel or intron position (tools/read_class.py, `identical_loci`), so that nothing in
the read tells the places apart; it counts for the merged gene `A--B` of those places, not split and not dropped.
A score band is NOT the criterion (user 2026-12-06: a place within 10 of the best score is no reliable sign of ambiguity;
rows 1786, 2043, 2089-2091): a read with a near-tied place that DIFFERS (contested) stays with its primary and is
tallied in reads_contested, as stage copies treats it.
With ANNOTATION a locus takes the name of the annotated gene sharing most exon bases on its strand, so the same row exists
in every sample; two loci of one gene are one gene. A locus on no annotated gene keeps its own id and named = no: those
rows are this run's only. Without ANNOTATION every row is this run's only.
Columns: feature, genes, reads, reads_contested, loci, named.
join: one column of reads per sample over the rows with named = yes; a row a sample lacks is 0."""
import sys, os, re, gzip, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtf_names
import eq_classes as E
GID = re.compile(r'gene_id "([^"]+)"')

def locus_names(gtf, annot):
    """{locus: gene name} for the loci with an annotated gene on their strand"""
    _, genes, gex = gtf_names.load_annot(annot)
    idx = {k: ([s for s, _, _ in v], max(e - s for s, e, _ in v)) for k, v in gex.items()}; ov = collections.defaultdict(collections.Counter)
    ex = collections.defaultdict(set)                               # the locus's exons once each: an exon in three transcripts is not three exons (audit 2026-12-07)
    for l in gtf_names.opn(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': ex[(GID.search(f[8]).group(1), f[0], f[6])].add((int(f[3]), int(f[4])))
    for (g, c, s), e in ex.items():
        for st in ((s,) if s in '+-' else '+-'):
            if (c, st) in gex: ov[g].update(gtf_names.overlap_genes(E.merge_exons(sorted(e)), gex[(c, st)], *idx[(c, st)]))
    return {l: genes[max(sorted(c), key=c.get)][1] for l, c in ov.items() if c}

def table(gtf, ties, classes, out, annot=None):
    # ANNOTATION may be the table `names` wrote ahead (the driver starts it beside the read classes: the annotation parse is 15-20 s)
    if annot and annot.endswith('.locus_names.tsv'): name = dict(l.rstrip('\n').split('\t') for l in open(annot))
    else: name = locus_names(gtf, annot) if annot else {}
    loci = {GID.search(l).group(1) for l in gtf_names.opn(gtf) if '\ttranscript\t' in l}
    rows = collections.defaultdict(lambda: [0, 0, set()])           # feature -> reads, contested reads, loci
    def add(ls, n, contested):
        g = sorted({name.get(x, x) for x in ls}); row = rows['--'.join(g)]; row[0] += n; row[1] += contested; row[2].update(ls)
    for l in open(ties + '.placed.tsv'):
        f = l.split('\t')
        if f[0] not in ('locus', 'outside') and int(f[1]): add([f[0]], int(f[1]), 0)     # `outside` = reads on no locus: no gene to count for
    seen = set(); real = lambda x: [y for y in x.split(',') if y not in ('.', 'outside', '')]
    for l in gzip.open(classes, 'rt'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'read': continue
        seen.add(f[0]); ls = real(f[2]) + real(f[3])
        if ls: add(ls, 1, bool(real(f[4])))
    # reads of the tie table without a class count at the locus of their primary (column `primary`, table v4; audit 2026-12-07:
    # before, a read whose primary is on no locus was counted at its secondary's). A table without the column: the old rule.
    R = collections.defaultdict(set); P = {}; v4 = False
    for l in gzip.open(ties, 'rt'):
        if l.startswith('read\t'): v4 = 'primary' in l.rstrip('\n').split('\t')
        elif l[0] != '#':
            f = l.rstrip('\n').split('\t'); r, loc = f[:2]
            if r in seen: continue
            if v4 and f[4] == '1': P[r] = loc
            if loc != 'outside': R[r].add(loc)
    lost = 0
    for r, v in R.items():
        if v4:
            if P.get(r, 'outside') != 'outside': add([P[r]], 1, 0)
        elif len(v) == 1: add(list(v), 1, 0)
        else: lost += 1
    if not all(x in loci for v in rows.values() for x in v[2]): sys.exit(f'merged_counts: {ties} names loci that {gtf} lacks: give the GTF the tie table was made from')
    with open(out + '.tmp', 'w') as w:
        w.write('feature\tgenes\treads\treads_contested\tloci\tnamed\n')
        for k in sorted(rows, key=lambda k: (-rows[k][0], k)):
            n, c, ls = rows[k]; w.write(f'{k}\t{k.count("--") + 1}\t{n}\t{c}\t{",".join(sorted(ls))}\t{"yes" if all(x in name for x in ls) else "no"}\n')
    os.replace(out + '.tmp', out)
    m = [k for k in rows if '--' in k]; tot = sum(v[0] for v in rows.values())
    print(f'merged_counts: {len(rows) - len(m)} genes and {len(m)} merged genes; {sum(rows[k][0] for k in m)} of {tot} reads on merged genes; {sum(v[1] for v in rows.values())} contested reads counted at their primary; '
          f'{sum(1 for k in rows if all(x in name for x in rows[k][2]))} rows named' + ('' if annot else ' (no annotation: rows are this run\'s only)') + (f'; {lost} reads at several loci without a class not counted' if lost else '') + f' -> {out}')

def join(out, specs):
    T = {}
    for s in specs:
        n, p = s.split('=', 1); T[n] = {f[0]: int(f[2]) for f in (l.rstrip('\n').split('\t') for l in open(p)) if f[0] != 'feature' and f[5] == 'yes'}
    feats = sorted(set().union(*T.values()))
    with open(out, 'w') as w:
        w.write('feature\t' + '\t'.join(T) + '\n'); w.writelines(k + '\t' + '\t'.join(str(T[n].get(k, 0)) for n in T) + '\n' for k in feats)
    print(f'merged_counts join: {len(feats)} named rows ({sum("--" in k for k in feats)} merged) over {len(T)} samples -> {out}')

def selftest():
    import tempfile
    d = tempfile.mkdtemp(); g, t, c, a, o = (os.path.join(d, x) for x in ('g.gtf', 't.tsv.gz', 'c.tsv.gz', 'a.gtf', 'o.tsv'))
    ex = lambda cg, s, e, gid: f'{cg}\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{gid}.1";\n'
    open(g, 'w').write(''.join(ex('c', s, s + 99, i).replace('exon', k) for i, s in (('L1', 100), ('L2', 1000), ('L3', 2000), ('L4', 3000)) for k in ('transcript', 'exon')))
    open(a, 'w').write(''.join(f'c\ta\texon\t{s}\t{s + 99}\t.\t+\t.\tgene_id "{n}"; gene_name "{n}"; transcript_id "{n}.t";\n' for n, s in (('A', 100), ('B', 1000), ('B', 2000))))
    with gzip.open(t, 'wt') as w: w.write('#x\nread\tlocus\tgap\tbest_ms\n' + ''.join(f'{r}\t{l}\t0\t9\n' for r, l in (('r1', 'L1'), ('r1', 'L2'), ('r2', 'L1'), ('r2', 'L2'), ('r3', 'L2'), ('r3', 'L3'), ('r4', 'L4'), ('r4', 'outside'), ('r5', 'outside'))))
    with gzip.open(c, 'wt') as w: w.write('read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\nr1\tshared\tL1\tL2\t.\nr2\tcontested\tL1\t.\tL2\nr3\tshared\tL2\tL3\t.\n')
    open(t + '.placed.tsv', 'w').write('locus\treads_placed_alone\nL1\t5\nL3\t2\nL4\t1\noutside\t7\n')
    table(g, t, c, o, a); rows = {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:] for l in open(o)}
    assert rows['A'] == ['1', '6', '1', 'L1', 'yes'] and rows['A--B'] == ['2', '1', '0', 'L1,L2', 'yes'], rows          # the contested read stays with its primary
    assert rows['B'] == ['1', '3', '0', 'L2,L3', 'yes'] and rows['L4'] == ['1', '2', '0', 'L4', 'no'], rows            # two loci of one gene; unnamed locus
    table(g, t, c, o + '2'); assert 'L1--L2\t2\t1\t0' in open(o + '2').read() and '\tyes\n' not in open(o + '2').read()
    join(o + '.j', [f'x={o}', f'y={o}']); assert open(o + '.j').read() == 'feature\tx\ty\nA\t6\t6\nA--B\t1\t1\nB\t3\t3\n'
    # audit 2026-12-07: a table with the column `primary`. rX's primary is on no locus (its secondary on L4): counted nowhere;
    # rY's primary is on L1, a better secondary on L4: counted at L1, not dropped
    with gzip.open(t, 'wt') as w: w.write('#x\nread\tlocus\tgap\tbest_ms\tprimary\nrX\toutside\t0\t9\t1\nrX\tL4\t7\t9\t0\nrY\tL1\t15\t9\t1\nrY\tL4\t0\t9\t0\n')
    with gzip.open(c, 'wt') as w: w.write('read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\n')
    table(g, t, c, o + '3'); rows = {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:] for l in open(o + '3')}
    assert rows['L1'][1] == '6' and rows['L4'][1] == '1', rows
    # a locus is named by its exon union: a 100-base exon in three transcripts (gene A) does not outweigh one 250-base exon (gene B)
    open(g, 'w').write('c\tx\ttranscript\t100\t1249\t.\t+\t.\tgene_id "L";\n' + ''.join(ex('c', 100, 199, 'L').replace('L.1', f'L.{i}') for i in range(3)) + ex('c', 1000, 1249, 'L'))
    open(a, 'w').write(''.join(f'c\ta\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{n}"; gene_name "{n}"; transcript_id "{n}.t";\n' for n, s, e in (('A', 100, 199), ('B', 1000, 1249))))
    assert locus_names(g, a) == {'L': 'B'}, locus_names(g, a)
    assert gtf_names.attrs('gene_id "A"; level 2; tag "x"; tag "y";') == (True, {'gene_id': 'A', 'tag': 'y'})
    print('merged_counts selftest ok')

def _rust(*a):
    """Run the Rust version (`annot_utils`, src/annot_utils.rs: same output, register 2359 / 2360) when the binary is found
    ($RUSTLE_ANNOT_UTILS_BIN, else on PATH); False = not found, RUSTLE_ANNOT_UTILS_PYTHON=1, or it failed: the script runs."""
    import os, shutil, subprocess
    exe = None if os.environ.get('RUSTLE_ANNOT_UTILS_PYTHON') == '1' else os.environ.get('RUSTLE_ANNOT_UTILS_BIN') or shutil.which('annot_utils')
    return bool(exe) and subprocess.run([exe, *a]).returncode == 0


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'table' and len(a) in (5, 6): _rust('merged-table', *a[1:]) or table(*a[1:])
    elif a and a[0] == 'join' and len(a) >= 3: _rust('merged-join', *a[1:]) or join(a[1], a[2:])
    elif a and a[0] == 'names' and len(a) == 4 and _rust('merged-names', *a[1:]): pass
    elif a and a[0] == 'names' and len(a) == 4:
        with open(a[3] + '.tmp', 'w') as w: w.writelines(f'{k}\t{v}\n' for k, v in locus_names(a[1], a[2]).items())
        os.replace(a[3] + '.tmp', a[3])
    else: sys.exit(__doc__)
