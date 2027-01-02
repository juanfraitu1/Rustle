#!/usr/bin/env python3
"""example.py WORKSPACE > tables/example.json: the same reads of one removed copy on three genomes (row 2020, HG002 on its own paternal assembly, part 1).
Needs pysam. orig = genome with the copy, erased = copy set to N, placed = the sequence Rustle wrote from the reads added as a contig.
Per read: length, and where its primary alignment differs from the genome, as distance from the read's 3' end; so a read keeps its row in all three pictures."""
import collections, json, random, sys
import pysam
W = sys.argv[1]; J = f'{W}/r2020_place_consensus'
COPY, GROUP, CONTIG = 'DN_1_164841834_8', 'DN_1_164684216_7', 'PLACED_172'
h = next(l.split('\t') for l in open(f'{J}/h1/ref.fa.hidden.tsv') if l.split('\t')[1] == COPY); reg = (h[2], int(h[3]), int(h[4]))
c = next(l.rstrip('\n').split('\t') for l in open(f'{J}/h1b.calls.tsv') if l.split('\t')[0] == GROUP)
assert next(l for l in open(f'{J}/h1b.C.tsv') if l.startswith(CONTIG + '\t')).split('\t')[1] == GROUP
pos = [int(''.join(x[:next(i for i, k in enumerate(x) if not k.isdigit())])) for x in c[6].split(',')]; rel = (reg[0], min(pos) - 2000, max(pos) + 2000)
B = {k: pysam.AlignmentFile(p) for k, p in (('orig', f'{W}/stage/hg002.pat.bam'), ('erased', f'{J}/h1/masked.bam'), ('placed', f'{J}/h1b.C.new.bam'))}
prim = lambda b, r: {a.query_name: a for a in b.fetch(*r) if not a.flag & 0x904}
def introns(a):
    p, out = a.reference_start, []
    for op, n in a.cigartuples:
        if op == 3: out.append((p, p + n))
        if op in (0, 2, 3, 7, 8): p += n
    return tuple(out)
def diffs(a):   # events as distance from the read's 3' end; a run of inserted or deleted bases is one event
    L, q, out = a.infer_read_length(), 0, []
    for op, n in a.cigartuples:
        if op == 8: out += range(q, q + n)
        elif op in (1, 2): out.append(q)
        elif op == 0: raise SystemExit('BAM without = and X')
        if op in (0, 1, 4, 5, 7, 8): q += n
    return L, sorted(out if a.is_reverse else [L - 1 - x for x in out])
src = prim(B['orig'], reg); res = prim(B['orig'], rel); era = prim(B['erased'], rel)
pl = {a.query_name: a for a in B['placed'].fetch(CONTIG) if not a.flag & 0x904}; stay = prim(B['placed'], rel)
spl = lambda d: {k: a for k, a in d.items() if len(introns(a)) >= 3}
src, res = spl(src), spl(res)
where = collections.Counter('relative' if k in era else 'elsewhere' for k in src)
print(reg, rel, 'reads of the copy', len(src), dict(where), 'on the contig', sum(k in pl for k in src), 'still at the relative', sum(k in stay for k in src), 'residents', len(res), 'residents erased', sum(k in era for k in res), 'on contig', sum(k in pl for k in res), file=sys.stderr)
ch = collections.Counter(introns(src[k]) for k in src); print(ch.most_common(4), file=sys.stderr); print(collections.Counter(introns(res[k]) for k in res).most_common(3), file=sys.stderr)
med = lambda v: sorted(v)[len(v) // 2] if v else None
kb = lambda a: 1000 * len(diffs(a)[1]) / a.query_alignment_length
mq = lambda d, K: dict(collections.Counter('60' if d[k].mapping_quality == 60 else '0' if d[k].mapping_quality == 0 else '1-59' for k in K if k in d))
ks, kr = [k for k in src if k in era], [k for k in res if k in era]
S = dict(copy=dict(n=len(src), at_relative=len(ks), contig=sum(k in pl for k in src), unmapped_or_else=len(src) - len(ks), kb=[round(med([kb(d[k]) for k in K]), 2) for d, K in ((src, src), (era, ks), (pl, [k for k in src if k in pl]))], mapq=[mq(src, src), mq(era, ks), mq(pl, src)]),
         resident=dict(n=len(res), erased=len(kr), contig=sum(k in pl for k in res), kb=[round(med([kb(d[k]) for k in K]), 2) for d, K in ((res, res), (era, kr), (stay, [k for k in res if k in stay]))]))
rnd = random.Random(1); pick = lambda K, n: sorted(rnd.sample(sorted(K), min(n, len(K))), key=lambda k: -src.get(k, res.get(k)).infer_read_length())
both = [k for k in ks if k in pl and len(introns(src[k])) >= 5]; rb = [k for k in kr if k in stay and len(introns(res[k])) >= 5]
rows = [dict(c=1, len=diffs(src[k])[0], d=[diffs(x[k])[1] for x in (src, era, pl)]) for k in pick(both, 24)] + [dict(c=0, len=diffs(res[k])[0], d=[diffs(x[k])[1] for x in (res, era, stay)]) for k in pick(rb, 14)]
json.dump(dict(S, rows=rows, drawn_from=[len(both), len(rb)], sites=len(pos)), sys.stdout, separators=(',', ':'))
