#!/usr/bin/env python3
"""Do reads carry the missed annotated chains when the genome alignment is set aside? (register 2007)

    reads_on_transcripts.py prep  ANNOTATION.gtf MISSED.tsv OUT.gtf OUT.junctions.tsv
    reads_on_transcripts.py score OUT.junctions.tsv READS_VS_TRANSCRIPTS.paf GENOME.bam OUT.tsv

MISSED.tsv = the table of missed_evidence.py (register 2005). prep writes one annotated transcript per missed chain (for
`gffread -w`) and its junction positions on the transcript. score: a read CARRIES a chain when one PAF record (cg tag) has
identity >= 0.98, covers every junction by >= 8 bases on both sides and has no insertion / deletion >= 3 bases within 8 bases
of a junction; the read's genome primary overlapping the chain's span = same locus, else other locus."""
import sys, re, os, collections
PAD = 8; BIG = 3; IDENT = float(os.environ.get('ROT_IDENT', 0.98))  # ROT_IDENT: post hoc, the WTC11 library has 16% of reads under 0.98

def carries(ts, te, nm, alen, cg, junc):
    if alen == 0 or 1 - nm / alen < IDENT or ts > junc[0] - PAD or te < junc[-1] + PAD: return False
    p = ts; bad = []
    for n, o in re.findall(r'(\d+)([MIDNSH=X])', cg):
        n = int(n)
        if o in 'ID' and n >= BIG: bad.append((p, p + (n if o == 'D' else 0)))
        if o in 'MD=XN': p += n
    return not any(a - PAD <= j <= b + PAD for a, b in bad for j in junc)

def prep(gtf, missed, out_gtf, out_j):
    cls = {}
    for l in list(open(missed))[1:]:
        f = l.rstrip('\n').split('\t'); cls[(f[0], f[1], f[-1])] = f[4]
    ex = collections.defaultdict(list); meta = {}; lines = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]) - 1, int(f[4]))); meta[t] = (f[0], f[6]); lines[t].append(l)
    done = set(); n = 0
    with open(out_gtf, 'w') as g, open(out_j, 'w') as w:
        for t, e in ex.items():
            e = sorted(set(e)); c, s = meta[t]
            if len(e) < 2 or len(e) != len(lines[t]): continue  # shortcut: transcripts with duplicated exon lines are skipped, gffread would not give the chain's sequence
            k = (c, s, ','.join(f'{e[i][1]}-{e[i + 1][0]}' for i in range(len(e) - 1)))
            if k not in cls or k in done: continue
            done.add(k); g.writelines(lines[t]); L = [b - a for a, b in (e if s == '+' else e[::-1])]; pos = []; x = 0
            for v in L[:-1]: x += v; pos.append(x)
            w.write(f'{t}\t{cls[k]}\t{c}\t{e[0][0]}\t{e[-1][1]}\t{",".join(map(str, pos))}\n'); n += 1
    print(f'prep: {n} transcripts for {len(cls)} missed chains', file=sys.stderr)

def score(jf, paf, bam, out):
    import pysam
    J = {}
    for l in open(jf):
        t, k, c, a, b, pos = l.rstrip('\n').split('\t'); J[t] = (k, c, int(a), int(b), [int(x) for x in pos.split(',')])
    car = collections.defaultdict(set)  # transcript -> reads
    for l in (sys.stdin if paf == '-' else open(paf)):
        f = l.split('\t', 12); j = J.get(f[5])
        if j is None or int(f[7]) > j[4][0] - PAD or int(f[8]) < j[4][-1] + PAD: continue
        nm = re.search(r'\tNM:i:(\d+)', l); cg = re.search(r'\tcg:Z:(\S+)', l)
        if nm and cg and carries(int(f[7]), int(f[8]), int(nm.group(1)), int(f[10]), cg.group(1), j[4]): car[f[5]].add(f[0])
    names = {r for v in car.values() for r in v}; loc = {}
    for r in pysam.AlignmentFile(bam):
        if not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.query_name in names: loc[r.query_name] = (r.reference_name, r.reference_start, r.reference_end)
    C = collections.Counter(); tot = collections.Counter(k for k, *_ in J.values())
    with open(out + '.tmp', 'w') as w:
        w.write('transcript\tclass\tcarrying_reads\tsame_locus\tother_locus\n')
        for t, (k, c, a, b, _) in J.items():
            rs = car.get(t, ()); same = sum(1 for r in rs if r in loc and loc[r][0] == c and loc[r][1] < b and loc[r][2] > a); n = len(rs)
            w.write(f'{t}\t{k}\t{n}\t{same}\t{n - same}\n')
            if n >= 1: C[(k, 1)] += 1
            if n >= 2: C[(k, 2)] += 1; C[(k, 'same' if same == n else 'other' if same == 0 else 'both')] += 1
    os.replace(out + '.tmp', out)
    print('class\tchains\t>= 1 carrying read\t>= 2\tshare >= 2\tof those: all same locus\tall other locus\tboth')
    for k in ['exact', 'exact_mapq0', 'exact_second', 'near', 'stitch_intron', 'stitch_exon', 'recombine', 'intron_second', 'part', 'none']:
        print(k, tot[k], C[(k, 1)], C[(k, 2)], f'{C[(k, 2)] / max(1, tot[k]):.3f}', C[(k, 'same')], C[(k, 'other')], C[(k, 'both')], sep='\t')
    U = ['recombine', 'intron_second', 'part', 'none']; a = sum(C[(k, 2)] for k in U); b = sum(tot[k] for k in U)
    print(f'classes without an exact or near read: {a} of {b} = {a / max(1, b):.4f} have >= 2 carrying reads')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert carries(0, 200, 1, 200, '200M', [100]) and not carries(95, 200, 0, 105, '105M', [100]) and not carries(0, 200, 0, 250, '100M50I100M', [100])
        assert carries(0, 300, 5, 300, '20M5D275M', [100, 200]) and not carries(0, 200, 10, 200, '200M', [100]); print('reads_on_transcripts selftest ok')
    elif sys.argv[1] == 'prep': prep(*sys.argv[2:6])
    else: score(*sys.argv[2:6])
