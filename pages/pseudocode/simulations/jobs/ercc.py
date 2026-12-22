#!/usr/bin/env python3
"""ercc.py BAM MIN_READS NAME=GTF... : ERCC spike-ins (one unspliced RNA per ERCC contig, + strand, the whole contig) per tool.
expressed = ERCC contigs with MIN_READS or more primary alignments. found = a single-exon transcript on the + strand that
covers 0.8 of the contig. other = every further transcript on an ERCC contig (a piece, the - strand, or spliced)."""
import sys, subprocess, collections
bam, least = sys.argv[1], int(sys.argv[2])
L = {f[0]: int(f[1]) for f in (l.split('\t') for l in subprocess.run(['samtools', 'idxstats', bam], capture_output=True, text=True, check=True).stdout.splitlines()) if f[0].startswith('ERCC')}
n = collections.Counter(l.split('\t')[2] for l in subprocess.run(['samtools', 'view', '-F', '0x904', bam] + sorted(L), capture_output=True, text=True, check=True).stdout.splitlines())
E = {c for c in L if n[c] >= least}
print(f'# {len(L)} ERCC contigs, {sum(n.values())} primary reads, {len(E)} with {least} or more reads')
print('tool\tfound\tof\tother models\tof them spliced\ton ERCCs under the read bar')
for kv in sys.argv[3:]:
    name, p = kv.split('=', 1); tx = collections.defaultdict(list)
    for l in open(p):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon' and f[0].startswith('ERCC'): tx[f[0], f[6], f[8].split('transcript_id "')[1].split('"')[0]].append((int(f[3]), int(f[4])))
    good = {c for (c, s, t), ex in tx.items() if c in E and s == '+' and len(ex) == 1 and ex[0][1] - ex[0][0] + 1 >= 0.8 * L[c]}
    hit = collections.Counter(); other = spl = low = 0
    for (c, s, t), ex in tx.items():
        ok = c in E and s == '+' and len(ex) == 1 and ex[0][1] - ex[0][0] + 1 >= 0.8 * L[c]
        if ok and not hit[c]: hit[c] = 1; continue
        other += 1; spl += len(ex) > 1; low += c not in E
    print(name, len(good), len(E), other, spl, low, sep='\t')
