#!/usr/bin/env python3
"""direct.py LRGASP_DIR > ../../tables/quant/direct.json: typical error of the WTC11 spike-ins when their reads are only counted,
no assembler: primary alignments per contig (loci) and per exact intron chain (transcripts; unspliced ones: all reads of the contig).
Same items and measure as wtc.py (`off`: found ones, one scale factor per replicate), mean of the three replicates. Needs samtools."""
import collections, json, re, subprocess, sys
import numpy as np
L = sys.argv[1]; T = collections.defaultdict(list); C = {}
for l in open(L + '/ref/v38_sirvs.gtf'):
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'exon' and f[0].startswith(('SIRV', 'ERCC')): t = re.search('transcript_id "([^"]+)', f[8])[1]; T[t].append((int(f[3]), int(f[4]))); C[t] = f[0]
R = [x.split('\t') for x in open(L + '/figdata/Challenge2_Figures_Data/SIRV-set4_data/raw_data/IsoTools_WTC11_cDNA_PacBio.tsv').read().splitlines()]; j = R[0].index('truth')
tx, lo = collections.Counter(), collections.Counter()          # true amount per (contig, introns) and per contig
for r in R[1:]:
    e = sorted(T[r[0]]); c = C[r[0]]; tx[c, tuple((a[1] + 1, b[0] - 1) for a, b in zip(e, e[1:]))] += float(r[j]); lo[c] += float(r[j])
def off(t, e): m = e > 0; k = np.median(e[m] / t[m]); return float(np.median(np.abs(e / k - t)[m] / t[m])), float(m.mean())
V = []
for i in (1, 2, 3):
    n, s = collections.Counter(), collections.Counter(); p = subprocess.run(['samtools', 'view', '-F', '2308', f'{L}/run/wtc{i}/x.bam', *sorted(lo)], check=True, capture_output=True, text=True).stdout
    for l in p.splitlines():
        f = l.split('\t'); q = int(f[3]); v = []
        for a, o in re.findall(r'(\d+)([MDN=X])', f[5]):
            if o == 'N': v.append((q, q + int(a) - 1))
            q += int(a)
        n[f[2]] += 1; s[f[2], tuple(v)] += 1
    V.append([off(np.array(list(t.values())), np.array([g(k) for k in t], float)) for t, g in ((tx, lambda k: s[k] if k[1] else n[k[0]]), (lo, lambda k: n[k]))])
assert (len(tx), len(lo)) == (171, 114)
json.dump({k: dict(off=x[0], found=x[1]) for k, x in zip(('transcripts', 'loci'), np.mean(V, 0).tolist())}, sys.stdout, indent=1)
