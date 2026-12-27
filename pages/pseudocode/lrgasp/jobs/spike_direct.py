"""spike_direct.py LRGASP_DIR > ../tables/quant.spike_direct.json: the measure of spike_error.py (`off`, 176 spike-ins, mean of 3 replicates) when the reads
are only counted, no tool: primary alignments per exact intron chain (unspliced ones: all reads of the contig), a shared chain divided evenly."""
import collections, json, re, sys
import numpy as np, pysam
W = sys.argv[1]; T = collections.defaultdict(list); C = {}; out = {}
R = [x.split('\t') for x in open(W + '/figdata/Challenge2_Figures_Data/SIRV-set4_data/raw_data/IsoTools_WTC11_cDNA_PacBio.tsv').read().splitlines()]; j = R[0].index('truth'); truth = {r[0]: float(r[j]) for r in R[1:]}
for l in open(W + '/ref/v38_sirvs.gtf'):
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'exon' and (t := re.search('transcript_id "([^"]+)', f[8])[1]) in truth: T[t].append((int(f[3]) - 1, int(f[4]))); C[t] = f[0]
assert len(T) == len(truth) == 176
K = [(C[t], tuple((a[1], b[0]) for a, b in zip(sorted(T[t]), sorted(T[t])[1:]))) for t in truth]; same = collections.Counter(K); amount = np.array(list(truth.values()))
def off(t, e): m = e > 0; k = np.median(e[m] / t[m]); return float(np.median(np.abs(e[m] / k - t[m]) / t[m])), int(m.sum())
for s, p in (('WTC11', 'wtc'), ('H1-mix', 'mix'), ('H1-hESC', 'h1_'), ('H1-DE', 'de')):
    V = []
    for i in (1, 2, 3):
        n = collections.Counter()
        with pysam.AlignmentFile(f'{W}/run/{p}{i}/x.bam') as b:
            for c in sorted(set(C.values())):
                for x in b.fetch(c):
                    if x.flag & 0x904: continue
                    q = x.reference_start; v = []
                    for o, k in x.cigartuples:
                        if o == 3: v.append((q, q + k))
                        if o in (0, 2, 3, 7, 8): q += k
                    n[c, tuple(v)] += 1; n[c] += 1
        V.append(off(amount, np.array([(n[k] if k[1] else n[k[0]]) / same[k] for k in K])))
    out[s] = dict(zip(('off', 'found'), np.mean(V, 0).tolist()))
json.dump(out, sys.stdout, indent=1)
