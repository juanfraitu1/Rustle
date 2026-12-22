#!/usr/bin/env python3
"""Single-exon family copies per tool (2026-12-19, user: RAB6C/D are intronless, the spliced-only scorer gives no tool credit).
Copy = target gene whose annotated exon union is ONE block. Modeled = the tool has a single-exon transcript on the gene's strand
whose overlap with the block is >= 0.5 of the block AND >= 0.5 of the transcript (rule fixed before scoring).
Expressed = modeled by any arm.  sexcopies.py TARGETS LABEL=GTF ...  -> family, single-exon copies, expressed, per arm modeled; ALL row."""
import sys, os, re, collections
sys.path.insert(0, os.environ['RUSTLE'] + '/bench/denovo_eval')
import famtruth as F
tfile, arms = sys.argv[1], [a.split('=', 1) for a in sys.argv[2:]]
G = F.load_cat()
fam = {}
for l in list(open(tfile))[1:]:
    t, _, g = l.rstrip('\n').split('\t')[:3]
    if len(F._union(G[g]['exons'])) == 1: fam[g] = t
by = collections.defaultdict(list)  # (chrom, strand) -> [(s, e, g)]
for g in fam:
    (s, e), = F._union(G[g]['exons']); by[(G[g]['chrom'], G[g]['strand'])].append((s, e, g))
def scan(path):
    tx = collections.defaultdict(list); meta = {}
    for line in open(path):
        f = line.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if m: tx[m.group(1)].append((int(f[3]) - 1, int(f[4]))); meta[m.group(1)] = (f[0], f[6])
    hit = set()
    for t, ex in tx.items():
        if len(ex) != 1: continue
        (s, e), k = ex[0], meta[t]
        for gs, ge, g in by.get(k, ()):
            ov = min(e, ge) - max(s, gs)
            if ov > 0 and ov >= 0.5 * (ge - gs) and ov >= 0.5 * (e - s): hit.add(g)
    return hit
res = {lab: scan(p) for lab, p in arms}
exp = set().union(*res.values())
fams = collections.defaultdict(set)
for g, t in fam.items(): fams[t].add(g)
print('family\tsingle_exon_copies\texpressed\t' + '\t'.join(l for l, _ in arms))
for t in sorted(fams):
    e = fams[t] & exp
    if e: print(f"{t}\t{len(fams[t])}\t{len(e)}\t" + '\t'.join(str(len(e & res[l])) for l, _ in arms))
print(f"ALL\t{len(fam)}\t{len(exp)}\t" + '\t'.join(str(len(res[l])) for l, _ in arms))
