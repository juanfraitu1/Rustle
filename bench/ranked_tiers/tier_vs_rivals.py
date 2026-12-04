#!/usr/bin/env python3
"""tier_vs_rivals.py SETS.tsv NAME FINAL.gtf ONEREAD_RANKED.gtf DEFAULT.tsv[,FLOOR1.tsv] [OLD_RANKED.gtf]
Row 2129 (docs/PREREG_table_tier_2026-12-04.md). The ranked list cut at each other tool's output size, with no third tier,
with the table tier (tools/ranked_list.py --tail-tables) and, when OLD_RANKED.gtf is given, with its list_tier "3" chains
(today's tier, RUSTLE_RANKED_TAIL=1). SETS.tsv = row 1880's table (name, group, bam, fasta, truth, contig prefix, four tool GTFs)."""
import os, re, sys, collections
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'famcmp')); sys.path.insert(0, os.path.join(here, '..', '..', 'tools'))
from curve import load
from ranked_list import table_tail
sets, name, final, ranked, tables = sys.argv[1:6]; old = sys.argv[6] if len(sys.argv) > 6 else None
row = next(l.rstrip('\n').split('\t') for l in open(sets) if l.split('\t')[0] == name)
_, grp, bam, fa, tr, keep, st, iq, fl, bb = row; pre = None if keep == '-' else keep; R = os.path.dirname(os.path.abspath(sets))
if st == 'TOOLS_ST': st = f'{R}/tools/{name}/st_dn.gtf'
if iq == 'TOOLS_IQ': iq = f'{R}/tools/{name}/iq_dn/x/x.transcript_models.gtf'
sel = lambda d: {k: v for k, v in d.items() if not pre or k[0].startswith(pre)}
T = set(sel(load(tr)))
F = sel(load(final, 'reads')); O = {k: v for k, v in sel(load(ranked, 'oneread_score')).items() if k not in F}
def by_reads(d):
    g = {}
    for k, r in d.items(): e = g.setdefault(r, [0, 0]); e[0] += 1; e[1] += k in T
    return [tuple(g[r]) for r in sorted(g, reverse=True)]
base = by_reads({k: v[0] for k, v in F.items()}) + [(1, int(k in T)) for k in sorted(O, key=lambda k: (-O[k][0], k))]
new = {k: r for k, r, _, _ in table_tail(tables.split(',')) if (not pre or k[0].startswith(pre)) and k not in F and k not in O}
arms = {'two tiers': base, 'table tier': base + by_reads(new)}
old3 = None
if old:
    ex = collections.defaultdict(list); rd = {}
    for l in open(old):
        f = l.split('\t')
        if len(f) < 9 or 'list_tier' in f[8] and 'list_tier "3"' not in f[8]: continue
        tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': rd[tid] = (f[0], f[6], float(re.search(r'reads "([^"]+)"', f[8]).group(1)))
        elif f[2] == 'exon': ex[tid].append((int(f[3]), int(f[4])))
    old3 = {}
    for tid, (c, s, r) in rd.items():
        e = sorted(ex[tid]); k = (c, s, tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1)))
        if k[2] and (not pre or c.startswith(pre)) and k not in F and k not in O: old3[k] = max(r, old3.get(k, 0))
    arms["today's tier"] = base + by_reads(old3)
def at(groups, n):
    c = 0.0; left = n
    for size, cor in groups:
        if left >= size: c += cor; left -= size
        else: c += cor * left / size; left = 0; break
    return c, n - left
ann = lambda d: sum(k in T for k in d)
print(f'## {name}\ttruth {len(T)}\ttier 1 {len(F)} / {ann(F)} correct\ttier 2 {len(O)} / {ann(O)}\ttable tier {len(new)} / {ann(new)} = {ann(new) / max(1, len(new)):.4f}'
      + (f"\ttoday's tier {len(old3)} / {ann(old3)} = {ann(old3) / max(1, len(old3)):.4f}" if old3 is not None else ''))
if old3 is not None:
    print(f"## {name}\tshared {len(set(new) & set(old3))}; annotated chains GAINED by the table tier {ann(set(new) - set(old3))} (of {len(set(new) - set(old3))} chains), LOST {ann(set(old3) - set(new))} (of {len(set(old3) - set(new))})")
rule = collections.Counter(); ruleann = collections.Counter()
for k, r, head, _ in table_tail(tables.split(',')):
    if k in new:
        q = re.search(r'dropped_by "([^"]+)"', head).group(1) + (' (floor-1 run)' if 'dropped_run' in head else ''); rule[q] += 1; ruleann[q] += k in T
print(f'## {name}\ttable tier by rule (chains, annotated share):', {q: (n, round(ruleann[q] / n, 3)) for q, n in rule.most_common()})
for lab, p in (('StringTie', st), ('IsoQuant', iq), ('FLAIR', fl), ('bambu', bb)):
    if p == '-': continue
    if not os.path.exists(p): print(f'{name}\t{lab}\tNO OUTPUT {p}'); continue
    X = sel(load(p)); n, c = len(X), ann(X); out = [f'{name}\t{lab}\tsize {n}\tits correct {c}']
    for a, g in arms.items():
        rc, used = at(g, n); out.append(f'{a}: {rc:.0f} ({"AHEAD" if rc >= c else "BEHIND"} {rc - c:+.0f}{", list ends at " + str(used) if used < n else ""})')
    print('\t'.join(out))
