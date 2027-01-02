#!/usr/bin/env python3
"""chains.py OUT.json : distinct spliced transcripts (intron chains) after every step and how many are in RefSeq, 12 libraries of the Assembly tab.
primary -> ties -> (loci compared, MCL: same GTF) -> candidate members (RUSTLE_FAMILY_MEMBERS=1) or family-wise after MCL (=dna, 4 libraries). Runs: pages_runs_2026-12-29c."""
import json, os, re, sys, gzip, collections, multiprocessing
W = '/anvme/workspace/v138da13-rustle'; R = W + '/pages_runs_2026-12-29c'; TID = re.compile(r'transcript_id "([^"]+)"')
def chains(p):
    D = collections.defaultdict(list)
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': D[TID.search(f[8])[1], f[0], f[6]].append((int(f[3]), int(f[4])))
    c = {(k[1], k[2]) + tuple((a[1], b[0]) for a, b in zip(e, e[1:]) if b[0] > a[1] + 1) for k, e in ((k, sorted(e)) for k, e in D.items())}
    return {x for x in c if len(x) > 2}
def one(r):
    n, _, _, _, ref, *_ = r; T = chains(ref); d = f'{R}/comparison/runs/{n}'; P = chains(d + '/pri/x.final.gtf'); S = chains(d + '/def/x.final.gtf'); out = {}
    arms = dict(primary=P, ties=S, members=S | chains(f'{R}/rest/members/{n}.gtf')); short = dict(A119b='a1', OR6737='or', GGO_KB3781_fib_mm='kb').get(n, 'hg' if n.startswith('HG002') else None)
    if short: arms['familywise'] = S | chains(f'{R}/rest/fam/{short}/dna/x.family_members.gtf')
    return n, dict({a: [len(s), len(s & T)] for a, s in arms.items()}, ties_change=[len((S - P) & T), len((P - S) & T), len(S - P - T), len(P - S - T)])
if __name__ == '__main__':
    os.environ.update(PAGES_RUNS=R + '/comparison', PAGES_DATA=W)
    L = [[os.path.expandvars(x) for x in l.rstrip('\n').split('\t')] for l in open(W + '/step_effect_2027-01-02/code/pages/comparison/jobs/samples.tsv') if l.strip() and l[0] != '#']
    with multiprocessing.Pool(6) as p: D = dict(p.imap(one, L))
    json.dump(D, open(sys.argv[1], 'w'), indent=0)
    for n, x in D.items(): print(n, x)
