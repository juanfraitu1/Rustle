"""sims.py : part 1 of PLAN.txt -> sims.json (locus.py's score on each start-to-finish run)"""
import sys, os, json
U = '/anvme/workspace/v138da13-rustle/pages_runs/usage'; sys.path.insert(0, U + '/jobs'); import locus, score
N = '/anvme/workspace/v138da13-rustle/pages_runs/usage2'; out = {}
for s in ('gorilla', 'mouse'):
    for d in ('d0', 'd10', 'd30'):
        O = f'{N}/sets/{s}/{d}'; V = f'{O}/score'; os.makedirs(f'{V}/u.{d}', exist_ok=True); D = f'/anvme/workspace/v138da13-rustle/r2677_usage_groups/sets/{s}'
        for a, b in ((f'{D}/deal.{d}.tsv', f'deal.{d}.tsv'), (f'{D}/genes.{d}.tsv', f'genes.{d}.tsv'), (f'{O}/x.final.gtf', 'rustle.gtf'), (f'{O}/usage/transcripts.B_vs_A.table.tsv', f'u.{d}/rustle.table.tsv'), (f'{O}/usage/transcripts.B_vs_A.tsv', f'u.{d}/rustle.rustle.tsv')):
            assert os.path.getsize(a); p = f'{V}/{b}'; os.path.lexists(p) and os.remove(p); os.symlink(a, p)
        r = {q: v for (_, q), v in locus.one(V, V, d, ['rustle'], ['rustle usage', 'rustle usage, plain FDR']).items()}; T = score.rows(f'{O}/usage/transcripts.B_vs_A.tsv')
        lab = len({t['gene_id'] for t in T if t.get('shares_reads_with', '.') != '.'}); out[f'{s} {d}'] = dict(r, tested_transcripts=len(T), tested_genes=len({t['gene_id'] for t in T}), labelled=lab, warning=os.path.exists(f'{O}/usage/transcripts.B_vs_A.tsv.warning'))
        x = r['rustle usage']; print(s, d, 'default', x, 'false share %.3f' % (x['false'] / max(1, x['false'] + x['found'])), '| plain', r['rustle usage, plain FDR'], '| tested', len(T), 'labelled', lab)
json.dump(out, open(N + '/sims.json', 'w'), indent=1)
