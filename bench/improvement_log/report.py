#!/usr/bin/env python3
"""report.py OUTDIR > OUTDIR/REPORT.txt: what the logs of chain_log.py say, as small tables. Every table also goes to OUTDIR/report.tsv (long form)."""
import collections, csv, glob, gzip, os, sys
D = sys.argv[1]; T = ('Rustle', 'StringTie', 'FLAIR', 'IsoQuant'); long = []
def rows(p): return csv.DictReader(gzip.open(p, 'rt'), delimiter='\t')
def show(title, head, body):
    print(f'\n## {title}'); body = [[str(x) for x in r] for r in body]; w = [max(len(r[i]) for r in [head, *body]) for i in range(len(head))]
    for r in [head, *body]: print('  '.join(x.ljust(w[i]) if not i else x.rjust(w[i]) for i, x in enumerate(r)))
    long.extend([title, r[0], h, v] for r in body for h, v in zip(head[1:], r[1:]))
pc = lambda a, b: f'{a / b:.3f}' if b else '-'
order = 'sce dre dme mmu sim_HSA sim_GGO sim_PTR sim_PPA sim_PPY sim_PAB heart es A119b OR6737 HG002_kinnex.t2t GGO_KB3781_fib_mm PTR_mm PTR_AG18354_lcl_mm PPA_mm PPA_PR00251_fib_mm PPY_mm PPY_AG05252_fib_mm PAB_mm PAB_AG06213_fib_mm wtc1 h1_1 de1'.split()
sets = [s for s in order if os.path.exists(f'{D}/{s}.chains.tsv.gz')]; print('sets:', len(sets), 'of', len(order), '; missing:', *([s for s in order if s not in sets] or ['none']))
C = collections.Counter; multi = {}; G3 = ('a unique primary read', 'primary reads, all of mapping quality 0', 'secondary alignments only'); score, why, wrong, only, rule, need, kinds = {}, {}, {}, {}, {}, {}, set()
for s in sets:
    mu = multi[s] = C(); sc, wy, wr, on, ru, ne = C(), C(), C(), C(), C(), C(); it = rows(f'{D}/{s}.chains.tsv.gz'); views = [v for v in ('primary', 'secondary', 'annotation') if f'Rustle.{v}' in it.fieldnames]
    for r in it:
        true = r['class'] == 'true'; ep, es = int(r['exact_primary']), int(r['exact_secondary'])
        g = None if not true else 0 if ep > int(r['exact_primary_mapq0']) else 1 if ep else 2 if es else None
        for v in views:
            has = [t for t in T if (f'{t}.{v}' if f'{t}.{v}' in r else f'{t}.primary') in r and r[f'{t}.{v}' if f'{t}.{v}' in r else f'{t}.primary'] == '1']
            for t in has: sc[v, t, 'n'] += 1; sc[v, t, 'ok'] += true
            sc[v, 'union'] += true and bool(has)
            if g is not None: mu[v, g] += 1; mu.update((v, g, t) for t in has)
            if v == 'annotation': continue
            w = r[f'Rustle_why.{v}']
            if true and 'Rustle' not in has and has:
                wy[v, w] += 1
                if len(has) == 1: on[v, has[0]] += 1
            if not true and 'Rustle' in has: wr[v, r['class']] += 1; wr[v, r['class'], 'alone'] += len(has) == 1
            if w != 'reported': ru[v, w, 'true' if true else 'not'] += 1
            if true and not has and int(r['exact_primary']) >= 2: ne[v, w] += 1
    score[s], why[s], wrong[s], only[s], rule[s], need[s] = sc, wy, wr, on, ru, ne; kinds.update(views)
for v in ('primary', 'secondary', 'annotation'):
    S = [s for s in sets if score[s][v, 'Rustle', 'n']]
    show(f'{v}: precision, and share of the true chains any tool finds (real sets: true = annotated)', ['set', *(f'{t} {m}' for m in ('prec', 'found') for t in T)],
         [[s, *(pc(score[s][v, t, 'ok'], score[s][v, t, 'n']) for t in T), *(pc(score[s][v, t, 'ok'], score[s][v, 'union']) for t in T)] for s in S])
    if v == 'annotation': continue
    K = [k for k, _ in sum((C({k[1]: n for k, n in why[s].items() if k[0] == v}) for s in S), C()).most_common()]
    show(f'{v}: true chains another tool reports and Rustle lacks, by what happened in Rustle', ['set', *K], [[s, *(why[s][v, k] for k in K)] for s in S])
    show(f'{v}: of those, chains only one other tool has', ['set', *T[1:]], [[s, *(only[s][v, t] for t in T[1:])] for s in S])
    show(f'{v}: true chains with two or more exact primary reads that no tool reports', ['set', *K], [[s, *(need[s][v, k] for k in K)] for s in S])
    K = [k for k, _ in sum((C({k[1]: n for k, n in wrong[s].items() if k[0] == v and len(k) == 2}) for s in S), C()).most_common()]
    show(f'{v}: chains Rustle reports that are not true (in brackets: no other tool has them)', ['set', *K], [[s, *(f'{wrong[s][v, k]} ({wrong[s][v, k, "alone"]})' for k in K)] for s in S])
    K = [k for k, _ in sum((C({k[1]: n for k, n in rule[s].items() if k[0] == v}) for s in S), C()).most_common() if any(rule[s][v, k, 'not'] for s in S)]
    show(f'{v}: what each Rustle rule removes, true / not true', ['set', *K], [[s, *(f'{rule[s][v, k, "true"]}/{rule[s][v, k, "not"]}' for k in K)] for s in S])
for v in ('primary', 'secondary'):
    show(f'{v}: true chains with an exact read, by the best alignment that carries them, and the share each tool reports', ['set / carried by', 'chains', *T],
         [[f'{s} / {G3[g]}', multi[s][v, g], *(pc(multi[s][v, g, t], multi[s][v, g]) for t in T)] for s in sets for g in range(3) if multi[s][v, g]])
sim = [s for s in sets if os.path.exists(f'{D}/{s}.reads.tsv.gz')]; P = ['placed_right', 'wrong_equal_score', 'wrong_1_10', 'wrong_11_50', 'wrong_over_50', 'wrong_true_place_absent', 'not_aligned']
tot, found, bad = {}, {}, {}
BIN = ['none', 'under half', 'half or more', 'all']; bn = lambda x: 0 if x == 0 else 1 if x < .5 else 2 if x < 1 else 3
for s in sim:
    tt, share = C(), {}
    for r in rows(f'{D}/{s}.reads.tsv.gz'):
        for p in ('simulated', *P): tt[p] += int(r[p])
        n = int(r['simulated'])
        if n: share[r['transcript']] = (int(r['placed_right_mapq0']) + n - int(r['placed_right']) - int(r['not_aligned'])) / n
    fo, ba = C(), C()
    for r in rows(f'{D}/{s}.chains.tsv.gz'):
        for v in ('primary', 'secondary'):
            if r['class'] == 'true' and int(r['simulated_reads']) >= 3:
                b = bn(share.get(r['transcript'], 0)); fo[v, b] += 1
                for t in T: fo[v, b, t] += r.get(f'{t}.{v}', r[f'{t}.primary']) == '1'
            elif r['class'] != 'true':
                o, e = int(r['exact_from_other_transcript']), int(r['exact_primary'])
                for t in T:
                    if r.get(f'{t}.{v}', r[f'{t}.primary']) == '1': ba[v, t, 'annotated_not_simulated' if r['class'] == 'annotated_not_simulated' else 'other', 'read' if e else 'noread'] += 1
    tot[s], found[s], bad[s] = tt, fo, ba
show('simulated reads: where the primary alignment is; wrong = by how much its score beats the true place', ['set', 'reads', *P], [[s, tot[s]['simulated'], *(pc(tot[s][p], tot[s]['simulated']) for p in P)] for s in sim])
for v in ('primary', 'secondary'):
    show(f'{v}: simulated chains with 3+ reads found, by the share of their reads that are misplaced or have mapping quality 0', ['set / share', 'chains', *T],
         [[f'{s} / {BIN[b]}', found[s][v, b], *(pc(found[s][v, b, t], found[s][v, b]) for t in T)] for s in sim for b in range(4) if found[s][v, b]])
    show(f'{v}: reported chains at annotated transcripts that were not simulated: with an exact primary read / without', ['set', *T],
         [[s, *(f'{bad[s][v, t, "annotated_not_simulated", "read"]}/{bad[s][v, t, "annotated_not_simulated", "noread"]}' for t in T)] for s in sim if s.startswith('sim_')])
with open(f'{D}/report.tsv', 'w') as o: csv.writer(o, delimiter='\t', lineterminator='\n').writerows([['table', 'row', 'column', 'value'], *long])
