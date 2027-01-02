#!/usr/bin/env python3
"""pages/refresh.py: recalculate the public page after a change of Rustle, doing only what the change reaches.

    python3 pages/refresh.py quick              3 small libraries, old against new program, about 5 min: does the change do anything, and what?
    python3 pages/refresh.py start [GROUP...]   build the working tree, submit workers; GROUP = names or the start of names of `list` (default: all but the slow ones)
    python3 pages/refresh.py status             what is done, running, failed, waiting
    python3 pages/refresh.py list               every step, its group and its last run time
    python3 pages/refresh.py collect            tables that changed -> this checkout (git diff shows them); then site.py, read the page, check.py --stamp
    python3 pages/refresh.py retry              forget the failures, so that `start` tries them again

How it saves time. A step runs again only when its KEY changed: its command, its scripts, the program if it runs Rustle, and the CONTENT of the files it reads from
earlier steps. A change that leaves a library's transcripts as they were therefore stops there: nothing of that library is scored again. A comment or a document
changes no key. Steps are not jobs: workers (one Slurm job each) take the next step whose inputs are ready, longest remaining path first, so nothing queues between steps.
Start more workers at any time (`start` again, WORKERS=n); a step is taken once.
One folder (RUN below), overwritten in place; RUN/state/STEP.json holds key, outputs and seconds, RUN/log/STEP.log what the step printed.
shortcut: reads, genomes and other tools' results are taken as fixed; delete RUN/state/STEP.json of the steps that read one when it changes."""
import collections, fnmatch, glob, hashlib, json, os, re, shutil, signal, subprocess, sys, threading, time
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(HERE)
W = os.environ.get('RUSTLE_WORKSPACE', '/anvme/workspace/v138da13-rustle'); RUN = os.environ.get('PAGES_HOME', W + '/pages_runs')   # SITE-SPECIFIC
CODE = RUN + '/code'; P = CODE + '/pages'; STATE = RUN + '/state'; LOG = RUN + '/log'
ENVS = os.path.expanduser('~/.pixi/detached-envs/rustle-7434162673922408322/envs')
# a step counts as failed when its log says so, whatever its exit code: many job scripts only print it
BAD = re.compile(r'FAILED|MISSING|\bmissing (input|/)|exit [1-9][0-9]*( |$)|exit code [1-9]|oom-kill|Traceback|No such file|^EMPTY|^BAD ', re.M)
STEPS = collections.OrderedDict()
TOUCHES = {  # what a step uses of Rustle: the whole program, or only a scorer inside it (its sources), so that a new default does not score everything again
    'asm': None, 'score': ['src/annot_utils.rs', 'src/annot_utils/*.rs', 'src/family_score.rs'], '': []}

def step(name, cmd, cwd, out, deps=(), clean=(), env='', prog='', uses=(), job='', cores=72, slow=False, big=False):
    """out / clean: globs under RUN. deps: 'STEP' or 'STEP|glob of its outputs that matter'. uses: files in cwd the command reads beside those it names."""
    assert name not in STEPS, name
    STEPS[name] = dict(cmd=cmd, cwd=cwd, out=[out] if isinstance(out, str) else list(out), deps=list(deps), clean=list(clean), env=env, prog=prog, uses=list(uses), job=job, cores=cores, slow=slow, big=big)

def table(path): return [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and l[0] != '#']

def define(J):
    """every step of the page; J = the pages/ folder whose sample lists are read"""
    # --- Assembly: twelve samples
    c, C, env = f'{P}/comparison/jobs', 'comparison', f'. {RUN}/comparison/env'; tab = 'code/pages/comparison/tables'
    N = [r[0] for r in table(f'{J}/comparison/jobs/samples.tsv')]; final = lambda n, a: f'asm.cmp.{n}|*/{a}/x.final.gtf'
    for n in N:
        step(f'asm.cmp.{n}', 'bash 1_rustle.sbatch', c, [f'{C}/runs/{n}/pri/x.{e}' for e in ('gtf', 'final.gtf', 'guided.gtf', 'polish_reasons.tsv')] + [f'{C}/runs/{n}/def/x.{e}' for e in ('gtf', 'final.gtf', 'families.gtf')], clean=[f'{C}/runs/{n}'], env=env, prog='asm', uses=['env.sh', 'samples.tsv'], job=n)
        step(f'score.cmp.{n}', 'bash 3a_score.sbatch && bash 3b_fair.sbatch', c, [f'{C}/score/{n}/*.txt', f'{C}/score/{n}/cat/*.txt', f'{C}/score/{n}/g?/cmp.stats', f'{C}/score/{n}/cat/g?/cmp.stats', f'{C}/score/{n}/sqanti/*/x_classification.txt', f'{C}/score/{n}/sqanti/cat/*/x_classification.txt'], deps=[f'asm.cmp.{n}'], env=env, prog='score', uses=['env.sh', 'samples.tsv', 'tools.tsv'], job=n)
    step('score.mm', f'bash {RUN}/mm.sbatch', c, [f'{C}/mm/*/{f}' for f in ('copies.tsv', 'copies.sets.tsv', 'chains.tsv', 'whole.txt', 'sets.json')], deps=[final(n, a) for n in ('A119b', 'OR6737') for a in ('pri', 'def')], env=env, prog='score', uses=['env.sh', '3c_mm_score.sh', '3d_mm_sets.sbatch', 'tools.tsv'])
    step('table.cmp', 'bash 4_reduce.sbatch', c, [f'{tab}/score/**', f'{tab}/mm/**', f'{tab}/classes/**'], deps=[f'score.cmp.{n}' for n in N] + ['score.mm'], env=env, uses=['env.sh', 'lib/*.py'])
    # --- Quantification
    q, Q = c + '/quant', 'comparison/quant'; T = [r[0] for r in table(f'{J}/comparison/jobs/quant/samples.tsv')]; sims = [t for t in T if not t.startswith('wtc')]
    for t in T:
        step(f'asm.q.{t}', f'bash 2_tool.sbatch {t} rustle', q, [f'{Q}/run/{t}/r{a}/x.final.gtf' for a in ('P' if t.startswith('wtc') else 'PM')], clean=[f'{Q}/run/{t}/rP', f'{Q}/run/{t}/rM'], env=env, prog='asm', uses=['../env.sh', 'samples.tsv'])
    step('score.q', 'bash 3_score.sbatch && bash 4_count.sbatch && bash 5_wtc.sbatch', q, [f'{Q}/out/*.nomt*', f'{Q}/out/wtc.json', f'{tab}/quant/wtc.json', f'{tab}/quant/*.nomt.json'], deps=[f'asm.q.{t}' for t in T], clean=[f'{Q}/out/*'], env=env, prog='asm', uses=['../env.sh', 'samples.tsv', 'score.py', 'wtc.py'])
    # --- the simulated and mouse libraries
    s, S, env2 = f'{P}/pseudocode/simulations/jobs', 'simulations', f'. {RUN}/simulations/env'; st = 'code/pages/pseudocode/simulations/tables'; M = ['dme', 'mmu', 'dre', 'es', 'heart', 'sce']
    for n in M:
        small = n == 'sce'
        step(f'asm.sim.{n}', 'bash 01_rustle_set.sbatch', s, [f'{S}/runs/{n}/now/x.final.gtf'] + ([] if small else [f'{S}/runs/{n}/now/x.guided.gtf', f'{S}/gffc/{n}/cmp.stats', f'{S}/guided/{n}/*.txt', f'{S}/sqanti/{n}/rustle/x_classification.txt']), clean=[f'{S}/runs/{n}', f'{S}/gffc/{n}', f'{S}/guided/{n}', f'{S}/sqanti/{n}/rustle', f'{S}/sqanti/{n}/done'], env=env2, prog='asm', uses=['config.sh', 'paths.sh'], job=n)
        step(f'asm.simmm.{n}', 'bash 03_multimap.sbatch', s, [f'{S}/multimap/{n}/def/x.final.gtf', f'{st}/fair/{n}.txt'] + ([] if small else [f'{st}/guided/{n}.classes.txt', f'{st}/gffcompare/{n}.mm.stats']), deps=[f'asm.sim.{n}'], clean=[f'{S}/multimap/{n}/def'], env=env2, prog='asm', uses=['config.sh', 'paths.sh'], job=n)
    step('table.sim', 'bash 02_tables.sbatch', s, [f'{st}/{f}' for f in ('scores.end2.tsv', 'sirv.end2.txt', 'class_codes.tsv', 'sqanti_categories.tsv', 'ercc.*.txt', 'guided/*.guided.txt', 'guided/*.union.txt')] + [f'{st}/gffcompare/{n}.stats' for n in M if n != 'sce'], deps=[f'asm.sim.{n}' for n in M], env=env2, prog='score', uses=['config.sh', 'paths.sh'])
    step('table.q', f'SIMRUN={RUN}/simulations bash {RUN}/extra.sbatch && bash {P}/refresh/merge.sh quant', q, [f'{tab}/quant/{f}.json' for f in ('agree', 'whole', 'whole_own', 'threshold')] + ['code/pages/performance/tables/sqanti.tsv'], deps=['score.q', 'table.sim'] + [f'asm.simmm.{n}' for n in M] + [final(n, 'pri') for n in N] + [f'score.cmp.{n}|*rustle_primary_final*' for n in N], env=env, prog='score', uses=['../env.sh', '../samples.tsv', '../tools.tsv', 'samples.tsv', 'agree.py', 'whole.py', 'whole_own.py', 'threshold.py', 'score.py', P + '/refresh/merge.sh'])
    # --- LRGASP
    l, L, env3 = f'{P}/pseudocode/lrgasp/jobs', 'lrgasp', f'. {RUN}/lrgasp/env'; lt = 'code/pages/pseudocode/lrgasp/tables'
    ug = lambda d, sq: [f'{L}/{d}/u/x.final.gtf', f'{L}/{d}/g/x.guided.gtf', f'{L}/{d}/{sq}/x_classification.txt']
    for n in ('wtc', 'es', 'hsim', 'msim'): step(f'asm.lrg.c1_{n}', f'bash 02_c1.sbatch {n}', l, ug('c1/' + n, 'sq_*'), clean=[f'{L}/c1/{n}/u', f'{L}/c1/{n}/g', f'{L}/c1/{n}/sq_*'], env=env3, prog='asm', uses=['config.sh'])
    reps = ['wtc1', 'wtc2', 'wtc3', 'mix1', 'mix2', 'mix3', 'h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3']
    for n in ['hsim', 'msim'] + reps: step(f'asm.lrg.{n}', f'bash 03_quant.sbatch {n}', l, ug('run/' + n, 'sq_?'), clean=[f'{L}/run/{n}/{x}' for x in ('u', 'g', 'sq_u', 'sq_g')], env=env3, prog='asm', uses=['config.sh'])
    step('asm.lrg.pooled', 'bash 04_pooled.sbatch', l, ug('run/pooled', 'sq_?') + [f'{L}/run/pooled/?.counts.tsv'], clean=[f'{L}/run/pooled/{x}' for x in ('u', 'g', 'sq_u', 'sq_g', '?.counts.tsv')], env=env3, prog='asm', uses=['config.sh'])
    step('score.lrg.busco', 'bash 06_busco.sbatch u', l, f'{L}/busco/u.txt', deps=['asm.lrg.c1_es|*/u/x.final.gtf'], env=env3, prog='score', uses=['config.sh'])
    step('table.lrg', 'bash 05_tables.sbatch', l, [f'{lt}/{f}.json' for f in ('results_c1', 'manual504', 'quant.B', 'quant.pooled', 'quant.spikes', 'quant.spike_error', 'busco')], deps=['score.lrg.busco'] + [f'asm.lrg.{n}' for n in ['c1_wtc', 'c1_es', 'c1_hsim', 'c1_msim', 'hsim', 'msim', 'pooled'] + reps], env=env3, uses=['config.sh', '*.py'])
    # --- SD genes
    o, env4 = f'{P}/soto/jobs', f'export SOTO_CONFIG={RUN}/soto/config.sh'; so = 'code/pages/soto/tables'
    for n in ('a1', 'hg', 'a1pri'): step(f'asm.soto.{n}', f'bash 1_assemble.sbatch {n}', o, [f'soto/{n}/x.{e}' for e in ('gtf', 'final.gtf', 'polish_reasons.tsv')], clean=[f'soto/{n}'], env=env4, prog='asm')
    for n in ('a1', 'hg'): step(f'asm.sotooff.{n}', f'bash 3_older_assemble.sbatch {n}', o, f'rest/soto_off/{n}/x.final.gtf', clean=[f'rest/soto_off/{n}'], prog='asm')
    step('table.soto', 'bash 2_tables.sbatch', o, [f'{so}/{f}' for f in ('copies.*.tsv', 'sex.*.tsv', 'ledger.tsv', 'reads.tsv', 'gffcompare.*.stats', 'cells.tsv', '*.s1c', '*.f80')], deps=[f'asm.soto.{n}' for n in ('a1', 'hg', 'a1pri')], env=env4, prog='score', uses=['reduce.sh'])
    step('table.soto.sd', f'bash 3_older_score.sbatch && bash {P}/refresh/merge.sh sd', o, [f'rest/sd/{f}' for f in ('cells.tsv', 'account.txt', 'spectrum.tsv', 'yag.tsv')] + [f'{so}/older/*', f'{so}/family_meaning.json'], deps=['table.soto', 'fam.a1'] + [f'asm.sotooff.{n}' for n in ('a1', 'hg')], prog='score', uses=['older_tables.py', P + '/refresh/merge.sh'])
    # --- rules: every rule off in turn (38 assemblies a library, in four parts beside each other)
    r, env5 = f'{P}/pseudocode/rules/jobs', f'. {RUN}/rules_run/env'; rt = 'code/pages/pseudocode/rules/tables'; RS = [x[0] for x in table(f'{J}/pseudocode/rules/jobs/sets.tsv')]
    for n in RS:
        step(f'asm.rules.{n}.base', f'SLICE=0/0 bash arms.sbatch && ln -sfn base {RUN}/rules_run/rules/{n}/fam0', r, [f'rules_run/rules/{n}/base/x.final.gtf', f'rules_run/rules/{n}/base/x.gtf'], env=env5, prog='asm', job=n)
        for k in range(4): step(f'asm.rules.{n}.{k}', f'SLICE={k}/4 bash arms.sbatch', r, f'rules_run/rules/{n}/*.ok', deps=[f'asm.rules.{n}.base'], env=env5, prog='asm', job=n)
    step('table.rules', f'bash score.sh && python3 right.py {RUN}/rules_run/rules {W}/genomes/MMU/MMU.ref.gtf {W}/reads/MMU/MMU_ES_slim.bam {W}/reads/MMU/MMU_heart_slim.bam > ../tables/right.json.tmp && mv ../tables/right.json.tmp ../tables/right.json && bash {P}/refresh/merge.sh bridges', r, [f'{rt}/{f}' for f in ('patterns.*.tsv', 'score.*.txt', 'single.tsv', 'right.json', 'bridges.tsv')], deps=[f'asm.rules.{n}.{k}' for n in RS for k in range(4)], env=env5, prog='asm', uses=['score_single.py'])
    # --- steps: the whole pipeline on one sample
    env6 = f'. {W}/page_refresh_2026-12-23b/env.sh; . {RUN}/rules_run/env'; j = f'{P}/pseudocode/steps/jobs'; A = 'rules_run/steps'
    step('asm.steps.all', 'bash steps.sbatch', j, [f'{A}/all/g.final.gtf', f'{A}/all/g.copies.copies.tsv', f'{A}/all/g.copies.families.tsv', f'{A}/dna.txt', f'{A}/union.wide.txt'], clean=[f'{A}/all'], env=env6, prog='asm', cores=104, big=True)
    for n in ('A119b', 'OR6737'): step(f'asm.steps.{n}', 'bash fair.sbatch', j, f'{A}/fair_{n}/score.txt', clean=[f'{A}/fair_{n}'], env=env6, prog='asm', job=n)
    step('table.steps', f'. {RUN}/comparison/env; bash refresh/merge.sh steps && python3 pseudocode/steps/jobs/counts.py {RUN}/rules_run/steps {RUN}/bin/rustle $(cat {CODE}/COMMIT) pseudocode/steps/counts.tsv > pseudocode/steps/counts.tsv.tmp && mv pseudocode/steps/counts.tsv.tmp pseudocode/steps/counts.tsv', P, ['code/pages/pseudocode/steps/counts.tsv'] + [f'code/pages/pseudocode/steps/tables/{f}' for f in ('driver.log.txt', 'dna.txt', 'union.wide.txt', 'fair.*.txt', 'g.copies.*.tsv')], deps=['asm.steps.all', 'asm.steps.A119b', 'asm.steps.OR6737'], uses=['refresh/merge.sh'])
    # --- one library against two
    v = f'{P}/performance/jobs/second_library'; two = [x[0] for x in table(f'{RUN}/second/pairs')] if os.path.exists(f'{RUN}/second/pairs') else []
    for a, b in table(f'{RUN}/second/pairs') if two else []: step(f'asm.two.{a}', f'RUNS={a}:{b} bash view.sbatch', v, [f'second/view/{a}.{m}/x.final.gtf' for m in ('one', 'two')], clean=[f'second/view/{a}.{m}' for m in ('one', 'two')], prog='asm')
    step('table.two', f'export PATH={ENVS}/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1 PYTHONPATH={W}/r2635_partner; cd {RUN}/second && python3 {v}/view.py > {P}/comparison/tables/second_library.tsv.tmp && mv {P}/comparison/tables/second_library.tsv.tmp {P}/comparison/tables/second_library.tsv', v, f'{tab}/second_library.tsv', deps=[f'asm.two.{a}' for a in two], uses=['view.py'])
    # --- families on the default assemblies; phasing; family finding
    f = f'{P}/family/jobs'; chm, sd, gg = f'{os.path.expanduser("~")}/data/chm13/chm13v2.0.fa', f'{W}/home_moved/data/chm13/chm13v2.0.fa.sedef.bed', f'{W}/genomes'; ggs = f'{W}/sedef_dl/gorilla/final.bed'
    FAM = dict(a1=('A119b', chm, sd), hg=('HG002_kinnex.t2t', chm, sd), kb=('GGO_KB3781_fib_mm', f'{gg}/GGO/GGO.fa', ggs), ppy=('PPY_AG05252_fib_mm', f'{gg}/PPY/PPY.fa', '-'), pab=('PAB_AG06213_fib_mm', f'{gg}/PAB/PAB.fa', '-'), ppa=('PPA_PR00251_fib_mm', f'{gg}/PPA/PPA.fa', '-'))
    for k, (n, fa, bed) in FAM.items(): step(f'fam.{k}', f'bash 9_families.sbatch {k} {n} {fa} {bed}', f, [f'rest/fam/{k}/base/x.fam.copies.tsv', f'rest/fam/{k}/base/x.fam.loci.tsv', f'rest/fam/{k}/base/x.final.gtf'], deps=[f'asm.cmp.{n}|*/def/*'], clean=[f'rest/fam/{k}'], prog='asm')
    h = f'{P}/comparison/jobs/phased'
    step('asm.hg03050', 'bash 1_hg03050.sbatch', h, ['rest/hg03050/x.final.gtf', 'rest/hg03050/x.fam.loci.tsv'], clean=['rest/hg03050/x*'], prog='asm')
    for k in ('dev', 'hg', 'kb', 'ppy', 'pab', 'ppa'): step(f'phase.{k}', f'bash 2_phase.sbatch {k}', h, [f'rest/phase/{k}/*/dump.tsv', f'rest/phase/{k}/base/x.hap.vcf', f'rest/phase/{k}/*/sites.txt'], deps=['asm.hg03050' if k == 'dev' else f'fam.{k}'], clean=[f'rest/phase/{k}'], prog='asm')
    step('phase.tools', 'bash 3_tools.sbatch', h, ['rest/phase/dev/judge/*.sites.txt', 'rest/phase/dev/panel.tsv', 'rest/phase/dev/pj/*.sites.txt'], deps=['phase.dev'])
    step('phase.missed', 'bash 4_missed.sbatch', h, 'rest/missed/new/missed.tsv', deps=['phase.dev'])
    step('table.phase', f'bash {P}/refresh/merge.sh phasing', h, [f'{tab}/phased/{x}.json' for x in ('results', 'one_copy', 'recall')], deps=['phase.tools', 'phase.missed'] + [f'phase.{k}' for k in ('hg', 'kb', 'ppy', 'pab', 'ppa')], uses=['collect.py', 'tables.py', P + '/refresh/merge.sh'])
    fz, both = f'{W}/r2501_phased_fresh_hg03050', f'{RUN}/rest/both'
    step('table.copies', f'bash 5_both.sbatch {RUN}/rest/phase/dev/base {both} && $HOME/.pixi/envs/flair/bin/python3 -B copies.py {RUN}/rest/phase/dev/base {fz}/frozen/repo/bench/copies_families {W}/home_moved/data/chm13/chm13v2.0.fa {fz}/pri.bam {W}/r2378_shadow_rule/chm13v2.0_CAT_Liftoff.slim.gff3.gz {both} && cp {both}/copies.json ../../tables/phased/', h, f'{tab}/phased/copies.json', deps=['phase.dev|*/base/*'], clean=['rest/both'], uses=['both.py'])
    # --- differential usage
    u, U = f'{RUN}/usage/jobs', 'usage'
    for n in ('cells', 'testis', 'ont', 'lb'):
        step(f'asm.usage.{n}', f'bash 2_tool.sbatch {n} rustle', u, [f'{U}/sets/{n}/rustle.counts.tsv', f'{U}/sets/{n}/rustle.gtf'], clean=[f'{U}/sets/{n}/r', f'{U}/sets/{n}/rustle.*'], prog='asm', uses=['env.sh'])
        step(f'score.usage.{n}', f'bash 5_test.sbatch {n}' + (f' && . ./env.sh && python3 locus.py {n}' if n in ('cells', 'testis') else ''), u, f'{U}/tables/{"planted" if n in ("cells", "testis") else "sequins"}.{n}.json', deps=[f'asm.usage.{n}'], uses=['env.sh', 'tests.sh', 'score.py', 'locus.py', 'st.py'])
    step('score.usage.real', 'bash 4_real.sbatch', u, [f'{U}/tables/{x}.json' for x in ('events', 'examples', 'null')] + [f'{U}/real/x.counts*.tsv'], deps=['asm.lrg.pooled|*/u/x.final.gtf'], prog='asm', uses=['env.sh', 'tests.sh', 'score.py', 'example.py', 'st.py'])
    step('score.usage.junc', f'bash 6_real.sbatch && . ./env.sh && cd {RUN}/usage2 && python3 {u}/6_junc.py', u, 'usage2/junc.json', deps=['score.usage.real'], clean=['usage2/real/*'], prog='asm', uses=['env.sh', '6_junc.py'])
    for sp in ('gorilla', 'mouse'):
        for d in ('d0', 'd10', 'd30'): step(f'asm.e2e.{sp}_{d}', f'bash 6_e2e.sbatch {sp} {d}', u, f'usage2/sets/{sp}/{d}/usage/*.tsv', clean=[f'usage2/sets/{sp}/{d}'], prog='asm', uses=['env.sh'])
    step('table.usage', f'. ./env.sh; python3 change.py && bash 7_splice.sh {RUN}/usage/splice && python3 splice.py {RUN}/usage/splice {RUN}/usage/sets {RUN}/usage2/real/h1de && python3 sets.py {RUN}/usage/real {RUN}/usage2/real/h1de && (cd {RUN}/usage2 && python3 {u}/6_sims.py) && bash {P}/refresh/merge.sh usage', u, [f'code/pages/usage/tables/{x}.json' for x in ('change', 'events', 'examples', 'junctions', 'null', 'planted.*', 'sequins.*', 'sets', 'species', 'splice')], deps=[f'score.usage.{n}' for n in ('cells', 'testis', 'ont', 'lb', 'real', 'junc')] + [f'asm.e2e.{sp}_{d}' for sp in ('gorilla', 'mouse') for d in ('d0', 'd10', 'd30')], prog='asm', uses=['env.sh', 'splice.py', '6_sims.py', P + '/refresh/merge.sh'])
    # --- Y gene families
    y = f'{RUN}/yag'
    Y = 'HSA_A119c HSA_A014a GGO_2006-91 PTR_9423-1 PTR_8720-2 PPA_5013 PAB_1991-51 PPY_3405'.split() + [x + '_untargeted' for x in ('GGO', 'PTR', 'PPA', 'PAB', 'PPY')]
    for n in Y: step(f'asm.yag.{n}', 'bash asm.sbatch', y, f'yag/run/{n}/full/rustle.gtf', clean=[f'yag/run/{n}/full/rustle.gtf'], prog='asm', uses=['lib.py'], job=n)
    step('table.yag', f'export PATH={ENVS}/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1; python3 asm.py && python3 page.py && cp tab/yag.json {P}/yag/tables/', y, 'code/pages/yag/tables/yag.json', deps=[f'asm.yag.{n}' for n in Y], uses=['lib.py', 'q.py', 'full.py'])
    # --- tied reads: what they add, with and without the rules; per-transcript log; Overview
    t, env7 = f'{P}/performance/jobs/ties', f'. {RUN}/rules_run/env; export TIES_RUN={RUN}/ties SETS_TSV={RUN}/ilog/sets.tsv OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; cd {RUN}/ties'
    own = {n: [final(n, 'pri'), final(n, 'def')] for n in N} | {f'sim_{n}': [f'asm.q.{n}'] for n in sims} | {n: [f'asm.rules.{n}.base|*/x.final.gtf', 'asm.rules.' + n + '.*'] for n in RS if n != 'OR6737'}
    own = {k: [d for x in v for d in ([f'asm.rules.{k}.{i}' for i in range(4)] if x.endswith('.*') else [x])] for k, v in own.items()}
    step('table.sets', f'cd {RUN}/ties && bash {t}/sets.sh && ln -sfn {t}/*.py . && cut -d"|" -f1 sets.txt | wc -l', t, 'ties/sets.txt', uses=['sets.sh'])
    ov = f'{P}/overview/jobs'
    for n, d in own.items():
        step(f'asm.ties.{n}', f'{env7} && bash {t}/run.sbatch && python3 {t}/loci.py {n} loci/{n}.json', t, [f'ties/run/{n}/L0/x.gtf', f'ties/run/{n}/L0own/x.gtf', f'ties/run/{n}/reads.txt', f'ties/loci/{n}.json'], deps=['table.sets'] + d, clean=[f'ties/run/{n}'], prog='asm', uses=['run.sbatch', 'loci.py'], job=n)
        step(f'score.ties.{n}', f'{env7} && python3 {t}/score.py {n} run/{n}.json && python3 {t}/reach.py {n} reach/{n}.json 72', t, [f'ties/run/{n}.json', f'ties/reach/{n}.json'], deps=[f'asm.ties.{n}'], uses=['score.py', 'reach.py'])
        step(f'score.ov.{n}', f'{env7} && mkdir -p {RUN}/overview/out {RUN}/overview/support && python3 {ov}/tied.py {n} {RUN}/overview/out/{n}.json 12 && python3 {ov}/support.py {n} {RUN}/overview/support/{n}.json', ov, [f'overview/out/{n}.json', f'overview/support/{n}.json'], deps=[f'asm.ties.{n}', 'table.logsets'] + d, uses=['tied.py', 'support.py'], cores=36)
    step('table.ties', f'{env7} && python3 {t}/table.py {RUN}/ties', t, [f'code/pages/performance/tables/{x}.json' for x in ('ties', 'ties_loci', 'reach')], deps=[f'asm.ties.{n}|*.json' for n in own] + [f'score.ties.{n}' for n in own], uses=['table.py'])
    step('table.ov', f'{env7} && python3 {ov}/locus.py {RUN}/overview/locus.json && python3 {ov}/table.py {RUN}/overview {RUN}/comparison && python3 {ov}/support.py --table {RUN}/overview/support', ov, [f'code/pages/overview/tables/{x}.json' for x in ('overview', 'support')], deps=[f'score.ov.{n}' for n in own] + ['score.mm', final('A119b', 'pri'), final('A119b', 'def')], uses=['locus.py', 'tied.py', 'table.py', 'support.py'])
    b, env8 = f'{CODE}/bench/improvement_log', f'. {RUN}/ilog/env.sh'; LS = M + [f'sim_{n}' for n in sims] + ['wtc1', 'h1_1', 'de1'] + N
    src = lambda n: [f'asm.sim.{n}|*.gtf', f'asm.simmm.{n}|*.gtf'] if n in M else [f'asm.q.{n[4:]}'] if n.startswith('sim_') else [f'asm.cmp.{n}'] if n in N else [f'asm.lrg.{n}|*.gtf']
    step('table.logsets', f'{env8}; export PATH=$TOOLS_BIN:$PATH; bash make_sets.sh $OUT > $OUT/sets.tsv.tmp && mv $OUT/sets.tsv.tmp $OUT/sets.tsv && [ $(wc -l < $OUT/sets.tsv) = {len(LS)} ] || echo "sets MISSING"', b, 'ilog/sets.tsv', deps=[x for n in LS for x in src(n)], uses=['make_sets.sh'])
    for n in LS: step(f'log.{n}', f'{env8}; bash log.sbatch', b, f'ilog/{n}.chains.tsv.gz', deps=src(n) + ['table.logsets'], clean=[f'ilog/{n}.*'], uses=['chain_log.py', 'make_sets.sh'], job=n)
    step('table.venn', f'export PATH={ENVS}/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1; python3 venn.py {RUN}/ilog > ../tables/venn.tsv.tmp && mv ../tables/venn.tsv.tmp ../tables/venn.tsv', f'{P}/performance/jobs', 'code/pages/performance/tables/venn.tsv', deps=[f'log.{n}' for n in LS])
    # --- family finding, tested; splicing of paralogs
    z = 'rest/proof'
    step('table.proof', f'export PATH={ENVS}/default/bin:$HOME/.pixi/bin:$HOME/Rustle/.pixi/envs/bench/bin:$PATH PYTHONDONTWRITEBYTECODE=1; mkdir -p {RUN}/{z}/f2 && cp *.py f2.sh {RUN}/{z}/ && bash f1.sbatch && bash f1b.sbatch && cd {RUN}/{z} && (. {W}/r1662_edgemiss/env.sh; . {W}/r2642_dna_family_wise/truth.sh; python3 f1.py && bash f2.sh && python3 f3.py && python3 lead_members.py) && python3 collect.py {P}/family_proof/tables/proof.json', f'{P}/family_proof/jobs', 'code/pages/family_proof/tables/proof.json', deps=['fam.a1|*/base/*', 'fam.hg|*/base/*', final('A119b', 'def').replace('x.final', 'x.families'), final('HG002_kinnex.t2t', 'def').replace('x.final', 'x.families')], prog='asm', uses=['*.py', '*.sh'])
    g, X, sn = f'{P}/paralog_splicing/jobs', 'paralog', f'{W}/r1802_crosscopy_sites/snap'; ten = [n for n in N if n.split('_')[0] in ('A119b', 'HG002', 'PTR', 'PPA', 'PPY', 'PAB')]; assert len(ten) == 10, ten
    for n in ten: step(f'asm.par.{n}', f'bash run.sbatch {n} {chm if n[0] in "AH" else f"{gg}/{n[:3]}/{n[:3]}.fa"}', g, [f'{X}/run/{n}/x.fam.psi.tsv', f'{X}/run/{n}/x.psi.introns.tsv', f'{X}/run/{n}/x.fam.loci.gated.paf', f'{X}/run/{n}/x.fam.loci.gff3', f'{X}/run/{n}/x.fam.exonmap.columns.tsv', f'{X}/run/{n}/x.gtf', f'{X}/run/{n}/x.final.gtf'], deps=[f'asm.cmp.{n}|*/def/*'], clean=[f'{X}/run/{n}'], prog='asm')
    step('score.par', 'bash score.sbatch', g, [f'{X}/run/*/x.sites.tsv', f'{X}/A.txt', f'{X}/tools/T.txt', f'{X}/rep/*.calls.tsv', f'{X}/rep/*.score.txt'], deps=[f'asm.par.{n}' for n in ten], uses=['people.py', f'{P}/comparison/jobs/tools.tsv'])
    hx = f'{RUN}/{X}/run/HG002_kinnex.t2t/x'
    step('score.par.origin', f'bash origin.sbatch {hx} {W}/reads/HSA/HG002_kinnex.t2t_p01.bam {chm} {W}/r1776_hg002_room/mat.mmi {W}/r1776_hg002_room/pat.mmi {sn} {RUN}/{X}/origin {hx}.sites.tsv', g, f'{X}/origin/C.txt', deps=['asm.par.HG002_kinnex.t2t|*/x.*', 'score.par|*HG002_kinnex.t2t/x.sites.tsv'], clean=[f'{X}/origin'])
    step('table.par', f'export PATH={ENVS}/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1; python3 1_tracks.py {sn} {RUN}/{X}/run/A119b {RUN}/{X}/rep/A119b.calls.tsv {W}/reads/HSA/A119b.t2t_p01.bam {chm} {W}/r2620_projection/dl/hs1.refseq.gff.gz names.tsv ../tables/loci.json && python3 2_summary.py {sn} {RUN}/{X} {RUN}/{X}/rep {RUN}/{X}/tools {RUN}/{X}/origin/C.txt ../tables/summary.json', g, [f'code/pages/paralog_splicing/tables/{x}.json' for x in ('loci', 'summary')], deps=['score.par', 'score.par.origin', 'asm.par.A119b'], uses=['names.tsv'])
    # --- trees: two thirds of all node hours, so only on request (`start trees`)
    e, env9, G = f'{P}/trees/jobs', f'export TREES_CONFIG={RUN}/trees/config.sh', ('HSA', 'GGO', 'PTR', 'PPA', 'PPY', 'PAB'); tr = lambda *a, **k: step(*a, env=env9, prog='score', slow=True, **k)
    tr('trees.union', f'STEP=union bash 1_models.sbatch', e, 'trees/run/union.gtf', deps=[final(n, 'def') for n in ('A119b', 'OR6737', 'PTR_mm', 'PPA_mm', 'PPY_mm', 'PAB_mm')], clean=['trees/run/*_to_HSA', 'trees/run/union.gtf'])
    for x in G: tr(f'trees.lift.{x}', f'bash {RUN}/trees/lift_one.sbatch {x}', e, f'trees/run/union_to_{x}/x.lift.tsv', deps=['trees.union'], clean=[f'trees/run/union_to_{x}', f'trees/run/side_{x}'])
    tr('trees.models', 'bash 1_models.sbatch', e, 'trees/run/chosen.gtf', deps=[f'trees.lift.{x}' for x in G], uses=['tree.py'])
    tr('trees.apes', 'bash 2_apes.sbatch', e, ['trees/run/apes.contree', 'trees/run/apes.dist.tsv', 'trees/run/apes.patterns.tsv', 'trees/run/fa/*.fa'], deps=['trees.models'], clean=['trees/run/fa', 'trees/run/ape_loci', 'trees/run/to_*', 'trees/run/apes*'], uses=['tree.py'])
    H = open(f'{J}/trees/tables/haps.txt').read().split()
    for i, x in enumerate(H, 1): tr(f'trees.hap.{x}', f'SLURM_ARRAY_TASK_ID={i} bash 3_haps.sbatch', e, f'trees/run/haps/{x}.fa', deps=['trees.models'], clean=[f'trees/run/haps/{x}', f'trees/run/haps/{x}.fa'], uses=['tree.py'])
    tr('trees.split', f'bash 4_panel_split.sbatch && ls {RUN}/trees/run/panel_loci > {RUN}/trees/run/panel.list', e, 'trees/run/panel.list', deps=['trees.apes|*/fa/*'] + [f'trees.hap.{x}' for x in H], clean=['trees/run/panel_loci', 'trees/run/auto'], uses=['tree.py'])
    for k in range(14): tr(f'trees.aln.{k}', f'SLURM_ARRAY_TASK_ID={k} bash 5_panel_aln.sbatch && touch {RUN}/trees/run/aln.{k}', e, f'trees/run/aln.{k}', deps=['trees.split'] + [f'trees.hap.{x}' for x in H])
    tr('table.trees', f'. {RUN}/trees/config.sh; bash 6_panel_dist.sbatch && bash 7_tables.sh', e, [f'code/pages/trees/tables/{x}' for x in ('counts.tsv', 'score.txt', 'apes.*', 'all/*', 'auto/*', 'fig/*')], deps=['trees.apes'] + [f'trees.aln.{k}' for k in range(14)], uses=['tree.py', 'score.R', 'plot.R'])

    m = f'{P}/graph/jobs'
    step('graph.families', 'bash 1_family_graphs.sbatch', m, 'graph/a1/g.graph/aggregate.tsv', deps=['asm.steps.all'], clean=['graph/a1'], prog='asm')
    step('graph.pan', 'bash 2_junctions.sbatch', m, ['graph/pan/pan.junctions.tsv', 'graph/pan/summary.txt'], deps=['trees.models'], clean=['graph/pan'], prog='score', slow=True)
    step('table.graph', f'python3 table.py {W} {RUN}/graph {CODE}/docs/NEGATIVE_RESULTS_REGISTER.md > ../tables/graph.json.tmp && mv ../tables/graph.json.tmp ../tables/graph.json', m, 'code/pages/graph/tables/graph.json', deps=['graph.families', 'graph.pan'], uses=['table.py'], slow=True)

# ---------- keys ----------
HASH = {}
def sha(path):
    """content of a file, remembered by size and time"""
    s = os.stat(path); k = (path, s.st_size, s.st_mtime_ns)
    if k not in HASH:
        h = hashlib.sha256()
        with open(path, 'rb') as f:
            while b := f.read(1 << 22): h.update(b)
        HASH[k] = h.hexdigest()[:20]
    return HASH[k]
def source(path):
    """a script without its comment lines: a changed comment is no change"""
    s = os.stat(path); m = ('source', path, s.st_size, s.st_mtime_ns)
    if m not in HASH: HASH[m] = hashlib.sha256(b'\n'.join(l for l in open(path, 'rb').read().split(b'\n') if not re.match(rb'\s*(#(?!!|SBATCH)|//)', l) and l.strip())).hexdigest()[:20]
    return HASH[m]
def program(kind):
    if kind == 'asm': L = [source(CODE + '/tools/rustle_pipeline.sh')] + [sha(RUN + '/bin/rustle')] + [source(p) for p in sorted(glob.glob(CODE + '/tools/data/*'))]
    else: L = [source(p) for g in TOUCHES[kind] for p in sorted(glob.glob(f'{CODE}/{g}'))]
    return hashlib.sha256(''.join(L).encode()).hexdigest()[:16]
PROG = {}
def files(globs): return sorted({f for g in globs for f in glob.glob(f'{RUN}/{g}', recursive=True) if os.path.isfile(f)})
def rec(name):
    try: return json.load(open(f'{STATE}/{name}.json'))
    except (FileNotFoundError, json.JSONDecodeError): return None
def signature(outs): return {f[len(RUN) + 1:]: [sha(f), os.stat(f).st_size, os.stat(f).st_mtime_ns] for f in outs}
def intact(r):
    """the recorded outputs are there and unchanged (content is read again only when size or time moved)"""
    for f, (h, size, t) in r['out'].items():
        try: s = os.stat(f'{RUN}/{f}')
        except FileNotFoundError: return False
        if (s.st_size, s.st_mtime_ns) != (size, t) and sha(f'{RUN}/{f}') != h: return False
    return True
def key(name, recipe=False):
    """None while an earlier step is not fresh; recipe = program and scripts alone, the same for steps that share them"""
    s = STEPS[name]; L = [s['cmd'], s['env'], s['prog'] and PROG.setdefault(s['prog'], program(s['prog']))]
    named = [w for w in re.split(r'[\s;&|()<>"]+', s['cmd']) if re.search(r'\.(py|sh|sbatch|R)$', w)]
    for g in named + s['uses']:
        p = [x for x in sorted(glob.glob(g if g[0] == '/' else f"{s['cwd']}/{g}"))]; L += [os.path.basename(x) + source(x) for x in p if os.path.isfile(x)]
    if recipe: return hashlib.sha256('\n'.join(map(str, L[1:])).encode()).hexdigest()[:20]
    for d in s['deps']:
        n, _, g = d.partition('|')
        if FRESH.get(n) is None: return None
        L += [f'{f} {v[0]}' for f, v in sorted(FRESH[n]['out'].items()) if not g or fnmatch.fnmatch(f, g)]
    return hashlib.sha256('\n'.join(map(str, L)).encode()).hexdigest()[:20]
FRESH = {}    # step -> its record, once the record's key is today's key
def refresh_state():
    """-> ready steps, {step: why not}; one pass in the order of definition would miss later ones, so dependencies first"""
    FRESH.clear(); ready, wait = [], {}
    for n in ORDER:
        k = key(n); r = rec(n)
        if k is None: wait[n] = 'waits'; continue
        if r and r['key'] == k and r['ok'] and intact(r): FRESH[n] = r
        elif r and r['key'] == k and not r['ok']: wait[n] = 'FAILED'
        else: ready.append((n, k))
    return ready, wait
def order():
    out, seen = [], set()
    def go(n):
        if n in seen: return
        seen.add(n); [go(d.partition('|')[0]) for d in STEPS[n]['deps']]; out.append(n)
    for n in STEPS: go(n)
    return out
def wanted(groups):
    if not groups: return {n for n in STEPS if not STEPS[n]['slow']}
    W_ = set()
    def go(n):
        if n not in W_: W_.add(n); [go(d.partition('|')[0]) for d in STEPS[n]['deps']]
    for g in groups:
        hit = [n for n in STEPS if n == g or n.startswith(g + '.') or (n.startswith('table.') and n[6:] == g)]; assert hit, f'no step or group {g}'
        for n in hit: go(n)
    return W_
def weight():
    """longest remaining path in seconds"""
    sec = {n: (rec(n) or {}).get('sec') or 300 for n in STEPS}; down = collections.defaultdict(list); w = {}
    for n in STEPS:
        for d in STEPS[n]['deps']: down[d.partition('|')[0]].append(n)
    for n in reversed(ORDER): w[n] = sec[n] + max((w[x] for x in down[n]), default=0)
    return w

# ---------- a worker ----------
def lock(n):
    p = f'{STATE}/{n}.lock'
    try: os.mkdir(p)
    except FileExistsError:
        try: dead = time.time() - os.stat(p).st_mtime > 300     # its worker touches it every 60 s
        except FileNotFoundError: return False
        if not dead: return False
        try: os.rename(p, f'{p}.{os.getpid()}.dead'); os.rmdir(f'{p}.{os.getpid()}.dead'); os.mkdir(p)
        except OSError: return False
    return True
def unlock(n):
    try: os.rmdir(f'{STATE}/{n}.lock')
    except FileNotFoundError: pass
def killed(): return int(re.search(r'^oom_kill (\d+)', open('/proc/vmstat').read(), re.M)[1])   # processes this node killed for memory so far
def execute(n, k, tmp):
    s = STEPS[n]; t0 = time.time(); oom = killed(); d = f'{tmp}/{n}'; os.makedirs(d, exist_ok=True)
    for g in s['clean']:
        for f in glob.glob(f'{RUN}/{g}'):
            assert os.path.normpath(f).startswith(RUN + '/') and not g.startswith(('code', 'bin')), f
            os.remove(f) if os.path.islink(f) or os.path.isfile(f) else shutil.rmtree(f)
    env = {**os.environ, 'TMPDIR': d, 'PYTHONHASHSEED': '0', 'SLURM_SUBMIT_DIR': s['cwd'], 'SLURM_JOB_NAME': s['job'] or n, 'SLURM_CPUS_PER_TASK': str(min(s['cores'], os.cpu_count())), 'RUN_KEY': key(n, True)}
    with open(f'{LOG}/{n}.log', 'w') as o:
        r = subprocess.run(['bash', '-c', (s['env'] + '\n' if s['env'] else '') + f"cd {s['cwd']} || exit 1\n{s['cmd']}"], stdout=o, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=env)
    shutil.rmtree(d, ignore_errors=True); said = BAD.search(open(f'{LOG}/{n}.log', errors='replace').read()); none = [g for g in s['out'] if not files([g])]
    why = f'exit {r.returncode}' if r.returncode else 'a process was killed for memory on this node' if killed() > oom else f'log: {said[0].strip()}' if said else f'no output {none[0]}' if none else ''
    old = rec(n) or {}; new = dict(key=k, ok=not why, why=why, sec=round(time.time() - t0), at=time.strftime('%Y-%m-%d %H:%M'), host=os.uname().nodename, out={} if why else signature(files(s['out'])))
    new['same'] = bool(old.get('out')) and {f: v[0] for f, v in old['out'].items()} == {f: v[0] for f, v in new['out'].items()}
    json.dump(new, open(f'{STATE}/{n}.json.tmp', 'w')); os.replace(f'{STATE}/{n}.json.tmp', f'{STATE}/{n}.json')
    print(time.strftime('%H:%M:%S'), n, 'ok' if not why else 'FAILED ' + why, f"{new['sec']} s", '(same output)' if new['same'] else '', flush=True)
def work(groups):
    global ORDER
    define(P); ORDER = order(); want = wanted(groups); pri = weight(); large = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') > 9e11; tmp = os.environ.get('TMPDIR', '/tmp') + f'/refresh.{os.getpid()}'; cap = max(1.0, os.cpu_count() // 72 if os.cpu_count() < 104 else 2)
    running = {}; idle = 0; me = sha(__file__)
    def beat():
        while True:
            for n in list(running):
                try: os.utime(f'{STATE}/{n}.lock')
                except FileNotFoundError: pass
            time.sleep(60)
    threading.Thread(target=beat, daemon=True).start(); end = time.time() + float(os.environ.get('REFRESH_HOURS', '23')) * 3600
    while True:
        for n in [n for n, t in running.items() if not t.is_alive()]: del running[n]; unlock(n)
        used = sum(min(1, STEPS[n]['cores'] / 72) for n in running)
        if sha(__file__) != me:      # a new version of this file: finish what runs, then go on with it
            if not running: os.execv(sys.executable, [sys.executable, '-u', *sys.argv])
            time.sleep(10); continue
        if used + .4 < cap and time.time() < end:
            PROG.clear(); ready, wait = refresh_state(); took = False
            for n, k in sorted((x for x in ready if x[0] in want and (large or not STEPS[x[0]]['big'])), key=lambda x: -pri[x[0]]):
                if n in running or used + min(1, STEPS[n]['cores'] / 72) > cap + .01 or not lock(n): continue
                r = rec(n)
                if r and r['key'] == k and r['ok'] and intact(r): unlock(n); continue      # another worker has just finished it
                running[n] = threading.Thread(target=execute, args=(n, k, tmp)); running[n].start(); used += min(1, STEPS[n]['cores'] / 72); took = True
                if used + .4 >= cap: break
            if not took and not running:
                left = [n for n in want if (n not in FRESH and n not in wait or wait.get(n) == 'waits') and (large or not STEPS[n]['big'])]
                idle += 1
                busy = any(os.path.exists(f'{STATE}/{n}.lock') for n in left)   # wait for a step another worker is making, at most half an hour
                if not left or idle > (180 if busy else 6): print('nothing left to take;', len([n for n in want if n in FRESH]), 'of', len(want), 'done'); return
            elif took: idle = 0
        elif time.time() >= end and not running: return
        time.sleep(10)

# ---------- commands ----------
def snapshot(dst=CODE, binary=RUN + '/bin/rustle'):
    """the working tree (tracked files and new files of pages/) and its program"""
    L = subprocess.run(['git', '-C', REPO, 'ls-files', '-co', '--exclude-standard', '--deduplicate'], capture_output=True, text=True, check=True).stdout.split('\n')
    L = [f for f in L if f and os.path.isfile(f'{REPO}/{f}')]; os.makedirs(dst, exist_ok=True)
    subprocess.run(['rsync', '-rlpc', '--files-from=-', REPO + '/', dst + '/'], input='\n'.join(L), text=True, check=True)
    if dst != CODE and not subprocess.run(['diff', '-rq', f'{dst}/src', f'{CODE}/src'], capture_output=True).stdout: shutil.copy2(RUN + '/bin/rustle', binary); return 'the one of the last refresh, with this driver'
    t = os.environ.get('CARGO_TARGET_DIR') or os.path.expanduser('~/rustle_target'); r = subprocess.run(['pixi', 'run', 'bash', '-c', f'CARGO_TARGET_DIR={t} cargo build --release --bins -j 24'], cwd=REPO, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    if not os.path.exists(binary) or sha(binary) != sha(t + '/release/rustle'): shutil.copy2(t + '/release/rustle', binary + '.new'); os.replace(binary + '.new', binary)   # a running step keeps the old file
    c = subprocess.run(['git', '-C', REPO, 'rev-parse', '--short=8', 'HEAD'], capture_output=True, text=True, check=True).stdout.strip(); d = subprocess.run(['git', '-C', REPO, 'status', '--porcelain', 'src', 'tools'], capture_output=True, text=True).stdout.strip()
    open(dst + '/COMMIT', 'w').write(c + '\n'); return c + (' + uncommitted changes of src/ or tools/' if d else '')
def jobs_folders():
    """job scripts that must lie in the run folder"""
    for a, b in (('usage/jobs', 'usage/jobs'), ('yag/jobs', 'yag'), ('refresh/site', '.')): subprocess.run(['rsync', '-rlpc', '--exclude=__pycache__', f'{P}/{a}/', f'{RUN}/{b}/'], check=True)
def start(groups):
    global ORDER
    busy = glob.glob(STATE + '/*.lock'); new = os.environ.get('KEEP_CODE') != '1'
    if new and [p for p in busy if time.time() - os.stat(p).st_mtime < 300]: sys.exit('steps are running: a new snapshot would mix two programs. Wait, cancel the workers, or KEEP_CODE=1 to add workers')
    os.makedirs(STATE, exist_ok=True); os.makedirs(LOG, exist_ok=True)
    if new: print('program:', snapshot())
    jobs_folders(); define(P); ORDER = order(); want = wanted(groups); ready, wait = refresh_state(); todo = [n for n in want if n not in FRESH]
    print(f'{len(want)} steps, {len(want) - len(todo)} up to date, {len(todo)} to look at (those whose input turns out the same are skipped)')
    if not todo: return
    n = int(os.environ.get('WORKERS', min(24, 1 + len(todo) // 6))); part = os.environ.get('PARTITION', 'singlenode').split(',')
    big = [n for n in todo if STEPS[n]['big']]   # steps that need 1 TB of memory: one worker on such a node
    for i in range(n + bool(big and not any(q.startswith('spr') for q in part))):
        q = part[i % len(part)] if i < n else 'spr2tb'; c = 104 if q.startswith('spr') else 72
        print(q, subprocess.run(['sbatch', '--parsable', '-p', q, '-N1', '-n1', '-c', str(c), '-t', '24:00:00', '-J', 'refresh', '-o', f'{LOG}/worker.%j.out', '--wrap', f'exec {ENVS}/default/bin/python3 -u {P}/refresh.py work {" ".join(groups)}'], capture_output=True, text=True, check=True).stdout.strip())
def status(groups):
    global ORDER
    define(P); ORDER = order(); want = wanted(groups); ready, wait = refresh_state(); locks = {os.path.basename(p)[:-5] for p in glob.glob(STATE + '/*.lock')}; g = collections.defaultdict(collections.Counter)
    for n in want: g['.'.join(n.split('.')[:2])]['done' if n in FRESH else 'running' if n in locks else 'FAILED' if wait.get(n) == 'FAILED' else 'waits' if n in wait else 'ready'] += 1
    for k in sorted(g): print(f'{k:22}', '  '.join(f'{a} {b}' for a, b in g[k].items()))
    t = collections.Counter(); [t.update(c) for c in g.values()]; print('\n' + '  '.join(f'{a} {b}' for a, b in t.items()))
    for n in want:
        if wait.get(n) == 'FAILED': print(f'FAILED {n}: {rec(n)["why"]}   {LOG}/{n}.log')
def collect(_):
    """tables the jobs wrote, where they differ from this checkout"""
    define(P); n = 0
    for f in sorted({f for s in STEPS.values() for f in files([g for g in s['out'] if g.startswith('code/pages/')])}):
        to = HERE + f[len(P):]
        if not os.path.exists(to) or open(f, 'rb').read() != open(to, 'rb').read(): os.makedirs(os.path.dirname(to), exist_ok=True); shutil.copy(f, to); n += 1; print(to[len(REPO) + 1:])
    print(n, 'tables changed')
    typed()
NUM = re.compile(r'(?<![\w.,#-])(\d{1,3}(?:,\d{3})+|\d{4,}|\d*\.\d{3,})(?![\w]|[.,]\d)')
def typed():
    """numbers typed in a tab's sources whose value was in that tab's committed tables and is in none of them now: read those sentences"""
    git = lambda *a: subprocess.run(['git', '-C', REPO, *a], capture_output=True, text=True).stdout; old, new = collections.defaultdict(set), collections.defaultdict(set); nums = lambda t: {x.replace(',', '').lstrip('0') for x in NUM.findall(t)}
    tab = lambda f: f[:f.index('/tables/')]
    hit = {tab(f) for f in git('diff', '--name-only', 'HEAD', '--', 'pages').split() if '/tables/' in f}
    for f in git('ls-files', 'pages').split():
        if '/tables/' in f and tab(f) in hit and os.path.isfile(f'{REPO}/{f}') and os.path.getsize(f'{REPO}/{f}') < 5e7: old[tab(f)] |= nums(git('show', 'HEAD:' + f)); new[tab(f)] |= nums(open(f'{REPO}/{f}', errors='replace').read())
    for t in sorted(hit):
        for f in git('ls-files', t).split():
            if '/tables/' in f or '/jobs/' in f or not f.endswith(('.py', '.html', '.js', '.tsv')) or not os.path.isfile(f'{REPO}/{f}'): continue
            for i, l in enumerate(open(f'{REPO}/{f}', errors='replace'), 1):
                for m in NUM.finditer(l):
                    if (x := m[1].replace(',', '').lstrip('0')) in old[t] - new[t] and m[1] != '000': print(f'typed? {f}:{i}  {m[1]}  ...{re.sub("<[^>]*>", " ", l[max(0, m.start() - 70):m.end() + 50]).strip()}')
def quick(_):
    """the working tree's program against the one of the last refresh, on three small libraries; the whole assembly, here, no Slurm"""
    D = f'{RUN}/quick'; ce = f'{RUN}/bin/rustle'; sets = [r for r in table(f'{HERE}/pseudocode/rules/jobs/sets.tsv') if r[0] in os.environ.get('QUICK', 'dme es OR6737').split()]; assert os.path.exists(ce), 'no refresh yet: nothing to compare with'
    os.makedirs(D + '/new/bin', exist_ok=True); print('program:', snapshot(D + '/new/code', D + '/new/bin/rustle'), flush=True)
    envf = {k: v for k, v in (l.split('=', 1) for l in subprocess.run(['bash', '-c', f'. {RUN}/rules_run/env; env'], capture_output=True, text=True).stdout.split('\n') if '=' in l)}
    def one(r, side):
        n, _, bam, fa, truth, keep = [os.path.expandvars(re.sub(r'\$(\w+)', lambda m: envf.get(m[1], m[0]), x)) for x in r]; c, b = (CODE, RUN + '/bin') if side == 'old' else (D + '/new/code', D + '/new/bin'); k = hashlib.sha256((source(c + '/tools/rustle_pipeline.sh') + sha(b + '/rustle')).encode()).hexdigest()
        o = f'{D}/{n}.{side}'; os.makedirs(o, exist_ok=True)
        if not (os.path.exists(o + '/key') and open(o + '/key').read() == k and os.path.exists(o + '/x.final.gtf')):
            x = subprocess.run(['bash', c + '/tools/rustle_pipeline.sh', 'assemble', '--seed-pool', 'own', '--bam', bam, '--fasta', fa, '--out', o + '/x', '--threads', '24', '--bin', b], env=envf, stdout=open(o + '/log', 'w'), stderr=subprocess.STDOUT)
            assert x.returncode == 0, f'{n} {side} failed: {o}/log'
            open(o + '/key', 'w').write(k)
        return n, side, truth, keep, o + '/x.final.gtf'
    from concurrent.futures import ThreadPoolExecutor
    t = time.time()
    with ThreadPoolExecutor(3) as ex: R = {(a[0], a[1]): a for a in ex.map(lambda x: one(*x), [(r, s) for r in sets for s in ('old', 'new')])}
    for r in sets:
        o, w = R[r[0], 'old'], R[r[0], 'new']
        if sha(o[4]) == sha(w[4]): print(f'{r[0]:8} same file'); continue
        print(f'{r[0]:8}', subprocess.run([ce, 'chain-eval', 'table', o[2], f'old={o[4]}', f'new={w[4]}'], capture_output=True, text=True, env=envf).stdout)
    print(f'{time.time() - t:.0f} s')
def main(a):
    global ORDER
    c, g = (a[0], a[1:]) if a else ('', [])
    if c == 'list':
        define(HERE); ORDER = order(); [print(f'{n:28} {(rec(n) or {}).get("sec", "-"):>6} s', 'slow' if s['slow'] else '', ' <- ' + ' '.join(d.partition('|')[0] for d in s['deps'][:4]) + (' ...' if len(s['deps']) > 4 else '') if s['deps'] else '') for n, s in STEPS.items()]; return
    if c == 'retry': return [os.remove(p) for p in glob.glob(STATE + '/*.json') if not json.load(open(p))['ok']] and None
    if c == 'selftest': return selftest()
    f = dict(start=start, status=status, work=work, collect=collect, quick=quick).get(c)
    if not f: sys.exit(__doc__)
    f(g)
def selftest():
    """a change that leaves the first step's output alone must not run the second; a changed output must; a lost output is made again"""
    global RUN, CODE, P, STATE, LOG, ORDER
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        RUN, CODE, P, STATE, LOG = d, d + '/code', d + '/code/pages', d + '/state', d + '/log'; [os.makedirs(x) for x in (STATE, LOG, d + '/j', d + '/o')]
        w = lambda s: open(d + '/j/a.sh', 'w').write(s); w('echo 1 > ../o/a; date +%N > ../o/log\n'); STEPS.clear()
        step('a', 'bash a.sh', d + '/j', ['o/a', 'o/log'], clean=['o/a']); step('b', 'cat ../o/a > ../o/b; echo x >> ../o/runs', d + '/j', 'o/b', deps=['a|*o/a']); ORDER = order()
        def go():
            ran = []
            while (r := refresh_state()[0]): [execute(n, k, d + '/tmp') or ran.append(n) for n, k in r]
            return ran
        assert go() == ['a', 'b']; assert go() == []
        w('# a comment\necho 1 > ../o/a; date +%N > ../o/log\n'); assert go() == []
        w('echo 1 > ../o/a; echo 7 > ../o/log\n'); assert go() == ['a']                 # other code, same o/a: b is left alone
        w('echo 2 > ../o/a; echo 7 > ../o/log\n'); assert go() == ['a', 'b'] and open(d + '/o/b').read() == '2\n'
        os.remove(d + '/o/b'); assert go() == ['b']; assert lock('a') and not lock('a'); unlock('a')
        w('echo 2 > ../o/a; echo 7 > ../o/log; echo "x FAILED"\n'); assert go() == ['a'] and refresh_state()[1] == {'a': 'FAILED', 'b': 'waits'}
    print('ok')
if __name__ == '__main__': main(sys.argv[1:])
