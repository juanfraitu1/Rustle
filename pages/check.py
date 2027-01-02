#!/usr/bin/env python3
"""pages/check.py: which tabs of the public page were measured at other defaults than today's?

    python3 pages/check.py            list every tab; exit 1 if a tab is stale
    python3 pages/check.py --line     the line the page shows under its tab bar: the tabs not yet rerun (empty when none)
    python3 pages/check.py --stamp TAB [COMMIT]   after a recalculation: TAB is now measured at COMMIT (default HEAD), today

A default = a `${RUSTLE_NAME:-value}`, a `step_on word 0|1` or an option of the POLISH line in tools/rustle_pipeline.sh, each under its
RUSTLE_ name of before row 2701, so that older commits compare. A tab is stale when a default differs between
the driver of the commit in measured.tsv and the driver in the working tree (a switch added since counts when it
is on by default). Switches that cannot change a result
(binaries, threads, timing, debug) are left out.
shortcut: a default that lives only in the Rust code or in another script is not seen; add its file to FILES when one matters."""
import datetime, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(H); FILES = ['tools/rustle_pipeline.sh']
SKIP = re.compile(r'(_BIN|_THREADS|_TIMING|_DEBUG|_MEMORY_DIR|_TMP|_KEEP)$|^RUSTLE_(BIN|DEBUG|ASYNC_REPORT)$')
PAT = re.compile(r'\$\{(RUSTLE_[A-Z0-9_]+):?[-=]([^}$]*)\}')
STEP = re.compile(r'step_on ([a-z0-9-]+) ([01])\b'); OPT = re.compile(r'--([a-z0-9-]+) ([a-z0-9.]+)'); env = lambda w: 'RUSTLE_' + w.upper().replace('-', '_')
SAME = {'on': '1', 'drop': '1', 'off': '0'}   # the words of a switch that became a step

LABEL = {'steps': 'pipeline steps', 'rules': 'rule effects', 'lrgasp': 'LRGASP', 'comparison': 'assembler comparison', 'comparison-quant': 'quantification', 'family': 'family-wise assembly', 'paralog-splicing': 'splicing of paralogs', 'soto': 'SD genes', 'usage': 'differential usage', 'yag': 'Y gene families', 'graph': 'people and species'}

def defaults(text):
    d = {}
    for name, val in PAT.findall(text):
        if not SKIP.search(name): d.setdefault(name, set()).add(val)
    for w, val in STEP.findall(text): d.setdefault(env(w), set()).add(val)
    if d.get('RUSTLE_GRAPH') == {''}: d['RUSTLE_GRAPH'] = {'1'}   # before row 2701: on when its tools are there, as now
    for l in text.split('\n'):
        if l.startswith('POLISH='):
            for o, val in OPT.findall(l): d.setdefault(env(o), set()).add(val)
    d = {k: {'1'} if v - {''} == {'0', '1'} else v for k, v in d.items()}   # asked with both defaults: the 0 only asks whether the step is forced
    return {k: '|'.join(sorted({SAME.get(x, x) for x in v - {''} or v})) for k, v in d.items()}   # `${X:-}` only asks whether X is set, unless it stands alone

def at(commit):
    return defaults(''.join(subprocess.run(['git', '-C', ROOT, 'show', f'{commit}:{f}'], capture_output=True, text=True, check=True).stdout for f in FILES).replace('POLISH_MONO_SHADOW', 'POLISH_MONO_OVERLAP'))   # switch renamed 2026-12-24

def rows():
    return [l.rstrip('\n').split('\t') for l in open(f'{H}/measured.tsv') if l.strip() and not l.startswith('#')]

def changed(commit, now):
    old = at(commit)
    return sorted(k for k in set(old) | set(now) if old.get(k) != now.get(k) and (k in old) == (k in now)) , sorted(k for k in set(now) - set(old) if now[k] not in ('', '0', 'off', 'none', 'no'))   # a new switch counts when it is on by default

def main(a):
    if a[:1] == ['--stamp']:
        tab = a[1]; c = subprocess.run(['git', '-C', ROOT, 'rev-parse', '--short=8', a[2] if len(a) > 2 else 'HEAD'], capture_output=True, text=True, check=True).stdout.strip()
        L = open(f'{H}/measured.tsv').read().split('\n'); hit = [i for i, l in enumerate(L) if l.split('\t')[0] == tab]; assert len(hit) == 1, f'no tab {tab}'
        f = L[hit[0]].split('\t'); f[2], f[3] = datetime.date.today().isoformat(), c; L[hit[0]] = '\t'.join(f)
        open(f'{H}/measured.tsv.tmp', 'w').write('\n'.join(L)); os.replace(f'{H}/measured.tsv.tmp', f'{H}/measured.tsv'); return 0
    now = defaults(''.join(open(f'{ROOT}/{f}').read() for f in FILES))
    if a[:1] == ['--line']:   # only the tabs behind the steps tab's defaults; empty when none
        d = lambda s: datetime.date.fromisoformat(s).strftime('%-d %b'); R = rows()
        old = [f'{LABEL.get(r[0], r[0])} ({d(r[2])})' for r in R if r[3] != '-' and any(changed(r[3], now))]
        print('Not yet rerun at these defaults: ' + ' · '.join(old) if old else ''); return 0
    stale = 0
    for tab, served, day, commit, *note in rows():
        if commit == '-': print(f'ok     {tab:17} {day}  does not depend on the defaults'); continue
        ch, new = changed(commit, now); stale += bool(ch or new)
        print(f'{"STALE" if ch or new else "ok   "}  {tab:17} {day}  {commit}  ' + (f'{len(ch)} defaults changed, {len(new)} new: ' + ', '.join((ch + new)[:6]) + (' ...' if len(ch + new) > 6 else '') if ch or new else ''))
    if stale: print(f'\n{stale} tab(s) measured at older defaults. Recalculate: bash pages/recalc.sh TAB   (it prints the jobs; add --go to submit)')
    return 1 if stale else 0

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        d = defaults('x ${RUSTLE_A:-1} ${RUSTLE_A:-} ${RUSTLE_B-} ${RUSTLE_X_BIN:-$v} ${RUSTLE_C:=0.2}'); assert d == {'RUSTLE_A': '1', 'RUSTLE_B': '', 'RUSTLE_C': '0.2'}, d; d = defaults('step_on a-b 1\nPOLISH="--polish-x 0.3 $V"'); assert d == {'RUSTLE_A_B': '1', 'RUSTLE_POLISH_X': '0.3'}, d; print('ok'); sys.exit(0)
    sys.exit(main(sys.argv[1:]))
