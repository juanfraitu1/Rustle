#!/usr/bin/env python3
"""pages/site.py OUT: build every tab from the committed tables into OUT, laid out as the artifact serves it
(slug 088b74f1-27b3-4420-b5fb-33fd94a65ef9, "Rustle: pipeline, rules and results").
Publish with claude-artifacts publish_files, each file under its path relative to OUT. Before publishing, list_files
on the slug and compare sha256: a live file that differs from a build of the unchanged repo was edited live."""
import hashlib, os, re, shutil, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.abspath(sys.argv[1]); py = sys.executable
run = lambda *a: subprocess.run(a, check=True, stdout=subprocess.DEVNULL)
for d in ('comparison', 'soto', 'psv', 'trees', 'data'): os.makedirs(f'{OUT}/{d}', exist_ok=True)
run(py, f'{H}/comparison/build/build.py', f'{OUT}/comparison')
run(py, f'{H}/pseudocode/rules/build.py', f'{OUT}/rules.html')
run(py, f'{H}/pseudocode/simulations/build/build.py', f'{OUT}/simulations.html')
run(py, f'{H}/pseudocode/lrgasp/build/build.py', f'{OUT}/lrgasp.html')
run(py, f'{H}/performance/build/build.py', OUT)   # performance.html, quantification.html
run(py, f'{H}/overview/build/build.py', OUT)   # overview.html, after the tabs whose numbers it shows
run(py, f'{H}/graph/build/build.py', f'{OUT}/graph.html')
run(py, f'{H}/family/build/build.py', f'{OUT}/family.html')
run(py, f'{H}/missing/build/build.py', f'{OUT}/missing.html')
run(py, f'{H}/assign_reads/build/build.py', f'{OUT}/assign_reads.html')
run(py, f'{H}/usage/build/build.py', f'{OUT}/usage.html')
run(py, f'{H}/yag/build/build.py', f'{OUT}/yag.html')
run(py, f'{H}/primary/build/build.py', f'{OUT}/primary.html')
run(py, f'{H}/paralog_splicing/build/build.py', f'{OUT}/paralog_splicing.html')
run(py, f'{H}/psv_effect/build/build.py', f'{OUT}/psv_effect.html')
run(py, f'{H}/family_proof/build/build.py', f'{OUT}/family_proof.html')
run('bash', f'{H}/soto/build/build.sh', f'{OUT}/soto')
for d in ('psv', 'trees', 'data'): run(py, f'{H}/{d}/build/build.py', f'{OUT}/{d}')
# entry page: tab bar + steps tab, with the line that says at which defaults each tab was measured
s = open(f'{H}/pseudocode/steps/index.html').read()
q = subprocess.run([py, f'{H}/check.py', '--line'], capture_output=True, text=True)   # needs the git history (old driver versions)
s, n = re.subn(r'(<!--measured-->).*?(<!--/measured-->)', lambda m: m.group(1) + q.stdout.strip() + m.group(2) if q.returncode == 0 else m.group(0), s, flags=re.S); assert n == 1, 'marker <!--measured--> not in steps/index.html'
if q.returncode: print('no git history (shallow clone or download): the "not yet rerun" line is kept as committed', file=sys.stderr)
open(f'{OUT}/index.html', 'w').write(s)
# one look for every tab: theme.css is the last stylesheet of each page; a page in a frame follows the light / dark choice of the page around it
shutil.copy(f'{H}/theme.css', OUT); shutil.copy(f'{H}/upset.js', OUT)
FONT = 'https://fonts.googleapis.com/css2?family=Hanken+Grotesk:wght@400..700&family=IBM+Plex+Mono:wght@400;500&display=swap'
FOLLOW = ("<script>try{const r=document.documentElement,p=parent.document.documentElement;if(p!==r){const f=()=>{const t=p.dataset.theme;"
          "if(t)r.dataset.theme=t;else delete r.dataset.theme};f();new MutationObserver(f).observe(p,{attributeFilter:['data-theme']})}}catch(e){}</script>")
for d, _, fs in os.walk(OUT):
    for f in fs:
        if not f.endswith('.html'): continue
        p = os.path.join(d, f); t = open(p).read()
        t = re.sub(r'<link[^>]*fonts\.googleapis\.com/css2[^>]*>\n?', '', t)
        i = t.index('</head>')
        css = os.path.relpath(f'{OUT}/theme.css', d)
        open(p, 'w').write(f'{t[:i]}<link rel="stylesheet" href="{FONT}"><link rel="stylesheet" href="{css}">{FOLLOW}\n{t[i:]}')
for d, _, fs in sorted(os.walk(OUT)):
    for f in sorted(fs): p = os.path.join(d, f); print(hashlib.sha256(open(p, 'rb').read()).hexdigest(), os.path.relpath(p, OUT))
