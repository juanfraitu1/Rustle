#!/usr/bin/env python3
"""build.py OUT_DIR: the "Data" tab (OUT_DIR/index.html) from ../tables/DATA.public.tsv (dataset, kind, what, source,
accession, status, tabs). ../tables/DATA.tsv is the evidence record behind it and is not shown."""
import html, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); out = sys.argv[1]; os.makedirs(out, exist_ok=True)
R = [l.rstrip('\n').split('\t') for l in open(f'{H}/../tables/DATA.public.tsv')][1:]
R = [r for r in R if r[6].strip() not in ('', '-', '–')]   # a dataset no tab uses is not shown
assert all(len(r) == 7 for r in R)
KIND = [('a', 'RNA libraries'), ('b', 'Genomes and annotations'), ('c', 'Simulated reads'), ('d', 'Spike-ins'), ('e', 'LRGASP and ENCODE'), ('f', 'Haplotype panels'), ('g', 'Truth tables from papers'), ('h', 'Other tools')]
ST = {'public': 'var(--good, #15803d)', 'public, different read set': 'var(--warn, #b45309)', 'public, version not recorded': 'var(--warn, #b45309)', 'not deposited': 'var(--bad, #b91c1c)'}
e = html.escape
link = lambda s: re.sub(r'doi:(10\.[^\s,;)]+)', r'<a href="https://doi.org/\1" target="_blank" rel="noopener">doi:\1</a>', re.sub(r'(https?://[^\s,;)]+)', r'<a href="\1" target="_blank" rel="noopener">\1</a>', e(s)))
n = {k: sum(1 for r in R if r[5] == k) for k in ST}
assert sum(n.values()) == len(R), 'unknown status'
body = []
for k, name in KIND:
    rows = [r for r in R if r[1].startswith(k)]
    if not rows: continue
    body.append(f'<h2>{name}</h2><table class="wt"><thead><tr><th style="width:14%">Dataset</th><th style="width:25%">What</th><th style="width:15%">Source</th><th style="width:24%">Accession</th><th style="width:10%">Status</th><th>Tabs</th></tr></thead><tbody>'
                + ''.join(f'<tr><td><b>{e(r[0])}</b></td><td>{e(r[2])}</td><td>{link(r[3])}</td><td class="m">{link(r[4])}</td><td><b style="color:{ST[r[5]]}">{r[5]}</b></td><td class="mu">{e(r[6])}</td></tr>' for r in rows) + '</tbody></table>')
head = re.sub(r'<meta name="claude:search"[^>]*>', '<meta name="claude:search" content="Datasets behind the Rustle page: source, accession and deposition status.">', open(f'{H}/head.html').read().replace('<title>Simulations</title>', '<title>Data</title>'))
css = '<style>main{max-width:74rem}.wt{border-collapse:collapse;width:100%;table-layout:fixed;font-size:.8rem}.wt th,.wt td{text-align:left;vertical-align:top;padding:.4rem .5rem;border-bottom:1px solid var(--line);overflow-wrap:anywhere}.wt th{font-weight:600;color:var(--muted)}.wt .mu{color:var(--muted);font-size:.74rem}.wt td.m{font-family:var(--mono);font-size:.74rem}h2{font-size:1rem;margin:1.6rem 0 .4rem}</style>'
open(f'{out}/index.html', 'w').write(head + css + '</head>\n<body>\n<main>\n<header>\n  <div class="kicker">Rustle · 22 Dec 2026</div>\n  <h1>Data</h1>\n</header>\n<section>\n'
    f'<p style="margin:0 0 1rem">{len(R)} datasets: ' + ' · '.join(f'{v} {k}' for k, v in n.items()) + '</p>\n'
    + '\n'.join(body) + '\n</section>\n</main>\n</body>\n</html>\n')
print(len(R), n)
