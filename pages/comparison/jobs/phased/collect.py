#!/usr/bin/env python3
"""Row 2568: every number of the page into results.json (read by build.py).   collect.py > results.json"""
import re, json, os, glob, collections
D = os.environ['PHASED_RUN']; R = os.environ['PHASED_TOOLS']   # run folders of row 2568 (IsoPhase, HapIso) and row 2501 (Rustle, FLAIR2)
CLAIM = {'R': ('PASS', 'PASS other block'), 'F': ('PASS',), 'I': ('PASS',), 'H': ('PASS', 'lone')}


def sites(path, arm):
    """hap_truth.py sites summary -> the claim counts of one arm"""
    if not os.path.exists(path): return None
    t = open(path).read(); o = collections.Counter()
    for flt in CLAIM[arm]:
        m = re.search(rf'^  {re.escape(flt)}: sites (\d+), judged (\d+); heterozygous (\d+) of \d+ = [\d.]+; both parents carry it (\d+); in neither parent (\d+) \(A>G or T>C (\d+)', t, re.M)
        for k, v in zip(('sites', 'judged', 'het', 'both', 'neither', 'ag'), map(int, m.groups())): o[k] += v
    m = re.search(r'heterozygous substitutions in callable regions (\d+); in the VCF, not editing (\d+) of \d+ = [\d.]+; as PASS (\d+)', t)
    o['truth'], o['found_any'], o['found'] = map(int, m.groups())
    m = re.search(r'blocks with >= 2 heterozygous PASS sites (\d+); sites on the wrong side (\d+) of (\d+)', t)
    o['blocks'], o['wrong'], o['side_total'] = map(int, m.groups())
    o['callable_mb'] = float(re.search(r'callable ([\d.]+) Mb', t).group(1))
    return dict(o)


def dump_genes(path, arm):
    """per gene from a per-site dump: claims by verdict, truth found"""
    g = collections.defaultdict(collections.Counter)
    if not os.path.exists(path): return g
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'call':
            if f[5] in CLAIM[arm]: g[f[6]]['claims'] += 1; g[f[6]][f[7].split(':')[0]] += 1
            else: g[f[6]]['flag:' + f[5]] += 1
        else:
            g[f[6]]['truth'] += 1; g[f[6]]['found'] += f[5] in CLAIM[arm]
    return g


def vcf_genes(path, arm):
    g = collections.defaultdict(collections.Counter)
    if not os.path.exists(path): return None
    for l in open(path):
        if l[0] == '#': continue
        f = l.split('\t'); flt = f[6] + (' other block' if f[6] == 'PASS' and 'BS=' in f[7] and not f[7].endswith('HAP') else '')
        g[re.search(r'GENE=([^;\t]+)', f[7]).group(1)]['claims' if flt in CLAIM[arm] else 'flag:' + f[6]] += 1
    return g


out = {'whole': {}, 'sets': {}, 'genes': [], 'hapiso': {}, 'isophase': {}}
full = os.path.exists(D + '/judge/I.sites.txt'); jd = 'judge' if full or not os.path.exists(D + '/judge20/I.sites.txt') else 'judge20'
for a in 'RFI': out['whole'][a] = sites(f'{D}/{jd}/{a}.sites.txt', a)
out['scope'] = {'chromosomes': 22 if jd == 'judge' else 20, 'reads': 22570625 if jd == 'judge' else 22570625 - 1760156 - 784951}
out['whole22'] = {a: sites(f'{D}/judge/{a}.sites.txt', a) for a in 'RF'}
if os.path.exists(D + '/attempted.json'): out['attempted'] = json.load(open(D + '/attempted.json'))
panel = [dict(zip(('set', 'sample', 'gene', 'chrom', 'start', 'end', 'reads', 'truth_het', 'family', 'names'), l.rstrip('\n').split('\t'))) for l in list(open(D + '/panel.tsv'))[1:]]
status = {}
for f in glob.glob(D + '/pj/H.*.status.txt') + glob.glob(D + '/pj/*x.H.status.txt'):
    for l in open(f):
        if l[0] != '#': s, smp, g, st, k = l.rstrip('\n').split('\t'); status[smp, g] = st
auto = {(s, a): dump_genes(f'{D}/pj/{s}.{a}.dump.tsv', a) for s in ('S1', 'S2') for a in 'RFIH'}
sex = {(x, a): vcf_genes(f'{D}/pj/{x}.{a}.vcf', a) for x in ('hgx', 'a1x') for a in 'RFIH'}
for s in ('S1', 'S2'): out['sets'][s] = {a: sites(f'{D}/pj/{s}.{a}.sites.txt', a) for a in 'RFIH'}
for r in panel:
    rec = {k: r[k] for k in ('set', 'sample', 'gene', 'chrom', 'reads', 'family')}; rec['start'], rec['end'] = int(r['start']), int(r['end'])
    rec['name'] = (r['names'].split(',')[0] if r['names'] != '.' else r['gene']); rec['names'] = r['names']
    ex = D + f"/H/{r['sample']}/{r['gene']}"
    rec['hapiso'] = status.get((r['sample'], r['gene']), 'not run'); rec['hapiso_s'] = int(open(ex + '/exit.txt').read().split()[1]) if os.path.exists(ex + '/exit.txt') else None
    rec['hapiso_reads'] = open(ex + '/reads.txt').read().split() if os.path.exists(ex + '/reads.txt') else None
    for a in 'RFIH':
        if r['sample'] == 'hg':
            c = auto[r['set'], a].get(r['gene'], {}); rec[a] = {k: c.get(k, 0) for k in ('claims', 'heterozygous', 'in neither parent', 'both parents carry it', 'not_judged', 'found')}; rec['truth'] = max(rec.get('truth', 0), c.get('truth', 0))
            rec[a]['flags'] = sum(v for k, v in c.items() if k.startswith('flag:'))
        else:
            v = sex[r['sample'], a]; c = (v or {}).get(r['gene'], {}); rec[a] = None if v is None else {'claims': c.get('claims', 0), 'flags': sum(x for k, x in c.items() if k.startswith('flag:'))}
    out['genes'].append(rec)
for s in ('S3', 'S4', 'S4b'):
    gs = [g for g in out['genes'] if g['set'] == s]
    out['sets'][s] = {a: None if any(g[a] is None for g in gs) else {'genes': len(gs), 'claims': sum(g[a]['claims'] for g in gs), 'genes_with_claim': sum(g[a]['claims'] > 0 for g in gs), 'flags': sum(g[a]['flags'] for g in gs)} for a in 'RFIH'}
out['hapiso'] = dict(collections.Counter(g['hapiso'] for g in out['genes']))
for tag, d in (('whole', 'I'), ('hgx', 'sex_hg/I'), ('a1x', 'sex_a1/I')):
    p = f'{D}/{d}/isophase.conv.txt' if tag != 'whole' or full else f'{D}/{d}/isophase20.conv.txt'
    if os.path.exists(p): out['isophase'][tag] = {l.split('\t')[0][4:]: int(l.split('\t')[1]) for l in open(p)}
print(json.dumps(out, indent=1))
