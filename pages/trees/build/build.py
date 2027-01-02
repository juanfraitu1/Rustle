#!/usr/bin/env python3
"""Page "Trees from shared gene models" (register row 2563).  usage: build.py OUTDIR  -> OUTDIR/index.html
Reads head.html (next to this script) and ../tables. The wording is typed below, its numbers are read from the tables by values(),
which stops when a statement in words no longer holds.
Python 3 standard library only."""
import base64, os, re, sys
sys.dont_write_bytecode = True
B = os.path.dirname(os.path.abspath(__file__)) + '/'; T = B + '../tables/'
head = open(B + 'head.html').read()
import methods   # second half: other methods, published multi-copy trees (row 2713)
img=lambda p,alt:'<div class="fig"><img alt="%s" src="data:image/svg+xml;base64,%s"></div>'%(alt,base64.b64encode(open(T+'fig/'+p,'rb').read()).decode())
def row(name,sub,val,lo,hi,txt,scale=1.0,unit=''):   # lo, hi = the range fixed beforehand; hi None = no upper limit
    assert lo <= val <= (hi or scale), name
    goal = f'target {lo:g} to {hi:g}' if hi else f'target at least {lo:g}{unit}'
    return (f'<div class="row"><div><b>{name}</b><small>{sub}</small></div><div class="track"><div class="fill" style="left:{100*lo/scale:.1f}%;width:{100*((hi or scale)-lo)/scale:.1f}%"></div>'
            f'<div class="dot" style="left:{100*val/scale:.1f}%"></div><span class="end">0</span><span class="end r">{scale:g}{unit}</span><span class="val">{txt}</span></div><div class="goal">{goal}</div></div>')
def values():
    """every number of the page that comes from the run, read from ../tables (score.txt = jobs/score.R on the same tables)"""
    d = {}
    for l in open(T + 'apes.dist.tsv').read().split('\n')[1:-1]:
        a, b, _, _, x = l.split('\t'); d[a, b] = float(x)
    h = {t: d['HSA', t] for t in ('PTR', 'GGO', 'PPY', 'SSY', 'MFA')}
    hc, hg, cg = map(int, open(T + 'apes.patterns.tsv').read().split()[3:])
    n = dict(l.split('\t')[:2] for l in open(T + 'counts.tsv').read().split('\n')[1:-1])
    scf = float(open(T + 'apes.scf.cf.stat').read().split('\n11\t')[1].split('\t')[0])
    top, *part = open(T + 'score.txt').read().split('== panel, '); equal, boot = re.search(r'topology equal: (\w+)\s+bootstrap min: (\d+)', top).groups()
    assert equal == 'TRUE' and int(boot) == 100, 'the text says: accepted topology, bootstrap 100 on every branch'
    # B1, B2 for both model sets: nearest haplotype of another person, mean distances within groups
    pop = dict((c[1], c[6]) for c in (l.split() for l in open(T + 'pop.txt'))); P = {}
    for sub, text in zip(('all', 'auto'), part):
        rows = [l.split('\t') for l in open(T + sub + '/panel.dist.tsv').read().split('\n')[1:-1]]
        tip = [r[0] for r in rows]; m = [list(map(float, r[1:])) for r in rows]; who = [t.rsplit('_h', 1)[0] for t in tip]
        lab = [pop.get(w) for w in who]; hap = [i for i, x in enumerate(lab) if x]
        hit = sum(lab[min((j for j in hap if who[j] != who[i]), key=lambda j: m[i][j])] == lab[i] for i in hap)
        mean = lambda ix: sum(m[i][j] for i in ix for j in ix if i < j) / (len(ix) * (len(ix) - 1) / 2)
        afr = mean([i for i in hap if lab[i] == 'AFR']); non = mean([i for i in hap if lab[i] in ('EUR', 'EAS', 'SAS')])
        assert f'superpopulation {hit} / {len(hap)} ' in text, 'score.txt is of another run than panel.dist.tsv'
        inside, african = map(int, re.search(r'holds (\d+) / (\d+) AFR', text).groups()); y = list(map(int, re.search(r'Y-carrying (\d+) of (\d+) in (\d+) tips', text).groups()))
        P[sub] = dict(hit=hit, n=len(hap), near=hit / len(hap), afr=100 * afr, non=100 * non, ratio=afr / non, out=african - inside, african=african, y=y)
    return h, (hc, hg, cg), {k: float(v) for k, v in n.items()}, scf, P['all'], P['auto']


D, (HC, HG, CG), N, SCF, ALL, AUTO = values(); HCS, AGREE = HC / (HC + HG + CG), min(HG, CG) / max(HG, CG); CHOSEN = f"{N['models_chosen']:,.0f}"
board=''.join([
 row('Species tree','accepted topology, lowest bootstrap',100,95,None,'100 on every branch',100),
 row('Distance ratio, chimpanzee / gorilla','from human',D['PTR']/D['GGO'],0.65,0.85,f"{D['PTR']/D['GGO']:.3f}"),
 row('Distance ratio, gorilla / orangutan','from human',D['GGO']/D['PPY'],0.40,0.58,f"{D['GGO']/D['PPY']:.3f}"),
 row('Sites grouping human + chimpanzee','of sites shared by two of human, chimpanzee, gorilla',HCS,0.50,None,f'{HC:,} / {HC + HG + CG:,} = {HCS:.3f}'),
 row('Two discordant classes agree','human + gorilla v chimpanzee + gorilla',AGREE,0.85,None,f'{HG:,} v {CG:,} = {AGREE:.3f}'),
 row('Nearest haplotype, same population group',f"another person; {ALL['n']} haplotypes",ALL['near'],0.70,None,f"{ALL['hit']} / {ALL['n']} = {ALL['near']:.3f}"),
 row('Diversity, African / non-African','mean pairwise distance',ALL['ratio'],1.15,None,f"{ALL['afr']:.3f} % / {ALL['non']:.3f} % = {ALL['ratio']:.2f}",1.5),
 row('Non-African clade free of African haplotypes','African haplotypes outside the clade',ALL['out']/ALL['african'],0.80,None,f"{ALL['out']} / {ALL['african']} outside"),
])
body=f'''</head><body>
<header class="band"><div class="wrap"><h1>Trees from {CHOSEN} shared gene models</h1>
<p>Gene models assembled by Rustle from one testis library in each of six apes, lifted to every genome, give the accepted primate tree and separate 300 human haplotypes by population. These are the transcripts whose splice junctions are compared under <a href="../index.html#graph" data-go="graph">People and species</a>.</p></div></header>
<section class="band zone"><div class="wrap"><div class="grid">
<div class="card"><h3>Eight primates, {N['columns_apes'] / 1e6:.1f} million aligned bases</h3>{img('apes.svg','Rooted tree: macaque, then siamang, then the two orangutans, then gorilla, then human as sister of chimpanzee and bonobo. Numbers at the branches are site concordance in per cent.')}
<p class="why">Maximum likelihood tree of {N['models_six_apes']:,.0f} gene models; every branch has bootstrap 100. Numbers are site concordance: {SCF:.1f} % of informative sites support human + chimpanzee.</p>
<table><tr><th>from human to</th><th>differences per 100 bases</th></tr><tr><td>chimpanzee</td><td class="n">{100 * D['PTR']:.2f}</td></tr><tr><td>gorilla</td><td class="n">{100 * D['GGO']:.2f}</td></tr><tr><td>orangutan</td><td class="n">{100 * D['PPY']:.2f}</td></tr><tr><td>siamang</td><td class="n">{100 * D['SSY']:.2f}</td></tr><tr><td>macaque</td><td class="n">{100 * D['MFA']:.2f}</td></tr></table></div>
<div class="card"><h3>300 human haplotypes, autosomal gene models</h3>{img('panel.auto.svg','Unrooted neighbour-joining tree of 300 haplotypes coloured by population group. African haplotypes form one long-branched group; East Asian haplotypes form a group; South Asian haplotypes form one large and one small group; European haplotypes lie together; American haplotypes are spread between the European group and their own.')}
<p class="why">Neighbour joining on differences per compared base ({N['median_compared_autosomal'] / 1e6:.1f} Mbp per pair, {N['models_panel_autosomal']:,.0f} models) over the 150 people of the HPRC panel; labels are the 1000 Genomes population groups: AFR African, AMR American (Latin American populations of mixed Indigenous American, European and African ancestry), EAS East Asian, EUR European, SAS South Asian. This is average relatedness, not a phylogeny: human haplotypes recombine.</p></div>
</div></div></section>
{methods.CSS}{methods.section()}{methods.JS}
<section class="band"><div class="wrap"><h2>Six measurements against targets set beforehand</h2>
<div class="board">{board}</div>
<div class="key"><span><i class="kd"></i> measured</span><span><i class="kz"></i> target range, fixed before any sequence was read</span><span>a dot inside the shaded range meets its target</span></div></div></section>
<section class="band"><div class="wrap"><div class="grid">
<div class="card"><h3>How the gene models were chosen</h3><p>A model is used when it lifts whole to all six ape genomes (intron chain kept, coverage at least 0.95), one model per locus.</p>
<table><tr><td>models chosen</td><td class="n">{CHOSEN}</td></tr><tr><td>in all six apes after the length rule</td><td class="n">{N['models_six_apes']:,.0f}</td></tr><tr><td>also in siamang and macaque</td><td class="n">{N['models_eight_species']:,.0f}</td></tr><tr><td>intron chain kept in a human haplotype</td><td class="n">median {N['median_chain_kept_haplotype']:.3f}</td></tr></table></div>
<div class="card"><h3>Sex chromosomes had to be left out</h3><p>With all models, {ALL['y'][0]} of the {ALL['y'][1]} Y-carrying haplotypes fell into one clade of {ALL['y'][2]} across populations: X gene models were lifted onto their Y homologues and the reverse. The scoreboard uses all models; on autosomal models the three human measurements are {AUTO['near']:.3f}, {AUTO['ratio']:.2f} and {AUTO['out']} / {AUTO['african']}.</p></div>
<div class="card"><h3>Limits</h3><p>One testis library per species, anchored on the human reference. The trees test the placement of the models and the lift, not expression. In gene families the lift can land on another copy.</p></div>
</div></div></section>
<script>document.addEventListener('click',e=>{{const a=e.target.closest('[data-go]');if(a){{e.preventDefault();try{{parent.location.hash=a.dataset.go}}catch(x){{}}}}}})</script>
</body></html>'''


page = head.replace('%CHOSEN%', CHOSEN) + body
if len(sys.argv) != 2: sys.exit(__doc__)
os.makedirs(sys.argv[1], exist_ok=True)
open(os.path.join(sys.argv[1], 'index.html'), 'w').write(page)
print('index.html', len(page.encode()), 'bytes')
