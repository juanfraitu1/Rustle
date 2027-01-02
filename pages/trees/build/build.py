#!/usr/bin/env python3
"""Page "Trees from shared gene models" (register row 2563).  usage: build.py OUTDIR  -> OUTDIR/index.html
Reads head.html (next to this script) and ../tables. The wording and its numbers are typed below, from the run of
30 December 2026; check() compares the typed numbers with the tables and stops when one no longer agrees.
Python 3 standard library only."""
import base64, os, sys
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
board=''.join([
 row('Species tree','accepted topology, lowest bootstrap',100,95,None,'100 on every branch',100),
 row('Distance ratio, chimpanzee / gorilla','from human',0.771,0.65,0.85,'0.771'),
 row('Distance ratio, gorilla / orangutan','from human',0.496,0.40,0.58,'0.496'),
 row('Sites grouping human + chimpanzee','of sites shared by two of human, chimpanzee, gorilla',0.655,0.50,None,'87,061 / 132,996 = 0.655'),
 row('Two discordant classes agree','human + gorilla v chimpanzee + gorilla',0.976,0.85,None,'22,692 v 23,243 = 0.976'),
 row('Nearest haplotype, same population group','another person; 294 haplotypes',0.810,0.70,None,'238 / 294 = 0.810'),
 row('Diversity, African / non-African','mean pairwise distance',1.251,1.15,None,'0.089 % / 0.071 % = 1.25',1.5),
 row('Non-African clade free of African haplotypes','African haplotypes outside the clade',1.0,0.80,None,'84 / 84 outside'),
])
body=f'''</head><body>
<header class="band"><div class="wrap"><h1>Trees from 21,218 shared gene models</h1>
<p>Gene models assembled by Rustle from one testis library in each of six apes, lifted to every genome, give the accepted primate tree and separate 300 human haplotypes by population. These are the transcripts whose splice junctions are compared under <a href="../index.html#graph" data-go="graph">People and species</a>.</p></div></header>
<section class="band zone"><div class="wrap"><div class="grid">
<div class="card"><h3>Eight primates, 56.7 million aligned bases</h3>{img('apes.svg','Rooted tree: macaque, then siamang, then the two orangutans, then gorilla, then human as sister of chimpanzee and bonobo. Numbers at the branches are site concordance in per cent.')}
<p class="why">Maximum likelihood tree of 20,850 gene models; every branch has bootstrap 100. Numbers are site concordance: 64.1 % of informative sites support human + chimpanzee.</p>
<table><tr><th>from human to</th><th>differences per 100 bases</th></tr><tr><td>chimpanzee</td><td class="n">0.95</td></tr><tr><td>gorilla</td><td class="n">1.24</td></tr><tr><td>orangutan</td><td class="n">2.49</td></tr><tr><td>siamang</td><td class="n">2.82</td></tr><tr><td>macaque</td><td class="n">4.25</td></tr></table></div>
<div class="card"><h3>300 human haplotypes, autosomal gene models</h3>{img('panel.auto.svg','Unrooted neighbour-joining tree of 300 haplotypes coloured by population group. African haplotypes form one long-branched group; East Asian haplotypes form a group; South Asian haplotypes form one large and one small group; European haplotypes lie together; American haplotypes are spread between the European group and their own.')}
<p class="why">Neighbour joining on differences per compared base (54.4 Mbp per pair, 20,358 models) over the 150 people of the HPRC panel; labels are the 1000 Genomes population groups: AFR African, AMR American (Latin American populations of mixed Indigenous American, European and African ancestry), EAS East Asian, EUR European, SAS South Asian. This is average relatedness, not a phylogeny: human haplotypes recombine.</p></div>
</div></div></section>
{methods.CSS}{methods.section()}{methods.JS}
<section class="band"><div class="wrap"><h2>Six measurements against targets set beforehand</h2>
<div class="board">{board}</div>
<div class="key"><span><i class="kd"></i> measured</span><span><i class="kz"></i> target range, fixed before any sequence was read</span><span>a dot inside the shaded range meets its target</span></div></div></section>
<section class="band"><div class="wrap"><div class="grid">
<div class="card"><h3>How the gene models were chosen</h3><p>A model is used when it lifts whole to all six ape genomes (intron chain kept, coverage at least 0.95), one model per locus.</p>
<table><tr><td>models chosen</td><td class="n">21,218</td></tr><tr><td>in all six apes after the length rule</td><td class="n">20,850</td></tr><tr><td>also in siamang and macaque</td><td class="n">15,680</td></tr><tr><td>intron chain kept in a human haplotype</td><td class="n">median 0.997</td></tr></table></div>
<div class="card"><h3>Sex chromosomes had to be left out</h3><p>With all models, 52 of the 69 Y-carrying haplotypes fell into one clade of 52 across populations: X gene models were lifted onto their Y homologues and the reverse. The scoreboard uses all models; on autosomal models the three human measurements are 0.823, 1.27 and 84 / 84.</p></div>
<div class="card"><h3>Limits</h3><p>One testis library per species, anchored on the human reference. The trees test the placement of the models and the lift, not expression. In gene families the lift can land on another copy.</p></div>
</div></div></section>
<script>document.addEventListener('click',e=>{{const a=e.target.closest('[data-go]');if(a){{e.preventDefault();try{{parent.location.hash=a.dataset.go}}catch(x){{}}}}}})</script>
</body></html>'''


def check(page):
    """Typed numbers against the tables (B3 and the Y clade need the tree: jobs/score.R, jobs/6_panel_dist.sbatch)."""
    need = lambda s: page.count(s) or sys.exit(f'check: the page text lacks "{s}", but the tables give it')
    d = {}
    for l in open(T + 'apes.dist.tsv').read().split('\n')[1:-1]:
        a, b, _, _, x = l.split('\t'); d[a, b] = float(x)
    h = lambda t: d['HSA', t]
    need(f'>{h("PTR") / h("GGO"):.3f}<'); need(f'>{h("GGO") / h("PPY"):.3f}<')
    for t in ('PTR', 'GGO', 'PPY', 'SSY', 'MFA'): need(f'<td class="n">{100 * h(t):.2f}</td>')
    hc, hg, cg = map(int, open(T + 'apes.patterns.tsv').read().split()[3:])
    need(f'{hc:,} / {hc + hg + cg:,} = {hc / (hc + hg + cg):.3f}'); need(f'{hg:,} v {cg:,} = {min(hg, cg) / max(hg, cg):.3f}')
    n = dict(l.split('\t')[:2] for l in open(T + 'counts.tsv').read().split('\n')[1:-1])
    for k in ('models_chosen', 'models_six_apes', 'models_eight_species', 'models_panel_autosomal'): need(f'{int(n[k]):,}')
    need(f'{int(n["columns_apes"]) / 1e6:.1f} million'); need(f'{int(n["median_compared_autosomal"]) / 1e6:.1f} Mbp')
    need(f'>median {float(n["median_chain_kept_haplotype"]):.3f}<'); need(f'the {int(n["y_haplotypes"])} Y-carrying')
    need(f'{float(open(T + "apes.scf.cf.stat").read().split(chr(10) + "11" + chr(9))[1].split(chr(9))[0]):.1f} % of informative')
    # B1, B2 for both model sets: nearest haplotype of another person, mean distances within groups
    pop = dict((c[1], c[6]) for c in (l.split() for l in open(T + 'pop.txt')))
    for sub, b1, b2 in (('all', '{} / {} = {:.3f}', '{:.3f} % / {:.3f} % = {:.2f}'), ('auto', '{2:.3f}, ', '{2:.2f} and ')):
        rows = [l.split('\t') for l in open(T + sub + '/panel.dist.tsv').read().split('\n')[1:-1]]
        tip = [r[0] for r in rows]; m = [list(map(float, r[1:])) for r in rows]
        lab = [pop.get(t.rsplit('_h', 1)[0]) for t in tip]; hap = [i for i, x in enumerate(lab) if x]
        hit = 0
        for i in hap:
            o = [j for j in hap if tip[j].rsplit('_h', 1)[0] != tip[i].rsplit('_h', 1)[0]]
            hit += lab[min(o, key=lambda j: m[i][j])] == lab[i]
        mean = lambda ix: sum(m[i][j] for i in ix for j in ix if i < j) / (len(ix) * (len(ix) - 1) / 2)
        afr = mean([i for i in hap if lab[i] == 'AFR']); non = mean([i for i in hap if lab[i] in ('EUR', 'EAS', 'SAS')])
        need(b1.format(hit, len(hap), hit / len(hap))); need(b2.format(100 * afr, 100 * non, afr / non))


page = head + body
check(page)
if len(sys.argv) != 2: sys.exit(__doc__)
os.makedirs(sys.argv[1], exist_ok=True)
open(os.path.join(sys.argv[1], 'index.html'), 'w').write(page)
print('index.html', len(page.encode()), 'bytes')
