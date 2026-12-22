#!/usr/bin/env python3
"""mm_tab.py OUT.html : fourth tab of the comparison artifact (row 2336). Reads ../tables/mm/{a1,or}/{copies.tsv,chains.tsv,whole.txt,sets.json,flx.json} (jobs/3c_mm_score.sh,
3d_mm_sets.sbatch, lib/reduce.py); a sample without its three tables is left off the page. Every figure on the page comes from those tables."""
import sys, os, json
O = os.path.dirname(os.path.abspath(__file__)) + '/../tables/mm'
SAMPLES = [('a1', 'human', 'Human testis A119b'), ('or', 'gorilla', 'Gorilla testis OR6737')]
# key in the tables, label, colour of the tool on the other tabs, 1 = the tool's multimapper strategy is on
ARMS = [('Rustle_primary', 'Rustle, primary only', 's1', 0), ('Rustle_default', 'Rustle, default seeding', 's1', 1),
        ('StringTie', 'StringTie -L (no switch)', 's2', 0),
        ('FLAIR', 'FLAIR', 's3', 0), ('FLAIR_paralogs', 'FLAIR --allow_paralogs', 's3', 1),
        ('IsoQuant', 'IsoQuant', 's4', 0), ('IsoQuant_secondary', 'IsoQuant --use_secondary', 's4', 1)]
def rows(p): return [l.split('\t') for l in open(p).read().splitlines() if l.strip()]
D = []
for d, key, name in SAMPLES:
    p = [f'{O}/{d}/{f}' for f in ('copies.tsv', 'chains.tsv', 'whole.txt')]
    if not all(os.path.exists(x) and os.path.getsize(x) for x in p): continue
    C, H, Wh = map(rows, p); ch, hh = C[0], H[0]
    # toolcompare's human table also lists autosomal families and its ALL row includes them: the page needs a Y-only table
    assert {r[0] for r in C[1:]} <= {r[0] for r in H[1:]}, (d, 'copies.tsv has families outside the Y-ampliconic set', sorted({r[0] for r in C[1:]} - {r[0] for r in H[1:]}))
    call, hall = next(r for r in C if r[0] == 'ALL'), next(r for r in H if r[0] == 'ALL')
    W = {r[0]: r for r in Wh if len(r) == 5}
    arms = []
    for k, lab, col, on in ARMS:
        ci = next(i for i, h in enumerate(ch) if h.startswith(k + ':')); hi = next(i for i, h in enumerate(hh) if h.startswith(k + ':'))
        mod, jp, _ = call[ci].split(' / '); tx, _ = hall[hi].split(' / ')
        arms.append(dict(k=k, lab=lab, col=col, on=on, copies=int(mod), jp=float(jp), tx=int(tx), n=int(W[k][1]), m=int(W[k][2]), p=float(W[k][4])))
    fam = [[r[0]] + [r[next(i for i, h in enumerate(ch) if h.startswith(k + ':'))].split(' / ')[0] for k, *_ in ARMS] for r in C[1:] if r[0] != 'ALL']
    D.append(dict(key=key, name=name, annotated=int(call[1]), expressed=int(call[2]), chains=int(hall[3]), arms=arms, fam=fam, flx=json.load(open(f'{O}/{d}/flx.json')), sets=json.load(open(f'{O}/{d}/sets.json'))))   # sets.json: yag_sets.py (item by item)
assert D, 'no scored sample'
A = lambda s, k: next(a for a in s['arms'] if a['k'] == k)
for s in D:   # self-check: the page's bars cannot exceed their denominators
    assert all(a['copies'] <= s['expressed'] <= s['annotated'] and a['tx'] <= s['chains'] and a['m'] <= a['n'] for a in s['arms']), s['key']
def delta(k0, k1):
    return '; '.join('%s %d &rarr; %d' % (s['name'].split()[0].lower(), A(s, k0)['copies'], A(s, k1)['copies']) for s in D)
html = '''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Assemblers with their multimapper switch on</title>
<style>
:root{--bg:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--grid:#e4e3df;--s1:#2a78d6;--s2:#eb6834;--s3:#1baf7a;--s4:#8a5cd6}
@media (prefers-color-scheme:dark){:root{--bg:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--grid:#383835;--s1:#3987e5;--s2:#d95926;--s3:#199e70;--s4:#a07be6}}
body{background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,sans-serif;margin:0;padding:24px;max-width:1000px;margin:auto}
h1{font-size:22px;margin:0 0 4px}h2{font-size:16px;margin:22px 0 4px}p{color:var(--ink2);margin:6px 0 14px}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(215px,1fr));gap:12px;margin:14px 0}
.tile{border:1px solid var(--grid);border-top:4px solid var(--c);border-radius:8px;padding:10px 12px}.tile b{display:block}.tile code{font-size:13px}
.tile span{color:var(--ink2);font-size:14px;display:block;margin-top:4px}.tile em{font-style:normal;font-weight:600;color:var(--ink);display:block;margin-top:6px;font-size:14px}
.tabs{display:flex;flex-wrap:wrap;gap:8px;margin:14px 0 6px}.tabs button{font:inherit;background:none;border:1px solid var(--grid);border-radius:16px;color:var(--ink2);padding:4px 14px;cursor:pointer}
.tabs button[aria-selected=true]{background:var(--ink);color:var(--bg);border-color:var(--ink)}
.row{display:flex;gap:24px;flex-wrap:wrap}.panel{flex:1 1 400px;min-width:320px}
svg{width:100%;height:auto;display:block}svg text{fill:var(--ink);font-size:13px}svg .v{font-weight:600}
table{border-collapse:collapse;width:100%;margin-top:8px;font-size:14px}th,td{text-align:right;padding:5px 8px;border-bottom:1px solid var(--grid)}th:first-child,td:first-child{text-align:left;white-space:nowrap}th{color:var(--ink2);font-weight:600}
td i{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:7px}
.big4{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin:10px 0}.big4 div{border:1px solid var(--grid);border-radius:8px;padding:10px 12px;color:var(--ink2);font-size:14px}.big4 b{display:block;font-size:26px;color:var(--ink);line-height:1.2}
.note{font-size:13px}table.how td,table.how th{text-align:left;vertical-align:top}table.how td{color:var(--ink2)}table.how td:first-child{color:var(--ink);white-space:normal;min-width:120px}table.how td:first-child code{white-space:nowrap}details{margin:10px 0}summary{cursor:pointer;font-weight:600}
</style></head><body>
<h1>The assemblers with their own multimapper strategy turned on</h1>
<p>The other tabs ran StringTie, FLAIR and IsoQuant on primary alignments, with their multimapper switches off. Here each switch is on, scored on the Y-ampliconic genes (BPY2, CDY, DAZ, HSFY, PRY, RBMY, TSPY, VCY, XKRY): near-identical copies where a read often fits several places.</p>
<div class="tiles">
<div class="tile" style="--c:var(--s2)"><b>StringTie <code>-L</code></b><span>Skips every secondary alignment in long-read mode. There is no switch.</span><em>One arm only.</em></div>
<div class="tile" style="--c:var(--s3)"><b>FLAIR <code>--allow_paralogs</code></b><span>Genome step stays primary only. A read is then counted for every first-pass isoform it fits equally well, so more isoforms reach the 3-read cut.</span><em>Shares read counts. Copies modelled: __FL__.</em></div>
<div class="tile" style="--c:var(--s4)"><b>IsoQuant <code>--use_secondary</code></b><span>Keeps one place per read. If that place is a secondary alignment, the read is left out of model building.</span><em>Can only remove reads. Copies modelled: __IQ__.</em></div>
<div class="tile" style="--c:var(--s1)"><b>Rustle, default seeding</b><span>Assembles a read at its primary, at every exact tie and at secondaries within 3 ms of the tie.</span><em>Adds reads to the other copies. Copies modelled: __RU__.</em></div>
</div>
<h2>How each assembler uses secondary alignments</h2>
<p>minimap2 writes one primary alignment per read and, for a read that also fits elsewhere, secondary alignments (flag 256). What each tool does with them, read in the tools' source code (StringTie 3.0.4, FLAIR 3.0.1, IsoQuant 4.1.0):</p>
<table class="how"><tr><th>Tool and switch</th><th>Reads secondary alignments?</th><th>Builds transcripts from them?</th><th>Counts or filters with them?</th><th>When a read fits several places</th></tr>
<tr><td>StringTie <code>-L</code></td><td>No. In long-read mode every secondary and supplementary record is skipped as it is read (<code>rlink.cpp</code>, <code>processRead</code>).</td><td>No</td><td>No. Its multi-hit correction (<code>-M</code>, <code>-u</code>) needs the <code>NH</code> tag, which minimap2 does not write.</td><td>The read stays at its primary.</td></tr>
<tr><td>FLAIR <code>--allow_paralogs</code></td><td>Not from the genome alignment: that step is primary only. It realigns every read to its own first-pass isoforms (<code>minimap2 -N 4</code>, at most 5 places, each within 80 % of the best score) and reads those secondaries.</td><td>No. The first-pass isoforms come from primary genome alignments only and are the same with or without the switch.</td><td>Yes: they decide which first-pass isoforms reach 3 reads and are kept. Without the switch a read counts once, at its best isoform. With it, the read counts for every isoform it fits with the same alignment score, the same matched bases and the same clipping (<code>count_sam_transcripts.py</code>, <code>getbesttranscript</code>).</td><td>Off: best score, then most matched bases, then least clipping, then the shorter isoform, then the name. On: every isoform tied on the first three.</td></tr>
<tr><td>IsoQuant <code>--use_secondary</code></td><td>Yes, with the switch (<code>alignment_processor.py</code>); without it they are skipped.</td><td>No. Every secondary alignment is flagged as a multimapper, and model construction skips multimappers: intron counts, graph edges, read ends, path counts (<code>intron_graph.py</code>, <code>intron_path.py</code>).</td><td>Only to pick one place per read; the other places are dropped.</td><td>One place is kept (<code>take_best</code>). Without an annotation it is the alignment with the largest overlap with its gene region, then the lowest start: not the best score, and the primary is not preferred. If a secondary wins, the read builds nothing.</td></tr>
<tr><td>Rustle, default seeding</td><td>Yes: those whose minimap2 score (<code>ms</code>) ties the primary's or is within 3 of the tie.</td><td>Yes: the read is assembled at each place kept.</td><td>Yes, at each place kept.</td><td>Every place kept, so a read can support two copies.</td></tr></table>
<h2>Why the switched-on runs score a little worse</h2>
<p><b>FLAIR</b> finds more RefSeq transcripts with <code>--allow_paralogs</code> but at lower precision (table below: human __FLP__, gorilla __FLPG__). The switch never builds a new isoform. It only keeps first-pass isoforms that had too few reads when each read counted once. A read that covers only the part two isoforms share aligns equally well to both, so it now counts for both. Most of what the switch keeps is therefore other isoforms of genes FLAIR already models, not other copies: __FLX__. Counted on the whole sample, only __FLM__ of the extra transcripts match a RefSeq transcript, against __FL0__ of plain FLAIR's, so precision falls.</p>
<p><b>IsoQuant</b> finds fewer RefSeq transcripts with <code>--use_secondary</code> (__IQP__). The switch cannot add a read to a second place. It can only move a read from its primary to a secondary alignment, and a read at a secondary alignment is left out of model building. Copies whose reads move away lose their support, and some models are lost. Precision rises slightly because the models lost were less often right than the rest: __IQM__ of the lost transcripts match RefSeq, against __IQ0__ of plain IsoQuant's. The switch is made for counting reads against a known annotation, not for finding transcripts.</p>
<p><b>StringTie</b> has no switch; its run is the same in both views.</p>
<div class="tabs" role="tablist" aria-label="Sample" id="sp"></div>
<div class="row"><div class="panel"><h2 id="h1"></h2><div id="c1"></div></div><div class="panel"><h2 id="h2"></h2><div id="c2"></div></div></div>
<p class="note">Pale bar = switch off, full bar = the tool's multimapper strategy on. A copy counts as modelled with any spliced transcript at it.</p>
<h2 id="h3"></h2><div class="big4" id="b4"></div><div id="lk"></div>
<p class="note">Item by item, each tool with its switch on. Gained = Rustle with default seeding has it and Rustle on primary alignments only does not. A copy is the same item across tools when their transcripts map to the same annotated copy; a transcript is the same when its whole intron chain is the same RefSeq chain.</p>
<h2>All measures</h2><div id="tb"></div>
<details><summary>Copies modelled, family by family</summary><div id="fm"></div></details>
<p class="note" id="lim"></p>
<script>
const D=__DATA__;let S=D[0];
const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;");
function bars(el,key,max){const W=470,L=190,bh=24,g=8,H=S.arms.length*(bh+g)+6;let o=`<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${key} per arm">`;
  S.arms.forEach((a,i)=>{const y=4+i*(bh+g),w=Math.max(1,(W-L-50)*a[key]/max);
    o+=`<text x="${L-8}" y="${y+17}" text-anchor="end">${esc(a.lab)}</text><rect x="${L}" y="${y}" width="${w}" height="${bh}" rx="3" fill="var(--${a.col})" opacity="${a.on||a.k=="StringTie"?1:.4}"><title>${esc(a.lab)}: ${a[key]} of ${max}</title></rect><text class="v" x="${L+w+6}" y="${y+17}">${a[key]}</text>`});
  el.innerHTML=o+"</svg>"}
function render(){document.querySelectorAll("#sp button").forEach(b=>b.setAttribute("aria-selected",b.dataset.k==S.key));
  h1.textContent=`Y-ampliconic copies modelled (of ${S.expressed} expressed in any arm)`;h2.textContent=`RefSeq transcripts of those genes found exactly (of ${S.chains})`;
  bars(c1,"copies",S.expressed);bars(c2,"tx",S.chains);
  tb.innerHTML="<table><tr><th>Arm</th><th>Copies modelled</th><th>Junction precision at those genes</th><th>Exact RefSeq transcripts</th><th>Whole sample: RefSeq matches</th><th>Whole sample: precision</th></tr>"+
    S.arms.map(a=>`<tr><td><i style="background:var(--${a.col});opacity:${a.on||a.k=="StringTie"?1:.4}"></i>${esc(a.lab)}</td><td>${a.copies}</td><td>${a.jp.toFixed(2)}</td><td>${a.tx}</td><td>${a.m.toLocaleString("en")}</td><td>${a.p.toFixed(3)}</td></tr>`).join("")+"</table>";
  const Z=S.sets,fam=o=>Object.entries(o).map(([k,v])=>v+" "+k).join(", "),T={StringTie:"StringTie",FLAIR_paralogs:"FLAIR --allow_paralogs",IsoQuant_secondary:"IsoQuant --use_secondary"};
  h3.textContent="What Rustle adds at these genes, item by item";
  const cell=(z,what)=>`<div><b>${z.gained}</b>${what} gained by default seeding (${z.primary} &rarr; ${z.rustle})${z.gained?": "+esc(fam(z.gained_fam)):""}</div><div><b>${z.only_rustle}</b>${what} that no other tool has${z.only_rustle?": "+esc(fam(z.only_rustle_fam)):""}<br>${z.missed} found by another tool and not by Rustle${z.missed?": "+esc(fam(z.missed_fam)):""}</div>`;
  b4.innerHTML=cell(Z.copies,"copies")+cell(Z.chains,"exact RefSeq transcripts");
  lk.innerHTML="<table><tr><th>Against</th><th>Copies: Rustle has, tool lacks</th><th>Copies: tool has, Rustle lacks</th><th>RefSeq transcripts: Rustle has, tool lacks</th><th>of them, the tool has a different transcript there</th><th>the tool has nothing there</th><th>RefSeq transcripts: tool has, Rustle lacks</th></tr>"+
    Object.keys(T).map(o=>`<tr><td>${T[o]}</td><td>${Z.copies.rustle_not_tool[o]}</td><td>${Z.copies.missed_by[o]}</td><td>${Z.chains.rustle_not_tool[o]}</td><td>${Z.chains.tool_lacks[o].different_chain_there}</td><td>${Z.chains.tool_lacks[o].nothing_there}</td><td>${Z.chains.missed_by[o]}</td></tr>`).join("")+"</table>";
  fm.innerHTML="<table><tr><th>Family</th>"+S.arms.map(a=>`<th>${esc(a.lab)}</th>`).join("")+"</tr>"+S.fam.map(r=>"<tr>"+r.map(x=>`<td>${esc(x)}</td>`).join("")+"</tr>").join("")+"</table>";
  lim.textContent=`${S.name}: ${S.annotated} annotated Y-ampliconic copies. Whole-sample precision = multi-exon transcripts whose intron chain matches a RefSeq transcript exactly.`+(S.key=="human"?" Copies are counted on the protein-coding copies of the CHM13 gene annotation, exact transcripts on the RefSeq genes of the same families. This man is not the individual of the reference Y chromosome, so copy counts on the Y need not match the annotation.":"")}
sp.innerHTML=D.map(s=>`<button role="tab" data-k="${s.key}">${esc(s.name)}</button>`).join("");
const post=h=>{if(parent!==window)parent.postMessage(Object.assign({h:Math.ceil(document.body.getBoundingClientRect().height)},h?{hash:S.key}:{}),"*")};
sp.onclick=e=>{const s=D.find(s=>s.key==(e.target.dataset||{}).k);if(s){S=s;render();post(1)}};
S=D.find(s=>location.hash.slice(1).startsWith(s.key))||D[0];render();new ResizeObserver(()=>post(0)).observe(document.body);post(0);
</script></body></html>
'''
def by(key): return next(s for s in D if s['key'] == key)
def pr(k0, k1, key): s = by(key); return 'precision %.3f &rarr; %.3f, RefSeq matches %s &rarr; %s' % (A(s, k0)['p'], A(s, k1)['p'], f"{A(s, k0)['m']:,}", f"{A(s, k1)['m']:,}")
flx = '; '.join('%s: %s more isoforms, %.1f %% of them on the same strand over an isoform plain FLAIR already has there, %s at a place where it has none' % (s['name'].split()[0].lower(), f"{s['flx']['n']:,}", 100 * s['flx']['same'] / s['flx']['n'], f"{s['flx']['n'] - s['flx']['same']:,}") for s in D)
iqp = '; '.join('%s %s' % (s['name'].split()[0].lower(), pr('IsoQuant', 'IsoQuant_secondary', s['key'])) for s in D)
def marg(k0, k1):   # share of RefSeq matches among the transcripts the switch adds (FLAIR) or removes (IsoQuant), whole sample
    f = lambda s: (A(s, k1)['m'] - A(s, k0)['m']) / (A(s, k1)['n'] - A(s, k0)['n'])
    return ' and '.join('%.1f %% (%s)' % (100 * f(s), s['name'].split()[0].lower()) for s in D), ' and '.join('%.1f %%' % (100 * A(s, k0)['m'] / A(s, k0)['n']) for s in D)
(flm, fl0), (iqm, iq0) = marg('FLAIR', 'FLAIR_paralogs'), marg('IsoQuant', 'IsoQuant_secondary')
html = html.replace('__FLM__', flm).replace('__FL0__', fl0).replace('__IQM__', iqm).replace('__IQ0__', iq0)
html = html.replace('__FLP__', pr('FLAIR', 'FLAIR_paralogs', 'human')).replace('__FLPG__', pr('FLAIR', 'FLAIR_paralogs', 'gorilla')).replace('__FLX__', flx).replace('__IQP__', iqp)
html = html.replace('__DATA__', json.dumps(D)).replace('__FL__', delta('FLAIR', 'FLAIR_paralogs')).replace('__IQ__', delta('IsoQuant', 'IsoQuant_secondary')).replace('__RU__', delta('Rustle_primary', 'Rustle_default'))
open(sys.argv[1], 'w').write(html); print('wrote', sys.argv[1], [s['key'] for s in D])
