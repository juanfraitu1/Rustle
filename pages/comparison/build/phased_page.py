#!/usr/bin/env python3
"""The phasing page (rows 2568, 2574, 2577) from ../tables/phased/{results,one_copy,recall}.json, then the wording edits of src/phased_text.json.
phased_build.py imports `page` and gives it the look of the comparison tab. results.json is written by ../jobs/phased/collect.py."""
import json, os, html
D = os.path.dirname(os.path.abspath(__file__)); TB = D + '/../tables/phased'; J = json.load(open(TB + '/results.json'))
T = [('R', 'Rustle'), ('F', 'FLAIR2'), ('I', 'IsoPhase'), ('H', 'HapIso')]; NAME = dict(T)
e = html.escape; n = lambda x: f'{x:,}'
def P(a): return a and a['judged'] and a['het'] / a['judged']
def Rc(a): return a and a['truth'] and a['found'] / a['truth']
def Wr(a): return a and a['side_total'] and a['wrong'] / a['side_total']
def f3(x): return '–' if x is None else f'{x:.3f}'


def bars(title, rows, cap, fmt=f3, top=1.0):
    """rows = [(arm, value or None, detail)]"""
    h = f'<div class="chart"><h3>{e(title)}</h3>'
    for a, v, d in rows:
        w = 0 if not v else max(0.4, 100 * v / top)
        h += (f'<div class="row" title="{e(NAME[a])}: {e(d)}"><span class="lab"><i class="sw {a}"></i>{NAME[a]}</span>'
              f'<span class="bar"><i class="{a}" style="width:{w:.1f}%"></i></span><em>{fmt(v) if v is not None else "–"}</em><small>{e(d)}</small></div>')
    return h + f'<p class="cap">{cap}</p></div>'


def setbars(s, arms='RFIH'):
    S = J['sets'][s]; A = [a for a in arms]
    d = lambda a, k1, k2: ('still running' if a == 'I' else 'no output') if not S[a] else f'{n(S[a][k1])} of {n(S[a][k2])}'
    return ('<div class="pair">' + bars('Claims that are real heterozygous sites', [(a, P(S[a]), d(a, 'het', 'judged')) for a in A], 'Heterozygous in the parents ÷ judged heterozygous claims.')
            + bars("Parents' heterozygous sites found", [(a, Rc(S[a]), d(a, 'found', 'truth')) for a in A], 'Found as a phased claim ÷ heterozygous substitutions in the callable spans of these genes.') + '</div>')


def cell(g, a):
    c = g[a]
    if a == 'H' and g['hapiso'] not in ('phased', 'sites, haplotypes not lined up', 'no heterozygous site'): return f'<td class="n mute">{e(g["hapiso"])}</td>'
    if c is None or (g['sample'] == 'hg' and not J['sets'][g['set']][a]): return '<td class="n mute">–</td>'
    if a == 'I' and J['scope']['chromosomes'] == 20 and g['chrom'] in ('chr11', 'chr14'): return '<td class="n mute">not run</td>'
    if g['sample'] == 'hg':
        bad = c['claims'] - c['heterozygous'] - c['not_judged']
        flag = ' <span class="mute">(' + str(c['flags']) + ' flagged)</span>' if a == 'R' and c['flags'] and not c['claims'] else ''
        return f'<td class="n" title="{c["heterozygous"]} heterozygous in the parents, {bad} not, {c["not_judged"]} not judged; {c["found"]} of the {g.get("truth", 0)} truth sites found"><b>{c["heterozygous"]}</b>{" + <span class=bad>" + str(bad) + "</span>" if bad else ""}{flag}</td>'
    return f'<td class="n">{"<span class=bad>" + str(c["claims"]) + "</span>" if c["claims"] else "0"}</td>'


def gtable(s, truth=True):
    gs = [g for g in J['genes'] if g['set'] == s]
    h = '<div class="scroll"><table><tr><th>Gene</th><th>Place</th><th class="n">Reads</th>' + ('<th class="n">Truth sites</th>' if truth else '') + ''.join(f'<th class="n"><i class="sw {a}"></i>{l}</th>' for a, l in T) + '</tr>'
    for g in sorted(gs, key=lambda g: (g['family'], -g.get('truth', 0), g['chrom'], g['start'])):
        nm = g['name'] + (f' <span class="mute">({e(g["family"])})</span>' if g['family'] != '.' and not g['name'].startswith(g['family']) else '')
        h += f'<tr><td title="{e(g["names"])}">{nm}</td><td class="mute">{g["chrom"]}:{g["start"] / 1e6:.2f} Mb</td><td class="n">{g["reads"]}</td>' + (f'<td class="n">{g.get("truth", 0)}</td>' if truth else '') + ''.join(cell(g, a) for a, _ in T) + '</tr>'
    return h + '</table></div>'


def hapl(s):
    S = J['sets'][s]; top = max([x['claims'] / x['genes'] for x in S.values() if x] + [0.01])
    return bars('False heterozygous claims per gene', [(a, S[a] and S[a]['claims'] / S[a]['genes'], 'no output' if not S[a] else f'{S[a]["claims"]} claims, in {S[a]["genes_with_claim"]} of {S[a]["genes"]} genes') for a, _ in T],
                'One X and one Y in a male: no site can be heterozygous, so every claim is false.', fmt=lambda v: f'{v:.2f}', top=top)


W = J['whole']; R, F, I = W['R'], W['F'], W['I']; S = J['sets']; sc = J['scope']
pool = lambda a, sets, k: sum((S[s][a] or {}).get(k, 0) for s in sets)
pp = {a: (pool(a, ('S1', 'S2'), 'het') / pool(a, ('S1', 'S2'), 'judged') if pool(a, ('S1', 'S2'), 'judged') else None, pool(a, ('S1', 'S2'), 'judged')) for a in 'RFIH'}
hp = {a: (None if any(S[s][a] is None for s in ('S3', 'S4', 'S4b')) else pool(a, ('S3', 'S4', 'S4b'), 'claims') / pool(a, ('S3', 'S4', 'S4b'), 'genes')) for a in 'RFIH'}
hp12 = {a: (None if any(S[s][a] is None for s in ('S3', 'S4')) else pool(a, ('S3', 'S4'), 'claims') / pool(a, ('S3', 'S4'), 'genes')) for a in 'RFIH'}
ok = lambda b: '<td class="ok">holds</td>' if b else '<td class="no">fails</td>'
verd = []
if I:
    verd += [('C1', 'Whole sample: Rustle precision − IsoPhase precision ≥ 0.02', f'{P(R):.3f} − {P(I):.3f} = {P(R) - P(I):+.3f}', P(R) - P(I) >= 0.02),
             ('C2', 'Whole sample: Rustle recall − IsoPhase recall ≥ 0.05', f'{Rc(R):.3f} − {Rc(I):.3f} = {Rc(R) - Rc(I):+.3f}', Rc(R) - Rc(I) >= 0.05)]
d1 = [(a, pp[a]) for a in 'FIH' if pp[a][1] >= 20]
if pp['R'][0] is not None and d1:
    verd.append(('D1', 'Family + heterozygous genes pooled: Rustle precision ≥ each other tool − 0.01', f'Rustle {pp["R"][0]:.3f}; ' + ', '.join(f'{NAME[a]} {v[0]:.3f}' for a, v in d1), all(pp['R'][0] >= v[0] - 0.01 for _, v in d1)))
if all(hp12[a] is not None for a in 'RFIH'):
    verd.append(('D2', 'One-copy genes pooled (as pre-registered: 31 genes): Rustle claims per gene ≤ each other tool', ', '.join(f'{NAME[a]} {hp12[a]:.2f}' for a in 'RFIH'), all(hp12['R'] <= hp12[a] for a in 'FIH')))
J['verdicts'] = [(k, t, v, bool(b)) for k, t, v, b in verd]
ip = J['isophase'].get('whole', {}); hs = J['hapiso']
tile = lambda cls, big, txt, sm: f'<div class="fig {cls}"><b>{big}</b><span>{txt}</span><small>{sm}</small></div>'

whole = ('<div class="figs">' + tile('key', f3(P(R)), "of Rustle's phased sites are real heterozygous variants", f'FLAIR2 {f3(P(F))} · IsoPhase {f3(P(I))}')
         + tile('', f3(Rc(R)), "of the parents' heterozygous sites found by Rustle", f'FLAIR2 {f3(Rc(F))} · IsoPhase {f3(Rc(I))}')
         + tile('', n(R['wrong']), f'Rustle sites on the wrong haplotype, of {n(R["side_total"])}', f'FLAIR2 {n(F["wrong"])} of {n(F["side_total"])}' + (f' · IsoPhase {n(I["wrong"])} of {n(I["side_total"])}' if I else '')) + '</div><div class="trio">'
         + bars('Precision', [(a, P(W[a]), f'{n(W[a]["het"])} of {n(W[a]["judged"])}' if W[a] else 'still running') for a in 'RFI'], 'Phased sites that are heterozygous in the parents.')
         + bars('Recall', [(a, Rc(W[a]), f'{n(W[a]["found"])} of {n(W[a]["truth"])}' if W[a] else 'still running') for a in 'RFI'], "Parents' heterozygous substitutions found as a phased site.")
         + bars('Wrong haplotype, per 1,000 sites', [(a, W[a] and 1000 * Wr(W[a]), f'{n(W[a]["wrong"])} of {n(W[a]["side_total"])}' if W[a] else 'still running') for a in 'RFI'], 'Sites placed on the other parent, in blocks of two or more. Fewer is better; the bars end at the largest value, not at 1,000.', fmt=lambda v: f'{v:.1f}', top=max(1000 * (Wr(W[a]) or 0) for a in 'RFI') or 1)
         + '</div>')
out_rows = [('Transcript models', 'its own assembly', 'its own assembly', 'its own collapse step', 'none'),
            ('Sequence per haplotype (FASTA)', 'yes', 'yes', 'no', 'no'), ('Transcripts per haplotype (GTF)', 'yes', 'no (BED of isoform × phase set)', 'no', 'no'),
            ('Phased VCF', 'yes, with a class per site', 'yes (longshot)', 'yes, per isoform', 'no (text file)'), ('Variant caller', 'built in', 'outside tool', 'built in', 'built in'),
            ('RNA editing kept apart', 'yes', 'no', 'no', 'no'), ('Runs on a whole sample', 'yes', 'yes', 'yes, loci of ≥ 40 reads', 'one gene per run'),
            ('Copies of a gene family', 'own class, not called alleles', 'not treated', 'not treated', 'not treated')]
tools = '<div class="scroll"><table><tr><th></th>' + ''.join(f'<th><i class="sw {a}"></i>{l}</th>' for a, l in T) + '</tr>' + ''.join('<tr><td><b>' + r[0] + '</b></td>' + ''.join(f'<td class="{"mute" if c.startswith("no") else ""}">{c}</td>' for c in r[1:]) + '</tr>' for r in out_rows) + '</table></div>'
tools += '<div class="pair"><div><h3>IsoPhase on the autosomes it finished</h3><table>' + ''.join(f'<tr><td>{e(k)}</td><td class="n">{n(v)}</td></tr>' for k, v in ip.items()) + '</table></div><div><h3>HapIso on the 79 panel genes</h3><table>' + ''.join(f'<tr><td>{e(k)}</td><td class="n">{v}</td></tr>' for k, v in sorted(hs.items(), key=lambda x: -x[1])) + '</table><p class="cap">At most 2,000 reads and 2 hours per gene. “no site” = the program stops when it finds no candidate site.</p></div></div>'
method = ('<div class="scroll"><table><tr><th>Bar</th><th>Fixed before the runs</th><th>Result</th><th></th></tr>' + ''.join(f'<tr><td><b>{k}</b></td><td>{e(t)}</td><td>{e(v)}</td>{ok(b)}</tr>' for k, t, v, b in verd if k != 'D2') + '</table></div>'
          '<ul><li><b>Sample.</b> HG03050, a lymphoblastoid line with trio-phased parental assemblies: 22,570,625 primary long RNA reads on chr1–22, the same reads for every tool. Rustle and FLAIR2 are the frozen runs of register row 2501.</li>'
          '<li><b>Truth.</b> A site is real when exactly one parent assembly carries the changed base. Sites are judged inside Rustle’s callable spans, for every tool.</li>'
          '<li><b>FLAIR2</b> = longshot variants and phase sets, the input FLAIR2 attaches to isoforms. <b>IsoPhase</b> = cDNA_Cupcake 29.0.0, defaults, loci of ≥ 40 reads. <b>HapIso</b> = the 2017 code with two one-line fixes so that it runs on current libraries.</li>'
          '<li><b>Gene panel.</b> Chosen from annotation, read counts and the parents only: named family genes (NPIP, GOLGA8, GOLGA6L), HLA genes and the 20 genes with most heterozygous sites.</li>'
          '<li><b>IsoPhase scope.</b> ' + ('All 22 autosomes.' if sc['chromosomes'] == 22 else 'Its collapse step did not finish on chr11 and chr14 (one process each at full load for over 4 hours; chr14 holds the immunoglobulin heavy-chain locus). The whole-sample tab leaves both out for every tool.') + '</li>'
          '<li><b>Limits.</b> The callable spans are Rustle’s own. HapIso saw at most 2,000 reads per gene. Family genes where Rustle abstains are not in the family set.</li></ul>')
W22 = J['whole22']; at = J.get('attempted')
scope_note = '' if sc['chromosomes'] == 22 else (f'<p class="cap">20 of 22 autosomes. IsoPhase’s first step did not finish on chr11 and chr14 within 4 hours, so all three tools are judged without them. On all 22, Rustle is {f3(P(W22["R"]))} / {f3(Rc(W22["R"]))} and FLAIR2 {f3(P(W22["F"]))} / {f3(Rc(W22["F"]))} (precision / recall).</p>')
if at: scope_note += f'<p class="cap">IsoPhase only tries loci with at least 40 reads. Inside the {n(at["loci"])} loci it tried, recall is Rustle {at["R"]["found"] / at["R"]["truth"]:.3f}, FLAIR2 {at["F"]["found"] / at["F"]["truth"]:.3f}, IsoPhase {at["I"]["found"] / at["I"]["truth"]:.3f}.</p>'
if I: scope_note += f'<p class="cap">False phased sites that are A→G or T→C, the mark of RNA editing: Rustle {n(R["ag"])} of {n(R["neither"])}, FLAIR2 {n(F["ag"])} of {n(F["neither"])}, IsoPhase {n(I["ag"])} of {n(I["neither"])}.</p>'
# ---- row 2574 follow-up: one-copy regions named, unlinked sites as a second tier ----
X = json.load(open(TB + '/one_copy.json')); tr = X['tier']; xs = X['samples']
fr = lambda a: a[0] / a[1]
both = [tr['pass'][0] + tr['lone'][0], tr['pass'][1] + tr['lone'][1]]; rec2 = (tr['found_pass'] + tr['found_lone']) / tr['truth']
held = ', '.join(f'{k} {fr(v["lone"]):.2f}' for k, v in tr['held'].items())
tier_html = ('<h2>Follow-up: Rustle’s unlinked sites as a second tier</h2>'
             '<div class="figs">' + tile('key', f'{rec2:.3f}', 'of the parents’ heterozygous sites found when unlinked sites count as “heterozygous, not phased”', f'phased sites alone {tr["found_pass"] / tr["truth"]:.3f}')
             + tile('', f'{fr(both):.3f}', 'of the sites of both tiers are real', f'{n(both[0])} of {n(both[1])} · phased alone {fr(tr["pass"]):.3f}')
             + tile('', f'{fr(tr["lone"]):.3f}', 'of the unlinked sites alone are real', f'{n(tr["lone"][0])} of {n(tr["lone"][1])}') + '</div>'
             f'<p class="cap">An unlinked site has two bases but no second site on the same reads to confirm it, so it cannot be placed on a haplotype. No new rule: these sites were already in Rustle’s VCF under the label <code>lone</code>. Checked on five other samples, the unlinked sites are real at {held}.</p>')
def onerow(k):
    v = xs[k]; b = v['labels']['base']; o = v['labels']['one']
    return (f'<tr><td>{e(v["name"])}</td><td class="n">{b.get("PASS", 0)}</td><td class="n">{b.get("lone", 0)}</td><td class="n ok">{o.get("PASS", 0) + o.get("lone", 0)}</td>'
            + ''.join(f'<td class="n">{n(v[a])}</td>' if a in v else '<td class="n mute">not run</td>' for a in 'FI') + '</tr>')
tot = lambda q: sum(v[q] for v in xs.values())
one_html = ('<h2>Follow-up: Rustle told which regions have one copy</h2>'
            '<div class="scroll"><table><tr><th>Whole chrX + chrY outside the pseudoautosomal regions</th><th class="n"><i class="sw R"></i>Rustle before: phased</th><th class="n"><i class="sw R"></i>Rustle before: unlinked</th><th class="n"><i class="sw R"></i>Rustle, regions named</th><th class="n"><i class="sw F"></i>FLAIR2</th><th class="n"><i class="sw I"></i>IsoPhase</th></tr>'
            + ''.join(onerow(k) for k in ('hg', 'h2', 'a1')) + '</table></div>'
            '<p class="cap">Heterozygous claims; every one is false in a male. With the new switch Rustle labels these sites <code>onecopy</code> and claims none. FLAIR2 and IsoPhase counted inside Rustle’s callable spans.</p>'
            f'<p class="cap"><b>What the relabelled sites are.</b> Not differences between gene copies: the changed base sits at another place of the genome for {tot("linked_explained") + tot("unlinked_explained")} of {tot("sites")} sites, against {tot("linked_control") + tot("unlinked_control")} for a random base. In testis {xs["a1"]["ag"]} of {xs["a1"]["sites"]} are A→G or T→C: RNA editing in blocks that the editing rule does not name.</p>'
            '<p class="cap"><b>Y ampliconic genes stay silent.</b> Reads there fit several identical copies equally well (mapping quality 0), and the haplotypes stage needs 20 uniquely placed reads per gene. Of the 12 genes below, one more reaches that when family genes are let in, and it shows no site.</p>')
follow = ('<h2>Follow-up bars (register rows 2574 and 2576)</h2><div class="scroll"><table><tr><th>Bar</th><th>Fixed before the runs</th><th>Result</th><th></th></tr>'
          + ''.join(f'<tr><td><b>{k}</b></td><td>{e(t)}</td><td>{e(v)}</td>{ok(b) if b is not None else "<td class=mute>undetermined</td>"}</tr>' for k, t, v, b in [
              ('B1', 'Unlinked sites real ≥ 0.85 in each of five other samples', held, all(fr(v['lone']) >= 0.85 for v in tr['held'].values())),
              ('B2', 'Both tiers pooled ≥ 0.95 in each of the five', ', '.join(f'{k} {(v["lone"][0] + v["pass"][0]) / (v["lone"][1] + v["pass"][1]):.3f}' for k, v in tr['held'].items()), all((v['lone'][0] + v['pass'][0]) / (v['lone'][1] + v['pass'][1]) >= 0.95 for v in tr['held'].values()))])
          + '<tr><td><b>E1</b></td><td>New rule against false sites (a phased A→G site beside editing-labelled sites is editing): false phased sites fall ≥ 10 % in 4 of 5 other samples</td><td>HG002 −18 %, bonobo −12 %, gorilla −7 %, orangutans −4 % and −6 %</td><td class="no">fails</td></tr>'
          + '<tr><td><b>E3</b></td><td>The sites that rule removes are real in ≤ 0.60 of cases in 4 of 5</td><td>HG002 0.52, bonobo 0.48, gorilla 0.78, orangutans 0.84 and 0.76</td><td class="no">fails</td></tr>'
          + '</table></div><p class="cap">On HG002 the unlinked sites are 0.86 and 0.84 in its two chromosome groups, 0.85 together.</p><p class="cap"><b>Fewer errors (register row 2576).</b> Of Rustle’s 802 false phased sites on this sample, 580 sit inside blocks whose other sites are real, so no block rule can name them. The one site rule with a signal removes a quarter of the errors here and on HG002, but on gorilla and orangutan it removes mostly real sites, so it is not built. A tab on chrX and chrY of a male was removed: one copy each, so every heterozygous claim there is false for every tool.</p>')
# ---- row 2577 follow-up: opt-in sensitive settings ----
S7 = json.load(open(TB + '/recall.json')); d7 = S7['rows'][0]
sens_html = ('<h2>Follow-up: more of the real sites, as an opt-in setting</h2>'
             '<div class="figs">' + tile('key', f'{d7[2]:.3f}', 'of the parents’ heterozygous sites phased with the sensitive setting', f'default {d7[1]:.3f}')
             + tile('', f'{d7[4]:.3f}', 'of its phased sites are real', f'default {d7[3]:.3f}')
             + tile('', f'{d7[6]:.3f}', 'of the sites it adds are real', f'{n(int(d7[5]))} added sites') + '</div>'
             '<div class="scroll"><table><tr><th>Sample</th><th class="n">Found, default</th><th class="n">Found, sensitive</th><th class="n">Real, default</th><th class="n">Real, sensitive</th><th class="n">Added sites real</th></tr>'
             + ''.join(f'<tr><td>{e(r[0])}</td><td class="n">{r[1]:.3f}</td><td class="n"><b>{r[2]:.3f}</b></td><td class="n">{r[3]:.3f}</td><td class="n"><b>{r[4]:.3f}</b></td><td class="n">{r[6]:.3f}</td></tr>' for r in S7['rows'])
             + '</table></div><p class="cap">The setting (<code>RUSTLE_HAP_SENSITIVE=1</code>) asks for the changed base on 4 reads instead of 5 and on 0.15–0.85 of the reads instead of 0.2–0.8, and keeps a second block of a gene when it is clean. It finds 3 to 7 more sites in 100 and loses up to 1 in 100 of precision. The first row counts all 22 autosomes of this sample, so its default differs in the third decimal from the chart above. It stays off by default: its bars, fixed before the runs on the other five samples, failed (Method tab).</p>'
             '<h3>Real sites with no call: 12 in 100 on this sample</h3><div class="scroll"><table><tr><th>Of the real sites with no call at all</th><th class="n">Share</th></tr>'
             + ''.join(f'<tr><td>{e(k)}</td><td class="n">{v:.2f}</td></tr>' for k, v in S7['missed'])
             + '</table></div><p class="cap">Three in four of these sites have too few reads of one of the two bases. No rule recovers them from these reads; only more reads would.</p>')
sens_html += ('<h2>Follow-up: reading all the reads of deep genes</h2>'
              '<div class="figs">' + tile('key', f'{S7["both"][0][2]:.3f}', 'of the parents’ heterozygous sites phased with the higher read cap and the sensitive setting together', f'default {S7["both"][0][1]:.3f} · cap alone {S7["cap"][0][2]:.3f}')
              + tile('', f'{S7["cap"][0][4]:.3f}', 'of the phased sites are real with the higher cap alone', f'default {S7["cap"][0][3]:.3f}')
              + tile('', f'{S7["cap"][0][6]:.3f}', 'of the sites the higher cap adds are real', f'{n(int(S7["cap"][0][5]))} added sites') + '</div>'
              '<div class="scroll"><table><tr><th>Sample</th><th class="n">Found, default</th><th class="n">Found, cap 20,000</th><th class="n">Real, default</th><th class="n">Real, cap 20,000</th><th class="n">Found, cap + sensitive</th><th class="n">Real, cap + sensitive</th></tr>'
              + ''.join(f'<tr><td>{e(c[0])}</td><td class="n">{c[1]:.3f}</td><td class="n"><b>{c[2]:.3f}</b></td><td class="n">{c[3]:.3f}</td><td class="n"><b>{c[4]:.3f}</b></td><td class="n">{b[2]:.3f}</td><td class="n">{b[4]:.3f}</td></tr>' for c, b in zip(S7['cap'], S7['both']))
              + '</table></div><p class="cap">Rustle reads at most 2,000 reads of a gene and samples deeper genes down, which costs their thinly covered sites. About half of the real sites that pass every threshold and still get no call are lost this way. Reading up to 20,000 (<code>RUSTLE_HAP_CAP=20000</code>) finds more sites on all six samples at the same precision, and all three of its bars hold (Method tab). It is opt-in until the default is decided. Judged inside the regions the default run covers; the extra sites a deeper run writes outside them are not judged.</p>')
follow_cap = ('<tr><td><b>R1</b></td><td>Cap 20,000 finds ≥ 0.005 more of the real sites in 4 of 5 other samples</td><td>0.038, 0.007, 0.005, 0.021, 0.008</td><td class="ok">holds</td></tr>'
              '<tr><td><b>R2</b></td><td>The sites it adds are real ≥ 0.93 in 4 of 5</td><td>0.937, 0.960, 0.993, 0.926, 0.956</td><td class="ok">holds</td></tr>'
              '<tr><td><b>R3</b></td><td>Precision falls ≤ 0.002 in each</td><td>0.002 at most</td><td class="ok">holds</td></tr></table></div>')
follow += ('<h2>Recall bars (register row 2577)</h2><div class="scroll"><table><tr><th>Bar</th><th>Fixed before the runs</th><th>Result</th><th></th></tr>'
           '<tr><td><b>T1</b></td><td>Sites of a clean second block are real ≥ 0.93 in 4 of 5 other samples</td><td>HG002 0.949, gorilla 0.848, Sumatran orangutan 0.866, bonobo 0.962, Bornean orangutan 0.955</td><td class="no">fails</td></tr>'
           '<tr><td><b>T2</b></td><td>That rule finds ≥ 0.015 more of the real sites in 4 of 5</td><td>0.021, 0.007, 0.004, 0.028, 0.029</td><td class="no">fails</td></tr>'
           '<tr><td><b>T3</b></td><td>Precision falls ≤ 0.003 in each</td><td>0.001 at most</td><td class="ok">holds</td></tr>'
           '<tr><td><b>M1</b></td><td>Lower thresholds find ≥ 0.015 more of the real sites in 4 of 5</td><td>0.029 to 0.033 in all five</td><td class="ok">holds</td></tr>'
           '<tr><td><b>M2</b></td><td>The sites they add are real ≥ 0.85 in 4 of 5</td><td>0.828, 0.860, 0.924, 0.827, 0.920</td><td class="no">fails</td></tr>'
           '<tr><td><b>M3</b></td><td>Precision falls ≤ 0.005 in each</td><td>HG002 0.008, bonobo 0.007, others ≤ 0.005</td><td class="no">fails</td></tr>' + follow_cap)
tabs = [('whole', 'Whole sample', f'<h2>Rustle, FLAIR2 and IsoPhase on the same {n(sc["reads"])} reads</h2>' + whole + scope_note + tier_html + sens_html),
        ('panel', 'Gene panel', '<h2>Family genes: NPIP, GOLGA8, GOLGA6L</h2>' + setbars('S1') + gtable('S1') + '<h2>Genes with many real heterozygous sites, HLA included</h2>' + setbars('S2') + gtable('S2')
         + '<p class="cap">Cells: claims that are heterozygous in the parents, <span class="bad">+ claims that are not</span>. Hover a cell for the full count.</p>'),
        ('tools', 'What each tool writes', '<h2>Only Rustle and FLAIR2 write a sequence per haplotype</h2>' + tools),
        ('method', 'Method and bars', '<h2>Pre-registered bars</h2>' + method + follow)]
page = '''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Phased transcript tools compared</title>
<meta name="claude:search" content="Comparison of four tools that phase long RNA reads into haplotypes: Rustle, FLAIR2 with longshot, IsoPhase and HapIso. Four tabs: precision, recall and wrong-haplotype rate on a whole human sample judged against the parents' assemblies, a gene panel of family genes and highly heterozygous genes, what each tool writes, and the pre-registered bars. A benchmark report with bar charts and tables.">
<link rel="preconnect" href="https://fonts.googleapis.com"><link href="https://fonts.googleapis.com/css2?family=Manrope:wght@400;600;700;800&display=swap" rel="stylesheet">
<style>
/* layout: tab bar on top, one view per tab; bars are rows of label / track / value; tool colour = series slot */
:root{--bg:#ffffff;--ink:#191919;--mute:#666666;--rule:#dfe3e7;--track:#f0f2f4;--bad:#b3261e;--key:#ffd84a;--R:#257de0;--F:#f47230;--I:#00b894;--H:#f2a600}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){color-scheme:dark;--bg:#191919;--ink:#efefef;--mute:#9c9c9c;--rule:#34383c;--track:#24282c;--bad:#ff8a80;--R:#338ced;--F:#e76624;--I:#00a888;--H:#d28e05}}
:root[data-theme="dark"]{color-scheme:dark;--bg:#191919;--ink:#efefef;--mute:#9c9c9c;--rule:#34383c;--track:#24282c;--bad:#ff8a80;--R:#338ced;--F:#e76624;--I:#00a888;--H:#d28e05}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.5 Manrope,system-ui,sans-serif}
header,main{max-width:1180px;margin:0 auto;padding:0 max(4vw,16px)}
h1{font-size:clamp(26px,3.6vw,38px);line-height:1.1;font-weight:800;margin:26px 0 6px;text-wrap:balance}
.lede{color:var(--mute);margin:0 0 14px;max-width:70ch}
nav{display:flex;flex-wrap:wrap;gap:4px;border-bottom:1px solid var(--rule)}
nav a{font-weight:700;color:var(--mute);text-decoration:none;padding:10px 14px;border-bottom:3px solid transparent}
nav a[aria-current=page]{color:var(--ink);border-bottom-color:var(--ink)}nav a:focus-visible{outline:2px solid var(--R)}
section{display:none;padding:8px 0 48px}section.on{display:block}
h2{font-size:clamp(19px,2.2vw,24px);font-weight:800;margin:30px 0 10px;text-wrap:balance}h3{font-size:16px;margin:0 0 8px}
.figs{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,230px),1fr));gap:14px;margin:8px 0 22px}
.fig{padding:16px 18px;border-top:2px solid var(--ink)}.fig.key{background:var(--key);color:#191919;border-top-color:#191919}
.fig b{display:block;font-size:clamp(32px,4vw,44px);line-height:1;font-weight:800}.fig span{display:block;margin-top:8px;font-size:15px}.fig small{display:block;margin-top:4px;font-size:14px;opacity:.78}
.trio{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,320px),1fr));gap:26px 36px}.pair{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,400px),1fr));gap:22px 40px;margin-bottom:14px}
.row{display:grid;grid-template-columns:6.4em minmax(0,1fr) 3.4em;align-items:center;column-gap:10px;margin:8px 0;font-size:15px}
.row small{grid-column:2/4;color:var(--mute);font-size:13px}.lab{white-space:nowrap}
.bar{height:18px;background:var(--track);border-radius:0 4px 4px 0;overflow:hidden}.bar i{display:block;height:100%;border-radius:0 4px 4px 0}
i.R{background:var(--R)}i.F{background:var(--F)}i.I{background:var(--I)}i.H{background:var(--H)}
.sw{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:6px}
.row em{font-style:normal;font-weight:700;text-align:right;font-variant-numeric:tabular-nums}
.pend{border-left:4px solid var(--H);padding:8px 12px;background:var(--track);max-width:78ch;margin:0 0 14px}
.cap{font-size:14px;color:var(--mute);margin:6px 0 0;max-width:70ch}
.scroll{overflow-x:auto;margin:10px 0 6px}table{border-collapse:collapse;width:100%;font-size:14.5px;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:7px 12px 7px 0;border-bottom:1px solid var(--rule);vertical-align:top}th{color:var(--mute);font-size:13.5px;white-space:nowrap}
.n{text-align:right}.mute{color:var(--mute)}.bad{color:var(--bad);font-weight:700}.ok{font-weight:800}.no{font-weight:800;color:var(--bad)}
ul{padding-left:20px;max-width:78ch}li{margin:7px 0}
</style></head><body>
<header><h1>Phasing long RNA reads: Rustle, FLAIR2, IsoPhase, HapIso</h1>
<p class="lede">One fresh human sample with both parents assembled. Every tool reads the same primary alignments.</p>''' + ('' if I else '<p class="pend"><b>IsoPhase is still running on the autosomes.</b> Its whole-sample and gene-panel numbers are missing here and will be added; its one-copy chromosome numbers are final.</p>') + '''
<nav aria-label="Analysis">''' + ''.join(f'<a href="#{k}" data-t="{k}">{l}</a>' for k, l, _ in tabs) + '</nav></header>\n<main>' + ''.join(f'\n<section id="v-{k}">{b}</section>' for k, _, b in tabs) + '''
</main>
<script>
const ids=[...document.querySelectorAll("nav a")].map(a=>a.dataset.t);
function show(){const t=ids.includes(location.hash.slice(1))?location.hash.slice(1):ids[0];
  for(const k of ids)document.getElementById("v-"+k).classList.toggle("on",k==t);
  document.querySelectorAll("nav a").forEach(a=>a.dataset.t==t?a.setAttribute("aria-current","page"):a.removeAttribute("aria-current"))}
addEventListener("hashchange",show);show();
</script></body></html>
'''
pos = 0
for a, b in json.load(open(D + '/src/phased_text.json')):   # wording cut or added by hand after the generator: [old text, new text], in page order
    k = page.index(a, pos); page = page[:k] + b + page[k + len(a):]; pos = k + len(b)

