#!/usr/bin/env python3
"""gen5.py PAGE.html: the spike-ins Rustle does not report (cause, which other tool reports each) and the decisions table. Run after gen4.py, before tabs.py.
Numbers are typed in from: row 2220 (docs/PREREG_sirv_missing_2026-12-08.md; found-by = chains of r1817_transfer_rerun/es tool GTFs and es.bambu.default.gtf
on the SIRV contigs, curve.load) and register rows 1793, 1800, 1811, 1845, 1848, 1850."""
import re, sys
RET = 'Retained-intron filter: it looks like a longer transcript with one intron left unspliced, and that one has over 10 times its reads'
SUB = 'Sub-chain rule: its introns are a contiguous part of a longer transcript that has far more reads'
MISS = [('SIRV107', 'Junction gate: both of its introns have non-canonical splice sites; 29 reads carry it', 'StringTie, FLAIR'),
        ('SIRV204', 'End-exon rule (default since 15 Dec): the retained-intron filter drops it and the read-end rule used to keep it back; the new rule gave 6 of its reads a short exon at their far end, so their ends moved and the read-end rule no longer keeps it; 19 reads carry it', 'FLAIR'),
        ('SIRV511', 'Junction snap: a transcript whose junction lies within 10 bp of its own is reported instead; 392 reads carry it', ''),
        ('SIRV303', 'Final filter layers: assembled in the first pass, then removed as a part of a longer transcript; its start lies inside an exon of that one, so the read-end rule does not apply; 716 reads carry it', '')]
assert len(MISS) == 4 and sum(1 for m in MISS if m[2]) == 2
DEC = [('Count every read, require two', 'A transcript needs two reads; reads at identical coordinates are no longer merged into one before counting.', '+0.005 to +0.056', '1.0% to 8.5%', '12 datasets', 1850),
       ('Drop rare isoforms', 'A transcript under 2% of its gene\'s reads is not reported.', '+0.028 to +0.110', '2.2% to 7.1%', '2 apes, fly, mouse sim, mouse ES', 1793),
       ('Sub-chain collapse', 'A transcript whose introns are a contiguous part of a much better supported longer one is treated as a truncated copy of it.', '+0.043 to +0.128', '1.4% to 9.8%', 'same five, at the stricter ratio 0.7 of that date', 1793),
       ('Strict junction gate', 'Every intron must have a known splice-site motif, however many reads show it.', '+0.012 to +0.069', '0.0% to 0.6%', 'same five', 1793),
       ('Junction snap', 'An intron within 10 bp of a much better supported one is moved onto it (read errors near splice sites).', '+0.000 to +0.074', '0.0% to 0.1%', 'same five; then zebrafish 0.738 to 0.793, mouse heart 0.553 to 0.557', '1793, 1800'),
       ('Junction replacement at 20x', 'A shifted splice site with a twentieth of its neighbour\'s reads is replaced by the neighbour.', 'up on all twelve (mouse ES 0.347 to 0.367)', '0.15% to 0.43%', '12 datasets', 1845),
       ('Retained-intron filter', 'A transcript that is another one with an intron left in, at a tenth of its reads, is dropped.', '+0.000 to +0.030', '0.3% to 2.4%', 'same five; again on 8 Dec: real libraries -0.005 to -0.024 without it', '1793, 2220'),
       ('Spliced share', 'A single-exon transcript inside a spliced gene needs 5% of the reads there.', 'up or level on twelve', '0.08% to 0.67%', '12 datasets', 1848),
       ('No joining of partial reads', 'Extending assembled fragments into longer transcripts (transfrag extension) is switched off.', 'extension added 7 or more wrong per correct transcript', 'under 0.4% lost by leaving it off', '5 non-primate datasets (it helps on the two apes: +2.5%, +3.6%)', 1811)]
esc = lambda s: s.replace('&', '&amp;')
missfig = ('<!--MISS--><figure class="card"><div class="plot"><h3>The 4 spike-ins Rustle does not report: 2 are reported by other tools, 2 by none</h3></div><div class="scroll"><table class="wt"><thead><tr><th>Spike-in</th><th>Why Rustle does not report it</th><th>Reported by</th></tr></thead><tbody>'
           + ''.join(f'<tr><td class="m">{a}</td><td>{esc(b)}</td><td>{c or "<span class=mu>no tool</span>"}</td></tr>' for a, b, c in MISS) + '</tbody></table></div>'
           '<figcaption>First cause per spike-in, found by tracing its reads through the assembler. Of the 4, StringTie reports one (SIRV107), FLAIR two (SIRV107, SIRV204) and IsoQuant none. '
           'The other way round, of the 56 Rustle reports, StringTie lacks 22, IsoQuant 17 and FLAIR 10; three are found by Rustle alone. The default of 15 Dec swapped one: SIRV503 (on 14 Dec missing, one read) is found, SIRV204 is lost. The one false transcript Rustle reports is a 15-intron chain on SIRV5 whose first splice site lies 6 bases from the true one. '
           'On 8 Dec twelve were missing. Eight came back with the read-end rules of 9 and 10 Dec: a shorter transcript, or one with a retained intron, is kept when its own reads start and end together (4 had been lost to the retained-intron filter, 3 to the sub-chain rule, 1 to the final layers). On real libraries those rules cost at most 0.003 precision. Rules tried for the remaining four (non-canonical sites, a wider junction window, the median start) failed on cost or added false spike-ins.</figcaption></figure><!--/MISS-->')
whyfig = ('<!--WHY--><figure class="card" data-why><div class="plot"><h3>Which decisions give the precision: several small rules on read evidence, each measured by switching it off</h3></div><div class="scroll"><table class="wt"><thead><tr><th style="width:42%">Decision</th><th>Precision it adds</th><th>Correct transcripts it costs</th><th>Measured on</th></tr></thead><tbody>'
          + ''.join(f'<tr><td><b>{a}</b><br><span class="mu">{esc(b)}</span></td><td>{c}</td><td>{d}</td><td>{e} <span class="mu">· row {r}</span></td></tr>' for a, b, c, d, e, r in DEC) + '</tbody></table></div>'
          '<figcaption>Each line is one rule of the assembler, measured by running with and without it and counting correct and wrong transcripts (distinct multi-exon intron chains). No single decision explains the result; the largest steps are counting every read, the rare-isoform cut and the sub-chain collapse, and the cheapest are the two junction rules. '
          'One process decision sits behind the table: on 18 Nov every rule was switched off in turn on fly, mouse and spike-in data that had played no part in tuning; the two rules that paid only on primates (sub-chain collapse, score filter) were loosened, and joining of partial reads was switched off. '
          'Limits: each number was measured on the defaults of its date (18 to 21 Nov), one rule at a time, so the lines cannot be added up; the whole set has not been re-measured on today\'s defaults. '
          'The table shows what each rule contributes to Rustle. It does not show that the other tools lack these rules: the other tools have their own versions of several of them. Row = line in the project\'s results register.</figcaption></figure>'
          '<style>.wt{border-collapse:collapse;width:100%;font-size:.85rem}.wt th,.wt td{text-align:left;vertical-align:top;padding:.4rem .6rem;border-bottom:1px solid var(--line)}.wt th{font-weight:600;color:var(--muted)}.wt .m{font-family:var(--mono);font-size:.78rem;white-space:nowrap}.wt .mu{color:var(--muted)}</style><!--/WHY-->')
p = sys.argv[1]; h = open(p).read()
h = re.sub(r'\n?<!--MISS-->.*?<!--/MISS-->', '', h, flags=re.S); h = re.sub(r'<!--WHY-->.*?<!--/WHY-->\n?', '', h, flags=re.S)
a = h.index('</figure>', h.index('SIRV spike-ins:')) + 9; h = h[:a] + '\n' + missfig + h[a:]
open(p, 'w').write(h); print(len(h))
# the decisions figure moved to its own artifact (user 2026-12-08): ~/ws/decisions_page_2026-12-08/build.py
