#!/usr/bin/env python3
"""gen5.py PAGE.html: the spike-ins Rustle does not report, SIRV and ERCC, each with its cause and the test of that cause. Run before gen6.py.
Typed in from the trace of 2026-12-26 (workspace spike_missed_2026-12-26: look.py, slice/, sv/): the spike-in reads assembled again with one rule switched off,
or with one thing changed in the reads or the sequence. The 20-library test of ERCC-00077 is register row 2639 (3 identical reads enough). The SIRV and ERCC counts are checked against ../tables."""
import os, re, sys
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
SIRV = [('SIRV107', '29', 'Both introns have splice sites outside the accepted set (CT-AG, CT-AC)', 'No switch for this rule; read from the sequence', 'StringTie, FLAIR'),
        ('SIRV204', '18', 'The short-end-exon repair moves the ends of some of its reads, and the retained-intron filter then drops it', 'Found without that repair, but SIRV503 is lost', 'FLAIR'),
        ('SIRV303', '716', 'Its introns are part of a longer transcript, so the final sub-chain rule takes it for a cut copy', 'Found without that rule', ''),
        ('SIRV511', '392', 'Its GC-AG intron is replaced by a nearby one with far more reads', 'Found without that rule, but 2 more false transcripts', '')]
MINUS = [('ERCC-00009', '564 / 102'), ('ERCC-00059', '4 / 3'), ('ERCC-00099', '9 / –'), ('ERCC-00116', '156 / 32')]
ERCC = [('ERCC-00077', '5 / –', 'All five reads have the same start and end, so they count as one', 'Found when the starts are shifted by a few bases. Counting identical reads one by one was tested on 10 simulated and 10 real libraries and not adopted: in all 20, the transcripts it added were correct less often than the single-exon transcripts already reported', 'FLAIR'),
        ('ERCC-00095', '– / 14', 'The poly-A tail of the ERCC itself looks like internal priming', 'Found when the tail is replaced by other bases', 'FLAIR, IsoQuant'),
        ('ERCC-00113', '674 / –', 'Its poly-A tail looks like internal priming, as many reads stop just before it; only a cut piece is reported', 'Found when the tail is replaced by other bases', 'StringTie, IsoQuant, FLAIR'),
        ('ERCC-00171', '1,809 / –', 'Same as ERCC-00113', 'Found when the tail is replaced by other bases', 'StringTie, IsoQuant, FLAIR')]
gone = lambda n: (lambda f: int(f[2]) - int(f[1]))(next(l.split('\t') for l in open(f'{T}/ercc.{n}.txt') if l.startswith('Rustle\t')))
for n, k in (('es', 0), ('heart', 1)): assert gone(n) == sum(r[1].split(' / ')[k] != '–' for r in MINUS + ERCC), f'STALE: ERCCs missed in {n}'
assert [l.split('\t')[1].split('-')[1] for l in open(f'{T}/sirv.end2.txt') if l.startswith('missing')] == [r[0] for r in SIRV], 'STALE: missed SIRVs'
row = lambda r: f'<tr><td class="m">{r[0]}</td><td class="r">{r[1]}</td><td>{r[2]}</td><td>{r[3]}</td><td>{r[4] or "<span class=mu>no tool</span>"}</td></tr>'
tab = lambda reads, rows: f'<div class="scroll"><table class="wt"><thead><tr><th>Spike-in</th><th>{reads}</th><th>Why Rustle does not report it</th><th>Test of the cause</th><th>Reported by</th></tr></thead><tbody>{rows}</tbody></table></div>'
missfig = ('<!--MISS--><figure class="card"><div class="plot"><h3>The 4 SIRVs Rustle does not report</h3></div>' + tab('Reads', ''.join(map(row, SIRV))) + '<figcaption>Reads = with exactly its introns.</figcaption></figure>'
           '<figure class="card"><div class="plot"><h3>The 8 ERCCs not counted as found: 4 lost, 4 read on the other strand</h3></div>'
           + tab('Reads, ES / heart', ''.join(map(row, ERCC)) + ''.join(f'<tr><td class="m">{a}</td><td class="r">{b}</td>' + ('<td rowspan="4" colspan="2">Every read lies on the minus strand, and only the plus strand counts here. Rustle reports them on the minus strand; two of them cut short in mouse ES</td><td rowspan="4"><span class=mu>no tool</span></td>' if i == 0 else '') + '</tr>' for i, (a, b) in enumerate(MINUS)))
           + '<figcaption>7 in mouse ES, 4 in mouse heart, 3 of them in both. – = found there, or fewer than 3 reads.</figcaption></figure><style>.wt .m,.wt .r{white-space:nowrap;font-variant-numeric:tabular-nums}</style><!--/MISS-->')
p = sys.argv[1]; h = open(p).read(); h = re.sub(r'\n?<!--MISS-->.*?<!--/MISS-->', '', h, flags=re.S)
a = h.index('</figure>', h.index('SIRV spike-ins:')) + 9; h = h[:a] + '\n' + missfig + h[a:]
open(p, 'w').write(h); print(len(h))
