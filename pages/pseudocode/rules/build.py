#!/usr/bin/env python3
"""build.py OUT.html: the 'which decisions matter' artifact from row 2222 (tables/score.SET.txt, written by jobs/score.py). Stylesheet = head.html."""
import os, re, statistics, sys
H = os.path.dirname(os.path.abspath(__file__)); R = f'{H}/tables'
SETS = [('dme', 'Fly, simulated'), ('mmu', 'Mouse, simulated'), ('dre', 'Zebrafish, simulated'), ('es', 'Mouse ES, real'), ('heart', 'Mouse heart, real'), ('OR6737', 'Gorilla testis, real (tuning sample)')]
NP = ['dme', 'mmu', 'dre', 'es', 'heart']
DEC = {'frac0': ('Rare-isoform cut', 'A transcript under 1% of its gene\'s reads is not reported (2% when measured).'), 'dup0': ('Every read counted', 'Reads at identical coordinates each count; before, they were merged into one.'),
       'floor1': ('Two-read floor', 'A transcript needs two reads.'), 'gate_off': ('Strict junction gate', 'Every intron needs a known splice-site motif, however many reads show it.'),
       'ext_on': ('No transfrag extension', 'Assembled fragments are not extended into longer transcripts.'), 'jratio0': ('Junction replacement', 'A shifted splice site with a twentieth of its neighbour\'s reads is replaced by the neighbour.'),
       'snap_off': ('Junction snap (clustering)', 'An intron within 10 bp of a much better supported one is moved onto it.'), 'ret0': ('Retained-intron filter', 'A transcript that is another one with an intron left in, at a tenth of its reads, is dropped.'),
       'cs_off': ('Chain score filter', 'A fitted score on read features removes the lowest-scoring transcripts at the end.'), 'ism0': ('Sub-chain collapse', 'A transcript whose introns are a contiguous part of a much better supported longer one is dropped.'),
       'share0': ('Spliced share', 'A transcript inside a spliced gene needs 5% of the reads there.'), 'trunc5_off': ('5\' truncation rule', 'A transcript that looks like a 5\'-shortened copy of another is dropped.'),
       'tss_off': ('Start rescue', 'A read-proven transcript start is kept.')}
LAD = [('L0', 'No rule: one read is enough, any junction'), ('L1', '+ two reads, every read counted'), ('L2', '+ strict junction gate'), ('L3', '+ junction snap (clustering)'), ('L4', '+ junction replacement'),
       ('L5', '+ rare-isoform cut, spliced share'), ('L6', '+ sub-chain collapse, retained-intron filter'), ('csr', '+ sub-chain drop, 5\' truncation rule'), ('resc_off', '+ chain score filter'), ('base', '+ three rules that give transcripts back = today\'s default')]
off, lad = {}, {}
for n, _ in SETS:
    mode = 0
    for l in open(f'{R}/score.{n}.txt'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'arm': mode = 1
        elif f[0] == 'ladder': mode = 2
        elif mode == 1 and f[0] in DEC: off[n, f[0]] = (float(f[4]), int(f[5]), float(f[8]))      # precision added, wrong removed (net), share of correct it costs
        elif mode == 2: lad[n, f[0]] = (int(f[1]), int(f[2]), float(f[3]), float(f[4]))
    assert all((n, a) in off for a in DEC) and all((n, a) in lad for a, _ in LAD) and lad[n, 'L7'] == lad[n, 'L6'], n   # start rescue changes no chain
rank = {}
for n in NP:
    for i, a in enumerate(sorted(DEC, key=lambda a: -off[n, a][1])): rank[n, a] = i + 1
order = sorted(DEC, key=lambda a: (statistics.median(rank[n, a] for n in NP), -sum(off[n, a][1] for n in NP)))
print('order', [(a, statistics.median(rank[n, a] for n in NP)) for a in order])
cell = lambda n, a: (lambda p, w, c: f'<td><b>{(0.0 if abs(p) < 0.0005 else p):+.3f}</b><br><span class="mu">{w:,} wrong · {100 * c:.1f}%</span></td>')(*off[n, a])
t1 = ('<figure class="card"><div class="plot"><h3>One decision switched off at a time: the rare-isoform cut and the read counting are the biggest; the junction rules look small here</h3></div><div class="scroll"><table class="wt"><thead><tr><th style="width:22%">Decision</th>'
      + ''.join(f'<th>{lab.split(" (")[0]}</th>' for _, lab in SETS) + '</tr></thead><tbody>'
      + ''.join(f'<tr><td><b>{DEC[a][0]}</b><br><span class="mu">{DEC[a][1]}</span></td>' + ''.join(cell(n, a) for n, _ in SETS) + '</tr>' for a in order) + '</tbody></table></div>'
      '<figcaption>Bold = precision the decision adds (default run minus the run without it). Below it: wrong transcripts it removes, and the share of correct transcripts it costs (negative = it also gains correct ones). '
      'Sorted by the registered rule: median rank of wrong transcripts removed over the five non-primate datasets. Gorilla testis is one of the twelve tuning samples, shown for reference; transfrag extension is the one decision that goes the other way there. '
      'The start rescue changes no intron chain on any dataset, and the 5\' truncation rule few: intron chains do not see transcript ends, so this table cannot judge the start and end rules. The sub-chain drop of the final layer could not be switched off alone.</figcaption></figure>')
rows = []
for n, lab in SETS:
    rows.append(f'<h4>{lab}</h4>'); top = lad[n, 'L0'][3]
    for a, name in LAD:
        rep, cor, p, rc = lad[n, a]
        rows.append(f'<div class="lr"><span class="n"{" style=font-weight:600" if a == "base" else ""}>{name}</span><div><i style="width:{100 * p:.1f}%;background:var(--accent)"></i><i style="width:{100 * rc:.1f}%;background:var(--warn)"></i></div><span class="t">P {p:.3f} · S {rc:.3f}<br>S {100 * (rc / top - 1):+.1f}% · {cor:,} of {rep:,}</span></div>')
t2 = ('<figure class="card"><div class="plot"><h3>Rules added one group at a time: every group raises precision and costs some sensitivity; the junction rules are large for precision and nearly free</h3></div>'
      '<div class="leg"><span><i style="background:var(--accent)"></i>P = precision</span><span><i style="background:var(--warn)"></i>S = sensitivity: correct transcripts over all transcripts of the answer key or annotation; second line: change in sensitivity against the run with no rule, then correct of reported</span></div><div class="cc">' + ''.join(rows) + '</div>'
      '<figcaption>On the real samples sensitivity is low at every step because the whole annotation is the denominator, expressed or not; read the change, not the level. Each line adds one group of rules to the line above, in the order the pipeline applies them. Read with the first table: on simulated mouse the junction snap lifts precision from 0.715 to 0.827 when it comes third, yet switching it off alone costs 0.027, '
      'because the later rules (rare-isoform cut, sub-chain collapse) remove most of the same wrong transcripts. The rules overlap; a different order would give different step sizes. The start rescue, added after the retained-intron filter, changed nothing and has no line.</figcaption></figure>')
# rule, StringTie -L 3.0.3, FLAIR 3.0.1 collapse, IsoQuant 4.1.0 default_pacbio, Rustle, relation, Rustle-only?, arms of row 2222 (or a fixed text)
RULES = [
 ('Reads needed for a transcript', '1 <span class="mu">(coverage 1 per base, -c 1)</span>', '3, counted after the reads are realigned to the candidate isoforms <span class="mu">(-s 3)</span>', '2', '2, at different coordinates', 'IsoQuant\'s value', 0, ['floor1']),
 ('Reads at identical coordinates', 'each counts', 'each counts', 'each counts', 'each counts <span class="mu">(merged into one before 21 Nov)</span>', 'same as all three', 0, ['dup0']),
 ('Rare isoform', 'under 1% of the coverage of the transcripts above it at that place: dropped <span class="mu">(-f 0.01; less for abundant ones)</span>', 'no rule', 'under 2% of the best-covered intron of its group: dropped', 'under 1% of the locus\'s top transcript: dropped <span class="mu">(2% until 19 Dec, and in the effect beside)</span>', 'StringTie\'s rule and value', 0, ['frac0']),
 ('Splice-site motif', 'not tested', 'not tested', 'needs known motifs on one strand; a non-canonical intron beside them passes <span class="mu">(803 kept on gorilla)</span>', 'every intron GT-AG, GC-AG or AT-AC, however many reads', 'Rustle only', 1, ['gate_off']),
 ('Shifted splice site', 'moved to a better site within 25 bp <span class="mu">(-E 25)</span>', 'only with an annotation or short reads <span class="mu">(15 bp)</span>', 'both ends within 10 bp of an intron with twice the reads: merged', 'within 10 bp of a better supported intron: moved only when under 2 of its own reads fit their site better than the neighbour\'s <span class="mu">(read bases realigned to both)</span>; a site its reads prove stays unless the neighbour has 20 x the reads', 'IsoQuant\'s window, Rustle\'s read test', 0, ['snap_off', 'jratio0']),
 ('Retained intron', 'dropped under a tenth of the spliced form\'s coverage', 'no rule', 'no rule', 'dropped under a tenth of the spliced form\'s reads', 'StringTie\'s rule and value', 0, ['ret0']),
 ('Transcript contained in a longer one', 'its reads feed the longer one', 'kept only above 1.2 x the longer one\'s reads; under 4 exons: always dropped', 'kept when its end is a peak <span class="mu">(5% of the main end)</span>', 'kept from 0.3 x the longer one\'s reads; 5\'-shortened copies dropped', 'FLAIR\'s rule, looser', 0, ['ism0', 'trunc5_off']),
 ('Transcript that no single read shows', 'built from graph paths <span class="mu">(12-16% of its transcripts that Rustle lacks)</span>', 'never', 'not measured', 'never <span class="mu">(extension off)</span>', 'opposite of StringTie', 0, ['ext_on']),
 ('Low share inside a spliced gene', 'single-exon: coverage 4.75 <span class="mu">(-s; the help text says 1.5 with -L, the code leaves 4.75)</span>', 'no rule', 'unspliced: 0.5% of its group; single-exon and one-intron models need mapping quality 30', '5% of the reads there', 'Rustle only', 1, ['share0']),
 ('Intron over 200 kb', 'an intron over 100 kb is not trusted unless its reads are well anchored <span class="mu">(25 bp on both sides)</span>', 'no rule', 'no rule', 'transcript dropped when half of that intron\'s reads have an almost equally good alignment without it <span class="mu">(since 19 Dec)</span>', 'Rustle\'s rule; StringTie distrusts long introns too', 0,
  '<b style="color:var(--accent)">mouse ES: 67 of 143 unannotated long introns removed, 0 of 41 annotated</b><br><b style="color:var(--warn)">0 to 3 introns on every other sample; no correct transcript lost</b><br>row 2511, measured apart'),
 ('Minimum length', '200 bp, every transcript <span class="mu">(-m 200)</span>', 'no rule', 'no rule', 'a single-exon model under 200 bp is dropped <span class="mu">(since 22 Dec)</span>', 'StringTie\'s value', 0,
  '<b style="color:var(--warn)">no expressed single-exon gene lost on four ape testis libraries</b><br>row 2603, measured apart; precision effect not measured alone'),
 ('Final score on read features', 'none', 'none', 'none', 'lowest-scoring transcripts dropped', 'Rustle only', 1, ['cs_off'])]
# sensitivity rules at the defaults of 9 Dec: rule, StringTie, FLAIR, IsoQuant, Rustle, relation, Rustle-only?, gain, cost, register rows
SENS = [
 ('One-read transcript', 'reported, no test <span class="mu">(42-58% of its transcripts that Rustle lacks)</span>', 'no <span class="mu">(3 reads)</span>', 'no <span class="mu">(2 reads)</span>',
  'kept when no read contains it, every junction is in another read, it has an open reading frame and a one-read score of 0.25', 'StringTie\'s floor, Rustle\'s test', 0,
  'correct +0.1 to +0.5%', 'precision 0.000 to -0.003', 'six datasets, rerun of 14 Dec; rule of row 2268'),
 ('Rare isoform, second look', 'dropped for good', 'no rule', 'dropped for good', 'under the cut <span class="mu">(1%; 2% when measured)</span> but chain score 0.2 or more: kept and tagged', 'Rustle only', 1,
  'correct +0.2 to +2.0%', 'precision -0.002 to -0.022', 'six datasets, rerun of 14 Dec; rule of row 2245; worst = mouse ES'),
 ('Contained transcript whose reads end together', 'its reads feed the longer one', 'read count only <span class="mu">(1.2 x)</span>', 'kept when its end is a peak <span class="mu">(5% of the main end)</span>',
  'kept when its end lies 20 bp inside an intron of the longer one, with 5 reads, 0.8 of them ending together; retained intron: 8 reads, 0.9 starting and ending together; not at an A-rich stretch', 'like IsoQuant\'s end peak', 0,
  '+3 to +5 spike-in isoforms per library; +4 to +558 correct per dataset', 'precision 0.000 to -0.002', 'six datasets, rerun of 14 Dec; rules of rows 2255, 2262, 2276'),
 ('Read tied between gene copies', 'secondary and supplementary alignments skipped', 'no secondary alignments on the genome; then every read is realigned to the candidate isoforms and counted at its one best <span class="mu">(a tie goes to one; --allow_paralogs, off, counts it at each)</span>', 'secondary alignments not used <span class="mu">(--use_secondary off)</span>',
  'a read whose best ranking score (minimap2\'s ms) is tied exactly between places builds at every tied place <span class="mu">(until 22 Dec also places within 3 points)</span>', 'Rustle only; FLAIR re-counts, does not build', 1,
  '+19 to +56 correct per real sample against primary alignments only', 'planted families: isoform precision 0.705 to 0.658, more false copies', 'exact ties, row 2211; a window of 10 points added none and was withdrawn, rows 2267, 2276; transcripts only the 3-point band added were right 0.17 to 0.40 of the time, row 2584'),
 ('Single-exon transcript', 'built from coverage: 4.75 per base <span class="mu">(-s)</span>', 'overlapping unspliced reads grouped; one model per group at its best-supported start and end <span class="mu">(3 reads)</span>', 'reported only from reads with a polyA tail; 0.5% of its group',
  '3 unspliced reads that start within 50 bp and end within 50 bp of each other: one model, median start to median end; dropped when it touches an exon of a spliced transcript on its strand, lies inside a longer such model, is under 200 bp, or ends at an A-rich stretch without a polyA signal', 'like FLAIR\'s grouping, with end clusters', 0,
  'expressed single-exon genes found 0.09-0.37 to 0.21-0.67 on nine ape libraries (StringTie 0.24-0.47, FLAIR 0.30-0.74)', 'transcript precision -0.002 to -0.014; mouse ES 0.343 to 0.327', 'row 2603, default since 22 Dec; spliced transcripts unchanged; most added models match no annotation'),
 ('Paralog with reads but no transcript', 'no rule', 'no rule', 'no rule',
  'a paralog of a transcribed gene gets a model when its reading frame aligns to that of another transcribed locus', 'Rustle only', 1,
  'family members with 3 reads or more that get a model: A119b 0.876 to 0.971 (StringTie 0.939, FLAIR 0.963); five apes 619 to 657 of 676', 'transcript precision -0.6 to -1.4 points', 'row 2605, default since 22 Dec by decision; its precision bar failed'),
 ('Transcript a rule dropped', 'no rule: a dropped transcript is not written', 'no rule: a dropped transcript is not written', 'no rule: a dropped transcript is not written', 'kept in a ranked list after the main one, with the rule that dropped it', 'Rustle only', 1,
  'list cut at the other tool\'s size holds more correct: StringTie 20 of 20 datasets, IsoQuant 20 of 20, FLAIR 14 of 15', 'main list unchanged', 'rows 1880-1900, 2126; ranking fitted on some of these datasets')]
t3 = ('<figure class="card"><div class="plot"><h3>Where the sensitivity comes from: seven rules that give a transcript back, four of them Rustle\'s alone</h3></div>'
      '<div class="leg"><span><span class="tag">shared</span> a rule another tool also has</span><span><span class="tag real">Rustle only</span> none of the three has it</span></div>'
      '<div class="scroll"><table class="wt" style="min-width:48rem"><thead><tr><th style="width:13%">Rule</th><th style="width:16%">StringTie -L</th><th style="width:14%">FLAIR</th><th style="width:16%">IsoQuant</th><th style="width:21%">Rustle</th><th>Measured gain and cost</th></tr></thead><tbody>'
      + ''.join(f'<tr><td><b>{r[0]}</b></td><td>{r[1]}</td><td>{r[2]}</td><td>{r[3]}</td><td>{r[4]}<br><span class="tag{" real" if r[6] else ""}">{r[5]}</span></td>'
                f'<td><b style="color:var(--accent)">{r[7]}</b><br><b style="color:var(--warn)">{r[8]}</b><br><span class="mu">{r[9]}</span></td></tr>' for r in SENS)
      + '</tbody></table></div><figcaption>Every rule in the first table removes transcripts; these seven put some back, each with its own test. The single-exon and paralog rules are defaults since 22 Dec 2026, the others since 9 Dec. The first three were measured on 14 Dec, each switched off alone on the six datasets of the ladder (correct = intron chains matching the annotation or answer key); together they are the last step of the ladder. The others come from their own tests. '
      'In the first table the sensitivity choices are the two-read floor (FLAIR asks 3) and keeping a contained transcript from 0.3 x the longer one\'s reads (FLAIR 1.2 x).</figcaption></figure>')
# ends and splice-site ends at the defaults of 14 Dec: rule, StringTie, FLAIR, IsoQuant, Rustle, relation, Rustle-only?, measured (bold), cost or limit, rows
ENDS = [
 ('Start of a transcript (5\' end)', 'start of its first graph node: the furthest read, or a pile-up of read starts <span class="mu">(merged within 100 bp)</span>', 'best-supported read start, reads within 100 bp weighted by distance', 'furthest start among reads that begin in the first exon',
  'the furthest start that a tenth of the chain\'s reads (at least 2) reach within 10 bp <span class="mu">(filtered list, default since 15 Dec; the main assembly keeps the furthest read)</span>', 'Rustle\'s rule', 1,
  'known models with the start at an annotated start or a CAGE peak: WTC11 0.78 to 0.94, mouse ES 0.62 to 0.82', 'gorilla RefSeq starts within 50 bp 0.60 to 0.47; human simulation: this end alone gives more wrong ends (377 to 451)', 'rows 1992, 2427; before: furthest read, mouse ES 0.49 within 50 bp as StringTie and IsoQuant, FLAIR 0.68'),
 ('End of a transcript (3\' end)', 'end of its last node; a soft-clipped polyA tail on 8 reads fixes it', 'best-supported read end within 100 bp; tails not used', 'commonest end among reads with a polyA tail, clusters of 50 bp',
  'the furthest end that a tenth of the chain\'s reads (at least 2) reach within 10 bp <span class="mu">(main assembly; filtered list too since 15 Dec)</span>', 'Rustle\'s rule', 1,
  'within 10 bp of the annotated end 0.49-0.54 to 0.57-0.68 on three unused libraries; at a polyA site 0.75 to 0.80; filtered list, both ends: full matches with both ends annotated WTC11 0.26 to 0.45, mouse ES 0.29 to 0.45', 'simulated reads -0.005', 'rows 1992, 2427; before the rule Rustle\'s 3\' end was the worst of the four on mouse ES (0.46)'),
 ('Second 3\' end on one intron chain', 'no: one transcript per intron chain', 'up to 2 starts x 2 ends; a second one needs a quarter of the reads and 4 at one position', 'yes, at polyA clusters over 50 bp apart; one start only',
  'second transcript when half of the chain\'s reads (at least 3) end together 50 bp or more inside, after a polyA signal <span class="mu">(AATAAA / ATTAAA)</span> and not before an A-rich stretch', 'like FLAIR and IsoQuant; the signal test is Rustle\'s', 0,
  '3-5% of chains; such ends lie at a polyA site 0.66-0.70 on two unused human libraries', 'looser form (a fifth of the reads, no signal) failed: 0.51-0.61', 'rows 1993, 1994; second starts are not built'),
 ('Shorter transcript that starts later: real start or 5\'-cut reads?', 'dropped unless its coverage exceeds the longer one\'s by 4.75; both sides alike', 'under 4 exons: dropped; else needs 1.2 x the reads; both sides alike', 'kept only when its polyA end is confirmed <span class="mu">(a 3\'-short one cannot be)</span>',
  'kept from 0.3 x the reads; below that, kept when its read starts pile up beyond the truncation rate fitted on internal exons <span class="mu">(p &lt; 0.05; capped reads counted where the library has them)</span>; dropped when reads that splice on past its start outnumber its own 3.22 to 1', 'Rustle only: start test and run-through test', 1,
  'run-through rule removes 6-17% of the wrong transcripts', 'for up to 0.8% of the correct ones (mouse ES 1.1%)', 'rows 1485, 1815; the start test changes no chain on the six datasets below'),
 ('End at a genomic A stretch (internal priming)', 'reads of 1-2 exons with an A-rich aligned end discarded; A-rich terminal exon removed', 'a test exists, off by default', 'none without an annotation: an aligned A-run counts as a tail',
  'single-exon transcript dropped when 0.8 of its reads end before 6 A in a row or 60% A in 20 bp; a second 3\' end or a rescued early end is refused before 12 A in 20', 'StringTie\'s filter, read on the genome', 0,
  '838 / 852 single-exon transcripts flagged on two held-out chromosomes, against 42 / 32 with the read ends shifted 1 kb', '0 / 1 annotated ones lost', 'mono-primed test of 26 Oct; row 2262'),
 ('Start or early end inside a longer transcript that the rules dropped', 'no rule', 'no rule', 'no rule',
  'two side files: a nested start with 3 capped reads at one position <span class="mu">(non-templated 5\' G; only where a self-check finds the library has it)</span>; a nested early end whose reads stop at one position after a polyA signal, no A-rich stretch', 'Rustle only', 1,
  'human: 1,298 / 2,568 starts added, in a CAGE peak 0.45 / 0.71 against 0.04 beside it; 2,930 / 4,071 early ends, at an annotated polyA site 0.52 / 0.60 against 0.04 without the signature', 'side files, not in the main list; chain precision -0.001 to -0.005 if merged', 'rows 1717, 1720-1722; gorilla libraries have no usable G'),
 ('Exon of 15 bp or less that the aligner skipped', 'no rule with -L', 'no rule', 'only with an annotation',
  'read rewritten through the exon when another read spells it, or 2 reads carry its bases at a splice-flanked site; since 15 Dec also an end exon of 6-34 bp that the aligner clipped, placed at the one splice-flanked site its end bases spell <span class="mu">(2 reads; 3 for introns of 5 kb or more)</span>', 'Rustle only', 1,
  'repairs a small class of reads; end exons: correct chains up on every simulated set', 'no consistent effect on precision; mouse ES 12 correct chains fewer (8 became a longer annotated chain); run time x1.4; on when the assembly is run alone, off in the full pipeline', 'rows 1753-1757, 1878, 2420, 2431, 2435'),
 ('Deletion or insertion beside a splice site', 'junction widened by the deletion', 'no rule', 'site moved 3-6 bp when 5 reads show the deletion and the move lands on a known motif',
  'opt-in: the weaker of two chains that differ by one exon end is dropped when half its reads carry an indel within 10 bp of it', 'like IsoQuant, as a drop', 0,
  '0.3-0.9% of chains, 2-4% of them annotated', 'not a default', 'rows 1728-1739'),
 ('Strand of a single-exon transcript', 'aligner\'s strand tag, then a polyA or polyT tail', 'aligner\'s strand tag, then a tail, then read orientation', 'polyA or polyT tail only',
  'vote of the reads\' orientation <span class="mu">(reads are oriented before alignment)</span>', 'like FLAIR\'s last step', 0,
  'human: single-exon genes of the annotation matched 1,465 to 1,490', 'spliced transcripts unchanged', 'r1525')]
t4 = ('<figure class="card"><div class="plot"><h3>Transcript ends and exon ends: where a transcript starts and stops, alternative ends, and what tells a real end from a cut read</h3></div>'
      '<div class="leg"><span><span class="tag">shared</span> a rule another tool also has</span><span><span class="tag real">Rustle only</span> none of the three has it</span></div>'
      '<div class="scroll"><table class="wt" style="min-width:48rem"><thead><tr><th style="width:13%">Rule</th><th style="width:16%">StringTie -L</th><th style="width:14%">FLAIR</th><th style="width:16%">IsoQuant</th><th style="width:21%">Rustle</th><th>Measured in Rustle</th></tr></thead><tbody>'
      + ''.join(f'<tr><td><b>{r[0]}</b></td><td>{r[1]}</td><td>{r[2]}</td><td>{r[3]}</td><td>{r[4]}<br><span class="tag{" real" if r[6] else ""}">{r[5]}</span></td>'
                f'<td><b style="color:var(--accent)">{r[7]}</b><br><b style="color:var(--warn)">{r[8]}</b><br><span class="mu">{r[9]}</span></td></tr>' for r in ENDS)
      + '</tbody></table></div><figcaption>Intron chains do not see transcript ends, so these rules are judged on other evidence: CAGE peaks for starts, polyA sites for ends, annotated ends, and the answer key of simulated reads. '
      'Other tools: read from their source on 14 Dec 2026 (StringTie 3.0.4, FLAIR 3.0.1 collapse without an annotation, IsoQuant 4.1.0 PacBio without an annotation), not run rule by rule. None of the three uses a polyA signal motif or the cap G. '
      'Shifted splice sites a few bases apart are in the first table (a site its own reads prove is kept); a shorter transcript that ends early, in an intron of a longer one, is in the second (reads ending together). '
      'Each Rustle figure comes from its own registered test and they were not measured together. Rules as of 22 Dec 2026.</figcaption></figure>')
def effect(arms):
    if isinstance(arms, str): return f'<span class="mu">{arms}</span>'
    out = []
    for a in arms:
        ps = [round(off[n, a][0], 3) + 0.0 for n, _ in SETS]; cs = [round(100 * off[n, a][2], 1) + 0.0 for n, _ in SETS]
        lab = f'<span class="mu">{DEC[a][0]}</span><br>' if len(arms) > 1 else ''
        out.append(f'{lab}<b style="color:var(--accent)">precision {min(ps):+.3f} to {max(ps):+.3f}</b><br><b style="color:var(--warn)">correct {0.0 - max(cs):+.1f} to {0.0 - min(cs):+.1f}%</b>')
    return '<br>'.join(out)
t0 = ('<figure class="card"><div class="plot"><h3>Rule by rule: what each assembler does, and what the rule does to Rustle</h3></div>'
      '<div class="leg"><span><span class="tag">shared</span> a rule another tool also has</span><span><span class="tag real">Rustle only</span> none of the three has it</span></div>'
      '<div class="scroll"><table class="wt" style="min-width:48rem"><thead><tr><th style="width:13%">Rule</th><th style="width:16%">StringTie -L</th><th style="width:14%">FLAIR</th><th style="width:16%">IsoQuant</th><th style="width:21%">Rustle</th><th>Effect in Rustle, six datasets</th></tr></thead><tbody>'
      + ''.join(f'<tr><td><b>{r[0]}</b></td><td>{r[1]}</td><td>{r[2]}</td><td>{r[3]}</td><td>{r[4]}<br><span class="tag{" real" if r[6] else ""}">{r[5]}</span></td><td>{effect(r[7])}</td></tr>' for r in RULES)
      + '</tbody></table></div><figcaption>Other tools: defaults of StringTie -L, FLAIR collapse and IsoQuant (PacBio), each cell checked in the tool\'s source on 10 Dec 2026 (StringTie 3.0.4 source, installed 3.0.3; FLAIR 3.0.1; IsoQuant 4.1.0). Effect = Rustle\'s default run against the run with that one rule off, lowest to highest over the six datasets of the ladder below; per dataset, the largest are the rare-isoform cut and the read counting '
      '(change in precision; change in the number of correct transcripts). "Shared" says the rule is alike, not where it came from. Transcript ends are in the third table. Tied reads, one-read transcripts and single-exon transcripts are in the next table. The two rows without a range (long introns, minimum length) were measured in their own tests. Gorilla testis is a tuning sample. The start rescue changes no intron chain and has no row: intron chains do not see transcript ends.</figcaption></figure>')
intro = ('<p style="margin:0 0 1rem">Measured on 14 Dec 2026 on the defaults of that day: 28 assemblies per dataset, six datasets, counted as distinct multi-exon intron chains against the answer key (simulated) or the annotation (real, where "wrong" means unannotated). '
         'Short answer: no single decision. Requiring real read support (two reads, every read counted, a share of the gene\'s reads) removes the most wrong transcripts and costs the most correct ones; the junction rules are nearly free; not extending fragments matters most on simulated reads.</p>')
css = ('<style>main{max-width:68rem}.wt{border-collapse:collapse;width:100%;font-size:.82rem}.wt th,.wt td{text-align:left;vertical-align:top;padding:.4rem .5rem;border-bottom:1px solid var(--line)}.wt th{font-weight:600;color:var(--muted)}.wt .mu{color:var(--muted);font-size:.72rem}'
       '.lr{display:grid;grid-template-columns:17rem 1fr 12rem;gap:.6rem;align-items:center;margin:.25rem 0;font-size:.82rem}.lr .n{text-align:right}.lr div i{display:block;height:.5rem;border-radius:2px;margin:2px 0;min-width:1px}.lr .t{color:var(--muted);font:500 .72rem/1.25 var(--mono)}'
       '@media(max-width:640px){.lr{grid-template-columns:9rem 1fr 6.5rem}}</style>')
h = open(f'{H}/head.html').read() + '</head>'   # head.html = the <head> of the Simulations page, up to </head>
head = re.sub(r'<meta name="claude:search"[^>]*>', '<meta name="claude:search" content="Which decisions of the Rustle long-read transcript assembler give its precision: each rule switched off in turn and a ladder from no rule to the defaults, on simulated fly, mouse and zebrafish reads, two real mouse libraries and gorilla testis.">', h[:h.index('</head>')]).replace('<title>Simulations</title>', '<title>Rustle: which decisions matter</title>')
open(sys.argv[1], 'w').write(head + css + '</head>\n<body>\n<main>\n<header>\n  <div class="kicker">Rustle · rules as of 22 Dec 2026 · effects in the first table and the ladder measured 14 Dec, at the defaults of that day (rare-isoform cut 2%, ties within 3 points); being measured again</div>\n  <h1>Which decisions make the assembler precise, and which keep it sensitive</h1>\n</header>\n<section>\n' + intro + t0 + '\n' + t3 + '\n' + t4 + '\n' + t2
    + '\n</section>\n<footer>Design of register row 2222 (8 Dec), run again on 14 Dec with the three give-back rules as a step of their own. Every dataset here has been used before to check the defaults, so none is blind. One rule off at a time does not show interactions; the ladder shows one order only. Earlier measurements of the same rules on the defaults of 18 to 21 Nov: rows 1793, 1811, 1845, 1848, 1850.</footer>\n</main>\n</body>\n</html>\n')
