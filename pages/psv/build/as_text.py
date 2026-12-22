"""The AS version of the page = src.html with these replacements: same layout and code, numbers of tables_as. Every string must occur exactly as often as stated."""
import re
SWAP = [
 ('<title>Primary choice versus PSVs</title>', '<title>Primary choice versus PSVs, by AS</title>'),
 ('see the ms score of the primary', 'see the AS score of the primary'),
 ('because minimap2 rescales scores before it ranks.', 'because minimap2 ranks by <i>ms</i>, while <i>AS</i> also pays for every intron: an intronless copy can score higher.'),
 ('99.3 %</div>of 3,653 exact ties', '98.6 %</div>of 3,674 exact ties'),
 ('37,015 sampled; the plot shows the 10,272', '36,992 sampled; the plot shows the 9,742'),
 ('keeps the right one in 99.6 % of ties', 'keeps the right one in 99.4 % of ties'),
 ('Of the 1,650 error-free reads that miss on CHM13, 1,123 are right on HG002, 482 become exact ties and 45 still miss.', 'Of the 1,726 error-free reads that miss on CHM13, 1,188 are right on HG002, 483 become exact ties and 55 still miss.'),
 ('1,650 of 31,177 not-tied reads (5.3 %)', '1,726 of 31,280 not-tied reads (5.5 %)'),
 ('In 1,630 of them no PSV', 'In 1,708 of them no PSV'), ('122 of 1,402 genes hold all 1,650.', '127 of 1,402 genes hold all 1,726.'),
 ('Reads that are not tied, aligned to CHM13.', 'The same result as on the <i>ms</i> tab: this test was run with ties by <i>ms</i> only. Reads that are not tied, aligned to CHM13.'),
 ('by <i>ms</i> gap between the primary and the next best place.', 'by <i>AS</i> gap between the primary and the next best place. Below 0 is far more common than with <i>ms</i> (WTC11: 4.15 % against 0.15 %).'),
 ('<h2>Tests fixed before the simulation, and their outcome</h2>', '<h2>The same tests with <i>AS</i></h2><p class="s">The thresholds were fixed for <i>ms</i>; <i>AS</i> was scored afterwards.</p>'),
 ('holds, 99.96 %</td><td>holds, 99.65 %</td><td class="no">fails, 94.65 %', 'holds, 99.96 %</td><td>holds, 99.54 %</td><td class="no">fails, 94.42 %'),
 ('fails, 98.2 %</td><td>holds, 99.0 %</td><td class="no">fails, 62.1 %', 'fails, 98.6 %</td><td>holds, 99.2 %</td><td class="no">fails, 63.3 %'),
 ('fails at 15 %: +0.8 %</td><td class="no">fails at 15 %: +0.8 %', 'fails at 15 %: +1.1 %</td><td class="no">fails at 15 %: +0.7 %'),
 ('holds, 99.2 %</td><td>holds, 99.4 %</td><td>holds, 99.1 %', 'holds, 98.9 %</td><td>holds, 98.9 %</td><td>holds, 98.9 %'),
 ('holds, 99.5 %</td><td>holds, 99.6 %</td><td class="no">fails, 80.8 %', 'holds, 99.3 %</td><td>holds, 99.3 %</td><td class="no">fails, 80.9 %'),
 ('and in 3,551 both places fit. At a gap of 1 to 10 it is right in 94 %.', 'and in 3,532 both places fit. At a gap of 1 to 10 it is right in 96 %.'),
 ("['Not tied, 0 % error',29527,31177,31458,31522],['Not tied, 1 % error',29543,31214,31445,31520],['Not tied, 5 % error',29438,31267,31291,31552],['Gap of 1 to 10, 1 % error',1727,2767,2134,2146],['Ties at 1 % error: right copy among the tied',4534,5611,5288,5305]",
  "['Not tied, 0 % error',29554,31280,31456,31530],['Not tied, 1 % error',29555,31300,31443,31528],['Not tied, 5 % error',29448,31333,31275,31531],['Gap of 1 to 10, 1 % error',1710,2703,2122,2134],['Ties at 1 % error: right copy among the tied',4472,5525,5281,5297]"),
 ('looks more like another CHM13 copy\',931]', 'looks more like another CHM13 copy\',990]'), ("nothing can place it',512]", "nothing can place it',515]"), ("['Not determined',207]", "['Not determined',221]"), ('${v/931*80}%', '${v/990*80}%'),
]
def to_as(s):
    keep = {}
    for i, (a, b) in enumerate(SWAP):
        assert s.count(a) == 1, (s.count(a), a)
        k = f'\x00{i}\x00'; keep[k] = b; s = s.replace(a, k)       # what the list writes is final: its own "ms" stays
    s = re.sub(r'\bms\b', 'AS', s)
    for k, b in keep.items(): s = s.replace(k, b)
    return s
