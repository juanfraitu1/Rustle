#!/usr/bin/env python3
"""NMD call per multi-exon transcript that stays honest when the transcript is partial (cut at its 5' or 3' end).

    gtf_nmd.py IN.gtf GENOME.fa > OUT.tsv   |   gtf_nmd.py --selftest

Unlike the `ptc` tag (gtf_ptc.py: longest ATG..stop only), a reading frame may here run off either end of the
transcript, and the answer has three states. Frame of a transcript, first that applies:
  cds    its CDS lines in IN.gtf (annotation, ORFanage, transcript_proteins.py OUT.gtf: the frame survives a cut 5' end);
  open   the longest frame of: transcript start or first ATG after a stop .. next stop or transcript end.
call (50-nt rule):
  nmd      the stop ends more than 50 nt before the last junction. A cut 3' end cannot undo this (more junctions only
           add to it); with open5 "1" and frame "open" the frame itself is the weak point.
  no       the stop is seen and is not. Holds for the exons seen: a transcript cut at its 3' end may hide a junction.
  unknown  the frame runs off the 3' end (open3 "1"): the stop was not seen.
  no_orf   frame "open" shorter than MIN_ORF nt: a chance frame, no call.
Columns: transcript, frame, orf_len (nt, with the stop), open5, open3, stop_to_last_junction (nt; negative = stop in
the last exon; "." without a stop), call. A summary line goes to stderr."""
import collections, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gtf_ptc import COMP, STOP, _MARK

MIN_ORF = 300

def orf(s):
    """-> (start, end, open5, open3) of the longest frame of s; end is after the stop, or the last whole codon (open3)"""
    best = (0, 0, 0, 0)
    def keep(a, b, o5, o3):
        nonlocal best
        if a is not None and b - a > best[1] - best[0]: best = (a, b, o5, o3)
    start = [0, 1, 2]; o5 = [1, 1, 1]                    # per frame: where the running frame began (None = waits for ATG)
    for m in _MARK.finditer(s):
        i = m.start(); fr = i % 3
        if s[i] == 'A':
            if start[fr] is None: start[fr] = i
        else: keep(start[fr], i + 3, o5[fr], 0); start[fr] = None; o5[fr] = 0
    for fr in range(3): keep(start[fr], len(s) - (len(s) - fr) % 3, o5[fr], 1)
    return best

def call(exons, cds, strand, fetch):
    """exons, cds 0-based half-open genomic, sorted; -> (frame, orf_len, open5, open3, stop_to_last_junction, call)"""
    s = ''.join(fetch(a, b) for a, b in exons).upper()
    if strand == '-': s = s.translate(COMP)[::-1]; exons = exons[::-1]
    junction = len(s) - (exons[-1][1] - exons[-1][0])
    if cds:
        off = lambda p, n=0: next(n_ + (p - a if strand == '+' else b - p) for n_, (a, b) in zip(_cum(exons), exons) if a <= p <= b)
        a, b = sorted((off(cds[0][0]), off(cds[-1][1])))
        if s[b - 3:b] not in STOP and s[b:b + 3] in STOP: b += 3                    # GTF keeps the stop outside the CDS, GFF3 inside
        frame, o5, o3 = 'cds', int(s[a:a + 3] != 'ATG'), int(s[b - 3:b] not in STOP)
    else: (a, b, o5, o3), frame = orf(s), 'open'
    d = junction - b
    c = 'no_orf' if frame == 'open' and b - a < MIN_ORF else 'unknown' if o3 else 'nmd' if d > 50 else 'no'
    return frame, b - a, o5, o3, '.' if o3 else d, c

def _cum(exons):
    n = 0
    for a, b in exons: yield n; n += b - a

def main(gtf, fasta):
    import pysam
    fa = pysam.FastaFile(fasta); ex = collections.defaultdict(list); cds = collections.defaultdict(list); info = {}
    for l in open(gtf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'CDS') or f[6] not in '+-': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); info[t] = (f[0], f[6])
        (ex if f[2] == 'exon' else cds)[t].append((int(f[3]) - 1, int(f[4])))
    n = collections.Counter(); print('transcript\tframe\torf_len\topen5\topen3\tstop_to_last_junction\tcall')
    for t, e in ex.items():
        if len(e) < 2: continue
        r = call(sorted(e), sorted(cds[t]), info[t][1], lambda a, b, c=info[t][0]: fa.fetch(c, a, b))
        n[r[-1]] += 1; print(t, *r, sep='\t')
    print('%d multi-exon transcripts: %s' % (sum(n.values()), ', '.join('%s %d' % x for x in sorted(n.items()))), file=sys.stderr)

def _orf_plain(s):
    """the codon-by-codon definition; the self-test holds orf's length to it"""
    best = 0
    for fr in range(3):
        start = fr
        for i in range(fr, len(s) - 2, 3):
            c = s[i:i + 3]
            if c in STOP:
                if start is not None: best = max(best, i + 3 - start)
                start = None
            elif start is None and c == 'ATG': start = i
        if start is not None: best = max(best, len(s) - (len(s) - fr) % 3 - start)
    return best

def selftest():
    global MIN_ORF; MIN_ORF = 30
    import random; rnd = random.Random(1)
    for n in list(range(0, 40)) + [300, 3000] * 150:
        x = ''.join(rnd.choice('ATGATGN' if n % 2 else 'ACGT') for _ in range(n)); o = orf(x); assert o[1] - o[0] == _orf_plain(x), x
    f = lambda g: (lambda a, b: g[a:b])
    # B: a frame whose two other phases stop at once; TAAC filler stops all three. Exon 1 = filler, ATG B TAA, 60 nt
    # filler; exon 2 = filler: the stop ends 60 nt before the junction
    B = 'CTAACTGAC' * 4; g = 'TAAC' * 3 + 'ATG' + B + 'TAA' + 'TAAC' * 15 + 'NNNNN' + 'TAAC' * 3; e = [(0, 114), (119, 131)]
    want = ('cds', 42, 0, 0, 60, 'nmd')
    assert call(e, [(12, 51)], '+', f(g)) == want == call(e, [(12, 54)], '+', f(g))          # stop outside / inside the CDS
    assert call(e, [], '+', f(g)) == ('open',) + want[1:]
    r = g.translate(COMP)[::-1]; assert call([(0, 12), (17, 131)], [(80, 119)], '-', f(r)) == want
    # cut at its 5' end, the ATG gone: CDS frame and open frame both still say nmd, with open5
    e5 = [(18, 114), (119, 131)]
    assert call(e5, [(18, 51)], '+', f(g)) == ('cds', 36, 1, 0, 60, 'nmd') and call(e5, [], '+', f(g)) == ('open', 36, 1, 0, 60, 'nmd')
    # cut at its 3' end before the stop (junction inside B): unknown
    g3 = 'TAAC' * 3 + 'ATG' + B[:18] + 'NNNNN' + B[18:]; assert call([(0, 33), (38, 56)], [], '+', f(g3)) == ('open', 39, 0, 1, '.', 'unknown')
    # stop in the last exon: no; the same frame under MIN_ORF: no_orf
    g4 = g3 + 'TAA' + 'TAAC' * 3; e4 = [(0, 33), (38, 71)]; assert call(e4, [], '+', f(g4)) == ('open', 42, 0, 0, -21, 'no')
    MIN_ORF = 300; assert call(e4, [], '+', f(g4))[-1] == 'no_orf' and call(e4, [(12, 56)], '+', f(g4))[-1] == 'no'
    print('gtf_nmd selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif len(sys.argv) == 3: main(*sys.argv[1:])
    else: sys.exit(__doc__)
