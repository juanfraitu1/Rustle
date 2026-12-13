#!/usr/bin/env python3
"""Per family: the share of its reads that the reads themselves cannot give to one place (user 2026-12-07; the "dark"
list of Ebbert 2019 / Wadsworth 2026 and the multimapping ratio of Nolte 2026, read from RNA).

    family_read_classes.py PREFIX.copies.copies.tsv PREFIX.copies.merged_counts.tsv OUT.tsv
    family_read_classes.py --selftest

Both inputs are default products of stage `copies`; no BAM pass. A read is in exactly one row of the merged counts
(tools/merged_counts.py), so the rows add up:
  reads                  reads whose primary (or a place identical to it) is at a member of the family
  shared                 reads on a merged row: another place fits them with no difference at all
  contested              reads with a near-tied place that differs (also counted inside `shared` when the read has both)
  ambiguous_share        (shared + contested reads of unmerged rows) / reads: each read once
  shared_outside_family  reads on a merged row that also holds a locus outside every member span of this family. An UPPER
                         bound: with gene names a row joins all loci of those names, tied to each other or not; and the
                         loci the multicopy stage makes (MC_...) have no family row. Per read (2026-12-08, two runs):
                         about a tenth of the shared reads, nearly all MC_ loci or a second locus inside a member's span.
  loci                   members with a read
Limit: with an annotation the merged counts put two loci of one gene NAME in one row; a read shared between two
such loci is then not counted as shared (the row is read as one gene). Without an annotation nothing is hidden.
The `reads` column of PREFIX.copies.families.tsv is NOT this total (it counts reads in assembled transcripts), so the
report's own reads_shared / reads is not a share.
shortcut: a separate table by the user's choice (the report is under a byte-identity check); join it into
tools/copies_family_report.py as columns once that check is over, and drop this file."""
import sys, csv, re, collections

def table(copies, counts):
    """-> {family: [reads, shared, contested, ambiguous, shared_outside, loci set]}"""
    fam = {r['gene_id']: r['family_id'] for r in copies}
    spans = collections.defaultdict(list)
    for r in copies:
        if r.get('chrom'): spans[r['chrom']].append((int(r['start']), int(r['end']), r['family_id']))
    def family(l):
        """by id; else by the start the id carries (DN_CONTIG_START_EXONS) inside ONE family's member spans: the copy table
        lists a member under one locus id, and a second locus inside its span is the same member (audit 2026-12-08)"""
        if l not in fam:
            m = re.match(r'(?:MC_)?DN_(.+)_(\d+)_\d+(?:\.\d+)?$', l)
            fs = {f for a, b, f in spans[m.group(1)] if a <= int(m.group(2)) <= b} if m else set()
            fam[l] = fs.pop() if len(fs) == 1 else None
        return fam[l]
    T = collections.defaultdict(lambda: [0, 0, 0, 0, 0, set()])
    for r in counts:
        loci = r['loci'].split(','); n = int(r['reads']); c = int(r['reads_contested'])
        merged = int(r['genes']) > 1                     # several loci of ONE named gene are one row and not shared
        for l in loci: family(l)
        for f in {fam[l] for l in loci if fam[l]}:
            t = T[f]; t[0] += n; t[2] += c; t[3] += n if merged else c; t[5].update(l for l in loci if fam.get(l) == f)
            if merged:
                t[1] += n
                if any(fam.get(l) != f for l in loci): t[4] += n
    return T

def main(a):
    if a == ['--selftest']: return selftest()
    if len(a) != 3: sys.exit(__doc__)
    rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
    T = table(rd(a[0]), rd(a[1]))
    with open(a[2], 'w') as w:
        w.write('family_id\treads\tshared\tcontested\tambiguous_share\tshared_outside_family\tloci\n')
        for f, t in sorted(T.items(), key=lambda x: (-(x[1][3] / x[1][0] if x[1][0] else 0), -x[1][0], x[0])):
            w.write(f'{f}\t{t[0]}\t{t[1]}\t{t[2]}\t{t[3] / t[0] if t[0] else 0:.3f}\t{t[4]}\t{len(t[5])}\n')
    r = sum(t[0] for t in T.values()) or 1
    print(f'family_read_classes: {len(T)} families with reads, {r} reads, ambiguous {sum(t[3] for t in T.values()) / r:.3f} -> {a[2]}')

def selftest():
    cp = [{'gene_id': g, 'family_id': f} for g, f in (('a', 'F1'), ('b', 'F1'), ('c', 'F2'))] + [{'gene_id': 'DN_c1_100_2', 'family_id': 'F3', 'chrom': 'c1', 'start': '100', 'end': '900'}]
    row = lambda feat, n, c, loci: {'feature': feat, 'genes': str(feat.count('--') + 1), 'reads': str(n), 'reads_contested': str(c), 'loci': loci}
    T = table(cp, [row('a', 10, 2, 'a'), row('a--b', 5, 1, 'a,b'), row('b--x', 3, 0, 'b,x'), row('G', 4, 0, 'c,d'), row('y', 9, 9, 'y'), row('DN_c1_100_2--MC_DN_c1_500_3', 7, 0, 'DN_c1_100_2,MC_DN_c1_500_3'), row('DN_c1_950_1', 2, 0, 'DN_c1_950_1')])
    assert T['F1'][:5] == [18, 8, 3, 10, 3] and T['F1'][5] == {'a', 'b'}, T['F1']   # the contested read of a--b is counted once
    assert T['F2'][:5] == [4, 0, 0, 0, 0] and len(T) == 3, T['F2']                  # two loci of one named gene: not shared
    assert T['F3'][:5] == [7, 7, 0, 7, 0], T['F3']                                   # a second locus inside the member's span is the member
    print('family_read_classes selftest ok')

if __name__ == '__main__': main(sys.argv[1:])
