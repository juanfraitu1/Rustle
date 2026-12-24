"""Per read: where two alignments differ, which one the read agrees with (from tools/psv_labels.py, tag python-2026-12-23)."""
import bisect, itertools

def compact(cig, start, rev, L):
    """CIGAR tuples -> (= runs [(read start, read end, ref start)], {X read position: ref position}); read positions in the
    original orientation; M runs are not usable (no =/X)"""
    runs = []; xs = {}; q = 0; p = start
    for op, n in cig:
        if op == 7:
            runs.append((L - q - n, L - q, p + n - 1) if rev else (q, q + n, p)); q += n; p += n
        elif op == 8:
            for i in range(n): xs[(L - 1 - (q + i)) if rev else (q + i)] = p + i
            q += n; p += n
        elif op == 0: q += n; p += n
        elif op in (1, 4): q += n
        elif op in (2, 3): p += n
    runs.sort(); return runs, xs

def votes(recs):
    """recs {locus: (runs, xs, rev)} of one read -> [(pair (A, B) sorted, winner, winner ref pos)]: a position that is = at one
    locus and X at the other votes for the = locus"""
    out = []
    for a, b in itertools.combinations(sorted(recs), 2):
        for w, l in ((a, b), (b, a)):
            runs, _, rev = recs[w]
            for qp in recs[l][1]:
                i = bisect.bisect_right(runs, (qp, float('inf'), 0)) - 1
                if i >= 0 and runs[i][0] <= qp < runs[i][1]:
                    s, e, r = runs[i]; out.append(((a, b), w, r - (qp - s) if rev else r + (qp - s)))
    return out
