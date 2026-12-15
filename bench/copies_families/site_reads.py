#!/usr/bin/env python3
"""row 2434: what the reads say at each family site of family_sites.py -- recurrence and linkage to another copy.

    site_reads.py PREFIX BAM FASTA SITES.tsv OUT.tsv [--threads N]      |      site_reads.py --selftest

Per substitution site of SITES.tsv (family_sites.py output; indels skipped), primary alignments only:
  depth, alt reads, alt fraction; an alt read is `foreign` when, at the positions where its member differs from another
  member R of the family (family PAF, substitutions, the site excluded), it carries R's base at >= 2 of them and at more
  of them than the member's own base. foreign share = foreign alt reads / alt reads (also counted for ref reads).
Class, in this order: single (alt reads < 2), read_psv (foreign share >= 0.5), read_allele (alt fraction >= 0.15),
recurrent_low (the rest).
"""
import collections, multiprocessing, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from family_sites import BIN, COMP, spans, members_of, load_paf

MAX_READS = 300   # shortcut: first 300 primary reads per site, not a random sample; raise if deep sites matter


def pairs(rec):
    """aligned genome positions of an alignment record: yields (query_pos0, target_pos0) for M / = / X columns"""
    (_, qs0, _), (_, ts0, _), strand, qs, qe, ts, te, ops = rec
    qo, to = qs, 0
    for n, o in ops:
        if o in 'M=X':
            for k in range(n):
                yield qs0 + qo + k, ts0 + (ts + to + k if strand == '+' else te - 1 - (to + k))
        qo += n if o in 'MI=X' else 0; to += n if o in 'MD=X' else 0


def diffs(rec, side, genome):
    """{member position: (own base, other member's base)} where they differ; member = the `side` of rec"""
    rev = rec[2] == '-'; D = {}
    for qp, tp in pairs(rec):
        qb = genome(rec[0][0], qp).upper(); tb = genome(rec[1][0], tp).upper()
        if rev:
            tb = tb.translate(COMP)        # tb now in query orientation
        if qb == tb or qb not in 'ACGT' or tb not in 'ACGT':
            continue
        if side == 'q':
            D[qp] = (qb, tb)
        else:                              # member is the target: its own base is the genome base, the other is qb in target orientation
            D[tp] = (tb.translate(COMP) if rev else tb, qb.translate(COMP) if rev else qb)
    return D


def is_foreign(base_at, Ds, site):
    """base_at(pos) -> the read's base or None; Ds = list of diff maps; True if the read follows another member"""
    for D in Ds:
        other = own = 0
        for p, (o, r) in D.items():
            if p == site:
                continue
            b = base_at(p)
            if b == r: other += 1
            elif b == o: own += 1
        if other >= 2 and other > own:
            return True
    return False


def klass(depth, alt, foreign):
    if alt < 2: return 'single'
    if foreign / alt >= 0.5: return 'read_psv'
    if alt / depth >= 0.15: return 'read_allele'
    return 'recurrent_low'


G = {}   # per-worker state


def init(prefix, bam, fasta):
    import pysam
    F = pysam.FastaFile(fasta)
    G['genome'] = lambda c, p: F.fetch(c, p, p + 1) if 0 <= p < F.get_reference_length(c) else 'N'
    G['S'] = spans(prefix + '.fam.copies.tsv'); G['M'] = members_of(G['S'])
    G['P'] = load_paf(prefix + '.fam.loci.gated.paf'); G['bam'] = pysam.AlignmentFile(bam); G['D'] = {}


def relatives(chrom, pos, fams):
    """diff maps of every alignment covering pos whose other side is a member of one of fams"""
    out = []
    for s0, e0, rec, side in G['P'].get((chrom, pos // BIN), ()):
        if not (s0 <= pos < e0):
            continue
        other = rec[1] if side == 'q' else rec[0]
        if not any(c == other[0] and s <= other[1] and other[2] <= e for f in fams for c, s, e in G['M'][f]):
            continue
        k = (id(rec), side)
        if k not in G['D']:
            G['D'][k] = diffs(rec, side, G['genome'])
        out.append(G['D'][k])
    return out


def one(site):
    chrom, pos, ref, alt, fams = site
    Ds = relatives(chrom, pos, fams)
    depth = n_alt = f_alt = n_ref = f_ref = 0; seen = 0
    for r in G['bam'].fetch(chrom, pos, pos + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate or r.is_qcfail:
            continue
        seen += 1
        if seen > MAX_READS:
            break
        q = r.query_sequence
        ap = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
        if pos not in ap:
            continue                       # deletion / skip over the site
        b = q[ap[pos]].upper(); depth += 1
        base_at = lambda p: q[ap[p]].upper() if p in ap else None
        if b == alt:
            n_alt += 1; f_alt += is_foreign(base_at, Ds, pos)
        elif b == ref:
            n_ref += 1; f_ref += is_foreign(base_at, Ds, pos)
    cls = klass(depth, n_alt, f_alt) if depth else 'single'
    return (chrom, pos + 1, ref, alt, depth, n_alt, round(n_alt / depth, 3) if depth else 0, f_alt, n_ref, f_ref, len(Ds), cls)


def main(prefix, bam, fasta, sites, out, threads=1):
    by = collections.OrderedDict()
    with open(sites) as f:
        h = f.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        for ln in f:
            p = ln.rstrip('\n').split('\t')
            if p[ix['class']] == 'indel':
                continue
            k = (p[ix['chrom']], int(p[ix['position']]) - 1, p[ix['ref']].upper(), p[ix['alt']].upper())
            by.setdefault(k, set()).add(p[ix['family']])
    todo = [k + (sorted(v),) for k, v in by.items()]
    todo.sort(key=lambda s: (s[0], s[1]))  # neighbouring sites share alignments in a worker's cache
    with multiprocessing.Pool(threads, init, (prefix, bam, fasta)) as pool:
        rows = pool.map(one, todo, chunksize=max(1, len(todo) // (threads * 8) or 1))
    with open(out, 'w') as w:
        w.write('chrom\tposition\tref\talt\tdepth\talt_reads\talt_fraction\tforeign_alt\tref_reads\tforeign_ref\trelatives\tread_class\n')
        for r in rows:
            w.write('\t'.join(map(str, r)) + '\n')
    assert len(rows) == len(todo)
    n = collections.Counter(r[-1] for r in rows)
    print(f'sites {len(rows)}: ' + ', '.join(f'{k} {n[k]}' for k in ('single', 'read_psv', 'read_allele', 'recurrent_low')))


def selftest():
    G0 = {'a': 'ACGTACGTAC', 'b': 'TTACGAACGTACTT'}
    genome = lambda c, p: G0[c][p] if 0 <= p < len(G0[c]) else 'N'
    # '+': a 0..10 against b 2..12 ('ACGAACGTAC'), 10M: differs at a3 (T v A) = b5
    rec = (('a', 0, 10), ('b', 2, 12), '+', 0, 10, 0, 10, [(10, 'M')])
    assert diffs(rec, 'q', genome) == {3: ('T', 'A')}, diffs(rec, 'q', genome)
    assert diffs(rec, 't', genome) == {5: ('A', 'T')}
    # '-': a 0..4 'ACGT' against c 0..4 'ACCT' reversed (revcomp 'AGGT'): a1 C v G, a2 G (same)
    G0['c'] = 'ACCT'
    rm = (('a', 0, 4), ('c', 0, 4), '-', 0, 4, 0, 4, [(4, 'M')])
    assert dict(pairs(rm)) == {0: 3, 1: 2, 2: 1, 3: 0}
    assert diffs(rm, 'q', genome) == {1: ('C', 'G')} and diffs(rm, 't', genome) == {2: ('C', 'G')}, (diffs(rm, 'q', genome), diffs(rm, 't', genome))
    D = {1: ('C', 'A'), 4: ('G', 'T'), 7: ('A', 'C'), 9: ('C', 'G')}
    read_other = {1: 'A', 4: 'T', 7: 'A', 9: 'G'}      # three of R's bases, one own
    read_own = {1: 'C', 4: 'G', 7: 'C', 9: 'C'}        # one of R's, three own
    assert is_foreign(read_other.get, [D], 9) is True and is_foreign(read_own.get, [D], 7) is False
    assert is_foreign({1: 'A'}.get, [D], 9) is False   # one base only: not enough
    assert klass(10, 1, 1) == 'single' and klass(10, 4, 2) == 'read_psv' and klass(10, 4, 1) == 'read_allele' and klass(40, 4, 0) == 'recurrent_low'
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        selftest()
    elif len(a) in (5, 7) and (len(a) == 5 or a[5] == '--threads'):
        main(*a[:5], threads=int(a[6]) if len(a) == 7 else 1)
    else:
        sys.exit(__doc__)
