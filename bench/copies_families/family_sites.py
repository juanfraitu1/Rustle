#!/usr/bin/env python3
"""row 2429: one table per family of every variant site the reads show.

    family_sites.py PREFIX FASTA OUT.tsv      |      family_sites.py --selftest

Joins files a run already wrote, nothing is recomputed from reads:
  PREFIX.fam.copies.tsv            family members and their locus spans
  PREFIX.fam.loci.gated.paf        the alignments the families were built from (names chrom:start-end, 1-based, with cg)
  PREFIX.hap.vcf                   haplotypes stage (optional)
  PREFIX.copies.sequences.tsv      copies stage with RUSTLE_COPIES_SEQUENCES=1 (optional)
A site (chrom, 0-based position, alt) inside a member's locus span is classed, in this order:
  psv            the alt base is the genome base at the aligned position of another member of the family
  psv_and_allele the same, and a PASS + HAP row of the VCF
  allele         a PASS + HAP row of the VCF
  unexplained    neither: no copy in the reference has the base the reads show
  indel          an insertion / deletion (listed, not classed)
"""
import collections, os, re, sys
BIN = 100_000

COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def spans(fam_copies):
    """-> {chrom: sorted [(start0, end, family, member)]}; member = the gene id of the copies table"""
    S = collections.defaultdict(list)
    with open(fam_copies) as f:
        h = f.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        for ln in f:
            p = ln.rstrip('\n').split('\t')
            s, e = int(p[ix['locus_start']]), int(p[ix['locus_end']])
            S[p[ix['chrom']]].append((s, e, p[ix['family_id']], p[ix['gene_id']]))
    return binned(S)


def binned(by_chrom):
    """{chrom: [(start, end, *rest)]} -> {(chrom, bin): [entries overlapping the bin]}"""
    B = collections.defaultdict(list)
    for c, L in by_chrom.items():
        for x in L:
            for b in range(x[0] // BIN, (x[1] - 1) // BIN + 1):
                B[(c, b)].append(x)
    return B


def families_at(S, chrom, pos):
    """families whose member span holds pos (0-based) -> {family: member}"""
    out = {}
    for s, e, fam, mem in sorted(S.get((chrom, pos // BIN), ())):
        if s <= pos < e:
            out.setdefault(fam, mem)
    return out


def members_of(S):
    """family -> set of (chrom, start, end) member spans"""
    M = collections.defaultdict(set)
    for (c, _), L in S.items():
        for s, e, fam, _m in L:
            M[fam].add((c, s, e))
    return M


def span_name(n):
    """'chrom:start-end' (1-based inclusive) -> (chrom, start0, end)"""
    c, r = n.rsplit(':', 1); a, b = r.split('-')
    return c, int(a) - 1, int(b)


def load_paf(paf):
    """-> {(chrom): [(span_start0, span_end, record)]} for query and target sides, record = (q, t, strand, qs, qe, ts, te, ops)"""
    by = collections.defaultdict(list)
    with open(paf) as f:
        for ln in f:
            p = ln.rstrip('\n').split('\t')
            cg = next((x[5:] for x in p[12:] if x.startswith('cg:Z:')), None)
            if cg is None:
                continue
            ops = [(int(n), o) for n, o in re.findall(r'(\d+)([MID=X])', cg)]
            rec = (span_name(p[0]), span_name(p[5]), p[4], int(p[2]), int(p[3]), int(p[7]), int(p[8]), ops)
            by[rec[0][0]].append((rec[0][1], rec[0][2], rec, 'q'))
            by[rec[1][0]].append((rec[1][1], rec[1][2], rec, 't'))
    return binned(by)


def map_pos(rec, side, pos):
    """genome position pos (0-based) on one side of an alignment -> (chrom, position, reversed) on the other side, or None"""
    (qc, qs0, _), (tc, ts0, tl), strand, qs, qe, ts, te, ops = rec
    tlen = tl - ts0
    # walk the cigar in query order; target offsets run forward on '+', backward from te on '-'
    qo, to = qs, 0
    for n, o in ops:
        dq = n if o in 'MI=X' else 0; dt = n if o in 'MD=X' else 0
        if side == 'q':
            off = pos - qs0
            if o in 'M=X' and qo <= off < qo + n:
                k = off - qo
                tt = ts + to + k if strand == '+' else te - 1 - (to + k)
                return tc, ts0 + tt, strand == '-'
        else:
            off = pos - ts0
            if o in 'M=X':
                lo = ts + to if strand == '+' else te - to - n
                if lo <= off < lo + n:
                    k = off - lo if strand == '+' else (lo + n - 1) - off
                    return qc, qs0 + qo + k, strand == '-'
        qo += dq; to += dt
    return None


def vcf_rows(path):
    """-> {(chrom, pos0, alt): (filter, phased_hap)} for substitutions; indels in a list"""
    S, ind = {}, []
    if not os.path.exists(path):
        return S, ind
    for ln in open(path):
        if ln[0] == '#':
            continue
        p = ln.split('\t'); c, pos, ref, alts, flt, info = p[0], int(p[1]) - 1, p[3], p[4], p[6], p[7]
        for alt in alts.split(','):
            if len(ref) == 1 and len(alt) == 1:
                S[(c, pos, alt.upper())] = (flt, 'HAP' in info.split(';'))
            else:
                ind.append((c, pos, f'{ref}>{alt}', flt))
    return S, ind


def seq_rows(path):
    """-> {(chrom, pos0, alt): (reads, group)} substitutions of the recurrent sequences; indels in a list"""
    S, ind = {}, []
    if not os.path.exists(path):
        return S, ind
    with open(path) as f:
        h = f.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        for ln in f:
            p = ln.rstrip('\n').split('\t')
            at, reads, grp = p[ix['read_at']], int(p[ix['reads']]), p[ix['group']]
            chrom = at[3:].rsplit('_', 2)[0]   # DN_<chrom>_<start>_<n>
            for a in filter(None, p[ix['alleles']].split(',')):
                m = re.fullmatch(r'(\d+)([SID])(\S*)', a)
                if not m:
                    continue
                pos, kind, alt = int(m[1]) - 1, m[2], m[3].upper()   # written 1-based by recurrence_test.py
                if kind == 'S':
                    k = (chrom, pos, alt); r0 = S.get(k, (0, grp))
                    S[k] = (r0[0] + reads, r0[1])
                else:
                    ind.append((chrom, pos, kind + alt, reads, grp))
    return S, ind


def classify(S, P, genome, vcf, seqs):
    """genome(chrom, pos) -> base. Yields output rows; also returns counts for the completeness check"""
    rows, outside = [], 0
    M = members_of(S)
    for key in sorted(set(vcf) | set(seqs)):
        chrom, pos, alt = key
        fams = families_at(S, chrom, pos)
        if not fams:
            outside += 1
            continue
        ref = genome(chrom, pos).upper()
        flt, hap = vcf.get(key, ('.', False)); reads, grp = seqs.get(key, (0, '.'))
        for fam, mem in sorted(fams.items()):
            members = M[fam]
            psv_with = set()
            for s0, e0, rec, side in P.get((chrom, pos // BIN), ()):
                if not (s0 <= pos < e0):
                    continue
                other = rec[1] if side == 'q' else rec[0]
                if (other[0], other[1], other[2]) not in members and not any(c == other[0] and s <= other[1] and other[2] <= e for c, s, e in members):
                    continue
                m = map_pos(rec, side, pos)
                if not m:
                    continue
                oc, op, rev = m
                if oc == chrom and op == pos:
                    continue
                b = genome(oc, op).upper(); b = b.translate(COMP) if rev else b
                if b == alt:
                    psv_with.add(f'{oc}:{op + 1}')
            allele = flt == 'PASS' and hap
            cls = ('psv_and_allele' if allele else 'psv') if psv_with else 'allele' if allele else 'unexplained'
            rows.append((fam, mem, chrom, pos + 1, ref, alt, cls, ','.join(sorted(psv_with)) or '.', flt, reads, grp,
                         'both' if key in vcf and key in seqs else 'vcf' if key in vcf else 'sequences'))
    return rows, outside


def main(prefix, fasta, out):
    import pysam
    F = pysam.FastaFile(fasta)
    genome = lambda c, p: F.fetch(c, p, p + 1) if 0 <= p < F.get_reference_length(c) else 'N'
    S = spans(prefix + '.fam.copies.tsv'); P = load_paf(prefix + '.fam.loci.gated.paf')
    vcf, vind = vcf_rows(prefix + '.hap.vcf'); seqs, sind = seq_rows(prefix + '.copies.sequences.tsv')
    rows, outside = classify(S, P, genome, vcf, seqs)
    keys = set(vcf) | set(seqs); inside = len(keys) - outside
    with open(out, 'w') as w:
        w.write('family\tmember\tchrom\tposition\tref\talt\tclass\tpsv_with\tvcf_filter\tsequence_reads\ttied_group\tsource\n')
        for r in rows:
            w.write('\t'.join(map(str, r)) + '\n')
        for c, p, a, flt in vind:
            for fam, mem in sorted(families_at(S, c, p).items()):
                w.write(f'{fam}\t{mem}\t{c}\t{p + 1}\t.\t{a}\tindel\t.\t{flt}\t0\t.\tvcf\n')
        for c, p, a, r, g in sind:
            for fam, mem in sorted(families_at(S, c, p).items()):
                w.write(f'{fam}\t{mem}\t{c}\t{p + 1}\t.\t{a}\tindel\t.\t.\t{r}\t{g}\tsequences\n')
    # completeness: every substitution inside a family span is in at least one row, and once per family holding it
    got = {(r[2], r[3] - 1, r[5]) for r in rows}
    assert len(got) == inside, (len(got), inside)
    n = collections.Counter(r[6] for r in rows)
    print(f'substitutions {len(keys)}: inside a family span {inside}, outside {outside}; rows {len(rows)}: '
          + ', '.join(f'{k} {n[k]}' for k in ('psv', 'psv_and_allele', 'allele', 'unexplained')) + f'; indels {len(vind) + len(sind)} listed')


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    G = {'c1': 'AAAAACGTACGTAAAAA' + 'T' * 10, 'c2': 'TTTTTTTTTTTACGTACGTTTTT', 'c3': 'GGGGGGGGGG'}
    genome = lambda c, p: G[c][p] if 0 <= p < len(G[c]) else 'N'
    # c1 span 5..13 (0-based 5-12 'CGTACGTA') aligned '+' to c2 11..19 ('ACGTACGT' shifted by one: c1[5]='C' <-> c2[12]='C')
    open(d + '/x.fam.copies.tsv', 'w').write('family_id\tgene_id\tchrom\tlocus_start\tlocus_end\n'
                                             'F1\tg1\tc1\t5\t13\nF1\tg2\tc2\t12\t20\nF2\tg3\tc3\t0\t10\n')
    # 8M: c1:6-13 (1-based) -> c2:13-20; one '-' record c1 -> c2 reversed for the strand walk
    open(d + '/x.fam.loci.gated.paf', 'w').write(
        'c1:6-13\t8\t0\t8\t+\tc2:13-20\t8\t0\t8\t8\t8\t60\tcg:Z:8M\n')
    P = load_paf(d + '/x.fam.loci.gated.paf'); S = spans(d + '/x.fam.copies.tsv')
    assert map_pos(P[('c1', 0)][0][2], 'q', 5) == ('c2', 12, False) and map_pos(P[('c2', 0)][0][2], 't', 19) == ('c1', 12, False)
    # minus strand: query 0..4 against target reversed, 2M1D2M
    rec = (('a', 0, 4), ('b', 100, 105), '-', 0, 4, 0, 5, [(2, 'M'), (1, 'D'), (2, 'M')])
    assert [map_pos(rec, 'q', i)[1] for i in range(4)] == [104, 103, 101, 100], [map_pos(rec, 'q', i) for i in range(4)]
    assert [map_pos(rec, 't', 100 + i) for i in (4, 3, 2, 1, 0)] == [('a', 0, True), ('a', 1, True), None, ('a', 2, True), ('a', 3, True)]
    # sites: c1 pos 6 genome G; c2 at the aligned pos 13 has G too -> alt must differ. Make the read alt = c2's base at pos 8 <-> c2 15
    # c1[8]='A', c2[15]='A' (same) ; c1[9]='C', c2[16]='C'. Put a real PSV: change c2 so that c2[14]='A' while c1[7]='T'
    G['c2'] = G['c2'][:14] + 'A' + G['c2'][15:]
    vcf = {('c1', 7, 'A'): ('PASS', True),                  # alt = c2's base -> psv_and_allele
           ('c1', 9, 'G'): ('PASS', True),                  # allele only
           ('c1', 10, 'T'): ('dense', False),               # neither -> unexplained (flag kept)
           ('c3', 2, 'A'): ('PASS', True),                  # family F2, no alignment -> allele
           ('c1', 20, 'C'): ('PASS', True)}                 # outside every span
    seqs = {('c1', 7, 'A'): (6, 'grp1'), ('c2', 14, 'T'): (5, 'grp1')}   # c2 14 alt T = c1's base at 7 -> psv
    rows, outside = classify(S, P, genome, vcf, seqs)
    got = {(r[2], r[3] - 1, r[5]): (r[6], r[11]) for r in rows}
    want = {('c1', 7, 'A'): ('psv_and_allele', 'both'), ('c1', 9, 'G'): ('allele', 'vcf'), ('c1', 10, 'T'): ('unexplained', 'vcf'),
            ('c3', 2, 'A'): ('allele', 'vcf'), ('c2', 14, 'T'): ('psv', 'sequences')}
    assert got == want and outside == 1, (got, outside)
    assert next(r for r in rows if r[3] == 15)[7] == 'c1:8'
    # sequences table parsing: chrom from read_at, alleles kinds
    open(d + '/s.tsv', 'w').write('group\tloci\tread_at\tcandidate\treads\talleles\tp\tambiguous_reads\tread_names\tisoform\n'
                                  'G\tDN_c1_5_2\tDN_c1_5_2\t1\t4\t8SA,10IAC\t0.01\t0\tr1\t1\n'
                                  'G\tDN_c1_5_2\tDN_c1_5_2\t2\t3\t8SA\t0.01\t0\tr2\t1\n'
                                  'G\tDN_NC_1.2_5_2\tDN_NC_1.2_5_2\t3\t2\treference\t1\t0\tr3\t1\n')
    s, i = seq_rows(d + '/s.tsv')
    assert s == {('c1', 7, 'A'): (7, 'G')} and i == [('c1', 9, 'IAC', 4, 'G')], (s, i)
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        selftest()
    elif len(sys.argv) == 4:
        main(*sys.argv[1:])
    else:
        sys.exit(__doc__)
