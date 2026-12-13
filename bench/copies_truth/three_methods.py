#!/usr/bin/env python3
"""PREREG r2102 (docs/PREREG_three_methods_2026-12-04.md): Winnowmap, Strainy / correlation clustering and IsoCon's
clustering as ways to place multi-copy reads, against minimap2's primary, on the truth by place of row 2085.

  prep MM.bam REF.copies.tsv GENES.tsv GENOME.fa OUTDIR F1,F2,...
      per family (reads = primary on a copy of the family): OUTDIR/F/reads.fa, reads.mixed.fq (half reverse-complemented:
      Strainy's SNP filter needs both strands, row 2051), ref.fa (the copy holding most primaries, +-2 kb), ids.tsv;
      OUTDIR/port/{copies.tsv,net.tsv} for copy_phasing
  clusters OUTDIR        -> OUTDIR/{strainy,isocon,port}.clusters.tsv (read, cluster), OUTDIR/isocon.cand.fa
  score NAME A.bam B.bam REF.bam A.gtf B.gtf REF.copies.tsv REF.gtf A.cp B.cp A.copies B.copies GAIN_FAMS CTRL_FAMS ARM...
      ARM = wm:LABEL=BAM | cl:LABEL=CLUSTERS.tsv | cons:LABEL=CLUSTERS.tsv,CAND.bam
  three_methods.py --selftest"""
import sys, os, re, glob, json, hashlib, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import own_genome_sim as O
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def prep(mm, ref_cop, genes, genome, out, fams):
    import pysam
    R = O.read_copies(ref_cop); fams = fams.split(','); BASE = O.placements(mm, O.gtf_blocks(ref_cop[:-len('.copies.tsv')] + '.gtf'))
    pool = collections.defaultdict(list)
    for q, v in BASE.items():
        if v[0] and R[v[0]][0] in fams: pool[R[v[0]][0]].append(q)
    want = {q for v in pool.values() for q in v}; seq = {}
    for r in pysam.AlignmentFile(mm, check_sq=False):
        if r.query_name in want and not r.is_secondary and not r.is_supplementary and r.query_sequence:
            seq[r.query_name] = r.query_sequence.translate(COMP)[::-1] if r.is_reverse else r.query_sequence
    fa = pysam.FastaFile(genome); os.makedirs(out + '/port', exist_ok=True)
    with open(out + '/port/net.tsv', 'w') as nw:
        nw.write('family\tread\tused\tvia\n')
        for f in fams:
            D = f'{out}/{f}'; os.makedirs(D, exist_ok=True); rs = sorted(q for q in pool[f] if q in seq)
            rep = collections.Counter(BASE[q][0] for q in rs).most_common(1)[0][0]; _, c, a, z = R[rep][:4]
            open(f'{D}/ref.fa', 'w').write(f'>{f}_{rep}\n{fa.fetch(c, max(0, a - 2000), z + 2000).upper()}\n')
            with open(f'{D}/reads.fa', 'w') as w, open(f'{D}/reads.mixed.fq', 'w') as m, open(f'{D}/ids.tsv', 'w') as iw:
                for i, q in enumerate(rs):      # short ids: IsoCon and Strainy never see the '/' of the read names
                    s = seq[q]; w.write(f'>r{i}\n{s}\n'); iw.write(f'r{i}\t{q}\n'); nw.write(f'{f}\t{q}\t1\tB\n')
                    if int(hashlib.md5(q.encode()).hexdigest(), 16) % 2: s = s.translate(COMP)[::-1]
                    m.write(f'@r{i}\n{s}\n+\n{"I" * len(s)}\n')
            print(f, 'reads', len(rs), 'representative', rep, f'{c}:{a}-{z}', flush=True)
    with open(out + '/port/copies.tsv', 'w') as cw:     # the reference's gene models of these families, in copy_phasing's format
        cw.write('family_id\tcopy_idx\ttid\tchrom\tstart\tend\tstrand\texons\n'); n = collections.Counter()
        for l in list(open(genes))[1:]:
            g, _, f, c, s, e, st, ex = l.rstrip('\n').split('\t')
            if f in fams: cw.write(f'{f}\t{n[f]}\t{g}\t{c}\t{s}\t{e}\t{st}\t{ex}\n'); n[f] += 1

def clusters(out):
    n = collections.Counter()
    with open(out + '/strainy.clusters.tsv', 'w') as sw, open(out + '/isocon.clusters.tsv', 'w') as iw, open(out + '/isocon.cand.fa', 'w') as cf:
        for D in sorted(glob.glob(out + '/F*/')):
            f = D.rstrip('/').split('/')[-1]; ids = dict(l.split() for l in open(D + 'ids.tsv')); seen = set()
            for p in glob.glob(D + 'strainy/intermediate/clusters/clusters_*.csv'):
                if p.endswith('_MERGED.csv'): continue
                for l in list(open(p))[1:]:
                    x = l.rstrip('\n').split(',')
                    if x[1] not in seen: seen.add(x[1]); sw.write(f'{ids[x[1]]}\t{f}:{os.path.basename(p)}:{x[2]}\n'); n['strainy'] += 1
            fin = set()
            if os.path.exists(D + 'isocon/final_candidates.fa'):
                for l in open(D + 'isocon/final_candidates.fa'):
                    if l[0] == '>': c = re.match(r'>(transcript_\d+_support_\d+)', l).group(1); fin.add(c); cf.write(f'>{f}:{c}\n')
                    else: cf.write(l)
                for l in open(D + 'isocon/cluster_info.tsv'):
                    x = l.split('\t')
                    if x[1] in fin: iw.write(f'{ids[x[0]]}\t{f}:{x[1]}\n'); n['isocon'] += 1
                    else: n['isocon read on a candidate not in the final set'] += 1
    with open(out + '/port.clusters.tsv', 'w') as pw:
        if os.path.exists(out + '/port/dump.jsonl'):
            for l in open(out + '/port/dump.jsonl'):
                d = json.loads(l); seen = set()
                for i, m in enumerate(d['merged']):
                    for q in m['reads']:
                        if q not in seen: seen.add(q); pw.write(f'{q}\t{d["family"]}:m{i}\n'); n['port'] += 1
    for k, v in sorted(n.items()): print(k, v)

def name_cluster(members, g0, clear, right_at=None):
    """the copy a cluster stands for. vote: the copy holding most primaries of the cluster's CLEAR reads (no clear read: of
    all its reads). oracle (right_at given, a ceiling, not a method): the members' primary copy at which most members are right."""
    if right_at:
        opts = sorted({g0[q] for q in members if g0.get(q)})
        return max(opts, key=lambda g: sum(right_at(q, g) for q in members)) if opts else None
    for pick in (lambda q: clear(q), lambda q: True):
        c = collections.Counter(g0[q] for q in members if g0.get(q) and pick(q))
        if c: return sorted(c.items(), key=lambda x: (-x[1], x[0]))[0][0]

def fixed_name(members, call):
    """the copy most of the cluster's fixed-site calls name: needs >= 2 calls and more than half of them (row 2111)"""
    c = collections.Counter(call[q][0] for q in members if q in call and call[q][0] != '.')
    return c.most_common(1)[0][0] if c and c.most_common(1)[0][1] >= 2 and c.most_common(1)[0][1] * 2 > sum(c.values()) else None

def score(name, a_bam, b_bam, ref_bam, a_gtf, b_gtf, ref_cop, ref_gtf, a_cp, b_cp, a_cop, b_cop, gain, ctrl, *arms):
    by = O.gtf_blocks(ref_gtf); P = {'A': O.hap_primaries(a_bam, O.gtf_blocks(a_gtf)), 'B': O.hap_primaries(b_bam, O.gtf_blocks(b_gtf))}
    CP = {'A': O.load_cp(a_cp), 'B': O.load_cp(b_cp)}; R = O.read_copies(ref_cop); COP = {'A': O.read_copies(a_cop), 'B': O.read_copies(b_cop)}
    BASE = O.placements(ref_bam, by); g0 = {q: v[0] for q, v in BASE.items()}; clear = lambda q: q in BASE and not BASE[q][2]
    gain = set(gain.split(',')); ctrl = set(ctrl.split(',')); CAND = {}; FAM = {}
    for q in set(P['A']) | set(P['B']):
        cand, lc = O.candidates(P['A'].get(q), P['B'].get(q))
        if cand: CAND[q] = cand; FAM[q] = COP[cand[0][0]][cand[0][1]][0]
    cls = lambda q, g: O.best_class({O.classify(c, g, CP[h].get(c, ('UNDEFINED', '.')), R) for h, c in CAND[q]})
    K0 = {q: cls(q, g0.get(q)) for q in CAND}; scored = [q for q in CAND if K0[q] != 'UNDEFINED']
    right0 = sum(K0[q] == 'RIGHT' for q in scored)
    print(f'# {name}: scored reads {len(scored)}, primary right {right0} = {right0 / len(scored):.4f}; rival within 10 ms: {sum(not clear(q) for q in scored)}')
    scope = {'all': scored, 'gain': [q for q in scored if FAM[q] in gain], 'control': [q for q in scored if FAM[q] in ctrl]}
    scope['panel'] = scope['gain'] + scope['control']
    for s, v in scope.items(): print(f'# scope {s}: reads {len(v)}, not right under the primary {sum(K0[q] != "RIGHT" for q in v)}')
    A = {}; CALL = {}                                   # arm -> {read: copy}; a read not in it keeps its primary
    for a in arms:
        kind, rest = a.split(':', 1); lab, path = rest.split('=', 1)
        if kind == 'fx':                                 # fixed-site calls (fixed_sites.py): read, called copy, copies it beats
            CALL = {f[0]: (f[1], set(f[2].split(','))) for f in (l.rstrip('\n').split('\t') for l in open(path))}
            mv = {q: c for q, (c, bt) in CALL.items() if c != '.' and g0.get(q) in bt}   # moves only off a primary the call beats
            A[lab + '.contested'] = {q: c for q, c in mv.items() if not clear(q)}; A[lab + '.everyread'] = mv
            print(f'# {lab}: reads with a call {len(CALL)}, call on a copy the reference lacks {sum(c == "." for c, _ in CALL.values())}, moves {len(mv)}'); continue
        if kind == 'wm':
            W = O.placements(path, by); A[lab] = {q: (W[q][0] if q in W else None) for q in scored}
            print(f'# {lab}: reads with a primary {sum(q in W for q in scored)} of {len(scored)}'); continue
        cons = None
        if kind == 'cons': path, cb = path.split(','); cons = {q: v[0] for q, v in O.placements(cb, by).items()}
        M = collections.defaultdict(list)
        for l in open(path):
            q, c = l.rstrip('\n').split('\t'); M[c].append(q)
        nr = sum(len(v) for v in M.values()); print(f'# {lab}: clusters {len(M)}, reads clustered {nr}, clusters of one read {sum(len(v) == 1 for v in M.values())}')
        ra = lambda q, g: q in K0 and K0[q] != 'UNDEFINED' and cls(q, g) == 'RIGHT'
        namers = [('consensus', lambda m, c: cons.get(c))] if cons is not None else [('vote', lambda m, c: name_cluster(m, g0, clear)), ('oracle', lambda m, c: name_cluster(m, g0, clear, ra))]
        if cons is None and CALL: namers.append(('fixed', lambda m, c: fixed_name(m, CALL)))
        for nm, fn in namers:
            G = {c: fn(m, c) for c, m in M.items()}
            for sc in ('contested', 'everyread'):
                A[f'{lab}.{nm}.{sc}'] = {q: G[c] for c, m in M.items() if G[c] for q in m if sc == 'everyread' or not clear(q)}
    print('arm', 'scope', 'reads', 'right_primary', 'right_arm', 'moved', 'fixed', 'broken', 'net', 'not_right_primary', 'verdict', sep='\t')
    for lab, asg in A.items():
        for s, v in scope.items():
            mv = fx = br = 0
            for q in v:
                if q not in asg or asg[q] == g0.get(q): continue
                mv += 1; k = cls(q, asg[q]); fx += K0[q] != 'RIGHT' and k == 'RIGHT'; br += K0[q] == 'RIGHT' and k != 'RIGHT'
            r0 = sum(K0[q] == 'RIGHT' for q in v); n0 = len(v) - r0; net = fx - br
            print(lab, s, len(v), r0, r0 + net, mv, fx, br, net, n0, verdict(fx, br, n0), sep='\t')
    print('# per family (reported, no bar): arm, family, half of the panel, reads, not right under the primary, moved, fixed, broken; families with >= 5 fixed + broken')
    for lab, asg in A.items():
        T = collections.defaultdict(collections.Counter)
        for q in scored:
            t = T[FAM[q]]; t['n'] += 1; t['n0'] += K0[q] != 'RIGHT'
            if q not in asg or asg[q] == g0.get(q): continue
            k = cls(q, asg[q]); t['mv'] += 1; t['fx'] += K0[q] != 'RIGHT' and k == 'RIGHT'; t['br'] += K0[q] == 'RIGHT' and k != 'RIGHT'
            if os.environ.get('TM_MOVES'): open(os.environ['TM_MOVES'], 'a').write(f'{lab}\t{q}\t{FAM[q]}\t{g0.get(q)}\t{asg[q]}\t{K0[q]}\t{k}\n')   # every moved read, for a hand check
        for f, t in sorted(T.items(), key=lambda x: -(x[1]['fx'] + x[1]['br'])):
            if t['fx'] + t['br'] >= 5: print('fam', lab, f, 'gain' if f in gain else 'control' if f in ctrl else 'other', t['n'], t['n0'], t['mv'], t['fx'], t['br'], sep='\t')

def verdict(fixed, broken, n0):
    """registered: HELPS = net gain >= 10% of the reads the primary places wrongly and fixed >= 2 x broken; HURTS = net loss
    of that size; else NO DIFFERENCE"""
    net = fixed - broken
    return 'HELPS' if net >= 0.10 * n0 and fixed >= 2 * broken and net > 0 else 'HURTS' if net <= -0.10 * n0 and net < 0 else 'NO DIFFERENCE'

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        g0 = {'a': 'X', 'b': 'X', 'c': 'Y', 'd': 'Y', 'e': 'Y', 'f': None}; cl = lambda q: q in ('a', 'b')
        assert name_cluster(list('abcde'), g0, cl) == 'X'                                   # clear reads decide, though Y has more primaries
        assert name_cluster(list('cdef'), g0, cl) == 'Y' and name_cluster(['f'], g0, cl) is None
        assert name_cluster(list('abcde'), g0, cl, lambda q, g: g == 'Y') == 'Y'            # the oracle takes the copy most reads are right at
        assert verdict(100, 10, 600) == 'HELPS' and verdict(100, 60, 600) == 'NO DIFFERENCE' and verdict(5, 80, 600) == 'HURTS' and verdict(0, 0, 0) == 'NO DIFFERENCE'
        assert fixed_name(list('abcd'), {'a': ('X', ()), 'b': ('X', ()), 'c': ('Y', ()), 'd': ('.', ())}) == 'X' and fixed_name(['a'], {'a': ('X', ())}) is None
        print('selftest ok')
    elif a and a[0] in ('prep', 'clusters', 'score'): globals()[a[0]](*a[1:])
    else: sys.exit(__doc__)
