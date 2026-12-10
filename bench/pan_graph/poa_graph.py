#!/usr/bin/env python3
"""Row 2221: the family graph built by partial order alignment (abPOA) beside the one built by minimap2 + seqwish.

    poa_graph.py build   FAMILY_DIR OUT_DIR [LIMIT_S [seqwish,poa,poa_seed]]   the graphs from FAMILY_DIR/{loci.fa,tx.gtf} -> OUT_DIR/{seqwish,poa}/, build.tsv
    poa_graph.py compare OUT_DIR [JOBS]                 -> OUT_DIR/{pairs.tsv,members.tsv,summary.json}
    poa_graph.py recruit FAMILY_DIR OUT_DIR JOBS OTHER_FAMILY_DIR[,...]    Amendment 1 -> OUT_DIR/{recruit.tsv,recruit.json}
    poa_graph.py judge   ROW_DIR FAMILY[,FAMILY...]                         tables + claims from fam/, cmp/, rec/ of run.sbatch
    poa_graph.py --selftest
    (python with pyabpoa; minimap2, seqwish, vg on PATH; psv_colors.py beside this file)

FAMILY_DIR is an output directory of gene_graph.build (family_splicing.py). The seqwish graph is gene_graph.build as
it is. The abPOA graph goes through the SAME function: its minimap2 call returns nothing and its seqwish call is
replaced by write_poa (alignment of all loci -> one node per base and column -> `vg mod -u`), so `vg rna`, the
transcript paths and junctions.tsv are made by one code for both.
compare, per pair of members and graph: matching bases (on nodes both paths visit once), substitution sites (equal
private stretches between neighbouring shared nodes, per base, keyed by both positions), length differences, junction
statuses and family_splicing.similarity; per graph: folds (a node one path visits twice), psv_colors sites.
shortcut: a pair's sites are read between neighbouring shared nodes in BOTH paths' order, so a rearranged stretch
gives no site in either graph; count rearrangements from loci.paf if they matter."""
import sys, os, json, time, subprocess, collections, itertools, resource
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gene_graph, family_splicing
HERE = os.path.dirname(os.path.abspath(__file__))

def load(fam):                                                  # -> {tag: (sequence, {transcript: local exons})} as gene_graph.build takes it
    seq, tag = {}, None
    for l in open(os.path.join(fam, 'loci.fa')):
        if l[0] == '>': tag = l[1:].strip(); seq[tag] = []
        else: seq[tag].append(l.strip())
    T = {t: collections.defaultdict(list) for t in seq}
    for l in open(os.path.join(fam, 'tx.gtf')):
        f = l.rstrip('\n').split('\t')
        tx = f[8].split('transcript_id "')[1].split('"')[0]
        T[f[0]][tx.split('|', 1)[1]].append((int(f[3]) - 1, int(f[4])))
    return {t: (''.join(s), {k: sorted(v) for k, v in T[t].items()}) for t, s in seq.items()}

def write_poa(loci, gfa, seed=False):                           # all loci in one partial order alignment -> GFA with one path per locus
    tags = list(loci)
    if seed:                                                    # Amendment 2: abpoa -S (minimizer anchors, POA between them); the python binding has no such switch
        fa = os.path.join(os.path.dirname(gfa), 'loci.fa'); m = fasta_rows(gene_graph.sh([os.environ.get('ABPOA', 'abpoa'), '-S', '-r', '1', fa]))
        rows = [m[t] for t in tags]
    else:
        import pyabpoa
        rows = pyabpoa.msa_aligner().msa([loci[t][0] for t in tags], out_cons=False, out_msa=True).msa_seq
    assert all(r.replace('-', '') == loci[t][0] for t, r in zip(tags, rows))
    ids, paths = {}, []
    for r in rows:                                              # node = (column, base)
        paths.append([ids.setdefault((c, b), len(ids) + 1) for c, b in enumerate(r) if b != '-'])
    raw = gfa + '.1bp.gfa'
    with open(raw, 'w') as f:
        f.write('H\tVN:Z:1.0\n')
        for (c, b), i in ids.items(): f.write(f'S\t{i}\t{b}\n')
        for u, v in sorted({e for p in paths for e in zip(p, p[1:])}): f.write(f'L\t{u}\t+\t{v}\t+\t0M\n')
        for t, p in zip(tags, paths): f.write(f'P\t{t}\t' + ','.join(f'{i}+' for i in p) + '\t*\n')
    gene_graph.sh(['vg', 'convert', '-g', raw, '-p'], gfa + '.1bp.pg')
    gene_graph.sh(['vg', 'mod', '-u', gfa + '.1bp.pg'], gfa + '.vg')
    gene_graph.sh(['vg', 'convert', '-f', gfa + '.vg'], gfa)
    for x in ('.1bp.pg', '.vg'): os.remove(gfa + x)

def fasta_rows(text):
    out, t = {}, None
    for l in text.splitlines():
        if l[:1] == '>': t = l[1:].strip(); out[t] = ''
        elif t: out[t] += l.strip()
    return out

def one(kind, fam, out):
    loci = load(fam)
    if kind != 'seqwish':
        real = gene_graph.sh
        def sh(cmd, o=None):
            if cmd[0] == 'minimap2': return ''
            if cmd[0] == 'seqwish': write_poa(loci, cmd[cmd.index('-g') + 1], kind == 'poa_seed'); return ''
            return real(cmd, o)
        gene_graph.sh = sh
    json.dump(gene_graph.build(out, loci), open(os.path.join(out, 'build.json'), 'w'))

def build(fam, out, limit, kinds=('seqwish', 'poa')):
    os.makedirs(out, exist_ok=True); rows = []
    for kind in kinds:
        t0 = time.time(); r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        try: rc = subprocess.run([sys.executable, __file__, '_one', kind, fam, os.path.join(out, kind)], timeout=limit).returncode
        except subprocess.TimeoutExpired: rc = 'timeout'
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)       # shortcut: peak of the largest child so far, so the second builder's figure is a floor of max(both)
        rows.append((kind, rc, round(time.time() - t0, 1), round(r1.ru_maxrss / 1e6, 2), round(r1.ru_utime + r1.ru_stime - r0.ru_utime - r0.ru_stime, 1)))
        print(*rows[-1], flush=True)
    new = not os.path.exists(os.path.join(out, 'build.tsv'))    # a later call adds its builders to the table
    with open(os.path.join(out, 'build.tsv'), 'a') as f:
        f.write(('builder\texit\twall_s\tpeak_gb_so_far\tcpu_s\n' if new else '') + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))

# ---- compare
def graph(d):                                                   # -> node lengths, {member: [(node, offset)]} of nodes visited once, folds per member
    S, P = {}, {}
    for l in open(os.path.join(d, 'graph.gfa')):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': S[c[1]] = len(c[2])
        elif c[0] == 'P': P[c[1]] = [x[:-1] for x in c[2].split(',')]
    once, folds = {}, {}
    for t, p in P.items():
        n = collections.Counter(p); o = 0; out = []; cf = 0     # cf: folded bases before this node
        for x in p:
            if n[x] == 1: out.append((x, o, cf))
            else: cf += S[x]
            o += S[x]
        once[t] = out; folds[t] = (sum(1 for x in n if n[x] > 1), sum(S[x] * n[x] for x in n if n[x] > 1), o)
    return S, once, folds

def pair_sites(S, A, B):                                        # two members' once-visited nodes -> matching bases, substitution site keys, length-difference keys
    ina = {x for x, *_ in A}; ib = {x: (i, o, c) for i, (x, o, c) in enumerate(e for e in B if e[0] in ina)}   # rank among the shared nodes, in B's order
    sh = [(x, oa, ca, *ib[x]) for x, oa, ca in A if x in ib]
    match = sum(S[x] for x, *_ in sh); sub, ln, subc, lnc = set(), set(), set(), set()
    for (x, oa, ca, i, ob, cb), (y, pa, da, j, pb, db) in zip(sh, sh[1:]):
        if j != i + 1: continue                                 # not neighbours in B's order: rearranged, not read
        la, lb = pa - oa - S[x], pb - ob - S[x]; clean = ca == da and cb == db      # no folded node of either member in the stretch
        if la == lb:
            k = {(oa + S[x] + k, ob + S[x] + k) for k in range(la)}; sub |= k
            if clean: subc |= k
        elif la >= 0 and lb >= 0:
            ln.add((oa + S[x], ob + S[x]))
            if clean: lnc.add((oa + S[x], ob + S[x]))
    return match, sub, ln, subc, lnc                            # sub / ln as registered; subc / lnc = Amendment 3 (a folded node between two shared nodes is not a substitution)

def statuses(d):                                                # {member: {junction: used / site / absent}}
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'junctions.tsv'))]
    return {t: {(r[0], r[1]): r[3 + k] for r in rows[1:]} for k, t in enumerate(rows[0][3:])}

def jcount(sa, sb):
    both = sum(sa[j] == sb[j] == 'used' for j in sa)
    one = sum('used' in (sa[j], sb[j]) and 'absent' not in (sa[j], sb[j]) for j in sa) - both
    out = sum('used' in (sa[j], sb[j]) and 'absent' in (sa[j], sb[j]) for j in sa)
    return both, one, out, family_splicing.similarity(sa, sb)

G = {}
def pair_row(ab):
    a, b = ab; r = [a, b]; subs = []; subc = []
    for k in ('seqwish', 'poa'):
        S, once, _ = G[k]; m, sub, ln, sc, lc = pair_sites(S, once[a], once[b]); subs.append(sub); subc.append(sc)
        bo, on, ou, sim = jcount(G[k + '.j'][a], G[k + '.j'][b])
        r += [m, len(sub), len(ln), bo, on, ou, '' if sim is None else round(sim, 4), len(sc), len(lc)]
    return r + [len(subs[0] & subs[1]), len(subs[0] | subs[1]), len(subc[0] & subc[1]), len(subc[0] | subc[1])]

def compare(out, jobs):
    import multiprocessing
    for k in ('seqwish', 'poa'): G[k] = graph(os.path.join(out, k)); G[k + '.j'] = statuses(os.path.join(out, k))
    tags = sorted(G['seqwish'][1]); assert tags == sorted(G['poa'][1])
    with multiprocessing.Pool(jobs) as pool: rows = pool.map(pair_row, itertools.combinations(tags, 2), chunksize=64)
    cols = ['a', 'b'] + [f'{k}_{c}' for k in ('seqwish', 'poa') for c in ('match', 'sub', 'len', 'j_both', 'j_one', 'j_out', 'similarity', 'subc', 'lenc')] + ['sub_both', 'sub_either', 'subc_both', 'subc_either']
    with open(os.path.join(out, 'pairs.tsv'), 'w') as f:
        f.write('\t'.join(cols) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
    R = [dict(zip(cols, r)) for r in rows]
    share = {k: collections.Counter() for k in ('seqwish', 'poa')}   # bases a member shares with its best partner
    for r in R:
        for k in share:
            for t in (r['a'], r['b']): share[k][t] = max(share[k][t], r[k + '_match'])
    inv = set()
    for l in open(os.path.join(out, 'seqwish', 'loci.paf')):
        c = l.split('\t')
        if c[4] == '-': inv.update((c[0], c[5]))
    with open(os.path.join(out, 'members.tsv'), 'w') as f:
        f.write('member\tlength\tseqwish_best_match\tpoa_best_match\treverse_alignment\tnot_placed\tseqwish_fold_nodes\tseqwish_fold_bases\tpoa_fold_nodes\n')
        for t in tags:
            f.write(f"{t}\t{G['seqwish'][2][t][2]}\t{share['seqwish'][t]}\t{share['poa'][t]}\t{int(t in inv)}\t{int(share['poa'][t] < 0.5 * share['seqwish'][t])}\t"
                    f"{G['seqwish'][2][t][0]}\t{G['seqwish'][2][t][1]}\t{G['poa'][2][t][0]}\n")
    psv = {}
    for k in ('seqwish', 'poa'):
        r = subprocess.run([sys.executable, os.path.join(HERE, 'psv_colors.py'), 'sites', os.path.join(out, k, 'graph.gfa')], capture_output=True, text=True)
        psv[k] = r.stdout.count('\n') if r.returncode == 0 else None
    B = [r for r in R if r['seqwish_match'] > 0 and r['sub_either'] > 0]
    C = [r for r in R if r['seqwish_similarity'] != '' and r['poa_similarity'] != '']
    B2 = [r for r in R if r['seqwish_match'] > 0 and r['subc_either'] > 0]
    s = dict(members=len(tags), pairs=len(R), bases=sum(G['seqwish'][2][t][2] for t in tags),
             build=[l.rstrip('\n').split('\t') for l in open(os.path.join(out, 'build.tsv'))][1:],
             match={k: sum(r[k + '_match'] for r in R) for k in share}, sub={k: sum(r[k + '_sub'] for r in R) for k in share},
             length={k: sum(r[k + '_len'] for r in R) for k in share},
             sub_both=sum(r['sub_both'] for r in R), sub_either=sum(r['sub_either'] for r in R),
             subc={k: sum(r[k + '_subc'] for r in R) for k in share}, lenc={k: sum(r[k + '_lenc'] for r in R) for k in share},
             subc_both=sum(r['subc_both'] for r in R), subc_either=sum(r['subc_either'] for r in R),
             B2_pairs=len(B2), B2_agree=sum(r['subc_both'] >= 0.95 * r['subc_either'] for r in B2),
             B_pairs=len(B), B_agree=sum(r['sub_both'] >= 0.95 * r['sub_either'] for r in B),
             C_pairs=len(C), C_agree=sum(abs(r['seqwish_similarity'] - r['poa_similarity']) <= 0.02 for r in C),
             similarity_defined={k: sum(r[k + '_similarity'] != '' for r in R) for k in share},
             junctions={k: [sum(r[f'{k}_j_{c}'] for r in R) for c in ('both', 'one', 'out')] for k in share},
             pairs_only_poa_aligns=sum(r['seqwish_match'] == 0 and r['poa_match'] > 0 for r in R),
             pairs_only_seqwish_aligns=sum(r['seqwish_match'] > 0 and r['poa_match'] == 0 for r in R),
             fold_members={k: sum(G[k][2][t][0] > 0 for t in tags) for k in share}, fold_bases={k: sum(G[k][2][t][1] for t in tags) for k in share},
             psv_sites=psv, reverse_members=len(inv), not_placed=sum(share['poa'][t] < 0.5 * share['seqwish'][t] for t in tags),
             graph_bp={k: sum(G[k][0].values()) for k in share}, nodes={k: len(G[k][0]) for k in share})
    json.dump(s, open(os.path.join(out, 'summary.json'), 'w'), indent=1); print(json.dumps(s, indent=1))

# ---- recruit (Amendment 1): outside sequences against the family model, those that fit are taken in, repeated
def fasta(path):
    out, t = {}, None
    for l in open(path):
        if l[0] == '>': t = l[1:].strip(); out[t] = []
        else: out[t].append(l.strip())
    return {t: ''.join(v) for t, v in out.items()}

def by_hash(names):
    import hashlib
    return sorted(names, key=lambda n: hashlib.sha1(n.encode()).hexdigest())

MODEL = None
def fit(seq):                                                   # share of a candidate's bases on a base some model member has in that column (local mode)
    import pyabpoa
    rows = pyabpoa.msa_aligner(aln_mode='l').msa([seq], out_cons=False, out_msa=True, incr_fn=MODEL).msa_seq
    return sum(c[-1] != '-' and c[-1] in c[:-1] for c in zip(*rows)) / len(seq)

def recruit(fam, out, jobs, others, cut=0.5, rounds=3):
    global MODEL
    import pyabpoa, multiprocessing
    os.makedirs(out, exist_ok=True); p = lambda x: os.path.join(out, x)
    seq = fasta(os.path.join(fam, 'loci.fa')); order = by_hash(seq)
    hidden = order[::4]; kept = [t for t in seq if t not in set(hidden)]
    pool_d = {}
    for d in others: pool_d.update({os.path.basename(d.rstrip('/')) + ':' + t: s for t, s in fasta(os.path.join(d, 'loci.fa')).items()})
    decoys = by_hash(pool_d)[:len(hidden)]
    cand = {**{t: seq[t] for t in hidden}, **{t: pool_d[t] for t in decoys}}; kind = {**{t: 'hidden' for t in hidden}, **{t: 'decoy' for t in decoys}}
    open(p('kept.fa'), 'w').write(''.join(f'>{t}\n{seq[t]}\n' for t in kept)); open(p('cand.fa'), 'w').write(''.join(f'>{t}\n{s}\n' for t, s in cand.items()))
    base = collections.Counter()                                # baseline: ONE alignment to ONE kept member
    for l in gene_graph.sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', '-t', str(jobs), p('kept.fa'), p('cand.fa')]).splitlines():
        c = l.split('\t'); base[c[0]] = max(base[c[0]], int(c[9]) / int(c[1]))
    t0 = time.time()
    rows = pyabpoa.msa_aligner(aln_mode='l').msa([seq[t] for t in kept], out_cons=False, out_msa=True).msa_seq
    model_s = time.time() - t0
    left, took, first = list(cand), {}, {}
    for r in range(1, rounds + 1):
        MODEL = p(f'model{r}.fa'); open(MODEL, 'w').write(''.join(f'>m{i}\n{x}\n' for i, x in enumerate(rows)))
        with multiprocessing.Pool(jobs) as pool: share = dict(zip(left, pool.map(fit, [cand[t] for t in left])))
        if r == 1: first = dict(share)
        new = [t for t in left if share[t] >= cut]
        for t in new: took[t] = r
        left = [t for t in left if t not in took]
        if not new or not left: break
        rows = pyabpoa.msa_aligner(aln_mode='l').msa([cand[t] for t in new], out_cons=False, out_msa=True, incr_fn=MODEL).msa_seq
    with open(p('recruit.tsv'), 'w') as f:
        f.write('candidate\tkind\tlength\tbaseline_share\tround1_share\trecruited_in_round\n')
        for t in cand: f.write(f'{t}\t{kind[t]}\t{len(cand[t])}\t{base[t]:.4f}\t{first[t]:.4f}\t{took.get(t, "")}\n')
    n = lambda k, f: sum(1 for t in cand if kind[t] == k and f(t))
    s = dict(kept=len(kept), n_hidden=len(hidden), n_decoys=len(decoys), model_s=round(model_s, 1), wall_s=round(time.time() - t0, 1))
    for k in ('hidden', 'decoy'):
        s[k] = dict(baseline=n(k, lambda t: base[t] >= cut), round1=n(k, lambda t: took.get(t) == 1), later=n(k, lambda t: took.get(t, 0) > 1),
                    baseline_080=n(k, lambda t: base[t] >= 0.8), round1_080=n(k, lambda t: first[t] >= 0.8),
                    graph_not_baseline=n(k, lambda t: t in took and base[t] < cut), baseline_not_graph=n(k, lambda t: t not in took and base[t] >= cut))
    json.dump(s, open(p('recruit.json'), 'w'), indent=1); print(json.dumps(s, indent=1))

# ---- the row's tables and claims from a row folder laid out as run.sbatch leaves it (fam/, cmp/, rec/)
def judge(row, fams):
    J = lambda f: json.load(open(f)) if os.path.exists(f) else None
    out = []; pool = {a: collections.Counter() for a in ('poa', 'poa_seed')}; fold = {a: [] for a in pool}; rec = collections.Counter()
    for f in fams:
        b = {r[0]: r for r in (l.rstrip('\n').split('\t') for l in list(open(os.path.join(row, 'fam', f, 'build.tsv')))[1:])}
        out.append(f'\n### {f}\n\n| builder | built | wall s | peak GB | matching bases | substitution sites (as registered) | substitution sites, no fold between | length differences, no fold between | pairs sharing >= 0.95 of sites (registered / no fold) | junctions both / one / left out | pairs with similarity within 0.02 | folded members | readable sites | members not placed |\n|' + '---|' * 15)
        for a in ('seqwish', 'poa', 'poa_seed'):
            if a not in b: continue
            ok = b[a][1] == '0'; s = J(os.path.join(row, 'cmp', f'{f}.{a}', 'summary.json')) if a != 'seqwish' else next((x for x in (J(os.path.join(row, 'cmp', f'{f}.{k}', 'summary.json')) for k in pool) if x), None)
            k = 'seqwish' if a == 'seqwish' else 'poa'
            if a != 'seqwish': pool[a]['fam'] += 1; pool[a]['built'] += ok
            if not ok or not s: out.append(f'| {a} | {"yes" if ok else "NO (" + b[a][1] + ")"} | {b[a][2]} | {b[a][3]} |' + ' |' * 11); continue
            cmpc = ('', '', '') if a == 'seqwish' else (f"{s['B_agree']} of {s['B_pairs']} / {s['B2_agree']} of {s['B2_pairs']}", f"{s['C_agree']} of {s['C_pairs']}", s['not_placed'])
            out.append(f"| {a} | yes | {b[a][2]} | {b[a][3]} | {s['match'][k]:,} | {s['sub'][k]:,} | {s['subc'][k]:,} | {s['lenc'][k]:,} | {cmpc[0]} | {' / '.join(map(str, s['junctions'][k]))} | {cmpc[1]} | {s['fold_members'][k]} | {s['psv_sites'][k]} | {cmpc[2]} |")
            if a != 'seqwish':
                for c in ('B_agree', 'B_pairs', 'B2_agree', 'B2_pairs', 'subc_both', 'subc_either', 'C_agree', 'C_pairs', 'not_placed', 'pairs_only_poa_aligns'): pool[a][c] += s[c]
                if s['fold_members']['seqwish'] and None not in s['psv_sites'].values(): fold[a].append((f, s['psv_sites']['poa'] > s['psv_sites']['seqwish']))
        r = J(os.path.join(row, 'rec', f, 'recruit.json'))
        if r:
            out.append(f"\nRecruiting: {r['n_hidden']} hidden, {r['n_decoys']} decoys; hidden found by one alignment {r['hidden']['baseline']}, by the model in round 1 {r['hidden']['round1']}, later rounds {r['hidden']['later']}; decoys {r['decoy']['baseline']} / {r['decoy']['round1']} / {r['decoy']['later']}.")
            for c in ('n_hidden', 'n_decoys'): rec[c] += r[c]
            for kd in ('hidden', 'decoy'):
                for c in ('baseline', 'round1', 'later'): rec[kd + c] += r[kd][c]
            rec['fam'] += 1
        else: out.append('\nRecruiting: no result (memory or the 1 h 30 limit).')
    out.append('\n### Claims (panel)\n')
    sh = lambda a, b: f'{a} of {b}' + (f' = {a / b:.3f}' if b else '')
    for a, q in pool.items():
        t = "'" if a == 'poa_seed' else ''
        out.append(f"- A{t} ({a}): built {sh(q['built'], q['fam'])} families -> {'HOLDS' if q['built'] == q['fam'] else 'FAILS'}")
        out.append(f"- B{t}: {sh(q['B_agree'], q['B_pairs'])} pairs (bar 0.95) -> {'not judged' if not q['B_pairs'] else 'HOLDS' if q['B_agree'] >= 0.95 * q['B_pairs'] else 'FAILS'}")
        out.append(f"  B{t} with folded stretches left out (Amendment 3, after the panel was seen): {sh(q['B2_agree'], q['B2_pairs'])} pairs; sites both graphs have {sh(q['subc_both'], q['subc_either'])} of the sites of either")
        out.append(f"- C{t}: {sh(q['C_agree'], q['C_pairs'])} pairs (bar 0.95) -> {'not judged' if not q['C_pairs'] else 'HOLDS' if q['C_agree'] >= 0.95 * q['C_pairs'] else 'FAILS'}")
        n = sum(x for _, x in fold[a]); out.append(f"- D{t}: more readable sites in {n} of {len(fold[a])} folded families that built ({', '.join(x for x, _ in fold[a])}) -> {'not judged (< 3)' if len(fold[a]) < 3 else 'HOLDS' if n >= 0.75 * len(fold[a]) else 'FAILS'}")
        out.append(f"  members not placed {q['not_placed']}; pairs only {a} aligns {q['pairs_only_poa_aligns']}")
    if rec['n_hidden']:
        h = rec['n_hidden']; e1 = (rec['hiddenround1'] - rec['hiddenbaseline']) / h; e2 = rec['hiddenlater'] / h; e3 = (rec['decoyround1'] + rec['decoylater']) / rec['n_decoys']
        out.append(f"- E1: round 1 {rec['hiddenround1']} v baseline {rec['hiddenbaseline']} of {h} hidden in {rec['fam']} families, difference {e1:+.3f} (bar +0.05) -> {'HOLDS' if e1 >= 0.05 else 'FAILS'}")
        out.append(f"- E2: later rounds {rec['hiddenlater']} of {h} = {e2:.3f} (bar 0.02) -> {'HOLDS' if e2 >= 0.02 else 'FAILS'}")
        out.append(f"- E3: decoys recruited {rec['decoyround1'] + rec['decoylater']} of {rec['n_decoys']} = {e3:.3f} (bar 0.01) -> {'HOLDS' if e3 <= 0.01 else 'FAILS'}")
    else: out.append('- E1-E3: not judged, no family has a recruiting result')
    print('\n'.join(out))

def selftest():
    import random, tempfile
    S = {'1': 10, '2': 1, '3': 1, '4': 10, '5': 3, '6': 5}       # a = 1 2 4 5 6, b = 1 3 4 6: one substitution, one length difference
    A = [('1', 0), ('2', 10), ('4', 11), ('5', 21), ('6', 24)]; B = [('1', 0), ('3', 10), ('4', 11), ('6', 21)]
    A = [(x, o, 0) for x, o in A]; B = [(x, o, 0) for x, o in B]
    assert pair_sites(S, A, B) == (25, {(10, 10)}, {(21, 21)}, {(10, 10)}, {(21, 21)})
    assert pair_sites(S, A, [B[0], B[1], (B[2][0], B[2][1], 1), (B[3][0], B[3][1], 1)])[3:] == (set(), {(21, 21)})      # a fold before node 4: that stretch is not read
    sa = {1: 'used', 2: 'used', 3: 'absent', 4: 'site'}; sb = {1: 'used', 2: 'site', 3: 'used', 4: 'site'}
    assert jcount(sa, sb) == (1, 1, 1, 0.5)
    random.seed(1); base = ''.join(random.choice('ACGT') for _ in range(3000))
    b2 = base[:1000] + ('A' if base[1000] != 'A' else 'C') + base[1001:2000] + base[2010:]      # substitution at 1000, 10 bases deleted at 2000
    with tempfile.TemporaryDirectory() as d:
        fam = os.path.join(d, 'fam'); os.makedirs(fam)
        open(os.path.join(fam, 'loci.fa'), 'w').write(f'>x\n{base}\n>y\n{b2}\n')
        open(os.path.join(fam, 'tx.gtf'), 'w').write(''.join(f'{t}\tpan\texon\t{s}\t{e}\t.\t+\t.\tgene_id "g"; transcript_id "{t}|t1";\n'
                                                              for t, sh in (('x', 0), ('y', 10)) for s, e in ((101, 300), (2501 - sh, 2700 - sh))))
        import shutil
        ks = ('seqwish', 'poa') + (('poa_seed',) if shutil.which(os.environ.get('ABPOA', 'abpoa')) else ())
        out = os.path.join(d, 'out'); build(fam, out, 600, ks)
        for k in ks:
            Sx, once, folds = graph(os.path.join(out, k)); m, sub, ln, _, _ = pair_sites(Sx, once['x'], once['y'])
            assert (m, sub, len(ln)) == (2989, {(1000, 1000)}, 1), (k, m, sub, ln)
            st = statuses(os.path.join(out, k)); assert jcount(st['x'], st['y'])[:3] == (1, 0, 0), (k, st)
        mut = lambda s, k: ''.join(c if random.random() > k else random.choice('ACGT') for c in s)
        for name, n in (('f1', 8), ('f2', 8)):                  # two unrelated families: f2's members are the decoys of f1
            b = ''.join(random.choice('ACGT') for _ in range(1500)); os.makedirs(os.path.join(d, name))
            open(os.path.join(d, name, 'loci.fa'), 'w').write(''.join(f'>{name}_{i}\n{mut(b, 0.03)}\n' for i in range(n)))
        recruit(os.path.join(d, 'f1'), os.path.join(d, 'r'), 2, [os.path.join(d, 'f2')])
        r = json.load(open(os.path.join(d, 'r', 'recruit.json')))
        assert r['hidden']['round1'] == r['hidden']['baseline'] == r['hidden'] ['round1_080'] == 2 and r['decoy']['round1'] == r['decoy']['later'] == 0, r
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['--selftest']: selftest()
    elif a[:1] == ['_one']: one(a[1], a[2], a[3])
    elif a[:1] == ['build']: build(a[1], a[2], int(a[3]) if len(a) > 3 else 5400, a[4].split(',') if len(a) > 4 else ('seqwish', 'poa'))
    elif a[:1] == ['recruit']: recruit(a[1], a[2], int(a[3]), a[4].split(','))
    elif a[:1] == ['judge']: judge(a[1], a[2].split(','))
    elif a[:1] == ['compare']: compare(a[1], int(a[2]) if len(a) > 2 else 8)
    else: sys.exit(__doc__)
