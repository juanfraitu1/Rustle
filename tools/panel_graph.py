#!/usr/bin/env python3
"""A panel of haplotype assemblies as ONE variation graph per gene family (register row 2583).

  panel_graph.py build OUT --ref REF_COPIES.fa HAP_COPIES.fa [...]   (minimap2 + seqwish on PATH; -t THREADS)
  panel_graph.py selftest

Input: the copies of one family cut from each haplotype (e.g. the `get_sequence` FASTAs of Ren 2026's workflow, or stage
`trees` copies) and the reference's own copies, named `ANYTHING_CONTIG:START-END`. Identical sequences are kept once, every
distinct sequence is aligned to the reference copies only (minimap2 asm20, primary chains; the reference copies pairwise, as
bench/pan_graph/gene_graph.py), and seqwish joins the aligned bases. Products:
  OUT.fa          distinct sequences (reference copies under their own names, the others P1, P2, ...)
  OUT.panel.tsv   name, n_sequences, reference copy of the best alignment, its contig / start / end, the input names
  OUT.gfa         the graph, one path per distinct sequence
  OUT.stats.tsv   input v graph sizes and the exactness check (every path spells its sequence)
shortcut: star alignment, so an insertion several haplotypes share but no reference copy has stays one node per sequence
(column bases_off_reference is its upper bound); align those segments to each other if that share matters."""
import collections, hashlib, os, re, subprocess, sys, tempfile

def fasta(p):
    n, s = None, []
    for l in open(p):
        if l[0] == '>':
            if n: yield n, ''.join(s).upper()
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s).upper()

def sh(cmd, out, inp=None):
    with open(out, 'w') as h: r = subprocess.run(cmd, stdout=h, stderr=subprocess.PIPE, input=inp, text=True)
    if r.returncode: sys.exit(f'{cmd[0]} failed: {r.stderr[-300:]}')

RC = str.maketrans('ACGTN', 'TGCAN')
def spelled(gfa):                                               # path name -> md5 of the sequence its walk spells; node -> length
    S, out = {}, {}
    for l in open(gfa):
        if l[0] == 'S': f = l.split('\t'); S[f[1]] = f[2].strip()
        elif l[0] == 'P':
            f = l.split('\t'); h = hashlib.md5()
            for x in f[2].split(','): h.update((S[x[:-1]] if x[-1] == '+' else S[x[:-1]].translate(RC)[::-1]).encode())
            out[f[1]] = (h.hexdigest(), {x[:-1] for x in f[2].split(',')})
    return S, out

def build(out, ref, haps, threads=8):
    R = dict(fasta(ref)); assert R, 'no reference copies'
    seen = {hashlib.md5(s.encode()).digest(): n for n, s in R.items()}; names = collections.defaultdict(list); n_in = b_in = b_dist = 0
    with open(out + '.q.fa', 'w') as q:
        for p in haps:
            for n, s in fasta(p):
                if not s: continue
                n_in += 1; b_in += len(s); k = hashlib.md5(s.encode()).digest()
                if k not in seen: seen[k] = f'P{len(seen) - len(R) + 1}'; b_dist += len(s); q.write(f'>{seen[k]}\n{s}\n')
                names[seen[k]].append(n)
    tags = sorted(R)
    with open(out + '.ref.fa', 'w') as h: h.write(''.join(f'>{n}\n{R[n]}\n' for n in tags))
    with tempfile.TemporaryDirectory() as d:                    # reference copies pairwise, primary chains only
        paf = ''
        for i in range(len(tags) - 1):
            open(d + '/t.fa', 'w').write(f'>{tags[i]}\n{R[tags[i]]}\n'); sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', '-t', str(threads), d + '/t.fa', '-'], d + '/o.paf', ''.join(f'>{n}\n{R[n]}\n' for n in tags[i + 1:]))
            paf += open(d + '/o.paf').read()
    sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', '-t', str(threads), out + '.ref.fa', out + '.q.fa'], out + '.q.paf')
    best = {}
    for l in open(out + '.q.paf'):
        f = l.split('\t')
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5])
    with open(out + '.paf', 'w') as h: h.write(paf); h.write(open(out + '.q.paf').read())
    with open(out + '.fa', 'w') as h: h.write(open(out + '.ref.fa').read()); h.write(open(out + '.q.fa').read())
    for x in ('.q.paf', '.q.fa', '.ref.fa'): os.remove(out + x)
    os.makedirs(out + '.seqwish_tmp', exist_ok=True)
    sh(['seqwish', '-t', str(threads), '-b', out + '.seqwish_tmp', '-s', out + '.fa', '-p', out + '.paf', '-g', out + '.gfa'], out + '.seqwish.log')
    os.rmdir(out + '.seqwish_tmp')
    with open(out + '.panel.tsv', 'w') as h:
        h.write('name\tn_sequences\tref_copy\tcontig\tstart\tend\tsequences\n')
        for n in tags + sorted(best, key=lambda x: int(x[1:])) + sorted((x for x in names if x not in best and x not in R), key=lambda x: int(x[1:])):
            r = n if n in R else best.get(n, (0, '.'))[1]; m = re.search(r'([^_:]+):(\d+)-(\d+)$', r)
            h.write('\t'.join([n, str(len(names[n]) + (n in R)), r, *(m.groups() if m else '...'), ','.join(names[n]) or '.']) + '\n')
    S, P = spelled(out + '.gfa'); want = {n: hashlib.md5(s.encode()).hexdigest() for n, s in fasta(out + '.fa')}
    exact = sum(1 for n in want if P.get(n, ('',))[0] == want[n]); on_ref = set().union(*(P[n][1] for n in tags if n in P))
    g = sum(map(len, S.values())); rb = sum(map(len, R.values()))
    row = [('family', os.path.basename(out)), ('ref_copies', len(R)), ('ref_bases', rb), ('sequences', n_in + len(R)), ('bases', b_in + rb), ('distinct', len(want)), ('distinct_bases', b_dist + rb),
           ('unaligned', len(want) - len(R) - len(best)), ('nodes', len(S)), ('graph_bases', g), ('bases_off_reference', sum(len(S[x]) for x in S if x not in on_ref)),
           ('graph_over_input', f'{g / (b_in + rb):.4f}'), ('graph_over_ref', f'{g / rb:.3f}'), ('paths_exact', exact), ('paths', len(want))]
    with open(out + '.stats.tsv', 'w') as h: h.write('\t'.join(k for k, _ in row) + '\n' + '\t'.join(str(v) for _, v in row) + '\n')
    print(' '.join(f'{k}={v}' for k, v in row)); return dict(row)

def selftest():
    import random, shutil
    if not (shutil.which('minimap2') and shutil.which('seqwish')): print('selftest skipped: minimap2 / seqwish not on PATH'); return
    random.seed(1); a = ''.join(random.choice('ACGT') for _ in range(3000)); b = a[:1500] + 'T' + a[1501:] if a[1500] != 'T' else a[:1500] + 'G' + a[1501:]
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(f'>REF_chr1:101-3100\n{a}\n'); open(d + '/h1.fa', 'w').write(f'>H1_c:1-3000\n{b}\n>H1_c:5001-8000\n{a}\n'); open(d + '/h2.fa', 'w').write(f'>H2_c:1-3000\n{b}\n')
        r = build(d + '/x', d + '/r.fa', [d + '/h1.fa', d + '/h2.fa'], 2)
        assert r['sequences'] == 4 and r['distinct'] == 2 and r['paths_exact'] == 2 and r['graph_bases'] == 3001 and r['bases_off_reference'] == 1, r
        t = [l.rstrip('\n').split('\t') for l in open(d + '/x.panel.tsv')]
        assert t[1][:6] == ['REF_chr1:101-3100', '2', 'REF_chr1:101-3100', 'chr1', '101', '3100'] and t[2][:3] == ['P1', '2', 'REF_chr1:101-3100'] and t[2][6] == 'H1_c:1-3000,H2_c:1-3000', t
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['selftest']: selftest()
    elif a[:1] == ['build'] and '--ref' in a:
        t = int(a.pop(a.index('-t') + 1)) if '-t' in a else 8
        if '-t' in a: a.remove('-t')
        ref = a.pop(a.index('--ref') + 1); a.remove('--ref'); build(a[1], ref, a[2:], t)
    else: sys.exit(__doc__)
