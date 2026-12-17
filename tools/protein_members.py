#!/usr/bin/env python3
"""Unspliced loci that joined no spliced locus, placed by a translated search (workspace r_annotfam_2026-12-16, lever L3).

    protein_members.py PREFIX GENOME.fa PROTEINS.faa [--gtf GTF] [--threads N] [--cover 0.35] [--outs F] [--max-hits N] [--min-protein 30]     (miniprot, samtools on PATH)
    protein_members.py --selftest

A locus of PREFIX.gtf whose transcripts are all single-exon and that PREFIX.fam.unspliced.tsv did not join is searched with
every protein and its reverse (`miniprot -S`, as stage `bridge`). It joins the gene of its best protein when that score is
above the locus's best reversed-protein score, the hit covers >= --cover of the protein, and the gene does not overlap the
locus. Proteins are named by gene_id or by a transcript_id of the GTF. Old processed pseudogenes that no longer align to
their parent as nucleotides are reached this way (held-out pseudogene -> parent recall 0.326 -> 0.395, 0.90 of new joins
supported; annotation level, annotated proteins).
--outs / --max-hits = miniprot's --outs / -N (its defaults 0.99 / 30 print only a protein's near-best places: a parent of
many pseudogenes reaches few of them; `--outs 0.2 --max-hits 1000` lifts that, the join rule is the same).
--min-protein: shorter proteins are not searched. With open frames of de novo transcripts as proteins use 250: below it
the joins are chance hits of short frames of non-coding transcripts (A119b: 0.40 of judged joins supported without it).
Writes PREFIX.fam.protein_members.tsv (unspliced_locus, joined_to, evidence). Nothing else is changed."""
import sys, os, re, csv, subprocess, collections, tempfile


def choose(paf, gene_of, span, cover=0.35):
    """miniprot PAF lines -> {locus: (gene, cover, score)}; `rev_` queries are the floor."""
    fwd, rev = {}, collections.defaultdict(int)
    for l in paf:
        f = l.split('\t')
        if len(f) < 12 or l[0] == '#': continue
        m = re.search(r'AS:i:(-?\d+)', l)
        if not m: continue
        sc, q, u = int(m.group(1)), f[0], f[5]
        if q.startswith('rev_'): rev[u] = max(rev[u], sc); continue
        g = gene_of.get(q)
        if g is None or g == u: continue
        a, b = span[g], span[u]
        if a[0] == b[0] and a[1] < b[2] and a[2] > b[1]: continue
        c = (int(f[3]) - int(f[2])) / int(f[1])
        if c >= cover and (u not in fwd or (sc, g) > (fwd[u][2], fwd[u][0])): fwd[u] = (g, c, sc)
    return {u: v for u, v in fwd.items() if v[2] > rev[u]}


def loci(gtf):
    """gene -> (contig, start0, end, all transcripts single-exon), and transcript -> gene."""
    ex, of = collections.Counter(), {}; span = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        ex[t] += 1; of[t] = g; s, e = int(f[3]) - 1, int(f[4]); o = span.get(g)
        span[g] = (f[0], min(s, o[1]), max(e, o[2])) if o else (f[0], s, e)
    multi = {of[t] for t, n in ex.items() if n > 1}
    return {g: v + (g not in multi,) for g, v in span.items()}, of


def selftest():
    span = {'A': ('c', 0, 100), 'B': ('c', 50, 80), 'U': ('d', 0, 500), 'V': ('c', 60, 70)}; of = {'A': 'A', 'tB': 'B'}
    P = lambda q, u, qs, qe, sc: f'{q}\t100\t{qs}\t{qe}\t+\t{u}\t500\t0\t300\t90\t100\t0\tAS:i:{sc}\n'
    r = choose([P('A', 'U', 0, 90, 200), P('tB', 'U', 0, 90, 150), P('rev_A', 'U', 0, 90, 60), P('A', 'V', 0, 90, 300), 'junk\n'], of, span)
    assert r == {'U': ('A', 0.9, 200)}, r                                 # V overlaps A: no join
    assert choose([P('A', 'U', 0, 30, 200)], of, span) == {} and choose([P('A', 'U', 0, 90, 50), P('rev_tB', 'U', 0, 90, 60)], of, span) == {}
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest(); sys.exit()
    if len(a) < 3: sys.exit(__doc__)
    opt = lambda k, d: a[a.index(k) + 1] if k in a else d
    prefix, genome, prot = a[:3]; gtf = opt('--gtf', prefix + '.gtf')
    L, of = loci(gtf); of.update({g: g for g in L})
    joined = {r['unspliced_locus'] for r in csv.DictReader(open(prefix + '.fam.unspliced.tsv'), delimiter='\t')} if os.path.exists(prefix + '.fam.unspliced.tsv') else set()
    # loci already in a family of >= 2 (pieces GENE.pK as GENE): family_relations_gtf.py drops their joins, so they are not searched
    mg = list(csv.DictReader(open(prefix + '.fam.mingled.tsv'), delimiter='\t')) if os.path.exists(prefix + '.fam.mingled.tsv') else []
    size = collections.Counter(r['family'] for r in mg)
    joined |= {re.sub(r'\.p\d+$', '', r['member']) for r in mg if size[r['family']] >= 2}
    U = sorted(g for g, v in L.items() if v[3] and g not in joined)
    new, n, paf = {}, 0, ''   # no unjoined single-exon locus: a valid state, an empty table
    if U:
        with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(prefix))) as d:
            open(d + '/r.txt', 'w').writelines(f'{L[g][0]}:{L[g][1] + 1}-{L[g][2]}\n' for g in U)
            fa = subprocess.run(['samtools', 'faidx', '-r', d + '/r.txt', genome], stdout=subprocess.PIPE, text=True, check=True).stdout.split('>')[1:]
            assert len(fa) == len(U), 'samtools faidx returned another number of sequences'
            open(d + '/u.fa', 'w').writelines(f'>{g}\n' + ''.join(s.split('\n')[1:]) + '\n' for g, s in zip(U, fa))
            n = 0
            with open(d + '/q.faa', 'w') as w:
                name = None; seq = []
                def flush():
                    global n
                    s = ''.join(seq).rstrip('*.')
                    if name in of and len(s) >= int(opt('--min-protein', 30)): w.write(f'>{name}\n{s}\n>rev_{name}\n{s[::-1]}\n'); n += 1
                for l in open(prot):
                    if l[0] == '>': flush(); name = l[1:].split()[0]; seq = []
                    else: seq.append(l.strip())
                flush()
            if not n: sys.exit(f'{prot}: no protein is named by a gene_id or transcript_id of {gtf}')
            paf = subprocess.run(['miniprot', '-S', '-t', opt('--threads', '4')] + (['--outs=' + opt('--outs', '')] if '--outs' in a else []) + (['-N', opt('--max-hits', '')] if '--max-hits' in a else []) + [d + '/u.fa', d + '/q.faa'], stdout=subprocess.PIPE, text=True, check=True).stdout
        new = choose(paf.splitlines(True), of, L, float(opt('--cover', 0.35)))
    out = prefix + '.fam.protein_members.tsv'
    with open(out + '.tmp', 'w') as w:
        w.write('unspliced_locus\tjoined_to\tevidence\n'); w.writelines(f'{u}\t{g}\tcover {c:.3f}, score {sc}\n' for u, (g, c, sc) in sorted(new.items()))
    os.replace(out + '.tmp', out)
    print(f'protein_members: {len(new)} of {len(U)} unjoined unspliced loci joined to {len({v[0] for v in new.values()})} genes ({n} proteins) -> {out}')
