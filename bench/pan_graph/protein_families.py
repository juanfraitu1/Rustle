#!/usr/bin/env python3
"""Description (2026-12-04, step 4 of the RNA-to-protein goal, no register row): the protein family rule of Yoo 2025 /
Makova 2024 run on the proteins of tools/transcript_proteins.py, set against the RNA families of the same run.

    protein_families.py PREFIX OUT [THREADS]        (PREFIX.gtf / .faa / .tsv of transcript_proteins.py; blastp on PATH)

Unit = transcripts whose coding regions share bases on the same strand (single linkage): one gene, however many
gene_ids the assembly gave it (a gene_id as the unit made 8 of 20 sampled "protein families" one gene with itself).
A unit with a transcript in a locus of an RNA family (the clusters table) is that locus. Its protein = the longest
among its transcripts. Edge = a blastp hit (e <= 1e-5) of >= 50 % identity whose alignment covers >= 35 % of the
longer protein; protein family = connected component (single linkage, as Yoo's transitive closure).
Reported twice: proteins of every frame source, and without `open_frame` (many are chance frames of non-coding RNA).
shortcut: one HSP per pair (the best), not chained HSPs; a pair that only passes over several HSPs is missed."""
import sys, os, re, subprocess, collections
COVER = float(os.environ.get('PF_COVER', '0.35'))   # row 2166: share of the longer protein the alignment must cover (0.35 = Yoo's rule)

def main(prefix, out, threads='8'):
    fam = {}; src = {}
    for l in list(open(prefix + '.tsv'))[1:]:
        x = l.rstrip('\n').split('\t'); fam[x[0]] = (x[1], x[2])
    unit = {}; cds = collections.defaultdict(list); par = {}
    def find(u):
        while par.setdefault(u, u) != u: par[u] = par[par[u]]; u = par[u]
        return u
    for l in open(prefix + '.gtf'):
        f = l.split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': src[t] = re.search(r'frame_source "([^"]+)"', f[8]).group(1)
        elif f[2] == 'CDS': cds[f[0], f[6]].append((int(f[3]), int(f[4]), t))
    for v in cds.values():                                      # sweep: coding pieces that overlap join their transcripts
        v.sort(); end, cur = -1, None
        for a, b, t in v:
            if a <= end: par[find(t)] = find(cur)
            else: cur = t
            end = max(end, b) if a <= end else b
    comp = collections.defaultdict(list)
    for t in list(par): comp[find(t)].append(t)
    for r, ts in comp.items():
        loci = collections.Counter(fam[t][0] + '|' + fam[t][1] for t in ts if t in fam)
        for t in ts: unit[t] = loci.most_common(1)[0][0] if loci else 'gene|' + min(ts)
    with open(out + '.units.tsv', 'w') as o:
        for t, u in unit.items(): o.write(f'{t}\t{u}\n')
    seq, k = collections.defaultdict(str), None
    for l in open(prefix + '.faa'):
        if l[0] == '>': k = l[1:].split()[0]
        else: seq[k] += l.strip().rstrip('.*')
    best = {}                                                   # unit -> its transcript with the longest protein, per source set
    for t, s in seq.items():
        if t not in unit: continue
        for tag in ('all', 'no_open'):
            if tag == 'no_open' and src[t] == 'open_frame': continue
            if len(s) > len(seq.get(best.get((tag, unit[t])), '')): best[tag, unit[t]] = t
    ts = sorted({t for t in best.values()})
    with open(out + '.faa', 'w') as o:
        for t in ts: o.write(f'>{t}\n{seq[t]}\n')
    if not os.path.exists(out + '.blastp.tsv'):
        subprocess.run(['makeblastdb', '-in', out + '.faa', '-dbtype', 'prot', '-out', out + '_db'], check=True, stdout=subprocess.DEVNULL)
        subprocess.run(['blastp', '-query', out + '.faa', '-db', out + '_db', '-evalue', '1e-5', '-num_threads', threads, '-outfmt', '6 qseqid sseqid pident length qlen slen', '-out', out + '.blastp.tmp'], check=True)
        os.replace(out + '.blastp.tmp', out + '.blastp.tsv')
    edges = set(); wt = {}
    for l in open(out + '.blastp.tsv'):
        q, s, pid, n, ql, sl = l.split('\t')
        if q != s and float(pid) >= 50 and int(n) >= COVER * max(int(ql), int(sl)): edges.add((q, s))
        if (q, s) in edges: wt[q, s] = max(wt.get((q, s), 0), float(pid) / 100 * int(n) / max(int(ql), int(sl)))
    rna = collections.defaultdict(set)
    for t, (f, loc) in fam.items(): rna[f].add(f + '|' + loc)
    for tag in ('all', 'no_open'):
        rep = {u: t for (g, u), t in best.items() if g == tag}; of = {t: u for u, t in rep.items()}; par = {u: u for u in rep}
        def find(u):
            while par[u] != u: par[u] = par[par[u]]; u = par[u]
            return u
        if os.environ.get('PF_CLUSTER') == 'mcl':   # row 2167: the stage's clustering instead of components
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import mcl_port
            E = {}
            for (q, s2), w in wt.items():
                if q in of and s2 in of and of[q] != of[s2]: k = tuple(sorted((of[q], of[s2]))); E[k] = max(E.get(k, 0), w)
            for cl in mcl_port.mcl(E, inflation=2.0):
                for u in cl: par[u] = cl[0]
            edges_used = ()
        else: edges_used = edges
        for q, s in edges_used:
            if q in of and s in of: par[find(of[q])] = find(of[s])
        comp = collections.defaultdict(set)
        for u in rep: comp[find(u)].add(u)
        c = collections.Counter(); extra = collections.Counter()
        for f, L in rna.items():
            P = [u for u in L if u in rep]
            if len(L) < 2: c['RNA family with one transcribed locus'] += 1; continue
            if len(P) < 2: c['fewer than two loci with a protein: cannot be compared'] += 1; continue
            roots = collections.Counter(find(u) for u in P); n = roots.most_common(1)[0][1]
            c['all its protein loci in one protein family' if n == len(P) else 'some of its protein loci linked, not all' if n > 1 else 'no two of its protein loci linked'] += 1
            c['pairs of loci, both with a protein'] += len(P) * (len(P) - 1) // 2; c['of them in one protein family'] += sum(v * (v - 1) // 2 for v in roots.values())
        for r, U in comp.items():
            if len(U) < 2: continue
            fs = {u.split('|')[0] for u in U}; g = 'gene' in fs; fs.discard('gene')
            extra['protein families (two or more units)'] += 1
            extra['  inside one RNA family' if len(fs) == 1 and not g else '  one RNA family plus genes outside any' if len(fs) == 1 else '  joining two or more RNA families' if fs else '  only genes outside any RNA family'] += 1
        print(f'== proteins: {tag}; units with a protein {len(rep)}, RNA families {len(rna)}')
        for k, v in list(c.items()) + list(extra.items()): print(f'  {v:7d}  {k}')
        with open(f'{out}.{tag}.tsv', 'w') as o:
            o.write('unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\n')
            for u, t in sorted(rep.items()): o.write(f'{u}\t{find(u)}\t{t}\t{len(seq[t])}\t{src[t]}\n')

if __name__ == '__main__': main(*sys.argv[1:])
