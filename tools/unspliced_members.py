#!/usr/bin/env python3
"""Unspliced loci as members of the family of the spliced gene they are an intronless copy of (register 2008; stage
`families`; default since 2026-11-30, user; RUSTLE_UNSPLICED_MEMBERS=0 = off).

    unspliced_members.py FAMILIES.gtf GENOME.fa PREFIX.fam.copies.tsv OUT_PREFIX [THREADS]   |   unspliced_members.py --selftest

A locus whose transcripts are all single-exon is aligned (minimap2 -x asm20) to the joined exons of every spliced locus's
most-reads transcript. It becomes a member when its sequence runs across >= 2 exon junctions of one of them with the intron
absent (no insertion / deletion >= 10 bases within 15 bases of the junction) at identity >= 0.80: an intronless copy
(processed pseudogene or retrogene), which a DNA duplicate of the gene would not look like. Each unspliced locus joins ONE
spliced locus (most junctions, then identity), as a leaf: two families of the families stage are never merged by it.
Writes
  OUT_PREFIX.fam.unspliced.tsv  one row per unspliced locus with such an alignment: the spliced locus, junctions, identity,
                                the family it joins, and `moved` (with the family it leaves) when the families stage had
                                it in another family of >= 2 loci (user 2026-11-30: it goes to its spliced gene's family)
  OUT_PREFIX.fam.mingled.tsv    family, member, kind (family_copy = a row of the families stage, spliced_locus = a locus
                                only an unspliced member names, unspliced_member), families_stage_id
The tables of the families stage are not changed (PREFIX.fam.copies.tsv pairs row by row with PREFIX.fam.copies.fa)."""
import sys, os, re, csv, subprocess, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_truth'))
import retro_edges as R
J = 2

def mingle(fam, edges):
    """fam: {gene_id: stage family}; edges: {U: (junctions, identity, S)} -> (unspliced rows, mingled rows)."""
    size = collections.Counter(fam.values()); urows = []; joined = {}
    for u, (nj, idt, s) in sorted(edges.items()):
        f = fam.get(s, 'UM_' + s); moved = u in fam and size[fam[u]] >= 2 and fam[u] != f
        urows.append((u, s, nj, f'{idt:.3f}', f, 'moved' if moved else 'joined', fam[u] if moved else '.')); joined[u] = (s, f)
    rows = [(f, g, 'family_copy', f) for g, f in sorted(fam.items()) if g not in joined]
    for s, f in sorted({v for v in joined.values() if v[0] not in fam}): rows.append((f, s, 'spliced_locus', '.'))
    for u, (s, f) in sorted(joined.items()): rows.append((f, u, 'unspliced_member', fam.get(u, '.')))
    return urows, rows

def main(gtf, fasta, copies, out, threads='8'):
    import shutil
    # the Rust binary does the work when it is found (`annot_utils unspliced-members`, src/annot_utils.rs: same files and
    # summary, register 2371; $RUSTLE_ANNOT_UTILS_BIN, else on PATH; RUSTLE_ANNOT_UTILS_PYTHON=1 or a failed run = the script).
    # It leaves the folder of intermediates, which is removed here as below.
    exe = None if os.environ.get('RUSTLE_ANNOT_UTILS_PYTHON') == '1' else os.environ.get('RUSTLE_ANNOT_UTILS_BIN') or shutil.which('annot_utils')
    if exe and subprocess.run([exe, 'unspliced-members', gtf, fasta, copies, out, str(threads)]).returncode == 0:
        if copies != '-' and os.environ.get('RUSTLE_KEEP_INTERMEDIATES', '0') != '1': shutil.rmtree(out + '.fam.unspliced.d', ignore_errors=True)
        return
    d = out + '.fam.unspliced.d'; os.makedirs(d, exist_ok=True); pre = os.path.join(d, 'x')
    # copies '-' = only the sequences and their alignment (the driver starts this beside the families all-vs-all, speed audit
    # 2026-12-07: they need the GTF and the genome, not the copy table); the full call then takes that alignment
    ahead = os.path.exists(pre + '.paf') and os.path.exists(pre + '.loci.tsv') and os.path.getmtime(pre + '.paf') >= os.path.getmtime(gtf)
    if not ahead: R.prep(gtf, fasta, pre)
    with open(pre + '.paf.tmp', 'w') as w: ahead or subprocess.run(['minimap2', '-x', 'asm20', '-c', '-N', '50', '-t', str(threads), pre + '.s.fa', pre + '.u.fa'], stdout=w, stderr=open(pre + '.mm.log', 'w'), check=True)
    if ahead: os.remove(pre + '.paf.tmp')
    else: os.replace(pre + '.paf.tmp', pre + '.paf'); os.remove(pre + '.s.fa'); os.remove(pre + '.u.fa')
    if copies == '-': return print('unspliced members: sequences aligned')
    loci = {}
    for l in open(pre + '.loci.tsv'):
        g, k, c, st, a, b, j, e = l.rstrip('\n').split('\t'); loci[g] = (k, c, int(a), int(b), [int(x) for x in j.split(',')] if j else [])
    best = {}
    for l in open(pre + '.paf'):
        f = l.split('\t', 12); u, s = f[0], f[5]; U, S = loci[u], loci[s]
        if U[1] == S[1] and U[2] < S[3] and U[3] > S[2]: continue
        idt = 1 - int(re.search(r'\tNM:i:(\d+)', l).group(1)) / max(1, int(f[10]))
        if idt < R.IDENT: continue
        nj = R.spanned(int(f[7]), int(f[8]), re.search(r'\tcg:Z:(\S+)', l).group(1), S[4])
        if nj >= J and (nj, idt, s) > best.get(u, (0, 0, '')): best[u] = (nj, idt, s)
    fam = {r['gene_id']: r['family_id'] for r in csv.DictReader(open(copies), delimiter='\t')}
    urows, rows = mingle(fam, best)
    for path, head, body in ((out + '.fam.unspliced.tsv', 'unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family', [(u, loci[u][1], loci[u][2], loci[u][3], *r) for u, *r in urows]),
                             (out + '.fam.mingled.tsv', 'family\tmember\tkind\tfamilies_stage_id', rows)):
        with open(path + '.tmp', 'w') as w: w.write(head + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in body))
        os.replace(path + '.tmp', path)
    nu = sum(1 for v in loci.values() if v[0] == 'U')
    print(f'{len(urows)} of {nu} unspliced loci joined to {len({r[1] for r in urows})} spliced loci ({sum(1 for r in urows if r[4].startswith("UM_"))} into a family of their own with the spliced locus, {sum(1 for r in urows if r[5] == "moved")} moved from another family)')
    if os.environ.get('RUSTLE_KEEP_INTERMEDIATES', '0') != '1': shutil.rmtree(d, ignore_errors=True)      # the alignment and its inputs were read once (speed audit 2026-12-07); a failed run keeps them and its minimap2 log

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        u, m = mingle({'S1': 'F1', 'S2': 'F1', 'U1': 'F9', 'U3': 'F2', 'S4': 'F2'}, {'U1': (3, 0.9, 'S1'), 'U2': (2, 0.95, 'S3'), 'U3': (2, 0.9, 'S1')})
        assert [r[5:] for r in u] == [('joined', '.'), ('joined', '.'), ('moved', 'F2')] and ('F1', 'U1', 'unspliced_member', 'F9') in m and ('UM_S3', 'S3', 'spliced_locus', '.') in m and ('UM_S3', 'U2', 'unspliced_member', '.') in m
        assert ('F1', 'U3', 'unspliced_member', 'F2') in m and ('F2', 'S4', 'family_copy', 'F2') in m and not any(r[1] in ('U1', 'U3') and r[2] == 'family_copy' for r in m); print('unspliced_members selftest ok')
    else: main(*sys.argv[1:6])
