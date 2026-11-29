#!/usr/bin/env python3
"""Processed copies joined to the family of the gene their reads are spliced like (register 1995; stage `families` of `all`
when RUSTLE_PROCESSED_COPIES=1).

    processed_links.py PREFIX.gtf PREFIX.fam.copies.tsv OUT_PREFIX   |   processed_links.py --selftest

PREFIX.gtf holds the models of tools/processed_copies.py (processed_copy "1"; processed_parent "GENE"). Writes
  OUT_PREFIX.fam.links.tsv   one row per processed copy: where it is, its parent, and the family the `families` stage gave each
  OUT_PREFIX.fam.linked.tsv  linked_family, member, kind (family = a copy of the families stage, parent = a locus only a link
                             names, processed_copy), families_stage_id: the families of the families stage JOINED through the links.
The family tables of the families stage are not changed (PREFIX.fam.copies.tsv pairs row by row with PREFIX.fam.copies.fa).
A link is a read-given relation: >= 2 reads lie unspliced at the copy and spliced, through the parent's intron, at the parent."""
import collections, csv, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import oneread

def family_of(rows):
    """-> ({gene_id or tid: family}, {chrom: [(locus_start, locus_end, family)]})"""
    by, iv = {}, collections.defaultdict(list)
    for r in rows:
        by[r['gene_id']] = by[r['tid']] = r['family_id']; iv[r['chrom']].append((int(r['locus_start']), int(r['locus_end']), r['family_id']))
    return by, iv

def lookup(gene, span, by, iv):
    """family of a gene: by its id, else by the family locus that covers most of its span"""
    if gene in by: return by[gene]
    c, a, b = span; best = max(((min(b, y) - max(a, x), f) for x, y, f in iv.get(c, ()) if x < b and a < y), default=None)
    return best[1] if best and best[0] >= 0.5 * (b - a) else None

def linked(fam_members, links):
    """fam_members = {family: [member]}; links = [(copy, parent, family of copy or None, family of parent or None)] -> {member: root}"""
    par = {}
    def find(x):
        par.setdefault(x, x)
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for f, ms in fam_members.items():
        for m in ms: par[find(m)] = find('F:' + f)
    for copy, parent, fc, fp in links:
        a = find('F:' + fc) if fc else find(copy); b = find('F:' + fp) if fp else find(parent)
        par[find(copy)] = a; par[find(parent)] = b; par[a] = b
    return {m: find(m) for m in list(par) if not m.startswith('F:')}

def main(gtf, copies, out):
    M = oneread.models(gtf); span = {}
    for t, (c, s, ex, lines) in M.items():
        g = re.search(r'gene_id "([^"]+)"', lines[0]).group(1); x = span.get(g); span[g] = (c, min(ex[0][0], x[1]) if x else ex[0][0], max(ex[-1][1], x[2]) if x else ex[-1][1])
    rows = list(csv.DictReader(open(copies), delimiter='\t')) if os.path.exists(copies) else []
    by, iv = family_of(rows); fam = collections.defaultdict(list)
    for r in rows: fam[r['family_id']].append(r['gene_id'])
    links = []
    with open(out + '.fam.links.tsv', 'w') as o:
        o.write('copy\tchrom\tstart\tend\treads\tsignature_reads\tparent\tparent_reads\tparent_chrom\tparent_start\tparent_end\tcopy_family\tparent_family\n')
        for t, (c, s, ex, lines) in M.items():
            m = re.search(r'processed_parent "([^"]+)"', lines[0])
            if not m or m.group(1) not in span: continue
            p = m.group(1); a = lambda k: re.search(k + r' "([^"]+)"', lines[0]).group(1); fc = lookup(t, (c, ex[0][0], ex[0][1]), by, iv); fp = lookup(p, span[p], by, iv)
            links.append((t, p, fc, fp)); pc, pa, pb = span[p]
            o.write(f"{t}\t{c}\t{ex[0][0] + 1}\t{ex[0][1]}\t{a('reads')}\t{a('signature_reads')}\t{p}\t{a('parent_reads')}\t{pc}\t{pa + 1}\t{pb}\t{fc or '.'}\t{fp or '.'}\n")
    root = linked(fam, links); groups = collections.defaultdict(list)
    for mbr, r in root.items(): groups[r].append(mbr)
    copy_ids = {l[0] for l in links}; fam_of_member = {g: f for f, ms in fam.items() for g in ms}
    with open(out + '.fam.linked.tsv', 'w') as o:
        o.write('linked_family\tmember\tkind\tfamilies_stage_id\n')
        for i, (r, ms) in enumerate(sorted(groups.items(), key=lambda x: (-len(x[1]), x[0]))):
            for mbr in sorted(ms): o.write(f"L{i}\t{mbr}\t{'processed_copy' if mbr in copy_ids else 'family' if mbr in fam_of_member else 'parent'}\t{fam_of_member.get(mbr, '.')}\n")
    big = [ms for ms in groups.values() if len(ms) >= 2]
    print(f'{len(links)} links; processed copies in a linked family of >= 2 members {sum(l[0] in root and len(groups[root[l[0]]]) >= 2 for l in links)}; linked families {len(big)} (families stage: {len(fam)}); families of the stage joined together by links {len(fam) - len({root[ms[0]] for ms in fam.values()})}')

def selftest():
    r = linked({'A': ['g1', 'g2'], 'B': ['g3', 'g4']}, [('pc1', 'g1', None, 'A'), ('pc2', 'x', None, None), ('pc3', 'g3', 'A', 'B')])
    assert r['pc1'] == r['g1'] == r['g2'] and r['pc2'] == r['x'] != r['g1'] and r['g3'] == r['g1'] == r['pc3'], r
    by, iv = family_of([dict(gene_id='g1', tid='t1', family_id='A', chrom='c', locus_start='100', locus_end='900')])
    assert lookup('g1', ('c', 0, 1), by, iv) == 'A' and lookup('zz', ('c', 200, 800), by, iv) == 'A' and lookup('zz', ('c', 850, 5000), by, iv) is None
    print('processed_links selftest ok')

if __name__ == '__main__': selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:])
