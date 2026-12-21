#!/usr/bin/env python3
"""One GTF that keeps the relations of a `families` run: transcript -> locus -> family, and a member's parent.

    family_relations_gtf.py PREFIX [--gtf GTF] [--joins TABLE] [--members-only] [--out FILE]      (default GTF: PREFIX.gtf, out: PREFIX.relations.gtf)
    family_relations_gtf.py --selftest

Reads PREFIX.fam.mingled.tsv (family, member, kind), PREFIX.fam.unspliced.tsv (parent of an unspliced member) and, when
there, PREFIX.fam.copy_label.tsv. Every transcript line of a locus in a family of >= 2 loci gains
  family_id, family_size, member_kind (family_copy | spliced_locus | unspliced_member), copy_label,
  parent_locus, parent_junctions, parent_identity   (unspliced members: the spliced locus they are an intronless copy of)
  retrocopies                                       (on the parent: its unspliced members)
Attributes the input already has (gene_biotype, pseudogene_of, ...) are kept as they are, exon lines are unchanged.
--joins TABLE (unspliced_locus, joined_to, evidence: tools/protein_members.py; the driver's stage `famgtf` passes it when it
exists) adds the loci joined by the translated search: member_kind "protein_member", parent_locus, parent_evidence; a locus the tables above already place is left as it is.
--members-only writes only the loci that are in a family: the small file. Nothing else is changed or read.
The driver runs `annot_utils family-relations-gtf` (src/family_relations_gtf.rs, same bytes; register 2570)."""
import re, sys, os, csv, collections


def rows(path):
    return list(csv.DictReader(open(path), delimiter='\t')) if os.path.exists(path) else []


def relations(prefix, joins=None, genes=None):
    """(locus -> ordered {attribute: value}, members that are no gene of `genes`). GENE.pK pieces fold onto GENE (when `genes`
    is given) BEFORE the joins and the family sizes, so a join to a split locus lands in its family and a family whose only
    members are pieces of one locus is no family."""
    fam = {r['member']: (r['family'], r['kind']) for r in rows(prefix + '.fam.mingled.tsv')}
    label = {r.get('gene_id', r.get('copy', '')): r.get('copy_label', '') for r in rows(prefix + '.fam.copy_label.tsv')}
    out = {}
    for g, (f, k) in fam.items():
        out[g] = {'family_id': f, 'family_size': '', 'member_kind': k}
        if label.get(g): out[g]['copy_label'] = label[g]
    kids = collections.defaultdict(list)
    for r in rows(prefix + '.fam.unspliced.tsv'):
        u, s = r['unspliced_locus'], r['spliced_locus']
        if u in out:
            out[u].update(parent_locus=s, parent_junctions=r['junctions'], parent_identity=r['identity']); kids[s].append(u)
    lost = fold(out, genes) if genes is not None else []
    n = collections.Counter(r['family_id'] for r in out.values())
    out = {g: r for g, r in out.items() if n[r['family_id']] >= 2}
    for r in rows(joins) if joins else ():
        u, s = r['unspliced_locus'], r['joined_to']
        if u in out: continue
        if s not in out: out[s] = {'family_id': 'PM_' + s, 'family_size': '1', 'member_kind': 'spliced_locus'}
        out[u] = {'family_id': out[s]['family_id'], 'family_size': '0', 'member_kind': 'protein_member', 'parent_locus': s, 'parent_evidence': r['evidence']}; kids[s].append(u)
    n = collections.Counter(r['family_id'] for r in out.values())
    for r in out.values(): r['family_size'] = str(n[r['family_id']])
    for s, v in kids.items():
        if s in out: out[s]['retrocopies'] = ','.join(sorted(x for x in v if x in out))
    return out, [g for g in lost if g in out]


def fold(rel, genes):
    """The families stage names a locus's extra representatives GENE.pK (annot_utils locus_base): they are not genes of the
    GTF, so they fold onto GENE; a second family reached that way is kept as other_families. Returns the names left over."""
    to = {g: re.sub(r'\.p\d+$', '', g) for g in rel if g not in genes and re.sub(r'\.p\d+$', '', g) in genes}
    for g in sorted(to, key=lambda g: (to[g], int(g.rsplit('.p', 1)[1]))):
        r, b = rel.pop(g), to[g]
        if b not in rel: rel[b] = r
        elif r['family_id'] != rel[b]['family_id'] and r['family_id'] not in rel[b].get('other_families', '').split(','):
            rel[b]['other_families'] = ','.join(filter(None, [rel[b].get('other_families'), r['family_id']]))
    for r in rel.values():
        if 'parent_locus' in r: r['parent_locus'] = to.get(r['parent_locus'], r['parent_locus'])
        if 'retrocopies' in r: r['retrocopies'] = ','.join(sorted({to.get(x, x) for x in r['retrocopies'].split(',')}))
    return sorted(g for g in rel if g not in genes)


def annotate(lines, rel, members_only=False):
    for l in lines:
        f = l.rstrip('\n').split('\t')
        if len(f) < 9:
            if not members_only or l.startswith('#'): yield l
            continue
        g = f[8].split('gene_id "')[1].split('"')[0] if 'gene_id "' in f[8] else None
        r = rel.get(g)
        if members_only and r is None: continue
        if r and f[2] == 'transcript':
            f[8] = f[8].rstrip() + ''.join(f' {k} "{v}";' for k, v in r.items() if f'{k} "' not in f[8])
        yield '\t'.join(f) + '\n'


def selftest():
    r = {'G.p1': {'family_id': 'F1'}, 'G.p2': {'family_id': 'F2', 'parent_locus': 'H.p1'}, 'H.p1': {'family_id': 'F1', 'retrocopies': 'G.p2'}, 'X.p1': {'family_id': 'F3'}, 'Q': {'family_id': 'F3'}}
    assert fold(r, {'G', 'H', 'X.p1'}) == ['Q'] and r['G'] == {'family_id': 'F1', 'other_families': 'F2'} and r['H']['retrocopies'] == 'G' and 'X.p1' in r, r
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = d + '/x'
        open(p + '.fam.mingled.tsv', 'w').write('family\tmember\tkind\tfamilies_stage_id\nF1\tA\tfamily_copy\tF1\nF1\tP\tunspliced_member\t.\nF2\tS\tfamily_copy\tF2\n')
        open(p + '.fam.unspliced.tsv', 'w').write('unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family\nP\tc\t1\t9\tA\t3\t0.950\tF1\tjoined\t.\n')
        gtf = ['c\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id "A"; transcript_id "A.1"; gene_biotype "protein_coding";\n', 'c\tx\texon\t1\t9\t.\t+\t.\tgene_id "A"; transcript_id "A.1";\n',
               'c\tx\ttranscript\t20\t30\t.\t+\t.\tgene_id "P"; transcript_id "P.1";\n', 'c\tx\ttranscript\t40\t50\t.\t+\t.\tgene_id "S"; transcript_id "S.1";\n']
        rel, _ = relations(p); out = list(annotate(gtf, rel)); small = list(annotate(gtf, rel, True))
        assert 'family_id "F1"; family_size "2"; member_kind "family_copy"; retrocopies "P";' in out[0] and 'gene_biotype "protein_coding";' in out[0], out[0]
        assert out[1] == gtf[1] and 'parent_locus "A"; parent_junctions "3"; parent_identity "0.950";' in out[2], out[2]
        open(p + '.j.tsv', 'w').write('unspliced_locus\tjoined_to\tevidence\nS\tQ\tcover 0.9, score 300\nP\tQ\tx\n')
        j, _ = relations(p, p + '.j.tsv')
        assert j['S'] == {'family_id': 'PM_Q', 'family_size': '2', 'member_kind': 'protein_member', 'parent_locus': 'Q', 'parent_evidence': 'cover 0.9, score 300'} and j['Q']['retrocopies'] == 'S' and j['P']['parent_locus'] == 'A', j
        assert out[3] == gtf[3] and len(small) == 3 and 'S.1' not in ''.join(small)      # a family of one locus is no family
        # pieces fold first: a join to split G lands in G's family F1, H counts 2 loci, K (pieces of one locus only) is no family
        open(p + '.fam.mingled.tsv', 'w').write('family\tmember\tkind\tfamilies_stage_id\nF1\tG.p1\tfamily_copy\tF1\nF1\tG.p2\tfamily_copy\tF1\nF1\tH\tfamily_copy\tF1\nF2\tK.p1\tfamily_copy\tF2\nF2\tK.p2\tfamily_copy\tF2\n')
        os.remove(p + '.fam.unspliced.tsv'); open(p + '.j.tsv', 'w').write('unspliced_locus\tjoined_to\tevidence\nU\tG\tx\n')
        k, lost = relations(p, p + '.j.tsv', {'G', 'H', 'K', 'U'})
        assert k['U']['family_id'] == 'F1' and k['G']['family_id'] == 'F1' and k['H']['family_size'] == '3' and 'K' not in k and lost == [], k
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest(); sys.exit()
    if not a or a[0].startswith('--'): sys.exit(__doc__)
    opt = lambda k, d: a[a.index(k) + 1] if k in a else d
    prefix = a[0]; out = opt('--out', prefix + '.relations.gtf')
    gtf = opt('--gtf', prefix + '.gtf')
    rel, lost = relations(prefix, opt('--joins', None), {m.group(1) for l in open(gtf) for m in [re.search(r'gene_id "([^"]+)"', l)] if m})
    if not rel: sys.exit(f'{prefix}.fam.mingled.tsv: no family of two or more loci (run stage families first)')
    if lost: print(f'family_relations_gtf: WARNING {len(lost)} family members are no gene_id of {gtf} (first: {lost[0]}); was the table made from another assembly?', file=sys.stderr)
    with open(gtf) as fh, open(out + '.tmp', 'w') as w:
        n = 0
        for l in annotate(fh, rel, '--members-only' in a):
            w.write(l); n += '\ttranscript\t' in l
    os.replace(out + '.tmp', out)
    print(f'family_relations_gtf: {len(rel) - len(lost)} loci in {len({r["family_id"] for r in rel.values()})} families, {n} transcripts written -> {out}')
