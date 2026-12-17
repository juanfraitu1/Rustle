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
--members-only writes only the loci that are in a family: the small file. Nothing else is changed or read."""
import sys, os, csv, collections


def rows(path):
    return list(csv.DictReader(open(path), delimiter='\t')) if os.path.exists(path) else []


def relations(prefix, joins=None):
    """locus -> ordered {attribute: value}."""
    fam = {r['member']: (r['family'], r['kind']) for r in rows(prefix + '.fam.mingled.tsv')}
    size = collections.Counter(f for f, _ in fam.values())
    label = {r.get('gene_id', r.get('copy', '')): r.get('copy_label', '') for r in rows(prefix + '.fam.copy_label.tsv')}
    out = {}
    for g, (f, k) in fam.items():
        if size[f] < 2: continue
        out[g] = {'family_id': f, 'family_size': str(size[f]), 'member_kind': k}
        if label.get(g): out[g]['copy_label'] = label[g]
    kids = collections.defaultdict(list)
    for r in rows(prefix + '.fam.unspliced.tsv'):
        u, s = r['unspliced_locus'], r['spliced_locus']
        if u in out:
            out[u].update(parent_locus=s, parent_junctions=r['junctions'], parent_identity=r['identity']); kids[s].append(u)
    for r in rows(joins) if joins else ():
        u, s = r['unspliced_locus'], r['joined_to']
        if u in out: continue
        if s not in out: out[s] = {'family_id': 'PM_' + s, 'family_size': '1', 'member_kind': 'spliced_locus'}
        out[u] = {'family_id': out[s]['family_id'], 'family_size': '0', 'member_kind': 'protein_member', 'parent_locus': s, 'parent_evidence': r['evidence']}; kids[s].append(u)
    n = collections.Counter(r['family_id'] for r in out.values())
    for r in out.values(): r['family_size'] = str(n[r['family_id']])
    for s, v in kids.items():
        if s in out: out[s]['retrocopies'] = ','.join(sorted(v))
    return out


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
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p = d + '/x'
        open(p + '.fam.mingled.tsv', 'w').write('family\tmember\tkind\tfamilies_stage_id\nF1\tA\tfamily_copy\tF1\nF1\tP\tunspliced_member\t.\nF2\tS\tfamily_copy\tF2\n')
        open(p + '.fam.unspliced.tsv', 'w').write('unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family\nP\tc\t1\t9\tA\t3\t0.950\tF1\tjoined\t.\n')
        gtf = ['c\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id "A"; transcript_id "A.1"; gene_biotype "protein_coding";\n', 'c\tx\texon\t1\t9\t.\t+\t.\tgene_id "A"; transcript_id "A.1";\n',
               'c\tx\ttranscript\t20\t30\t.\t+\t.\tgene_id "P"; transcript_id "P.1";\n', 'c\tx\ttranscript\t40\t50\t.\t+\t.\tgene_id "S"; transcript_id "S.1";\n']
        rel = relations(p); out = list(annotate(gtf, rel)); small = list(annotate(gtf, rel, True))
        assert 'family_id "F1"; family_size "2"; member_kind "family_copy"; retrocopies "P";' in out[0] and 'gene_biotype "protein_coding";' in out[0], out[0]
        assert out[1] == gtf[1] and 'parent_locus "A"; parent_junctions "3"; parent_identity "0.950";' in out[2], out[2]
        open(p + '.j.tsv', 'w').write('unspliced_locus\tjoined_to\tevidence\nS\tQ\tcover 0.9, score 300\nP\tQ\tx\n')
        j = relations(p, p + '.j.tsv')
        assert j['S'] == {'family_id': 'PM_Q', 'family_size': '2', 'member_kind': 'protein_member', 'parent_locus': 'Q', 'parent_evidence': 'cover 0.9, score 300'} and j['Q']['retrocopies'] == 'S' and j['P']['parent_locus'] == 'A', j
        assert out[3] == gtf[3] and len(small) == 3 and 'S.1' not in ''.join(small)      # a family of one locus is no family
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest(); sys.exit()
    if not a or a[0].startswith('--'): sys.exit(__doc__)
    opt = lambda k, d: a[a.index(k) + 1] if k in a else d
    prefix = a[0]; out = opt('--out', prefix + '.relations.gtf')
    rel = relations(prefix, opt('--joins', None))
    if not rel: sys.exit(f'{prefix}.fam.mingled.tsv: no family of two or more loci (run stage families first)')
    with open(opt('--gtf', prefix + '.gtf')) as fh, open(out + '.tmp', 'w') as w:
        n = 0
        for l in annotate(fh, rel, '--members-only' in a):
            w.write(l); n += '\ttranscript\t' in l
    os.replace(out + '.tmp', out)
    print(f'family_relations_gtf: {len(rel)} loci in {len({r["family_id"] for r in rel.values()})} families, {n} transcripts written -> {out}')
