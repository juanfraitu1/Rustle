#!/usr/bin/env python3
"""build.py OUT.html: the tab "Gene models between species": human RefSeq models projected onto three apes by CAT, Liftoff and Rustle.
Every number comes from ../tables: score.T.json (jobs/score.py), loci.T.json (jobs/loci.py), time.tsv, input.tsv,
reads.T.json (jobs/reads_table.py), sbds.json (jobs/sbds.py)."""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); P = f'{H}/../..'; T = f'{H}/../tables'; n0 = '{:,}'.format
SP = [('PTR', 'Chimpanzee', 'Pan troglodytes'), ('GGO', 'Gorilla', 'Gorilla gorilla'), ('PAB', 'Sumatran orangutan', 'Pongo abelii')]
R = {s[0]: json.load(open(f'{T}/score.{s[0]}.json')) for s in SP}; tools = R['PTR']['order']; assert tools == sorted(tools) and all(r['order'] == tools for r in R.values())
inp = dict(l.rstrip('\n').split('\t') for l in open(f'{T}/input.tsv'))
def row(t, p, keys, tot, unit):
    v, of = [], []
    for s in SP:
        r = R[s[0]]; c = [[r['tools'][x].get(k, 0) for k in keys] if isinstance(keys, tuple) else keys(r, r['tools'][x]) for x in tools]
        if tot: assert all(sum(x) == r[tot] for x in c), (t, s[0], c, r[tot]); of.append(f'of {n0(r[tot])} {unit}')
        else: of.append(unit)
        v.append(c)
    return dict(t=t, p=p, v=v, of=of)
rows = [
 row('Genes on their ortholog', 'Shares exonic bases with the gene NCBI lists as the one ortholog.', ('g_ortholog', 'g_elsewhere', 'g_none'), 'genes', 'genes'),
 row('The same, in segmental duplications', 'Genes with at least half of their exonic bases in a duplication of CHM13.', ('sd_ortholog', 'sd_elsewhere', 'sd_none'), 'genes_sd', 'genes'),
 row('Genes with an identical transcript', 'At least one projected transcript has every intron of an NCBI transcript.', lambda r, x: [x['genes_with_same'], r['genes_multi'] - x['genes_with_same'], 0], 'genes_multi', 'spliced genes'),
 row('Transcripts, every intron equal', 'NCBI does not annotate the same isoforms in every species, so a transcript that differs can still be right.', ('t_same', 't_other', 't_none'), 'multi', 'spliced transcripts'),
 row('Introns annotated by NCBI', 'Of the different introns each tool projects.', lambda r, x: [x['introns_annotated'], x['introns'] - x['introns_annotated'], 0], None, 'of the introns projected'),
 row('Coding sequence intact', 'Start, stop, no stop in between, whole codons.', ('c_intact', 'c_broken', 'c_none'), 'coding_intact_in_human', 'transcripts intact in human')]
tm = [l.rstrip('\n').split('\t') for l in open(f'{T}/time.tsv')]
loci = [json.load(open(f'{T}/loci.{s[0]}.json'))['loci'] for s in SP]
reads = [json.load(open(f'{T}/reads.{s[0]}.json')) for s in SP]; sbds = json.load(open(f'{T}/sbds.json'))
for r in reads: assert sum(r['n'].values()) == r['total'] and r['with_use'] == 0 and all(x['use'] == 0 for x in r['examples']), r['T']
assert [x['sp'] for x in sbds] == ['Human', 'PTR', 'PTR', 'GGO', 'GGO', 'PAB'], 'the SBDS text names the apes with a second copy'
EXNOTE = ("Chosen by rule: annotated by NCBI in human and not in the ape, in at least 10 human reads and 80 % of those there, outside segmental duplications, at least 20 ape reads across; the "
          "genes with most ape reads are shown (" + ', '.join(f"{len(r['examples'])} of {r['n_examples']}" for r in reads) + "). One tissue and one library per species, so a difference can also be one of the person or animal. "
          "NCBI may have used some of the same public ape reads. Liftoff reads no RNA; CAT can use RNA as hints for its gene prediction, not done here.")
ex = json.load(open(f'{T}/pseudo_example.json')); pc = json.load(open(f'{T}/pseudo_counts.json')); pt = ['Liftoff', 'Rustle']  # row 2625
pct = lambda v: f'{n0(v[0])} of {n0(v[1])} ({100 * v[0] / v[1]:.1f} %)'
counts = [['', *pt]] + [[f'{nm}: annotated pseudogenes met by an extra copy (source genes)', *(f"{n0(pc[t][x]['pseudogenes'])} ({n0(pc[t][x]['parents_with_pseudogene'])})" for x in pt)] for t, nm in (('human', 'Human'), *((a, b) for a, b, _ in SP))]
counts += [[f'Human: {k} pseudogenes found from the parent NCBI names', *(pct(pc['human'][x]['recall'][k]) for x in pt)] for k in ('unprocessed', 'processed')]
counts += [['Human: extra copies on a pseudogene whose source gene is the parent NCBI names', *(pct([pc['human'][x]['parent_right'], pc['human'][x]['with_ncbi_parent']]) for x in pt)]]
D = dict(ex=ex, counts=counts, sp=SP, sbds=sbds, reads=reads, tools=tools, rows=rows, how=tm, loci=loci)
EXH = f"A second gene, chosen by rule: <i>{ex['gene']}</i>"
EXT = "The longest coding gene with 3 to 15 coding exons, other than <i>SBDS</i>, whose extra copies meet a pseudogene of NCBI in at least two apes, with Liftoff and Rustle writing the same exons."
QNOTE = ("An extra copy is a second place with at least half of the gene's exonic bases at 90 % identity or more. It meets a pseudogene when they share half of the exonic bases of the shorter one, on the same strand. "
         "Unprocessed pseudogenes are duplicated genes that keep their introns; processed ones come from an mRNA and have none, so aligning whole genes is not expected to find them. "
         "Liftoff gives each place to one gene; Rustle also writes copies that overlap another gene or copy, so several genes of a family can meet the same pseudogene, while NCBI names one parent. CAT ran in its default mode and is not part of this count.")
CMD = open(f'{T}/commands.txt').read().replace('&', '&amp;').replace('<', '&lt;')
FOOT = (f"Input: {n0(int(inp['genes']))} human genes, {n0(int(inp['transcripts']))} curated transcripts (NM_, NR_). Scored: protein-coding genes with exactly one ortholog in NCBI's ortholog table. "
        "CAT ran in its default mode, without its optional AUGUSTUS steps and without RNA-seq or Iso-Seq of the apes. NCBI's annotation is itself a prediction supported by RNA and proteins, not a complete truth.")
head = open(f'{P}/pseudocode/rules/head.html').read(); head = head[:head.index('</head>')] if '</head>' in head else head
head = re.sub(r'<meta name="claude:search"[^>]*>', '<meta name="claude:search" content="Human gene models projected onto the chimpanzee, gorilla and orangutan genomes by CAT, Liftoff and Rustle, compared with the NCBI annotation of each ape: genes on their ortholog, identical transcripts, introns, intact coding sequence, run time, the pseudogene of SBDS found from its gene, introns checked against RNA reads of each ape, and a viewer that draws one gene in every projection.">', head)
head, k = re.subn(r'<title>.*?</title>', '<title>Gene models between species</title>', head); assert k == 1
s = open(f'{H}/template.html').read()
for a, b in (('/*DATA*/', json.dumps(D, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')), ('<!--CMD-->', CMD), ('<!--FOOT-->', FOOT), ('<!--EXNOTE-->', EXNOTE), ('<!--EXH-->', EXH), ('<!--EXT-->', EXT), ('<!--QNOTE-->', QNOTE)): assert s.count(a) == 1, a; s = s.replace(a, b)
open(sys.argv[1], 'w').write(head + s); print(len(s), 'bytes')
