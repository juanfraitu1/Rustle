#!/usr/bin/env python3
"""Mark each transcript by whether a PRIMARY alignment carries it (register 1952).

    support_tier.py ASSEMBLY.gtf PREFIX.provenance.transcripts.tsv OUT_PREFIX [--reads PREFIX.provenance.reads.tsv.gz [--ties PREFIX.copies.ties.tsv.gz]]

A transcript built with near-tied secondary alignments may have no primary alignment behind it: it then shows a chain
some read fits there as well as elsewhere, not a chain a read was placed on. tools/read_provenance.py counts, per
transcript, the primary alignments whose intron chain is the transcript's (`exact`, `exact_after_replacement`) or, for a
single-exon transcript, that lie inside it (`unspliced`). Tier:
  primary     at least one such primary alignment
  tied_only   none
Three LAYERS (2026-11-25, user: one product for primaries only and a layer that shows what the near ties add) split the
primary tier by the number of primary alignments that carry the chain, N (attribute primary_reads; the assembler's read
floor is 2):
  layer "primary"       N >= 2   the transcript stands without any tied read
  layer "tied_support"  N = 1    a primary alignment carries it and tied reads lifted it over the floor
  layer "tied_only"     N = 0
(N counts alignments, the floor counts distinct start-end pairs: a transcript with two coordinate-duplicate primaries is
called `primary` here.)
CONTESTED PRIMARIES DO NOT COUNT (2026-11-26, user: "avoid counting as primaries the primaries of contested multimapping
reads"). The primary of a read with a rival within 10 ms was placed by the aligner's tie-break, so with --reads N is the
number of UNCONTESTED primary alignments that carry the chain: the table's count minus the carrying reads marked
rival_within_10ms = yes (attribute contested_primaries). A contested primary is treated like a tied secondary: a
transcript that only contested primaries carry is `tied_only`. Without --reads every primary counts, as before.
Writes OUT_PREFIX.gtf (every transcript, tagged support, primary_reads, contested_primaries, own_chain_reads and layer; nothing is dropped;
own_chain_reads = primary_reads + contested_primaries, register 2402: at a thinly covered copy a chain with 0 is a relative's about six times in seven),
OUT_PREFIX.primary.gtf (layer primary), OUT_PREFIX.tied.gtf (layers tied_support and tied_only),
OUT_PREFIX.tied_only.gtf and OUT_PREFIX.primary_tier.gtf (the two tiers of register 1952, for scoring), and
OUT_PREFIX.layers.tsv: per layer the transcripts, loci and copies_status labels; with --reads, of the reads that have a
rival within 10 ms (near-tied multimappers) how many a transcript of each layer carries and how many no transcript
carries, by reason: what the tied reads explain and what they leave unexplained.
With --ties (the tie table of stage copies: read, locus, gap) a read no transcript carries at its PRIMARY is also looked up
at its tied places: when the table lists for it an assembled locus other than the one under its primary, it is counted as
"a tied alignment sits at another assembled locus". The primary of a tied read is the aligner's arbitrary choice, so only
the reads carried at NO tied locus are unexplained (gorilla OR6737: 11% of the near-tied reads, not 25%)."""
import sys, re, os, gzip, collections, functools

LAYERS = ('primary', 'tied_support', 'tied_only')
def layer_of(n): return 'primary' if n >= 2 else 'tied_support' if n == 1 else 'tied_only'

def counts(table):
    """-> {transcript: primary alignments that carry it} from the provenance transcript table"""
    out = {}
    with open(table) as f:
        h = f.readline().rstrip('\n').split('\t'); i = {k: h.index(k) for k in ('transcript', 'exact', 'exact_after_replacement', 'unspliced')}
        for l in f:
            x = l.rstrip('\n').split('\t')
            out[x[i['transcript']]] = int(x[i['exact']]) + int(x[i['exact_after_replacement']]) + int(x[i['unspliced']])
    return out

@functools.lru_cache(maxsize=1)
def rival_rows(reads):
    """-> header, the rows with a rival within 10 ms: ONE pass over the provenance read table for both users below (it
    is hundreds of MB and under 1% of its rows have a rival; two full passes were most of this tool's time)"""
    with gzip.open(reads, 'rt') as f:
        h = f.readline().rstrip('\n').split('\t'); v = h.index('rival_within_10ms')
        return h, [x for x in (l.rstrip('\n').split('\t') for l in f if '\tyes' in l) if x[v] == 'yes']

def contested(reads):
    """-> {transcript: contested primary alignments (a rival within 10 ms) that carry it} from the provenance read table"""
    out = collections.Counter(); h, rows = rival_rows(reads); r, t = h.index('relation'), h.index('transcript')
    for x in rows:
        if x[r] in ('exact', 'exact_after_replacement', 'unspliced_model', 'unspliced'):
            for tid in x[t].split(','): out[tid] += 1
    return out

def read_ties(path):
    """{read: assembled loci within 10 ms of its best} from the tie table (read, locus, gap, best_ms)"""
    out = collections.defaultdict(set)
    with gzip.open(path, 'rt') as f:
        for l in f:
            if l[0] == '#' or l.startswith('read\t'): continue
            q, g, gap = l.split('\t')[:3]
            if g != 'outside' and int(gap) <= 10: out[q].add(g)
    return out

def tied_reads(reads, layer, ties=None, under=None):
    """the near-tied reads of the provenance read table by what carries them: -> Counter. ties {read: loci} and
    under(contig, start, end) -> loci under the primary: a read no transcript carries is then split by whether a tied
    alignment sits at another assembled locus"""
    c = collections.Counter(); h, rows = rival_rows(reads)
    i = {k: h.index(k) for k in ('read', 'contig', 'start', 'end', 'relation', 'transcript', 'rival_within_10ms', 'reason') if k in h}
    for x in rows:
        rel = x[i['relation']]
        if rel == 'none':
            why = re.sub(r' \(\d+ distinct alignments?\)', '', x[i['reason']])
            if ties is None: c['carried by no transcript: ' + why] += 1
            elif ties.get(x[i['read']], set()) - under(x[i['contig']], int(x[i['start']]), int(x[i['end']])): c['no transcript at the primary, a tied alignment sits at another assembled locus: ' + why] += 1
            else: c['carried at no tied locus: ' + why] += 1
        elif rel == 'unspliced_in_exon': c['unspliced, inside an exon of a spliced transcript (not counted as support)'] += 1
        else: c['carried by a transcript of layer ' + layer.get(x[i['transcript']].split(',')[0], 'tied_only')] += 1
    return c

def run(gtf, table, out, reads=None, ties=None):
    N = counts(table); C = contested(reads) if reads else {}; n = {'primary': 0, 'tied_only': 0}; layer = {}
    per = {k: [0, set(), collections.Counter()] for k in LAYERS}       # transcripts, loci, labels
    # SUPPORT_TIER_SCORE_FILES=0 (the driver sets it; speed audit 2026-12-07): no .primary_tier.gtf / .tied_only.gtf, which only the scoring of row 1952 reads
    score = os.environ.get('SUPPORT_TIER_SCORE_FILES', '1') != '0'
    names = ('.gtf', '.primary.gtf', '.tied.gtf') + (('.primary_tier.gtf', '.tied_only.gtf') if score else ())
    fh = {x: open(out + x + '.tmp', 'w') for x in names}
    exons = collections.defaultdict(list)       # contig -> (start, end, gene) of every exon, to find the loci under a primary
    for l in open(gtf):
        m = re.search(r'transcript_id "([^"]+)"', l)
        if not m or l.startswith('#'): fh['.gtf'].write(l); continue
        if ties and '\texon\t' in l:
            f0 = l.split('\t', 5); g0 = re.search(r'gene_id "([^"]+)"', l)
            if g0: exons[f0[0]].append((int(f0[3]), int(f0[4]), g0.group(1)))
        cp = C.get(m.group(1), 0); k = max(0, N.get(m.group(1), 0) - cp); L = layer_of(k); tier = 'primary' if k else 'tied_only'; layer[m.group(1)] = L; f = l.split('\t')
        if len(f) > 8 and f[2] == 'transcript':
            n[tier] += 1; per[L][0] += 1; g = re.search(r'gene_id "([^"]+)"', l); st = re.search(r'copies_status "([^"]+)"', l)
            if g: per[L][1].add(g.group(1))
            per[L][2][st.group(1) if st else 'unlabelled'] += 1
        l = l.rstrip('\n').rstrip().rstrip(';') + f'; support "{tier}"; primary_reads "{k}"; contested_primaries "{cp}"; own_chain_reads "{k + cp}"; layer "{L}";\n'
        fh['.gtf'].write(l); fh['.primary.gtf' if L == 'primary' else '.tied.gtf'].write(l)
        if score: fh['.primary_tier.gtf' if k else '.tied_only.gtf'].write(l)
    for x in names: fh[x].close(); os.replace(out + x + '.tmp', out + x)
    with open(out + '.layers.tsv.tmp', 'w') as w:
        w.write('section\titem\tvalue\n')
        for L in LAYERS:
            w.write(f'layer {L}\ttranscripts\t{per[L][0]}\nlayer {L}\tloci\t{len(per[L][1])}\n')
            for s_, v in sorted(per[L][2].items()): w.write(f'layer {L}\ttranscripts labelled {s_}\t{v}\n')
        only = lambda L: len(per[L][1] - set().union(*(per[x][1] for x in LAYERS if x != L)))
        w.write(f"loci\twith a transcript of layer primary\t{len(per['primary'][1])}\nloci\tadded by tied_support (no primary-layer transcript)\t{len(per['tied_support'][1] - per['primary'][1])}\nloci\tadded by tied_only alone\t{only('tied_only')}\n")
        if reads:
            under = None
            if ties:
                import bisect
                for v in exons.values(): v.sort()
                st = {c0: [e[0] for e in v] for c0, v in exons.items()}; mx = {c0: max(e[1] - e[0] for e in v) for c0, v in exons.items()}
                def under(c0, a, b):
                    v = exons.get(c0, ()); o = set(); k = bisect.bisect_left(st.get(c0, []), a - mx.get(c0, 0))
                    while k < len(v) and v[k][0] <= b:
                        if v[k][1] >= a: o.add(v[k][2])
                        k += 1
                    return o
            c = tied_reads(reads, layer, read_ties(ties) if ties else None, under); tot = sum(c.values()); w.write(f'near-tied reads\ttotal (primary alignments with a rival within 10 ms)\t{tot}\n')
            for k, v in sorted(c.items(), key=lambda kv: (not kv[0].startswith('carried by a'), kv[0].startswith('carried at no'), -kv[1])): w.write(f'near-tied reads\t{k}\t{v}\n')
            if ties:
                n0 = sum(v for k, v in c.items() if k.startswith('carried at no tied locus')); w.write(f'near-tied reads\tUNEXPLAINED: carried at no tied locus, all reasons\t{n0}\nnear-tied reads\tunexplained share\t{n0 / max(1, tot):.3f}\n')
    os.replace(out + '.layers.tsv.tmp', out + '.layers.tsv')
    print(f"support_tier: {n['primary']} transcripts with an uncontested primary alignment ({per['primary'][0]} stand on primaries alone, {per['tied_support'][0]} with tied support), {n['tied_only']} tied-only -> {out}.gtf")
    return n

def _rust(a):
    """the Rust binary writes the files when it is found (`annot_utils support-tier`, src/annot_utils.rs: same files and
    summary, register 2375; $RUSTLE_ANNOT_UTILS_BIN, else on PATH); RUSTLE_ANNOT_UTILS_PYTHON=1 or a failing binary = the script"""
    import shutil, subprocess
    exe = None if os.environ.get('RUSTLE_ANNOT_UTILS_PYTHON') == '1' else os.environ.get('RUSTLE_ANNOT_UTILS_BIN') or shutil.which('annot_utils')
    return bool(exe) and subprocess.run([exe, 'support-tier', *a]).returncode == 0

def selftest():
    import tempfile
    d = tempfile.mkdtemp(); g = os.path.join(d, 'x.gtf'); t = os.path.join(d, 't.tsv')
    L = lambda f, tid: f'c\tx\t{f}\t1\t9\t.\t+\t.\tgene_id "G"; transcript_id "{tid}";\n'
    open(g, 'w').write('# h\n' + L('transcript', 'A') + L('exon', 'A') + L('transcript', 'B') + L('exon', 'B') + L('transcript', 'M') + L('transcript', 'N'))
    open(t, 'w').write('transcript\tgene\texact\texact_after_replacement\tpartial\tunspliced\nA\tG\t0\t1\t3\t0\nB\tG\t0\t0\t7\t0\nM\tG\t0\t0\t0\t2\n')
    open(t, 'a').write('P\tG\t3\t0\t0\t0\n'); open(g, 'a').write(L('transcript', 'P').replace('transcript_id "P";', 'transcript_id "P"; copies_status "shared";'))
    rd = os.path.join(d, 'r.tsv.gz')
    with gzip.open(rd, 'wt') as w: w.write('read\trelation\ttranscript\trival_within_10ms\treason\nr1\texact\tP\tyes\t.\nr2\texact\tA\tyes\t.\nr3\tnone\t.\tyes\tunder the read floor (1 distinct alignment)\nr4\texact\tP\tno\t.\nr5\tpartial\tB,P\tyes\t.\n')
    assert run(g, t, os.path.join(d, 'o'), rd) == {'primary': 2, 'tied_only': 3}       # M unspliced, P (3 primaries, 1 contested); A's only primary is contested; B has only partial reads; N is not in the table
    o = open(os.path.join(d, 'o.gtf')).read(); assert o.count('support "primary"') == 2 and o.count('support "tied_only"') == 5 and o.startswith('# h') and 'transcript_id "P"; copies_status "shared"; support "primary"; primary_reads "2"; contested_primaries "1"; own_chain_reads "3"' in o
    assert 'transcript_id "B"' in open(os.path.join(d, 'o.tied_only.gtf')).read() and 'transcript_id "B"' not in open(os.path.join(d, 'o.primary_tier.gtf')).read()
    assert 'layer "tied_only"' in [l for l in o.splitlines() if 'transcript_id "A"' in l][0] and 'transcript_id "A"' in open(os.path.join(d, 'o.tied.gtf')).read() and open(os.path.join(d, 'o.primary.gtf')).read().count('transcript_id') == 2      # M (two unspliced primaries) and P
    T = dict((l.split('\t')[0] + '|' + l.split('\t')[1], l.rstrip('\n').split('\t')[2]) for l in open(os.path.join(d, 'o.layers.tsv')))
    assert T['layer primary|transcripts'] == '2' and T['layer primary|transcripts labelled shared'] == '1' and T['near-tied reads|total (primary alignments with a rival within 10 ms)'] == '4'
    assert T['near-tied reads|carried by a transcript of layer primary'] == '1' and T['near-tied reads|carried by a transcript of layer tied_only'] == '2' and T['near-tied reads|carried by no transcript: under the read floor'] == '1', T
    rd2 = os.path.join(d, 'r2.tsv.gz'); tt = os.path.join(d, 'ties.tsv.gz')
    with gzip.open(rd2, 'wt') as w: w.write('read\tcontig\tstart\tend\trelation\ttranscript\trival_within_10ms\treason\nr1\tc\t1\t9\texact\tP\tyes\t.\nr3\tc\t500\t600\tnone\t.\tyes\tunder the read floor (1 distinct alignment)\nr6\tc\t700\t800\tnone\t.\tyes\tunspliced, no model here\nr7\tc\t2\t8\tnone\t.\tyes\tremoved by a later rule (3 distinct alignments)\n')
    with gzip.open(tt, 'wt') as w: w.write('#tie_table\t[]\nread\tlocus\tgap\tbest_ms\nr3\toutside\t0\t90\nr3\tG\t0\t90\nr6\toutside\t0\t80\nr6\toutside\t4\t80\nr7\tG\t0\t70\nr7\tG\t3\t70\nr3\tH\t30\t90\n')
    run(g, t, os.path.join(d, 'copies'), rd2, tt)
    T = dict((l.split('\t')[1], l.rstrip('\n').split('\t')[2]) for l in open(os.path.join(d, 'copies.layers.tsv')) if l.startswith('near-tied'))
    # r3: primary off every locus, tied alignment at G -> elsewhere; r6: ties only outside -> nowhere; r7: its only tied locus is the one under its primary -> nowhere
    assert T['no transcript at the primary, a tied alignment sits at another assembled locus: under the read floor'] == '1' and T['carried at no tied locus: unspliced, no model here'] == '1' and T['carried at no tied locus: removed by a later rule'] == '1' and T['UNEXPLAINED: carried at no tied locus, all reasons'] == '2' and T['unexplained share'] == '0.500', T
    print('support_tier selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif len(sys.argv) in (4, 6, 8) and _rust(sys.argv[1:]): pass
    elif len(sys.argv) == 4: run(*sys.argv[1:])
    elif len(sys.argv) == 6 and sys.argv[4] == '--reads': run(*sys.argv[1:4], sys.argv[5])
    elif len(sys.argv) == 8 and sys.argv[4] == '--reads' and sys.argv[6] == '--ties': run(*sys.argv[1:4], sys.argv[5], sys.argv[7])
    else: sys.exit(__doc__)
