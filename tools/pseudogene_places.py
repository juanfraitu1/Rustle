#!/usr/bin/env python3
"""Processed pseudogenes of the assembled genes, expressed or not (register rows 2418 / 2419). The opt-in stage
`pseudogenes` of tools/rustle_pipeline.sh.

    pseudogene_places.py RUN.gtf GENOME.fa OUT_PREFIX [--threads N] [--top 5] [--bam READS.bam]
    pseudogene_places.py --selftest

The joined exons of each spliced locus's --top most-read transcripts are aligned to the genome WITHOUT splicing
(minimap2 -x asm20). A place = an alignment that crosses >= 2 exon junctions of the transcript cleanly (10 bases each
side aligned, no insertion or deletion of >= 10 bases there) at gap-compressed identity >= 0.80: a copy of the spliced
message with the introns gone. The gene's own locus and its spliced paralogues cannot pass (their introns are deletions
at the junctions). Overlapping places are one cluster, named for the transcript with most matched bases.

OUT_PREFIX.pseudogene_places.tsv   one row per cluster: chrom, start, end, strand, parent_locus, parent_transcript,
                                   junctions, identity, matched_bases, status (expressed = an assembled locus overlaps
                                   it, silent = none), loci_here, all_parent_loci
OUT_PREFIX.pseudogene_places.gtf   one single-exon model per SILENT cluster with zero reads (a separate layer, never the
                                   assembly: user 2026-12-01), attributes as bench/copies_truth/family_places.py
OUT_PREFIX.pseudogene_places.paf.gz the alignments (kept: a rerun skips minimap2 while it is newer than RUN.gtf)
With --bam (opt-in, register rows 2423 / 2430): READ places as well. A read whose primary is spliced and whose secondary
runs straight through >= 2 of the primary's intron positions (10 bases each side, no intron or gap >= 10 there) points at
a retrocopy; such secondaries (not overlapping the primary) are merged by overlapping span; a place is kept with >= 10
reads and every secondary there under 0.7 of its read's primary `ms` (near-tie hits name the wrong parent), named for
the source locus (under the primary) with most records. On four human samples the places the transcript layer lacks
are on an annotated pseudogene 0.91-0.93 with the right parent 0.89-0.93, and the share of silent processed
pseudogenes found rises from about 0.4 to about 0.6. Needs the BAM with all secondaries (`-N 50 -p 0.1`): a slim BAM
loses 0.93-0.97 of these places. Adds OUT_PREFIX.pseudogene_places.reads.tsv (chrom, start, end, parent_locus, reads,
records, max_score_ratio, status, in_layer) and the silent read places the layer lacks to the GTF (evidence
"pseudogene_reads"); without --bam every product is as before.
The run is handed to `annot_utils pseudogene-places` (src/pseudogene_places.rs, same bytes, row 2551) when the binary is found
($RUSTLE_ANNOT_UTILS_BIN, else on PATH); RUSTLE_PSEUDOGENE_PLACES_PYTHON=1 = this script, which is also the fallback and the reference.
shortcut: one sample at a time and minimap2's default seeding, reaches about 4 in 10 annotated processed pseudogenes of
expressed parents (row 2418); upgrade the aligner step if older pseudogenes are wanted."""
import sys, os, re, gzip, bisect, argparse, subprocess, collections

def clean_junctions(qs, qe, strand, cg, juncs):
    """Junctions crossed cleanly, gap-compressed identity, matched bases. Query coordinates on the query's own strand."""
    q = qs if strand == '+' else qe; big = []; m = x = ev = 0
    for n, op in re.findall(r'(\d+)([=XID])', cg):
        n = int(n)
        if op == '=': m += n
        elif op == 'X': x += n
        else: ev += 1
        if op == 'D':
            if n >= 10: big.append((q, q))
        else:
            a, b = (q, q + n) if strand == '+' else (q - n, q); q = b if strand == '+' else a
            if op == 'I' and n >= 10: big.append((a, b))
    ok = sum(1 for j in juncs if qs <= j - 10 and qe >= j + 10 and not any(a <= j + 10 and b >= j - 10 for a, b in big))
    return ok, m / max(1, m + x + ev), m

def run_gtf(gtf):
    """transcript -> [locus, chrom, strand, reads, exons]; locus -> (chrom, start, end)."""
    T = {}; L = {}
    for line in open(gtf):
        f = line.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript':
            r = re.search(r' reads "([^"]+)"', f[8]); T.setdefault(t, [g, f[0], f[6], 0.0, []])[3] = float(r.group(1)) if r else 0.0
        else:
            T.setdefault(t, [g, f[0], f[6], 0.0, []])[4].append((int(f[3]) - 1, int(f[4])))
            c, s, e = L.get(g, (f[0], 1 << 60, 0)); L[g] = (c, min(s, int(f[3]) - 1), max(e, int(f[4])))
    return T, L

def clusters(places):
    """places: (chrom, start, end, strand, locus, transcript, junctions, identity, matched) -> merged overlapping ones,
    each [chrom, start, end, best place, set of source loci]; best = most matched bases."""
    out = []
    for p in sorted(places):
        if out and out[-1][0] == p[0] and p[1] < out[-1][2]:
            k = out[-1]; k[2] = max(k[2], p[2]); k[4].add(p[4])
            if p[8] > k[3][8]: k[3] = p
        else: out.append([p[0], p[1], p[2], p, {p[4]}])
    return out

def read_record(pos, cigar, rev):
    """(ref end, read start, read end, intron read positions, gaps) in the read's own orientation; gaps = indels >= 10."""
    ops = [(int(n), op) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]
    lead = ops[0][0] if ops[0][1] in 'SH' else 0; trail = ops[-1][0] if len(ops) > 1 and ops[-1][1] in 'SH' else 0
    q, r, intr, gaps = lead, pos, [], []
    for n, op in ops:
        if op in 'M=X': q += n; r += n
        elif op == 'I':
            if n >= 10: gaps.append((q, q + n))
            q += n
        elif op == 'D':
            if n >= 10: gaps.append((q, q))
            r += n
        elif op == 'N': intr.append(q); r += n
    L = q + trail; qs, qe = lead, q
    if rev: qs, qe = L - qe, L - qs; intr = [L - x for x in intr]; gaps = [(L - b, L - a) for a, b in gaps]
    return r, qs, qe, intr, gaps

def runs_through(qs, qe, intr, gaps, j):
    return qs <= j - 10 and qe >= j + 10 and not any(abs(x - j) <= 10 for x in intr) and not any(a <= j + 10 and b >= j - 10 for a, b in gaps)

def _contig_records(job):
    """One contig of the BAM -> a file of records: read, secondary, chrom, strand, start, end, qs, qe, ms, introns, gaps."""
    bam, contig, path = job; ms_re = re.compile(r'\tms:i:(-?\d+)')
    p = subprocess.Popen(['samtools', 'view', '-F', '0x804', bam, contig], stdout=subprocess.PIPE, text=True)
    with open(path, 'w') as w:
        for line in p.stdout:
            f = line.split('\t', 11); fl = int(f[1]); rev = bool(fl & 16); m = ms_re.search(f[11]) if len(f) > 11 else None
            re_, qs, qe, intr, gaps = read_record(int(f[3]) - 1, f[5], rev)
            w.write(f"{f[0]}\t{1 if fl & 256 else 0}\t{f[2]}\t{'-' if rev else '+'}\t{int(f[3]) - 1}\t{re_}\t{qs}\t{qe}\t{m.group(1) if m else 0}\t"
                    f"{','.join(map(str, intr)) or '.'}\t{','.join(f'{x}:{y}' for x, y in gaps) or '.'}\n")
    if p.wait() != 0: raise RuntimeError(f"samtools view failed on {contig}")
    return path

def retro_evidence(recs, locus_at):
    """The records of one read -> evidence (chrom, start, end, source locus, ratio) for each secondary of retrocopy shape."""
    prim = [r for r in recs if r[1] == '0']
    if len(prim) != 1 or len(recs) < 2: return []
    p = prim[0]; pint = [int(x) for x in p[9].split(',')] if p[9] != '.' else []
    if len(pint) < 2: return []
    c, s, e = p[2], int(p[4]), int(p[5]); pm = max(1, int(p[8])); src = None; out = []
    for r in recs:
        if r[1] == '0' or (r[2] == c and int(r[4]) < e and int(r[5]) > s): continue
        qs, qe = int(r[6]), int(r[7]); intr = [int(x) for x in r[9].split(',')] if r[9] != '.' else []
        gaps = [tuple(map(int, x.split(':'))) for x in r[10].split(',')] if r[10] != '.' else []
        if sum(1 for j in pint if runs_through(qs, qe, intr, gaps, j)) >= 2:
            if src is None: src = locus_at(c, p[3], s, e)
            out.append((r[2], int(r[4]), int(r[5]), src, int(r[8]) / pm))
    return out

def _bucket_evidence(job):
    path, gtf, outp = job
    _, L = run_gtf(gtf); LS = loci_by_strand(gtf)
    def locus_at(c, sd, s, e):
        best = (0, '.')
        for x, y, g in LS.get((c, sd), ()):
            if x < e and y > s: best = max(best, (min(e, y) - max(s, x), g))
        return best[1]
    p = subprocess.Popen(f"sort -k1,1 -S 1G '{path}'", shell=True, stdout=subprocess.PIPE, text=True, env=dict(os.environ, LC_ALL='C'))
    with open(outp, 'w') as w:
        cur, recs = None, []
        def flush():
            for c, s, e, src, ratio in retro_evidence(recs, locus_at): w.write(f"{c}\t{s}\t{e}\t{src}\t{recs[0][0]}\t{ratio:.4f}\n")
        for line in p.stdout:
            f = line.rstrip('\n').split('\t')
            if f[0] != cur:
                if recs: flush()
                cur, recs = f[0], []
            recs.append(f)
        if recs: flush()
    if p.wait() != 0: raise RuntimeError(f"sort failed on {path}")
    return outp

def loci_by_strand(gtf):
    """(chrom, strand) -> [(start, end, locus)] from transcript lines; a short list per strand, read by _bucket_evidence."""
    d = collections.defaultdict(dict)
    for line in open(gtf):
        f = line.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); k = d[f[0], f[6]]
            s, e = k.get(g, (1 << 60, 0)); k[g] = (min(s, int(f[3]) - 1), max(e, int(f[4])))
    out = {}
    for key, v in d.items():
        out[key] = IntervalList(sorted((s, e, g) for g, (s, e) in v.items()))
    return out

class IntervalList(list):
    """Sorted (start, end, payload); iteration yields only intervals that can overlap the last queried window."""
    def __init__(self, v):
        super().__init__(v); self.st = [x[0] for x in v]; self.mx = max((x[1] - x[0] for x in v), default=0)
    def hits(self, s, e):
        i = bisect.bisect_left(self.st, s - self.mx)
        while i < len(self) and self[i][0] < e:
            if self[i][1] > s: yield self[i]
            i += 1

def read_places(gtf, bam, out, threads, min_reads=10, max_ratio=0.7):
    """The --bam pass -> [(chrom, start, end, parent_locus, reads, records, max_ratio)] of the places kept."""
    import shutil, multiprocessing, hashlib
    d = out + '.reads.d'; shutil.rmtree(d, ignore_errors=True); os.makedirs(d + '/c'); os.makedirs(d + '/b'); os.makedirs(d + '/e')
    contigs = [l.split('\t')[0] for l in subprocess.run(['samtools', 'idxstats', bam], check=True, capture_output=True, text=True).stdout.splitlines() if l.split('\t')[2] != '0']
    with multiprocessing.Pool(threads) as pool:
        files = pool.map(_contig_records, [(bam, c, f"{d}/c/{k}") for k, c in enumerate(contigs)], chunksize=1)
    NB = 64; bw = [open(f"{d}/b/{k}", 'w') for k in range(NB)]
    for fp in files:   # every record of a read in one bucket
        with open(fp) as fh:
            for line in fh: bw[int(hashlib.md5(line[:line.index('\t')].encode()).hexdigest()[:8], 16) % NB].write(line)
        os.remove(fp)
    for w in bw: w.close()
    with multiprocessing.Pool(threads) as pool:
        ev = pool.map(_bucket_evidence, [(f"{d}/b/{k}", gtf, f"{d}/e/{k}") for k in range(NB)], chunksize=1)
    subprocess.run(f"cat {' '.join(ev)} | sort -t $'\\t' -k1,1 -k2,2n -S 4G -T '{d}' > '{d}/all.tsv'", shell=True, check=True, executable='/bin/bash', env=dict(os.environ, LC_ALL='C'))
    kept = []; cur = None
    def done(k):
        if k and len(k[3]) >= min_reads and k[5] < max_ratio: kept.append((k[0], k[1], k[2], k[4].most_common(1)[0][0], len(k[3]), sum(k[4].values()), k[5]))
    with open(f"{d}/all.tsv") as fh:
        for line in fh:
            c, s, e, src, read, ratio = line.rstrip('\n').split('\t'); s, e = int(s), int(e)
            if cur and cur[0] == c and s < cur[2]: cur[2] = max(cur[2], e)
            else: done(cur); cur = [c, s, e, set(), collections.Counter(), 0.0]
            cur[3].add(read); cur[4][src] += 1; cur[5] = max(cur[5], float(ratio))
    done(cur)
    shutil.rmtree(d)
    return kept

def selftest():
    assert read_record(100, '5S50=1000N45=', False) == (1195, 5, 100, [55], [])
    assert read_record(100, '5S50=1000N45=', True)[1:] == (0, 95, [45], [])
    rec = lambda name, sec, c, s, e, qs, qe, ms, intr, gaps='.': [name, sec, c, '+', str(s), str(e), str(qs), str(qe), str(ms), intr, gaps]
    prim = rec('r', '0', 'c', 1000, 9000, 0, 300, 290, '100,200'); at = lambda *x: 'SRC'
    assert retro_evidence([prim, rec('r', '1', 'd', 50, 350, 0, 300, 100, '.')], at) == [('d', 50, 350, 'SRC', 100 / 290)]
    assert retro_evidence([prim, rec('r', '1', 'd', 50, 350, 0, 300, 100, '.', '95:110')], at) == []          # a gap over a junction
    assert retro_evidence([prim, rec('r', '1', 'c', 2000, 2300, 0, 300, 100, '.')], at) == []                 # inside the primary's span
    assert retro_evidence([rec('r', '0', 'c', 1000, 9000, 0, 300, 290, '100'), rec('r', '1', 'd', 50, 350, 0, 300, 100, '.')], at) == []
    il = IntervalList([(10, 20, 'a'), (30, 90, 'b')]); assert [x[2] for x in il.hits(15, 31)] == ['a', 'b']
    assert clean_junctions(0, 300, '+', '300=', [100, 200])[:2] == (2, 1.0)
    assert clean_junctions(0, 300, '+', '100=5000D200=', [100, 200])[0] == 1   # an intron at the first junction
    assert clean_junctions(0, 300, '+', '95=20I185=', [100, 200])[0] == 1      # insertion over the junction
    assert clean_junctions(0, 300, '-', '95=5000D205=', [100, 205])[0] == 1    # reverse strand: the deletion sits at query 205
    assert clean_junctions(0, 205, '+', '205=', [100, 200])[0] == 1            # second junction not 10 bases inside
    k = clusters([('c', 0, 10, '+', 'A', 'a', 2, 0.9, 5), ('c', 5, 30, '-', 'B', 'b', 3, 0.95, 20), ('c', 30, 40, '+', 'A', 'a', 2, 0.9, 9)])
    assert [(x[1], x[2], x[3][4], sorted(x[4])) for x in k] == [(0, 30, 'B', ['A', 'B']), (30, 40, 'A', ['A'])]
    print('selftest ok')

def main():
    if '--selftest' in sys.argv: return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gtf'); ap.add_argument('fasta'); ap.add_argument('out'); ap.add_argument('--threads', type=int, default=8); ap.add_argument('--top', type=int, default=5); ap.add_argument('--bam')
    a = ap.parse_args()
    # row 2551: the whole run in Rust (`annot_utils pseudogene-places`, src/pseudogene_places.rs, same products) unless RUSTLE_PSEUDOGENE_PLACES_PYTHON=1
    import shutil
    exe = None if os.environ.get('RUSTLE_PSEUDOGENE_PLACES_PYTHON') == '1' else os.environ.get('RUSTLE_ANNOT_UTILS_BIN') or shutil.which('annot_utils')
    if exe:
        sys.stdout.flush()
        if subprocess.run([exe, 'pseudogene-places', a.gtf, a.fasta, a.out, '--threads', str(a.threads), '--top', str(a.top)] + (['--bam', a.bam] if a.bam else [])).returncode == 0: return
        print('pseudogene_places: annot_utils pseudogene-places failed; the script runs', file=sys.stderr)
    import pysam
    T, L = run_gtf(a.gtf); fa = pysam.FastaFile(a.fasta); by = collections.defaultdict(list); out = a.out + '.pseudogene_places'
    for t, (g, c, sd, r, ex) in T.items():
        ex.sort()
        if len(ex) > 1: by[g].append((-r, t))
    paf = out + '.paf.gz'
    if not os.path.exists(paf) or os.path.getmtime(paf) < os.path.getmtime(a.gtf):
        q = f"{out}.q.fa.tmp.{os.getpid()}"
        with open(q, 'w') as w:
            for g, ts in by.items():
                for _, t in sorted(ts)[:a.top]:
                    ex = T[t][4]; j, js = 0, []
                    for s, e in ex[:-1]: j += e - s; js.append(str(j))
                    w.write(f">{t}|{','.join(js)}\n{''.join(fa.fetch(T[t][1], s, e) for s, e in ex).upper()}\n")
        tmp = f"{paf}.tmp.{os.getpid()}"
        try: subprocess.run(f"set -o pipefail; minimap2 -x asm20 -c --eqx -N 500 -p 0.2 -I 100G -t {a.threads} '{a.fasta}' '{q}' 2> '{out}.minimap2.log' | gzip -1 > '{tmp}'", shell=True, check=True, executable='/bin/bash')
        finally: os.remove(q)
        os.replace(tmp, paf)
    places = []
    with gzip.open(paf, 'rt') as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t'); cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
            if cg is None: continue
            t, js = f[0].split('|'); ok, ident, m = clean_junctions(int(f[2]), int(f[3]), f[4], cg, list(map(int, js.split(','))))
            if ok >= 2 and ident >= 0.80:
                sd = T[t][2] if f[4] == '+' else {'+': '-', '-': '+'}.get(T[t][2], '.')   # the query is in genome orientation
                places.append((f[5], int(f[7]), int(f[8]), sd, T[t][0], t, ok, ident, m))
    loci = collections.defaultdict(list)
    for g, (c, s, e) in L.items(): loci[c].append((s, e, g))
    st = {}; mx = {}
    for c, v in loci.items(): v.sort(); st[c] = [x[0] for x in v]; mx[c] = max(x[1] - x[0] for x in v)
    n = collections.Counter(); layer = []
    with open(out + '.tsv.tmp', 'w') as w, open(out + '.gtf.tmp', 'w') as gw:
        w.write("chrom\tstart\tend\tstrand\tparent_locus\tparent_transcript\tjunctions\tidentity\tmatched_bases\tstatus\tloci_here\tall_parent_loci\n")
        for c, s, e, best, src in clusters(places):
            here = []; i = bisect.bisect_left(st.get(c, []), s - mx.get(c, 0))
            while c in loci and i < len(loci[c]) and loci[c][i][0] < e:
                if loci[c][i][1] > s: here.append(loci[c][i][2])
                i += 1
            status = 'expressed' if here else 'silent'; n[status] += 1; layer.append((c, s, e))
            w.write(f"{c}\t{s}\t{e}\t{best[3]}\t{best[4]}\t{best[5]}\t{best[6]}\t{best[7]:.4f}\t{best[8]}\t{status}\t{','.join(here) or '.'}\t{','.join(sorted(src))}\n")
            if status == 'silent':
                at = (f'gene_id "PP_{c}_{s}"; transcript_id "PP_{c}_{s}.1"; reads "0"; cov "0.000000"; TPM "0.000000"; expression_status "not_expressed"; '
                      f'evidence "pseudogene_place"; place_kind "unspliced"; source_locus "{best[4]}"; source_transcript "{best[5]}"; source_identity "{best[7]:.4f}"; junctions "{best[6]}";')
                gw.write(f"{c}\trustle_pseudogene_place\ttranscript\t{s + 1}\t{e}\t.\t{best[3]}\t.\t{at}\n{c}\trustle_pseudogene_place\texon\t{s + 1}\t{e}\t.\t{best[3]}\t.\t{at} exon_number \"1\";\n")
        if a.bam:
            LI = collections.defaultdict(list)
            for c, s, e in layer: LI[c].append((s, e, 1))
            LI = {c: IntervalList(sorted(v)) for c, v in LI.items()}; nr = collections.Counter()
            with open(out + '.reads.tsv.tmp', 'w') as rw:
                rw.write("chrom\tstart\tend\tparent_locus\treads\trecords\tmax_score_ratio\tstatus\tin_layer\n")
                for c, s, e, src, nreads, nrec, mr in read_places(a.gtf, a.bam, out, a.threads):
                    here = []; i = bisect.bisect_left(st.get(c, []), s - mx.get(c, 0))
                    while c in loci and i < len(loci[c]) and loci[c][i][0] < e:
                        if loci[c][i][1] > s: here.append(loci[c][i][2])
                        i += 1
                    status = 'expressed' if here else 'silent'; inl = any(True for _ in LI[c].hits(s, e)) if c in LI else False
                    nr[status, inl] += 1
                    rw.write(f"{c}\t{s}\t{e}\t{src}\t{nreads}\t{nrec}\t{mr:.4f}\t{status}\t{'yes' if inl else 'no'}\n")
                    if status == 'silent' and not inl:
                        at = (f'gene_id "PR_{c}_{s}"; transcript_id "PR_{c}_{s}.1"; reads "0"; cov "0.000000"; TPM "0.000000"; expression_status "not_expressed"; '
                              f'evidence "pseudogene_reads"; place_kind "unspliced"; source_locus "{src}"; secondary_reads "{nreads}"; max_score_ratio "{mr:.4f}";')
                        gw.write(f"{c}\trustle_pseudogene_reads\ttranscript\t{s + 1}\t{e}\t.\t.\t.\t{at}\n{c}\trustle_pseudogene_reads\texon\t{s + 1}\t{e}\t.\t.\t.\t{at} exon_number \"1\";\n")
            os.replace(out + '.reads.tsv.tmp', out + '.reads.tsv')
            print(f"pseudogene_places: read places {sum(nr.values())}, of them not in the transcript layer {nr['expressed', False] + nr['silent', False]} ({nr['silent', False]} silent, added to the GTF) -> {out}.reads.tsv")
    os.replace(out + '.tsv.tmp', out + '.tsv'); os.replace(out + '.gtf.tmp', out + '.gtf')
    print(f"pseudogene_places: {len(places)} places in {sum(n.values())} clusters ({n['expressed']} expressed, {n['silent']} silent) -> {out}.tsv, {out}.gtf")

if __name__ == '__main__': main()
