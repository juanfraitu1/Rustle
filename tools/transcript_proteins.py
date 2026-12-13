#!/usr/bin/env python3
"""transcript_proteins.py — RNA to protein continuity: every assembled transcript of a multi-copy family gets its
coding region as CDS lines under its own transcript_id, its protein under the same id, and a column saying where the
reading frame came from. A post-step on the output GTF; never part of the default pipeline; families are read, never
changed. An open frame is NOT a coding / pseudogene label (row 2120).

    transcript_proteins.py --gtf ASSEMBLY.gtf --clusters PREFIX.fam.clusters.tsv --genome GENOME.fa \\
                           --annotation ANNOTATION.gff3[.gz] --out OUT [--threads N]
    transcript_proteins.py --gtf ASSEMBLY.gtf --clusters PREFIX.fam.clusters.tsv --genome GENOME.fa --out OUT --open-all
                           (row 2195, opt-in: no annotation, and EVERY transcript gets its open frame, not only the
                           family transcripts; the protein tier then needs no input annotation)
    transcript_proteins.py --selftest
    (orfanage, miniprot, gffread on PATH; python with pysam)

frame_source of a transcript, first that applies:
  annotated    ORFanage carries the CDS of an overlapping annotated gene onto the transcript (all transcripts);
  sibling      family transcripts left without one: the proteins of the family's `annotated` transcripts are aligned
               to the transcript (miniprot, no splicing); the best hit on the transcript's strand picks the frame, the
               coding region is the first ATG to the stop of the stop-to-stop window that holds most of the hit;
  open_frame   else the longest ATG-to-stop frame of the transcript, at least MIN_AA amino acids;
  none         no such frame.
A transcript is in a family when it overlaps a locus of the clusters table by half of the shorter of the two.
Writes OUT.gtf (the assembly + CDS lines, `frame_source` on the transcript lines), OUT.faa (gffread -y, same ids),
OUT.tsv (transcript, family, locus, frame_source, template, protein length, template protein length, complete).
shortcut: the sibling frame is one frame from the hit's window; a frameshifted copy gets the part up to its first stop.
shortcut: a sibling or open frame needs an ATG; a transcript cut at its 5' end gets a shorter protein or none."""
import sys, os, re, gzip, argparse, collections, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gtf_ptc

MIN_AA = int(os.environ.get('RUSTLE_PROTEINS_MIN_AA', '100'))   # row 2232: shortest open frame taken
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
STOPS = {'TAA', 'TAG', 'TGA'}
AAS = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def translate(s): return ''.join(AAS.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))

def windows(s):                                                 # stop-to-stop windows of the three frames: (start, end, has stop)
    for f in range(3):
        a = f
        for i in range(f, len(s) - 2, 3):
            if s[i:i + 3] in STOPS: yield a, i + 3, True; a = i + 3
        if a < len(s) - 2: yield a, a + (len(s) - a) // 3 * 3, False

def atg(s, a, b):                                               # first ATG of a window -> start or None
    return next((i for i in range(a, b - 2, 3) if s[i:i + 3] == 'ATG'), None)

def sibling_orf(s, hs, he):                                     # hit interval on the transcript -> (start, end, complete) or None
    ov, a, b, stop = max(((min(he, b) - max(hs, a)) if (a - hs) % 3 == 0 else 0, a, b, st) for a, b, st in windows(s))
    i = atg(s, a, b) if ov > 0 else None
    return (i, b, stop) if i is not None and i < he else None

def open_orf(s):                                                # longest complete ATG-to-stop frame
    # gtf_ptc.orf visits only start and stop codons (speed audit 2026-12-07, about 5 x here); same frame on ties
    # (lowest frame, then first), held to the codon walk below in the self-test
    n, e = gtf_ptc.orf(s)
    return (e - n, e, True) if n and n // 3 - 1 >= MIN_AA else None

def _open_orf_plain(s):
    best = None
    for a, b, stop in windows(s):
        i = atg(s, a, b) if stop else None
        if i is not None and (b - i) // 3 - 1 >= MIN_AA and (best is None or b - i > best[1] - best[0]): best = (i, b, True)
    return best

def to_genome(exons, strand, a, b):                             # transcript interval -> genomic (start0, end) pieces
    if strand == '-': L = sum(e - s for s, e in exons); a, b = L - b, L - a
    out, k = [], 0
    for s, e in sorted(exons):
        lo, hi = max(a, k), min(b, k + e - s)
        if lo < hi: out.append((s + lo - k, s + hi - k))
        k += e - s
    return out

def selftest():
    s = 'CC' + 'ATGGCTGAAAAGTAA' + 'G'                          # frame 2: M A E K *
    assert translate('ATGGCTGAAAAGTAA') == 'MAEK*'
    assert sibling_orf(s, 5, 14) == (2, 17, True), sibling_orf(s, 5, 14)
    assert sibling_orf(s, 6, 15) is None                        # a hit in another frame finds no ATG before its end
    assert to_genome([(100, 110), (200, 208)], '+', 2, 17) == [(102, 110), (200, 207)]
    assert to_genome([(100, 110), (200, 208)], '-', 1, 16) == [(102, 110), (200, 207)]
    global MIN_AA; MIN_AA = 3
    assert open_orf(s) == (2, 17, True) and open_orf('CCATGGCTGAAAAG') is None
    import random; rnd = random.Random(7)
    for _ in range(3000):
        q = ''.join(rnd.choice('ACGT') for _ in range(rnd.randrange(0, 90))); assert open_orf(q) == _open_orf_plain(q), q
    print('selftest ok')

def tid(a): return re.search(r'transcript_id "([^"]+)"', a).group(1)

def main():
    ap = argparse.ArgumentParser()
    for x in ('gtf', 'clusters', 'genome', 'annotation', 'out'): ap.add_argument('--' + x)
    ap.add_argument('--threads', type=int, default=4); ap.add_argument('--selftest', action='store_true'); ap.add_argument('--open-all', action='store_true'); a = ap.parse_args()
    if a.selftest: return selftest()
    import pysam
    run = lambda c, **k: subprocess.run(c, check=True, **k)
    ann = a.annotation
    src = a.out + '.orfanage.gtf' if ann else a.gtf              # row 2173: no annotation, every frame is an open frame (the assembly is read as it is)
    if ann and ann.endswith('.gz'):                                     # ORFanage reads plain text only
        # the plain copy (1-2 GB) goes to the node's $TMPDIR when there is one, else beside the output (speed audit 2026-12-07)
        ann = os.path.join(os.environ['TMPDIR'], f'{os.path.basename(a.out)}.{os.getpid()}.annotation.gff3') if os.path.isdir(os.environ.get('TMPDIR', '')) else a.out + '.annotation.gff3'
        with gzip.open(a.annotation, 'rb') as i, open(ann, 'wb') as o:
            for chunk in iter(lambda: i.read(1 << 24), b''): o.write(chunk)
    try:
        if ann: run(['orfanage', '--reference', a.genome, '--query', a.gtf, '--output', a.out + '.orfanage.gtf', '--cleanq', '--threads', str(a.threads), ann])
    finally:
        if ann and ann != a.annotation: os.remove(ann)

    loci = collections.defaultdict(list)
    for l in open(a.clusters):
        x = l.rstrip('\n').split('\t')
        if x[0] != 'cluster_id': loci[x[5]].append((int(x[6]), int(x[7]), x[0]))
    def family(c, s, e):
        for lo, hi, k in loci.get(c, ()):
            if lo < e and s < hi and min(e, hi) - max(s, lo) >= 0.5 * min(e - s, hi - lo): return k, f'{c}:{lo}-{hi}'
        return None
    T, lines = {}, []                                           # transcript -> record; the ORFanage GTF as read
    for l in open(src):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        lines.append(f); t = tid(f[8])
        r = T.setdefault(t, {'c': f[0], 'strand': f[6], 'ex': [], 'cds': [], 'tpl': '-', 'src': 'none', 'fam': None, 'complete': ''})
        if f[2] == 'transcript':
            r['fam'] = family(f[0], int(f[3]) - 1, int(f[4])); m = re.search(r'orfanage_template "([^"]+)"', f[8]); r['tpl'] = m.group(1) if m else '-'
        elif f[2] == 'exon': r['ex'].append((int(f[3]) - 1, int(f[4])))
        elif f[2] == 'CDS': r['cds'].append((int(f[3]) - 1, int(f[4]))); r['src'] = 'annotated'
    G = pysam.FastaFile(a.genome)
    def rna(r, iv=None):
        s = ''.join(G.fetch(r['c'], x, y) for x, y in sorted(iv or r['ex'])).upper()
        return s.translate(COMP)[::-1] if r['strand'] == '-' else s
    prot = {t: translate(rna(r, r['cds'])).rstrip('*') for t, r in T.items() if r['fam'] and r['src'] == 'annotated'}
    gap = {t: rna(r) for t, r in T.items() if (r['fam'] or a.open_all) and r['src'] == 'none' and r['strand'] in '+-'}
    fams = {T[t]['fam'][0] for t in prot}; seqs = collections.defaultdict(list)
    for t, p in prot.items(): seqs[p].append(t)                 # identical proteins are aligned once
    with open(a.out + '.sib.faa', 'w') as o:
        for i, p in enumerate(seqs): o.write(f'>p{i}\n{p}\n')
    with open(a.out + '.gap.fa', 'w') as o:
        for t, s in gap.items():
            if T[t]['fam'] and T[t]['fam'][0] in fams: o.write(f'>{t}\n{s}\n')
    names = list(seqs.values()); hit = {}                       # transcript -> (score, sibling, start, end)
    if seqs and os.path.getsize(a.out + '.gap.fa'):
        r = run(['miniprot', '-S', '-t', str(a.threads), '--outs=0.5', '--outn=1000', '-N', '1000', a.out + '.gap.fa', a.out + '.sib.faa'], capture_output=True, text=True)
        for l in r.stdout.splitlines():
            f = l.split('\t')
            if f[4] != '+': continue
            t = f[5]; sc = int(next(x[5:] for x in f[12:] if x.startswith('ms:i:')))
            sib = next((s for s in names[int(f[0][1:])] if T[s]['fam'][0] == T[t]['fam'][0]), None)
            if sib and (t not in hit or sc > hit[t][0]): hit[t] = (sc, sib, int(f[7]), int(f[8]))
    for n in ('.sib.faa', '.gap.fa'): os.remove(a.out + n)
    new = []
    for t, s in gap.items():
        r = T[t]; o = sibling_orf(s, *hit[t][2:]) if t in hit else None
        if o: r['src'], r['tpl'] = 'sibling', hit[t][1]
        else:
            o = open_orf(s)
            if o: r['src'] = 'open_frame'
        if o:
            r['complete'] = str(o[2]).lower(); r['cds'] = to_genome(r['ex'], r['strand'], o[0], o[1] - (3 if o[2] else 0))   # CDS lines without the stop, as ORFanage
            new += [[r['c'], 'rustle', 'CDS', str(x + 1), str(y), '.', r['strand'], '.', f'transcript_id "{t}";'] for x, y in r['cds']]
    with open(a.out + '.gtf.tmp', 'w') as o:
        for f in lines + new:
            if f[2] == 'transcript': f[8] = f[8].rstrip() + f' frame_source "{T[tid(f[8])]["src"]}";'
            o.write('\t'.join(f) + '\n')
    os.replace(a.out + '.gtf.tmp', a.out + '.gtf')
    if ann: os.remove(src)
    run(['gffread', a.out + '.gtf', '-g', a.genome, '-y', a.out + '.faa'])
    plen = {}
    for l in open(a.out + '.faa'):
        if l[0] == '>': k = l[1:].split()[0]; plen[k] = 0
        else: plen[k] += len(l.strip().rstrip('.*'))
    c = collections.Counter()
    with open(a.out + '.tsv.tmp', 'w') as o:
        o.write('transcript\tfamily\tlocus\tframe_source\ttemplate\tprotein_aa\ttemplate_aa\tcomplete\n')
        for t, r in T.items():
            if not r['fam']: c['outside a family', r['src']] += 1; continue
            c['in a family', r['src']] += 1
            o.write(f'{t}\t{r["fam"][0]}\t{r["fam"][1]}\t{r["src"]}\t{r["tpl"]}\t{plen.get(t, 0)}\t{plen.get(r["tpl"], "") if r["src"] == "sibling" else ""}\t{r["complete"]}\n')
    os.replace(a.out + '.tsv.tmp', a.out + '.tsv')
    for k, v in sorted(c.items()): print(f'{k[0]:18s} {k[1]:12s} {v}')

if __name__ == '__main__': main()
