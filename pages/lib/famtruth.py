"""CHM13 CAT / Liftoff genes and the gene a transcript belongs to, for the page scripts (the scorers themselves: `rustle pair-score`,
src/annot_utils/pair_score.rs). File: DENOVO_CAT_TSV, the gene table."""
import bisect, collections, os, sys

# IsoCon's nine Y-ampliconic families
YAGS = {"BPY2": r"^BPY2[BC]?$", "CDY": r"^CDY[12][AB]?$", "DAZ": r"^DAZ[1-4]$", "HSFY": r"^HSFY[12]$", "PRY": r"^PRY2?$",
        "RBMY": r"^RBMY1[A-J][0-9]?$", "TSPY": r"^TSPY[0-9]+$", "VCY": r"^VCY(1B)?$", "XKRY": r"^XKRY2?$"}
GENES = {}


def _union(iv):
    """sorted half-open intervals merged where they touch or overlap -> [(s, e)]"""
    m = []
    for s0, e0 in sorted(iv):
        if m and s0 <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e0)
        else:
            m.append([s0, e0])
    return [tuple(x) for x in m]


def load_cat():
    """gene id -> dict(name, biotype, chrom, strand, exons)."""
    if not os.environ.get('DENOVO_CAT_TSV'):
        sys.exit('famtruth: set DENOVO_CAT_TSV')
    for line in open(os.environ['DENOVO_CAT_TSV']):
        f = line.rstrip('\n').split('\t')
        if f[0] != 'gene_id':
            exons = [tuple(map(int, b.split('-'))) for b in f[9].split(',') if b]
            GENES[f[0]] = dict(name=f[1], biotype=f[2], chrom=f[4], strand=f[7], exons=exons)
    return dict(GENES)


def exon_index(genes):
    by = collections.defaultdict(list)
    for g, d in genes.items():
        for s, e in d['exons']:
            by[(d['chrom'], d['strand'])].append((s, e, g))
    out = {}
    for k, v in by.items():
        v.sort()
        out[k] = (v, [x[0] for x in v], max(x[1] - x[0] for x in v))
    return out


def map_copy(idx, chrom, strand, exons):
    """The gene sharing the most exonic bp with the copy on its strand, protein-coding genes first (None if none)."""
    if (chrom, strand) not in idx:
        return None
    v, st, m = idx[(chrom, strand)]
    share = collections.Counter()
    for s, e in exons:
        i = bisect.bisect_left(st, s - m)
        while i < len(v) and v[i][0] < e:
            a, b, g = v[i]
            if b > s:
                share[g] += min(b, e) - max(a, s)
            i += 1
    if not share:
        return None
    pc = [g for g in share if GENES.get(g, {}).get('biotype') == 'protein_coding']
    return max(pc or share, key=lambda g: (share[g], g))
