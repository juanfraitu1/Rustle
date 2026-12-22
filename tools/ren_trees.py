#!/usr/bin/env python3
"""Gene-family trees as in Ren 2026 (pangenome SD genes): build, root, prune, cut into paralog groups, date, compare.

Port of the tree part of the paper's Methods ("Phylogenetic trees construction and paralog grouping", "Duplication time
and ancestor identification") and of its workflow (tree.smk, tree_plot.R). Standard library + numpy; no tree package.
What comes from where:
  copies   Methods: the reference genes of a family searched in every assembly of a panel (minimap2 -x asm20 -c
           --secondary=yes -p 0.3 -N 10000 --eqx -r 500 -K 500M). Kept: hits with identity >= 0.90 over >= 0.90 of the
           gene ("partial gene duplications were removed"), the best gene per place. Their workflow filters with
           rustybam and a script; this is the same rule written directly, whole gene bodies (they use introns).
  build    workflow: mafft --adjustdirection --auto --reorder | trimal -gappyout -keepheader | iqtree2 -m MFP -B 1000
  root     tree_plot.R: outgroup = first species present of MFA SSY PAB PPY GGO PTR PPA; keep human tips, drop the outgroup.
           Bootstrap values move with their branch here (ape's root() leaves them on the node).
  prune    Methods: "tips with abnormally long branch length ... were removed". The paper gives NO cut-off; ours is
           terminal branch > K x the 90th percentile of the human terminal branches (K = 10) and > 15.3 per 10 kbp, printed so it can be checked by eye.
  cut ref  tree_plot.R split_clades: from the MRCA of the reference (CHM13) tips, split while a node is the MRCA of
           two or more reference tips -> one clade per reference gene. This is what their clade tables are.
  cut var  Methods (and Guitart 2024): largest clades whose intra-group variation is <= 1.5 x allelic variation in SDs
           (15.3 SNVs per 10 kbp); bootstrap > 90 and >= 100 members (Guitart: 10) are REPORTED as flags, because the
           paper resolves those cases by hand ("reevaluated and reassigned"). Variation = mean pairwise SNVs per 10 kbp
           in the alignment the tree was built from.
  date     Methods: duplication time = MRCA of the human duplicated loci. The paper names no estimator; this one is a
           strict clock: time = calibration x height(node) / height(split from the outgroup), height = median distance
           to the human tips below (2.5 - 97.5 percentiles given). Needs the unrooted tree with the outgroup in it.
  compare  two trees on their shared tips: Robinson-Foulds distance (unrooted splits), optionally well-supported only.
  clades   two clade tables: pair precision / recall of "same clade" (the measure of register row 2450).
  mono     a clade table against a tree: is each clade one branch of the tree, and how many foreign tips sit inside.
  units    a clade table as reporting units (row 2556): the reference genes of each group (one = single, several =
           paragroup in Ren's sense, none = non-reference), its copies per haplotype of the panel, Ren's copy number
           score (share of haplotypes with exactly one copy) and, with --counts merged_counts.tsv --gtf copies.gtf of a
           Rustle run on the reference, the reads of the loci on its genes.
Tips are matched between files by sample + contig + reciprocal overlap >= 0.5 (coordinates differ between releases).

  ren_trees.py copies  --manifest SAMPLES.tsv --ref REF.fa --regions chr:a-b[,chr:c-d] --out PREFIX
  ren_trees.py build   --fasta F.fa --out PREFIX [--threads N]
  ren_trees.py root    TREE [--keep-outgroup] > rooted.nwk
  ren_trees.py prune   TREE [--k 10] > pruned.nwk
  ren_trees.py cut     TREE --mode ref|var [--msa trimmed.fa] [--snv 15.3 --times 1.5 --min-n 100] > clades.tsv
  ren_trees.py date    TREE --calib MFA=25 [--clades clades.tsv]
  ren_trees.py compare A.nwk B.nwk [--min-support 90]
  ren_trees.py clades  OURS.tsv THEIRS.tsv
  ren_trees.py mono    TREE CLADES.tsv
  ren_trees.py units   CLADES.tsv --genes GENES.bed [--counts C.tsv --gtf G.gtf] [--matrix M.tsv]
Not handled: quoted Newick labels. Register row 2554.
"""
import argparse, collections, itertools, os, re, shutil, subprocess, sys

def _np():
    import numpy as np          # lazy: tree building / RF compare stay stdlib-only (tools/graph_tree.py)
    return np

OUTGROUPS = ["MFA", "SSY", "PAB", "PPY", "GGO", "PTR", "PPA"]      # tree_plot.R, most distant first
HUMAN = re.compile(r"^(NA|HG|GRCh38|CHM13)")                       # tree_plot.R
ALLELIC = 15.3e-4                                                  # Methods: 15.3 SNVs per 10 kbp in SDs
TIP = re.compile(r"^(.+?_h\d)_(.+?)_(\d+)-(\d+)(?=_|$)")


class Node:
    __slots__ = ("ch", "up", "name", "len", "sup", "tip")

    def __init__(self, up=None):
        self.ch, self.up, self.name, self.len, self.sup, self.tip = [], up, "", None, None, False


def parse(text):
    root = cur = Node()
    for t in re.findall(r"[(),]|[^(),]+", text.strip().rstrip(";")):
        if t == "(":
            cur.ch.append(Node(cur)); cur = cur.ch[-1]
        elif t == ",":
            cur.up.ch.append(Node(cur.up)); cur = cur.up.ch[-1]
        elif t == ")":
            cur = cur.up
        else:
            name, _, ln = t.strip().partition(":")
            cur.len = float(ln) if ln else None
            if cur.ch:
                m = re.match(r"[\d.]+", name)
                cur.sup = float(m.group()) if m else None
            else:
                cur.name = name
    for n in postorder(root):
        n.tip = not n.ch
    return root


def postorder(root):
    out, stack = [], [root]
    while stack:
        n = stack.pop(); out.append(n); stack.extend(n.ch)
    return out[::-1]


def write(root):
    s = {}
    for n in postorder(root):
        body = n.name if n.tip else "(" + ",".join(s.pop(c) for c in n.ch) + ")" + ("" if n.sup is None else f"{n.sup:g}")
        s[n] = body + ("" if n.len is None or n is root else f":{n.len:.10g}")
    return s[root] + ";"


def tips(n):
    return [x for x in postorder(n) if x.tip]


def tidy(root):
    """drop emptied inner nodes, merge nodes left with one child"""
    for n in postorder(root):
        if n.tip or n is root:
            continue
        if not n.ch:
            n.up.ch.remove(n)
        elif len(n.ch) == 1:
            c = n.ch[0]
            c.len = (c.len or 0) + (n.len or 0)
            c.sup = n.sup if c.sup is None and not c.tip else c.sup
            c.up = n.up; n.up.ch[n.up.ch.index(n)] = c
    while not root.tip and len(root.ch) == 1:
        root = root.ch[0]; root.up = root.len = root.sup = None
    return root


def drop(root, gone):
    for t in tips(root):
        if gone(t.name):
            t.up.ch.remove(t)
    return tidy(root)


def reroot(x):
    """new root = the node the tip x hangs on; length and support stay with their branch"""
    path, n = [], x.up
    while n is not None:
        path.append(n); n = n.up
    edge = [(n.len, n.sup) for n in path]
    for a, b in zip(path, path[1:]):
        b.ch.remove(a); a.ch.append(b)
    for i in range(len(path) - 1, 0, -1):
        path[i].up = path[i - 1]; path[i].len, path[i].sup = edge[i - 1]
    path[0].up = path[0].len = path[0].sup = None
    return tidy(path[0])


def species(name):
    return name.split("_")[0]


def outgroup_tip(root):
    ts = tips(root)
    for sp in OUTGROUPS:
        for t in ts:
            if sp in t.name and not HUMAN.match(t.name):
                return t
    sys.exit("no outgroup tip (looked for " + " ".join(OUTGROUPS) + ")")


def root_tree(root, keep_outgroup=False):
    og = outgroup_tip(root).name
    root = drop(root, lambda nm: not HUMAN.match(nm) and nm != og)
    root = reroot(next(t for t in tips(root) if t.name == og))
    return root if keep_outgroup else drop(root, lambda nm: nm == og)


def long_tips(root, k):
    np = _np()
    hum = [t for t in tips(root) if HUMAN.match(t.name) and t.len is not None]
    cut = max(k * np.percentile([t.len for t in hum], 90), ALLELIC)      # never a tip within allelic variation
    return cut, [t for t in hum if t.len > cut]


def masks(root):
    """node -> bit set of the tips below it, and the tip order"""
    order = {t.name: i for i, t in enumerate(tips(root))}
    m = {}
    for n in postorder(root):
        m[n] = 1 << order[n.name] if n.tip else sum(m[c] for c in n.ch)
    return m, order


def cut_ref(root, is_ref):
    """tree_plot.R split_clades, as written: a tip hanging directly on a split node gets no clade"""
    nref = {}
    for n in postorder(root):
        nref[n] = int(is_ref(n.name)) if n.tip else sum(nref[c] for c in n.ch)
    top = root
    while True:
        nxt = [c for c in top.ch if nref[c] == nref[root]]
        if not nxt or top.tip:
            break
        top = nxt[0]
    out, stack = [], [top]
    while stack:
        n = stack.pop()
        if n.tip or nref[n] <= 1 or any(nref[c] == nref[n] for c in n.ch):
            out.append(n)
        else:
            stack.extend(c for c in reversed(n.ch) if not c.tip)
    return out


def read_msa(path):
    np = _np()
    seqs, name = {}, None
    for ln in open(path):
        if ln.startswith(">"):
            name = ln[1:].split()[0].replace(":", "_"); seqs[name] = []
        else:
            seqs[name].append(ln.strip().upper())
    code = np.full(256, 4, np.uint8)
    code[[ord(c) for c in "ACGT"]] = range(4)
    return {k: code[np.frombuffer("".join(v).encode(), np.uint8)] for k, v in seqs.items()}


def variation(rows):
    np = _np()
    """mean pairwise SNVs per 10 kbp over the columns where both sequences have a base"""
    sub = np.stack(rows)
    cnt = np.stack([(sub == b).sum(0) for b in range(4)]).astype(np.int64)
    n = cnt.sum(0)
    comp = (n * (n - 1) // 2).sum()
    return float(((n * n - (cnt * cnt).sum(0)) // 2).sum() / comp * 1e4) if comp else 0.0


def key(name):
    m = TIP.match(name)
    return m.group(0) if m else name


def cut_var(root, msa, thr):
    out, stack = [], [root]
    while stack:
        n = stack.pop()
        v = 0.0 if n.tip else variation([msa[key(t.name)] for t in tips(n)])
        if v <= thr:
            out.append((n, v))
        else:
            stack.extend(reversed(n.ch))
    return out


def coords(name):
    """tip name -> (sample, contig, start, end) or None"""
    m = TIP.match(name)
    if not m:
        return None
    c = m.group(2)
    if "_" in c and not c.startswith(("NC_", "NW_", "NT_")):
        c = c.rsplit("_", 1)[1]
    return m.group(1), c, int(m.group(3)), int(m.group(4))


def match(a, b):
    """names of a -> names of b: same name, else same sample + contig with reciprocal overlap >= 0.5, one to one"""
    b = list(b)
    kb = {key(x): x for x in b}
    pairs = {x: kb[key(x)] for x in a if key(x) in kb}
    by = collections.defaultdict(list)
    for y in set(b) - set(pairs.values()):
        if coords(y):
            by[coords(y)[:2]].append(y)
    cand = []
    for x in a:
        cx = coords(x)
        if x in pairs or not cx:
            continue
        for y in by.get(cx[:2], []):
            cy = coords(y)
            ov = min(cx[3], cy[3]) - max(cx[2], cy[2])
            if ov > 0 and ov >= 0.5 * (cx[3] - cx[2]) and ov >= 0.5 * (cy[3] - cy[2]):
                cand.append((ov, x, y))
    used = set()
    for ov, x, y in sorted(cand, reverse=True):
        if x not in pairs and y not in used:
            pairs[x] = y; used.add(y)
    return pairs


def compare(a, b, min_support=None):
    pairs = match([t.name for t in tips(a)], [t.name for t in tips(b)])
    back = {v: k for k, v in pairs.items()}
    a = drop(a, lambda nm: nm not in pairs)
    b = drop(b, lambda nm: nm not in back)
    for t in tips(b):
        t.name = back[t.name]
    order = {t.name: i for i, t in enumerate(tips(a))}

    def sp(root):
        below, out = {}, set()
        full = (1 << len(order)) - 1
        for n in postorder(root):
            below[n] = 1 << order[n.name] if n.tip else sum(below[c] for c in n.ch)
            if n.tip or n is root or (min_support is not None and n.sup is not None and n.sup < min_support):
                continue
            s = below[n] if below[n] & 1 else full ^ below[n]
            if 1 < bin(s).count("1") < len(order) - 1:
                out.add(s)
        return out
    sa, sb = sp(a), sp(b)
    return len(pairs), len(sa), len(sb), len(sa & sb)


def read_clades(path):
    """clade table: clade <tab> tip ... -> {tip: clade}"""
    out = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if len(f) >= 2 and not ln.startswith("#"):
            out[f[1]] = f[0]
    return out


def clade_pairs(ours, theirs):
    m = match(list(ours), list(theirs))
    tp = fp = fn = 0
    for x, y in itertools.combinations(sorted(m), 2):
        po, pt = ours[x] == ours[y], theirs[m[x]] == theirs[m[y]]
        tp += po and pt; fp += po and not pt; fn += pt and not po
    return len(m), tp, fp, fn


def mono(root, clades):
    m, order = masks(root)
    pairs = match(list(clades), list(order))
    want = collections.defaultdict(int)
    for tip, cl in clades.items():
        if tip in pairs:
            want[cl] |= 1 << order[pairs[tip]]
    rows = []
    for cl, w in sorted(want.items()):
        best = min((v for v in m.values() if v & w == w), key=lambda v: bin(v).count("1"))
        rows.append((cl, bin(w).count("1"), bin(best ^ w).count("1")))
    return rows


def read_bed(path):
    """BED chrom start end name -> [(chrom, start, end, name)]"""
    out = []
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if len(f) >= 4 and f[1].isdigit():
            out.append((f[0], int(f[1]), int(f[2]), f[3]))
    return out


def gtf_loci(path):
    """Rustle GTF -> {gene_id: (chrom, start, end)}"""
    span = {}
    for ln in open(path):
        f = ln.split("\t")
        if len(f) > 8 and f[2] == "transcript":
            g = re.search(r'gene_id "([^"]*)"', f[8]).group(1)
            c, a, b = span.get(g, (f[0], int(f[3]), int(f[4])))
            span[g] = (f[0], min(a, int(f[3])), max(b, int(f[4])))
    return span


def units(clade_rows, genes, ref_prefix="CHM13", counts=None, loci=None):
    """clade_rows [(clade, tip)], genes [(chrom, start, end, name)] ->
    (rows [unit, kind, genes, copies, haplotypes with a copy, panel haplotypes, min, max, mean, share with exactly
    one copy, reads inside the unit, reads of features that span units], {unit: {haplotype: copies}}).
    A gene belongs to the unit whose reference tip covers >= 0.5 of it; a locus to the genes it shares >= 0.5 of the
    shorter of the two with."""
    per, where = collections.defaultdict(collections.Counter), []
    for cl, tip in clade_rows:
        c = coords(tip)
        if not c or not HUMAN.match(tip):
            continue
        per[cl][c[0]] += 1
        if c[0].startswith(ref_prefix):
            where.append((c[1], c[2], c[3], cl))
    panel = sorted({h for cnt in per.values() for h in cnt})
    gene_unit = {}
    for ch, a, b, name in genes:
        best = max(((min(b, e) - max(a, s), cl) for c, s, e, cl in where if c == ch), default=(0, None))
        if best[0] >= 0.5 * (b - a):
            gene_unit[name] = best[1]
    of = collections.defaultdict(list)
    for name, cl in gene_unit.items():
        of[cl].append(name)
    inside, across = collections.Counter(), collections.Counter()
    if counts and loci:
        gpos = [g for g in genes if g[3] in gene_unit]
        for ln in list(open(counts))[1:]:
            f = ln.rstrip("\n").split("\t")
            hit = set()
            for l in f[4].split(","):
                if l in loci:
                    c, a, b = loci[l]
                    hit |= {gene_unit[n] for ch, s, e, n in gpos if ch == c and min(b, e) - max(a, s) >= 0.5 * min(b - a, e - s)}
            for u in hit:
                (inside if len(hit) == 1 else across)[u] += int(f[2])
    rows = []
    for cl in sorted(per, key=lambda c: (-sum(per[c].values()), c)):
        n = [per[cl].get(h, 0) for h in panel]
        kind = "non-reference" if not of[cl] else "single" if len(of[cl]) == 1 else "paragroup"
        rows.append([cl, kind, ",".join(sorted(of[cl])) or ".", sum(n), sum(x > 0 for x in n), len(panel), min(n), max(n),
                     f"{sum(n) / len(n):.3f}", f"{sum(x == 1 for x in n) / len(n):.3f}", inside[cl], across[cl]])
    return rows, per


MM2 = ["-x", "asm20", "-c", "--secondary=yes", "-p", "0.3", "-N", "10000", "--eqx", "-r", "500", "-K", "500M"]   # Methods


def pick_copies(paf_lines, min_id=0.90, min_cover=0.90):
    """PAF (query = reference gene, target = an assembly; --eqx cigar) -> [(contig, start, end, strand, query, identity)]:
    hits with identity >= min_id over >= min_cover of the gene, best first, none overlapping a better one by half."""
    hits = []
    for ln in paf_lines:
        f = ln.rstrip("\n").split("\t")
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), "")
        eq = sum(int(n) for n, op in re.findall(r"(\d+)([=X])", cg) if op == "=")
        x = sum(int(n) for n, op in re.findall(r"(\d+)([=X])", cg) if op == "X")
        if eq and eq / (eq + x) >= min_id and (int(f[3]) - int(f[2])) >= min_cover * int(f[1]):
            hits.append((eq, f[5], int(f[7]), int(f[8]), f[4], f[0], eq / (eq + x), int(f[2]), int(f[3]), cg))
    out = []
    for eq, *h in sorted(hits, reverse=True):
        c, a, b = h[:3]
        if all(c != c2 or min(b, b2) - max(a, a2) < 0.5 * min(b - a, b2 - a2) for c2, a2, b2, *_ in out):
            out.append(tuple(h))                               # ..., query start, query end, cigar (for carry)
    return sorted(out)


def read_introns(annot, regions):
    """region -> [(a, b)] offsets in the region not covered by an exon of any transcript (GTF / GFF3, may be .gz)"""
    import gzip
    reg = [(r, r.rsplit(":", 1)[0], *map(int, r.rsplit(":", 1)[1].split("-"))) for r in regions]
    ex = collections.defaultdict(list)
    for ln in (gzip.open if annot.endswith(".gz") else open)(annot, "rt"):
        f = ln.split("\t", 5)
        if len(f) > 4 and f[2] == "exon":
            for r, c, a, b in reg:
                if f[0] == c and int(f[3]) <= b and int(f[4]) >= a:
                    ex[r].append((max(int(f[3]), a) - a, min(int(f[4]), b) - a + 1))
    out = {}
    for r, c, a, b in reg:
        out[r], at = [], 0
        for x, y in sorted(ex[r]) + [(b - a + 1, b - a + 1)]:
            if x > at:
                out[r].append((at, x))
            at = max(at, y)
    return out


def carry(spans, strand, qs, qe, ts, cg):
    """query intervals -> target intervals through an --eqx CIGAR (None where nothing of the interval is aligned)"""
    got, q, t = [None] * len(spans), (qs if strand == "+" else qe), ts
    for n, op in re.findall(r"(\d+)([=XMIDN])", cg):
        n = int(n)
        if op in "=XM":
            lo_q = q if strand == "+" else q - n
            for i, (a, b) in enumerate(spans):
                lo, hi = max(a, lo_q), min(b, lo_q + n)
                if lo < hi:
                    x, y = (t + lo - lo_q, t + hi - lo_q) if strand == "+" else (t + lo_q + n - hi, t + lo_q + n - lo)
                    got[i] = (min(x, got[i][0]), max(y, got[i][1])) if got[i] else (x, y)
        if op in "=XMI":
            q += n if strand == "+" else -n
        if op in "=XMDN":
            t += n
    return got


def copies(manifest, ref, regions, out, threads="12", min_id=0.90, min_cover=0.90, introns=None, index_dir=None):
    """the reference genes searched in every assembly of the manifest (sample <tab> fasta) with the paper's minimap2
    command; writes OUT.copies.fa (tips SAMPLE_CONTIG_START-END, gene strand) and OUT.copies.tsv.
    introns = annotation of the reference: each copy's sequence is only its introns, carried through the hit's CIGAR.
    index_dir: INDEX_DIR/SAMPLE.asm20.mmi is built once and used by every later family."""
    intr = read_introns(introns, regions) if introns else None
    run = lambda cmd, **k: subprocess.run(cmd, check=True, capture_output=True, text=True, **k).stdout
    with open(out + ".queries.fa", "w") as w:
        w.write(run(["samtools", "faidx", ref] + regions))
    with open(out + ".copies.fa", "w") as fa, open(out + ".copies.tsv", "w") as tsv:
        tsv.write("sample\tcontig\tstart\tend\tstrand\tbest_query\tidentity\n")
        for ln in open(manifest):
            f = ln.rstrip("\n").split("\t")
            if len(f) < 2 or not os.path.exists(f[1]):
                continue
            target = f[1]
            if index_dir:
                target = os.path.join(index_dir, f[0] + ".asm20.mmi")
                if not os.path.exists(target):                 # written beside, then renamed: other runs may share it
                    os.makedirs(index_dir, exist_ok=True)
                    run(["minimap2", "-x", "asm20", "-t", str(threads), "-d", f"{target}.{os.getpid()}", f[1]])
                    os.replace(f"{target}.{os.getpid()}", target)
            paf = run(["minimap2", *MM2, "-t", str(threads), target, out + ".queries.fa"]).splitlines()
            for c, a, b, strand, q, ident, qs, qe, cg in pick_copies(paf, min_id, min_cover):
                where = [f"{c}:{a + 1}-{b}"]
                if intr is not None:
                    where = [f"{c}:{x + 1}-{y}" for x, y in sorted(p for p in carry(intr[q], strand, qs, qe, a, cg) if p)][::1 if strand == "+" else -1]
                    if not where:
                        continue
                seq = run(["samtools", "faidx", f[1], *where] + (["-i", "--mark-strand", "no"] if strand == "-" else []))
                fa.write(f">{f[0]}_{c}_{a}-{b}\n" + "".join(x for x in seq.splitlines() if x[:1] != ">") + "\n")
                tsv.write(f"{f[0]}\t{c}\t{a}\t{b}\t{strand}\t{q}\t{ident:.5f}\n")


def heights(root):
    """node -> distances to the human tips below it"""
    h = {}
    for n in postorder(root):
        h[n] = [0.0] if n.tip and HUMAN.match(n.name) else [] if n.tip else [d + (c.len or 0) for c in n.ch for d in h[c]]
    return h


def mrca(root, m, want):
    n = root
    while True:
        nxt = [c for c in n.ch if m[c] & want == want]
        if not nxt:
            return n
        n = nxt[0]


def date(root, sp, mya, clades=None):
    np = _np()
    """[(label, n human tips, median, low, high)] in the unit of mya; the tree is re-rooted on the outgroup species sp"""
    og = [t for t in tips(root) if species(t.name) == sp]
    if not og:
        sys.exit(f"no {sp} tip in the tree")
    root = reroot(og[0])
    m, order = masks(root)
    h = heights(root)
    human = sum(1 << i for nm, i in order.items() if HUMAN.match(nm))
    base = np.median(h[root])                              # the root is the split from the outgroup
    groups = {"all human copies": human}
    if clades:
        pairs = match(list(clades), list(order))
        per = collections.defaultdict(int)
        for tip, cl in clades.items():
            if tip in pairs:
                per[cl] |= 1 << order[pairs[tip]]
        groups.update(per)
        for x, y in itertools.combinations(sorted(per), 2):
            groups[f"{x} | {y}"] = per[x] | per[y]
    rows = []
    for lab, w in groups.items():
        d = np.array(h[mrca(root, m, w)])
        rows.append((lab, bin(w).count("1"), *(mya * np.percentile(d, q) / base for q in (50, 2.5, 97.5))))
    return rows


def selftest():
    np = _np()
    nw = ("(MFA_h1_c_1-9:0.2,((CHM13_h1_chr1_100-200:0.01,HG1_h1_x_100-200:0.01)95:0.05,"
          "((CHM13_h1_chr1_500-600:0.01,HG1_h1_x_500-600:0.012)80:0.02,HG2_h1_y_500-600:0.9)99:0.03)100:0.1,PTR_h1_c_1-9:0.15);")
    r = root_tree(parse(nw))
    assert sorted(species(t.name) for t in tips(r)) == ["CHM13", "CHM13", "HG1", "HG1", "HG2"]
    assert write(parse(write(r))) == write(r)
    assert sorted(c.sup for c in r.ch) == [95, 99]                               # support stayed with its branch
    cl = cut_ref(r, lambda nm: nm.startswith("CHM13"))
    assert sorted(len(tips(c)) for c in cl) == [2, 3]
    assert [t.name for t in long_tips(r, 1)[1]] == ["HG2_h1_y_500-600"]
    msa = {key(t.name): np.array([0] * 100, np.uint8) for t in tips(r)}
    msa["HG2_h1_y_500-600"] = np.array([1] * 100, np.uint8)
    assert variation([msa["HG1_h1_x_100-200"], msa["HG2_h1_y_500-600"]]) == 1e4
    assert sorted(len(tips(n)) for n, v in cut_var(r, msa, 22.95)) == [1, 2, 2]
    # same tree, coordinates shifted in one copy: tips still pair up and the trees agree
    n, sa, sb, sh = compare(root_tree(parse(nw)), root_tree(parse(nw.replace("HG1_h1_x_500-600", "HG1_h1_x_510-600"))))
    assert (n, sa, sb, sh) == (5, 2, 2, 2), (n, sa, sb, sh)
    swapped = nw.replace("HG1_h1_x_100-200", "@").replace("HG2_h1_y_500-600", "HG1_h1_x_100-200").replace("@", "HG2_h1_y_500-600")
    assert compare(root_tree(parse(nw)), root_tree(parse(swapped)))[3] < 2
    ours = {t.name: f"c{i}" for i, c in enumerate(cl) for t in tips(c)}
    assert clade_pairs(ours, ours) == (5, 4, 0, 0)
    assert all(extra == 0 for _, _, extra in mono(r, ours))
    assert mono(r, {"CHM13_h1_chr1_100-200": "a", "HG2_h1_y_500-600": "a"})[0][2] == 3
    rows, per = units([(c, t) for t, c in ours.items()] + [("c9", "HG3_h1_z_1-9")], [("chr1", 100, 200, "A"), ("chr1", 500, 600, "B"), ("chr2", 1, 9, "C")])
    kinds = {r[0]: (r[1], r[2], r[3], r[9]) for r in rows}
    assert sorted(kinds.values()) == [("non-reference", ".", 1, "0.250"), ("single", "A", 2, "0.500"), ("single", "B", 3, "0.750")], kinds
    paf = ["g\t100\t0\t100\t+\tc\t999\t10\t110\t97\t100\t60\tcg:Z:97=3X", "g\t100\t0\t100\t-\tc\t999\t20\t120\t91\t100\t0\tcg:Z:91=9X",
           "g\t100\t0\t50\t+\tc\t999\t500\t550\t50\t50\t0\tcg:Z:50=", "g\t100\t0\t100\t+\tc\t999\t700\t800\t80\t100\t0\tcg:Z:80=20X"]
    assert [(x[1], x[3]) for x in pick_copies(paf)] == [(10, "+")]            # overlapping worse hit, half copy, low identity: out
    assert carry([(2, 6), (8, 10), (50, 60)], "+", 0, 12, 100, "4=2D3=1I4=") == [(102, 108), (109, 111), None]
    assert carry([(0, 4)], "-", 0, 12, 100, "4=2D8=") == [(110, 114)]       # minus strand: the query runs backwards
    d = dict((lab, med) for lab, _, med, _, _ in date(parse(nw), "MFA", 25.0))
    assert 0 < d["all human copies"] < 25
    print("ren_trees selftest ok")


def main():
    np = _np()
    if "--selftest" in sys.argv:
        return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build"); p.add_argument("--fasta", required=True); p.add_argument("--out", required=True)
    p.add_argument("--threads", default="12")
    p = sub.add_parser("copies"); p.add_argument("--manifest", required=True); p.add_argument("--ref", required=True)
    p.add_argument("--regions", required=True, help="chr:start-end[,chr:start-end] of the reference genes (1-based)")
    p.add_argument("--out", required=True); p.add_argument("--threads", default="12")
    p.add_argument("--min-identity", type=float, default=0.90); p.add_argument("--min-cover", type=float, default=0.90)
    p.add_argument("--introns", help="annotation of the reference (GTF / GFF3 exon lines): keep only each copy's introns")
    p.add_argument("--index-dir", help="keep one minimap2 index per assembly here and reuse it for every family")
    p = sub.add_parser("root"); p.add_argument("tree"); p.add_argument("--keep-outgroup", action="store_true")
    p = sub.add_parser("prune"); p.add_argument("tree"); p.add_argument("--k", type=float, default=10)
    p = sub.add_parser("cut"); p.add_argument("tree"); p.add_argument("--mode", choices=["ref", "var"], required=True)
    p.add_argument("--msa"); p.add_argument("--ref-prefix", default="CHM13")
    p.add_argument("--snv", type=float, default=15.3); p.add_argument("--times", type=float, default=1.5)
    p.add_argument("--min-n", type=int, default=100); p.add_argument("--min-support", type=float, default=90)
    p = sub.add_parser("date"); p.add_argument("tree"); p.add_argument("--calib", required=True, help="SPECIES=TIME, e.g. MFA=25")
    p.add_argument("--clades")
    p = sub.add_parser("compare"); p.add_argument("a"); p.add_argument("b"); p.add_argument("--min-support", type=float)
    p = sub.add_parser("clades"); p.add_argument("ours"); p.add_argument("theirs")
    p = sub.add_parser("mono"); p.add_argument("tree"); p.add_argument("clades")
    p = sub.add_parser("units"); p.add_argument("clades"); p.add_argument("--genes", required=True, help="BED of the reference genes")
    p.add_argument("--ref-prefix", default="CHM13"); p.add_argument("--counts"); p.add_argument("--gtf"); p.add_argument("--matrix")
    a = ap.parse_args()
    load = lambda path: parse(open(path).read())

    if a.cmd == "build":
        for tool in ("mafft", "trimal", "iqtree2"):
            if not shutil.which(tool):
                sys.exit(f"{tool} not on PATH (row 2450's pixi environment has all three)")
        msa = subprocess.run(["mafft", "--adjustdirection", "--thread", a.threads, "--auto", "--reorder", a.fasta], stdout=subprocess.PIPE, check=True, text=True).stdout
        with open(a.out + ".msa.fa", "w") as w:
            w.write(re.sub(r"(?m)^>_R_", ">", msa))             # mafft renames the sequences it reverses; keep the tip names
        subprocess.run(["trimal", "-in", a.out + ".msa.fa", "-out", a.out + ".trimal.fa", "-gappyout", "-keepheader"], check=True)
        subprocess.run(["iqtree2", "-T", "AUTO", "-s", a.out + ".trimal.fa", "-m", "MFP", "-B", "1000", "--threads-max", a.threads], check=True)
        print(a.out + ".trimal.fa.treefile")
    elif a.cmd == "copies":
        for tool in ("minimap2", "samtools"):
            if not shutil.which(tool):
                sys.exit(f"{tool} not on PATH")
        copies(a.manifest, a.ref, a.regions.split(","), a.out, a.threads, a.min_identity, a.min_cover, a.introns, a.index_dir)
        print(a.out + ".copies.fa")
    elif a.cmd == "root":
        print(write(root_tree(load(a.tree), a.keep_outgroup)))
    elif a.cmd == "prune":
        r = load(a.tree)
        cut, gone = long_tips(r, a.k)
        for t in gone:
            print(f"removed\t{t.name}\t{t.len:g}\tcut {cut:g}", file=sys.stderr)
        names = {t.name for t in gone}
        print(write(drop(r, lambda nm: nm in names)))
    elif a.cmd == "cut":
        r = load(a.tree)
        if a.mode == "ref":
            groups = [(n, None) for n in cut_ref(r, lambda nm: nm.startswith(a.ref_prefix))]
        else:
            if not a.msa:
                sys.exit("cut --mode var needs --msa (the alignment the tree was built from)")
            groups = cut_var(r, read_msa(a.msa), a.snv * a.times)
        print("#clade\ttip\tcontig\tstart\tend\tmembers\tsupport\tsnv_per_10kbp\tflags")
        for i, (n, v) in enumerate(groups, 1):
            ts = tips(n)
            flags = [f"support<={a.min_support:g}"] if n.sup is not None and n.sup <= a.min_support else []
            flags += [f"members<{a.min_n}"] if a.mode == "var" and len(ts) < a.min_n else []
            for t in ts:
                c = coords(t.name) or ("", "", "", "")
                print(f"clade{i}", t.name, *c[1:], len(ts), "" if n.sup is None else f"{n.sup:g}",
                      "" if v is None else f"{v:.2f}", ",".join(flags), sep="\t")
    elif a.cmd == "date":
        sp, _, t = a.calib.partition("=")
        print("#group\thuman_tips\ttime\tlow\thigh")
        for lab, n, med, lo, hi in date(load(a.tree), sp, float(t), read_clades(a.clades) if a.clades else None):
            print(lab, n, f"{med:.3f}", f"{lo:.3f}", f"{hi:.3f}", sep="\t")
    elif a.cmd == "compare":
        n, sa, sb, sh = compare(load(a.a), load(a.b), a.min_support)
        rf = sa + sb - 2 * sh
        print(f"shared tips {n}\tsplits A {sa}\tsplits B {sb}\tshared {sh}\tRobinson-Foulds {rf}\tnormalised {rf / max(1, sa + sb):.4f}")
    elif a.cmd == "clades":
        n, tp, fp, fn = clade_pairs(read_clades(a.ours), read_clades(a.theirs))
        print(f"matched tips {n}\tpairs TP {tp} FP {fp} FN {fn}\tprecision {tp / max(1, tp + fp):.4f}\trecall {tp / max(1, tp + fn):.4f}")
    elif a.cmd == "units":
        rows, per = units([(c, t) for t, c in read_clades(a.clades).items()], read_bed(a.genes),
                          a.ref_prefix, a.counts, gtf_loci(a.gtf) if a.gtf else None)
        print("#unit\tkind\tgenes\tcopies\thaplotypes_with_copy\thaplotypes\tmin\tmax\tmean\tshare_one_copy\treads\treads_across_units")
        for r in rows:
            print(*r, sep="\t")
        if a.matrix:
            panel = sorted({h for cnt in per.values() for h in cnt})
            with open(a.matrix, "w") as w:
                w.write("unit\t" + "\t".join(panel) + "\n")
                for r in rows:
                    w.write(r[0] + "\t" + "\t".join(str(per[r[0]].get(h, 0)) for h in panel) + "\n")
    elif a.cmd == "mono":
        print("#clade\ttips_in_tree\tforeign_tips_inside")
        for row in mono(load(a.tree), read_clades(a.clades)):
            print(*row, sep="\t")


if __name__ == "__main__":
    main()
