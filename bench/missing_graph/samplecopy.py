#!/usr/bin/env python3
"""The sample's own copies for copies's ambiguous reads (2026-10-19; user: "lets ... focus on building on those families that are more
likely to work"; design approved the same day). Framing (user, same day): an missing STEP FEEDING copies -- copies itself is CHM13-PSV
tie-breaking on AS-tied reads; this step clusters the reads by the variants CHM13 does not explain, hands a cluster back to
the CHM13 copy its confidently placed reads name, and leaves the rest as candidate copies CHM13 lacks. Only CHM13 and the
sample's reads are inputs; a donor's phased assembly is used only as a truth for testing. copies applies only to AS-tied multimapping reads, and on real data most of them
carry the donor's own alleles, which CHM13's copies lack equally (registers 1182, 1329): CHM13's PSVs cannot place them. So the
family's reads are clustered by the alleles they share (read-backed phasing over N copies: SDA / Chaisson 2017, IsoCon), each
cluster is one of the sample's copy-haplotypes, and a cluster takes the copy minimap2 resolves its untied reads to (98% right
against the donor's genome, register 1330). A tied read takes its cluster's copy, or abstains.

    samplecopy.py run FAMILIES.json SET FAMILY CHM13.bam TIED.tsv UNTIED.tsv GENOME.fa OUT_DIR [--male]
                                         -> OUT_DIR/<family>.calls.tsv (read, call, posterior, cluster, label, rule)
                                            + .clusters.json
    samplecopy.py splithalf FAMILIES.json SET FAMILY CHM13.bam TIED.tsv UNTIED.tsv GENOME.fa OUT_DIR [--male]
                                         -> two models from disjoint halves of the reads, every tied read called by both
    (--male: the sample is male, so its chrX and chrY copies outside the pseudoautosomal regions are haploid: step 6)
    samplecopy.py margins CHM13.bam UNTIED.tsv FAMILIES.json SET OUT.tsv
                                         -> each untied read's AS margin over its best alignment off its copy
    (run ... --margins MARGINS.tsv: only untied reads resolved by >= TEACH_MARGIN teach the clusters' labels)
    samplecopy.py combine TRUTH.tsv OUT_DIR WORLD FAMILY ... OUT.json
                                         -> per family and pooled: the sample copies, v14 (WORLD's copies.integv) and v14 + them

Steps (all reads of the family, tied or not):
1. every read aligned to one copy's locus (the anchor: the copy with most untied reads), minimap2 splice:hq;
2. informative columns: substitutions where two alleles each have >= max(min_reads, min_frac x coverage) reads;
3. a mixture of haplotypes over those columns (EM, the error rate estimated), started at kmax = 2 x copies and reduced by
   merging clusters that differ at fewer than two columns (one difference can be one error) and dissolving clusters under
   min_size reads;
4. labels: a cluster's copy is the one its untied members resolve to by a clear majority;
5. a tied read takes its cluster's label when its posterior is >= 0.99 and the label is a copy it ties on;
6. (--male) the haploid rule: a read tied only on haploid copies is placed only when each of those copies labels exactly
   one cluster (one_copy_one_group); missing's flags name the haploid copies that label several clusters or none.
"""
import collections
import csv
import json
import math
import os
import random
import subprocess
import sys
import tempfile

BASES = "ACGT"


def informative_columns(reads, min_reads=3, min_frac=0.1):
    """Columns where two or more alleles each have >= max(min_reads, min_frac x the column's coverage) reads; reads are
    {column: base}."""
    cnt = collections.defaultdict(collections.Counter)
    for r in reads:
        for c, b in r.items():
            cnt[c][b] += 1
    out = []
    for c, v in cnt.items():
        floor = max(min_reads, min_frac * sum(v.values()))
        if sum(1 for n in v.values() if n >= floor) >= 2:
            out.append(c)
    return sorted(out)


def _loglik(read, hap, le, lm):
    return sum(le if hap.get(c) == b else lm for c, b in read.items())


def _em(reads, haps, iters=50, fixed_e=None):
    """EM of a haplotype mixture from initial haplotypes [{col: base}] -> (haps, posteriors, weights, error, loglik); fixed_e:
    the error rate held at the reads' background (background_error) rather than fitted."""
    k = len(haps)
    w = [1.0 / k] * k
    e = fixed_e if fixed_e is not None else 0.01
    post = []
    ll = -math.inf
    for _ in range(iters):
        le, lm = math.log(1 - e), math.log(e / 3)
        post, ll_new = [], 0.0
        for r in reads:
            lp = [math.log(max(w[j], 1e-300)) + _loglik(r, haps[j], le, lm) for j in range(k)]
            m = max(lp)
            z = sum(math.exp(x - m) for x in lp)
            post.append([math.exp(x - m) / z for x in lp])
            ll_new += m + math.log(z)
        w = [sum(p[j] for p in post) / len(reads) for j in range(k)]
        cnt = [collections.defaultdict(collections.Counter) for _ in range(k)]
        mism, obs = 0.0, 0.0
        for r, p in zip(reads, post):
            for j in range(k):
                if p[j] > 1e-9:
                    for c, b in r.items():
                        cnt[j][c][b] += p[j]
        haps = [{c: max(sorted(v), key=v.__getitem__) for c, v in cnt[j].items()} or haps[j] for j in range(k)]
        for r, p in zip(reads, post):
            for j in range(k):
                mism += p[j] * sum(1 for c, b in r.items() if haps[j].get(c) != b)
            obs += len(r)
        if fixed_e is None:
            e = min(max(mism / obs if obs else 0.01, 1e-4), 0.25)
        if abs(ll_new - ll) < 1e-6:
            ll = ll_new
            break
        ll = ll_new
    return haps, post, w, e, ll


def _seeds(reads, k, seed):
    """k starting haplotypes: a seeded first read, then each next the read farthest from those chosen (Hamming over shared
    columns), its missing columns filled with the column's majority."""
    maj = {}
    cnt = collections.defaultdict(collections.Counter)
    for r in reads:
        for c, b in r.items():
            cnt[c][b] += 1
    for c, v in cnt.items():
        maj[c] = max(sorted(v), key=v.__getitem__)
    rng = random.Random(seed)
    chosen = [rng.randrange(len(reads))]

    def dist(a, b):
        return sum(1 for c in a if c in b and a[c] != b[c])
    while len(chosen) < min(k, len(reads)):
        best = max(range(len(reads)), key=lambda i: (min(dist(reads[i], reads[j]) for j in chosen), -i))
        if min(dist(reads[best], reads[j]) for j in chosen) == 0:
            break
        chosen.append(best)
    return [{**maj, **reads[i]} for i in chosen]


def _support(post, reads, j):
    """{column: posterior weight of cluster j's reads covering it}."""
    s = collections.Counter()
    for r, p in zip(reads, post):
        for c in r:
            s[c] += p[j]
    return s


def fit_clusters(reads, cols, kmax, seed=0, min_size=3, min_diff=2, iters=50, error=None):
    """The sample's copy-haplotypes over `cols`: EM from kmax farthest-point seeds, then clusters closer than min_diff
    columns (compared where both have >= 1 read of support) merged and clusters under min_size reads dissolved, EM rerun
    until nothing changes. -> {haplotypes, posteriors, weights, error, loglik}."""
    reads = [{c: b for c, b in r.items() if c in set(cols)} for r in reads]
    haps = _seeds(reads, kmax, seed)
    while True:
        haps, post, w, e, ll = _em(reads, haps, iters, error)
        k = len(haps)
        size = [sum(p[j] for p in post) for j in range(k)]
        small = [j for j in range(k) if size[j] < min_size]
        if small and k > 1:
            drop = min(small, key=lambda j: size[j])
            haps = [h for j, h in enumerate(haps) if j != drop]
            continue
        sup = [_support(post, reads, j) for j in range(k)]
        pair = None
        for a in range(k):
            for b in range(a + 1, k):
                shared = [c for c in cols if sup[a][c] >= 1 and sup[b][c] >= 1]
                if sum(1 for c in shared if haps[a].get(c) != haps[b].get(c)) < min_diff:
                    pair = (a, b) if pair is None or size[a] + size[b] < sum(size[x] for x in pair) else pair
        if pair:
            a, b = pair
            keep = a if size[a] >= size[b] else b
            haps = [h for j, h in enumerate(haps) if j not in pair] + [haps[keep]]
            continue
        return dict(haplotypes=haps, posteriors=post, weights=w, error=e, loglik=ll)


def _wilson_lower(k, n, z=1.96):
    if n == 0:
        return 0.0
    p, d = k / n, 1 + z * z / n
    return ((p + z * z / (2 * n)) - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d


def label_clusters(member, resolved, n_clusters):
    """{cluster: the copy its members' minimap2 resolutions (untied reads; None for tied ones) name by a CONFIDENT majority --
    the 95% Wilson lower bound of its share above one half -- or None}; member: each read's cluster (or None). (Development,
    TBC1D3: a label from 2 untied reads of 2 was wrong for every tied read it placed.)"""
    cnt = [collections.Counter() for _ in range(n_clusters)]
    for m, r in zip(member, resolved):
        if m is not None and r is not None:
            cnt[m][r] += 1
    out = {}
    for j, v in enumerate(cnt):
        top = max(sorted(v), key=v.__getitem__) if v else None
        out[j] = top if top is not None and _wilson_lower(v[top], sum(v.values())) > 0.5 else None
    return out


MIN_SITES = 2                                                       # copies's certificate: one site can be one error


def decisive_sites(read, j, haps, labels):
    """How many of the read's own sites back cluster j against its closest differently-labelled rival (an unlabelled cluster
    counts as different): columns where the read carries j's allele and the rival's differs. 0 with no such rival."""
    rivals = [k for k in range(len(haps)) if k != j and labels.get(k) != labels.get(j)]
    if not rivals:
        return 0
    return min(sum(1 for c, b in read.items() if haps[j].get(c) == b and haps[k].get(c) != b) for k in rivals)


def assign_tied(post, labels, tied, min_post=0.99, sites=None):
    """A tied read's call: its most likely cluster's label when the posterior is >= min_post, the label is one of the copies
    the read ties on and (when given) the read's decisive sites number >= MIN_SITES; else None (abstain)."""
    j = max(range(len(post)), key=post.__getitem__)
    lab = labels.get(j)
    if sites is not None and sites < MIN_SITES:
        return None
    return lab if post[j] >= min_post and lab is not None and lab in tied else None


def one_copy_one_group(tied, labels, haploid):
    """The haploid rule (2026-10-19; user: "yes lets implement the rule"). A sample carries a haploid copy once, so the
    copy gives one group of reads. A read tied only on haploid copies is placeable only when each of them labels exactly
    one cluster: two clusters on one copy (RBMY1F in A119b testis, register 1336) mean one of them is not that copy, and a
    copy that labels none (CDY1) may sit unseen inside another copy's cluster. Reads tied on a diploid copy are not judged."""
    if not tied or not set(tied) <= set(haploid):
        return True
    n = collections.Counter(v for v in labels.values() if v is not None)
    return all(n[c] == 1 for c in tied)


def haploid_flags(labels, haploid):
    """missing's flags on the haploid copies: {shared: the copies two or more clusters are labelled with, missing: the copies
    no cluster is}."""
    n = collections.Counter(v for v in labels.values() if v is not None)
    return {"shared": sorted(c for c in haploid if n[c] >= 2), "missing": sorted(c for c in haploid if n[c] == 0)}


def haploid_copies(family, copies, male):
    """The family's copies a male sample carries once: on chrX or chrY outside the pseudoautosomal regions (CHM13 v2.0,
    hg002truth.PAR); none for a female sample."""
    if not male:
        return set()
    par = _sibling("hg002truth").PAR
    return {f"{family}.{k}" for k, c in enumerate(copies) if c["chrom"] in ("chrX", "chrY")
            and not any(s <= c["start"] and c["end"] <= e for s, e in par.get(c["chrom"], ()))}


def read_pileup(rec):
    """{reference position: read base} over a pysam alignment's aligned (=, X, M) positions; insertions, deletions and clips
    are left out (substitutions only: HiFi's errors are mostly homopolymer indels)."""
    q = rec.query_sequence
    return {rp: q[qp] for qp, rp in rec.get_aligned_pairs(matches_only=True)}


def choose_anchor(resolved_counts, copies):
    """The anchor copy: the one most untied reads resolve to (the best-supported frame); the first copy when none do."""
    return max(copies, key=lambda c: (resolved_counts.get(c, 0), -copies.index(c)))


def background_error(reads, ref, informative):
    """The reads' mismatch rate to the anchor's bases ({position: base}) off the informative columns: the sequencing error
    the mixture's likelihood should assume (fitting it instead lets an under-split model call its own mixing error)."""
    inf = set(informative)
    mism = obs = 0
    for r in reads:
        for c, b in r.items():
            if c in inf or c not in ref:
                continue
            obs += 1
            mism += b != ref[c]
    return mism / obs if obs else 0.0


def evidence_posteriors(reads, haps, e):
    """Each read's posterior over the clusters from its own alleles alone (a uniform prior): the clusters' sizes must not
    place a read that carries no informative site (one large cluster would otherwise take every such read)."""
    le, lm = math.log(1 - e), math.log(e / 3)
    out = []
    for r in reads:
        lp = [_loglik(r, h, le, lm) for h in haps]
        m = max(lp)
        z = sum(math.exp(x - m) for x in lp)
        out.append([math.exp(x - m) / z for x in lp])
    return out


PAD, KMAX_CAP, MIN_POST = 1000, 24, 0.99
TEACH_MARGIN = 10                    # only untied reads resolved by >= 10 AS teach labels (the adapted Eichler filter, user 2026-10-19)


def _realreads():
    import importlib.util
    spec = importlib.util.spec_from_file_location("missing_graph_realreads_sc", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                                         "realreads.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _sibling(name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(f"missing_graph_{name}_sc", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                                    f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def margin_of(alns, resolved, idx):
    """An untied read's AS margin: its best AS minus the best AS of any alignment not on its resolved copy (another copy, or
    off every copy); None when it has no other alignment. alns: [(chrom, blocks, AS)]."""
    R = _realreads()
    best = max(a[2] for a in alns)
    others = [sc for ch, bl, sc in alns if R.truth_copy(ch, bl, 0, idx, min_mapq=0) != resolved]
    return best - max(others) if others else None


def cmd_margins(bam_p, untied_p, fam_p, set_name, out_p):
    """OUT.tsv: read, margin (inf without a rival) of every untied read, from all its alignments in the CHM13 BAM."""
    import pysam
    R = _realreads()
    idx = R.copy_exons(json.load(open(fam_p))["sets"][set_name])
    resolved = {r["read"]: r["copies"] for r in csv.DictReader(open(untied_p), delimiter="\t")}
    alns = collections.defaultdict(list)
    with pysam.AlignmentFile(bam_p) as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.query_name in resolved and not (rec.is_unmapped or rec.is_supplementary):
                alns[rec.query_name].append((rec.reference_name, rec.get_blocks(), rec.get_tag("AS")))
    with open(out_p, "w") as fh:
        fh.write("read\tmargin\n")
        for q, al in alns.items():
            m = margin_of(al, resolved[q], idx)
            fh.write(f"{q}\t{'inf' if m is None else m}\n")
    print(f"[samplecopy] margins of {len(alns)} untied reads -> {out_p}", flush=True)
    return 0
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _prepare(fam_p, set_name, family, bam_p, tied_p, untied_p, genome_p, out_dir, threads=2, margins_p=None, male=False):
    """A family's reads realigned to its anchor copy: {copies, tied, resolved, anchor, names, reads (pileups), locus,
    haploid (the copies a male sample carries once)}."""
    import pysam
    fam = {f["family"]: f for f in json.load(open(fam_p))["sets"][set_name]}[family]
    copies = [f"{family}.{k}" for k in range(len(fam["copies"]))]
    seqs = {}
    with pysam.AlignmentFile(bam_p) as bam:
        for c in fam["copies"]:
            for rec in bam.fetch(c["chrom"], max(0, c["start"] - PAD), c["end"] + PAD):
                if rec.is_secondary or rec.is_supplementary or rec.is_unmapped or rec.query_sequence is None:
                    continue
                if rec.query_name not in seqs:
                    q = rec.query_sequence
                    seqs[rec.query_name] = q[::-1].translate(COMP) if rec.is_reverse else q
    tied = {r["read"]: set(r["copies"].split(",")) for r in csv.DictReader(open(tied_p), delimiter="\t")
            if r["family"] == family}
    resolved = {r["read"]: r["copies"] for r in csv.DictReader(open(untied_p), delimiter="\t") if r["family"] == family}
    anchor = choose_anchor(collections.Counter(resolved[q] for q in seqs if q in resolved), copies)   # all untied reads
    if margins_p:                                      # only reads resolved by >= TEACH_MARGIN teach the labels
        mg = {r["read"]: float(r["margin"]) for r in csv.DictReader(open(margins_p), delimiter="\t")}
        resolved = {q: c for q, c in resolved.items() if mg.get(q, 0) >= TEACH_MARGIN}
    a = fam["copies"][copies.index(anchor)]
    with tempfile.TemporaryDirectory(dir=out_dir) as d:
        s0 = max(0, a["start"] - PAD)
        with pysam.FastaFile(genome_p) as fa:
            locus = fa.fetch(a["chrom"], s0, a["end"] + PAD)
        open(f"{d}/anchor.fa", "w").write(f">anchor\n{locus}\n")
        open(f"{d}/reads.fa", "w").write("".join(f">{q}\n{x}\n" for q, x in seqs.items()))
        subprocess.run(f"minimap2 -a -x splice:hq -uf --eqx --secondary=no -t {threads} {d}/anchor.fa {d}/reads.fa > {d}/aln.sam "
                       f"2> {d}/mm2.log", shell=True, check=True)
        pile = {}
        with pysam.AlignmentFile(f"{d}/aln.sam") as al:
            for rec in al:
                if not (rec.is_unmapped or rec.is_secondary or rec.is_supplementary):
                    pile[rec.query_name] = read_pileup(rec)
    names = sorted(pile)
    return dict(copies=copies, tied=tied, resolved=resolved, anchor=anchor, names=names, reads=[pile[q] for q in names],
                locus=locus, haploid=haploid_copies(family, fam["copies"], male))


def _model(reads, resolved, n_copies, locus):
    """The clusters and labels learned from reads (pileups) with their minimap2 resolutions (None for tied reads)."""
    kmax = min(2 * n_copies, KMAX_CAP)
    cols = informative_columns(reads, min_reads=3, min_frac=0.5 / kmax)    # half of one copy-haplotype's expected share
    ref = dict(enumerate(locus.upper()))                                   # the anchor FASTA is the locus: positions from 0
    err = max(background_error(reads, ref, cols), 1e-4)
    fit = fit_clusters(reads, cols, kmax=kmax, error=err)
    sub = [{c: b for c, b in r.items() if c in set(cols)} for r in reads]
    ev = evidence_posteriors(sub, fit["haplotypes"], fit["error"])
    member = [max(range(len(p)), key=p.__getitem__) if max(p) >= MIN_POST else None for p in ev]
    labels = label_clusters(member, resolved, len(fit["haplotypes"]))
    return dict(cols=cols, fit=fit, sub=sub, ev=ev, member=member, labels=labels)


def _call(model, read, tied_copies, haploid=frozenset()):
    """(call or None, posterior, cluster, label, blocked) of one tied read (a pileup) under a model; blocked: the haploid
    rule (one_copy_one_group) turned a placement into an abstention."""
    fit, labels = model["fit"], model["labels"]
    sub = {c: b for c, b in read.items() if c in set(model["cols"])}
    p = evidence_posteriors([sub], fit["haplotypes"], fit["error"])[0]
    j = max(range(len(p)), key=p.__getitem__)
    ns = decisive_sites(sub, j, fit["haplotypes"], labels)
    call = assign_tied(p, labels, tied_copies, MIN_POST, ns)
    blocked = call is not None and not one_copy_one_group(tied_copies, labels, haploid)
    return (None if blocked else call), p[j], j, labels.get(j), blocked


def cmd_run(fam_p, set_name, family, bam_p, tied_p, untied_p, genome_p, out_dir, threads=2, margins_p=None, male=False):
    d = _prepare(fam_p, set_name, family, bam_p, tied_p, untied_p, genome_p, out_dir, threads, margins_p, male)
    names, reads, tied, resolved, hap = d["names"], d["reads"], d["tied"], d["resolved"], d["haploid"]
    m = _model(reads, [resolved.get(q) for q in names], len(d["copies"]), d["locus"])
    fit, labels, member = m["fit"], m["labels"], m["member"]
    with open(f"{out_dir}/{family}.calls.tsv", "w") as fh:
        fh.write("read\tcall\tposterior\tcluster\tlabel\trule\n")
        for q, r in zip(names, reads):
            if q in tied:
                c, p, j, lab, blk = _call(m, r, tied[q], hap)
                fh.write(f"{q}\t{c or '-'}\t{p:.4f}\t{j}\t{lab or '-'}\t{'haploid' if blk else '-'}\n")
    lab_counts = [collections.Counter(resolved[q] for q, mm in zip(names, member) if mm == j and q in resolved)
                  for j in range(len(fit["haplotypes"]))]
    json.dump(dict(family=family, anchor=d["anchor"], reads=len(names), tied=sum(q in tied for q in names), columns=len(m["cols"]),
                   error=fit["error"], haploid=sorted(hap), haploid_flags=haploid_flags(labels, hap), clusters=[dict(size=sum(mm == j for mm in member), label=labels[j], untied=dict(lab_counts[j]),
                                                      haplotype="".join(fit["haplotypes"][j].get(c, "-") for c in m["cols"]))
                                                 for j in range(len(fit["haplotypes"]))]),
              open(f"{out_dir}/{family}.clusters.json", "w"), indent=1)
    n = collections.Counter("placed" if r["call"] != "-" else "blocked (haploid rule)" if r["rule"] == "haploid" else "abstain"
                            for r in csv.DictReader(open(f"{out_dir}/{family}.calls.tsv"), delimiter="\t"))
    print(f"[samplecopy] {family}: {len(names)} reads, {len(m['cols'])} informative columns, {len(fit['haplotypes'])} clusters "
          f"({sum(1 for v in labels.values() if v)} labelled), error {fit['error']:.4f}; tied reads {dict(n)}", flush=True)
    return 0


def cmd_splithalf(fam_p, set_name, family, bam_p, tied_p, untied_p, genome_p, out_dir, seed=1, male=False):
    """Two models learned from disjoint halves of the family's reads (split_names); every tied read called by both ->
    OUT_DIR/<family>.split.tsv (read, half, call_a, call_b) and the concordance: no donor truth needed."""
    d = _prepare(fam_p, set_name, family, bam_p, tied_p, untied_p, genome_p, out_dir, male=male)
    names, reads, tied, resolved = d["names"], d["reads"], d["tied"], d["resolved"]
    pos = {q: i for i, q in enumerate(names)}
    halves = split_names(names, seed)
    models = []
    for h in halves:
        rs = [reads[pos[q]] for q in h]
        models.append(_model(rs, [resolved.get(q) for q in h], len(d["copies"]), d["locus"]))
    ca, cb = {}, {}
    with open(f"{out_dir}/{family}.split.tsv", "w") as fh:
        fh.write("read\thalf\tcall_a\tcall_b\n")
        inb = set(halves[1])
        for q in names:
            if q in tied:
                ca[q] = _call(models[0], reads[pos[q]], tied[q], d["haploid"])[0]
                cb[q] = _call(models[1], reads[pos[q]], tied[q], d["haploid"])[0]
                fh.write(f"{q}\t{'b' if q in inb else 'a'}\t{ca[q] or '-'}\t{cb[q] or '-'}\n")
    both, agree = concordance(ca, cb)
    print(f"[samplecopy] {family} split-half: {len(ca)} tied reads; model A calls {sum(v is not None for v in ca.values())}, "
          f"B {sum(v is not None for v in cb.values())}; both {both}, agree {agree}"
          + (f" ({agree / both:.3f})" if both else ""), flush=True)
    return 0


def cmd_score(truth_p, out_dir, families):
    """Per family: the tied reads with a donor copy (unique / unique_elsewhere) placed right / wrong / abstained, and the
    donor-tied (own_tie) ones placed."""
    truth = {r["read"]: r for r in csv.DictReader(open(truth_p), delimiter="\t")}
    tot = collections.Counter()
    for f in families:
        n = collections.Counter()
        for r in csv.DictReader(open(f"{out_dir}/{f}.calls.tsv"), delimiter="\t"):
            t = truth.get(r["read"])
            if t is None:
                continue
            placed = r["call"] != "-"
            if t["class"] in ("unique", "unique_elsewhere"):
                n["right" if placed and r["call"] == t["truth"] else "wrong" if placed else "abstain"] += 1
            elif t["class"] == "own_tie":
                n["own_tie placed" if placed else "own_tie abstain"] += 1
            else:
                n[f"{t['class']} {'placed' if placed else 'abstain'}"] += 1
        tot.update(n)
        print(f"{f}: {dict(sorted(n.items()))}", flush=True)
    print(f"TOTAL: {dict(sorted(tot.items()))}", flush=True)
    return 0


def split_names(names, seed=0):
    """Two disjoint halves of the reads by a seeded hash of their names (stable across runs and machines)."""
    import hashlib
    a, b = [], []
    for q in names:
        h = hashlib.sha1(f"{seed}:{q}".encode()).digest()[0]
        (a if h % 2 == 0 else b).append(q)
    return a, b


def concordance(calls_a, calls_b):
    """(reads both models call, of them the ones both call the same copy)."""
    both = [q for q in calls_a if calls_a[q] is not None and calls_b.get(q) is not None]
    return len(both), sum(1 for q in both if calls_a[q] == calls_b[q])


def combine(v14_call, sc_call):
    """v14's copies placement stands; where it abstains, the sample-copy call."""
    return v14_call if v14_call is not None else sc_call


def fates(calls, truth):
    """{fate: n} of placed and abstained tied reads by donor class: right / wrong / abstain for reads with a donor copy,
    own_tie placed / abstain for the donor-tied ones; other classes are not counted. calls: {read: copy or None}; truth:
    {read: (class, copy)}."""
    n = collections.Counter()
    for q, (cls, cp) in truth.items():
        c = calls.get(q)
        if cls in ("unique", "unique_elsewhere"):
            n["right" if c is not None and c == cp else "wrong" if c is not None else "abstain"] += 1
        elif cls == "own_tie":
            n["own_tie placed" if c is not None else "own_tie abstain"] += 1
    return {k: v for k, v in n.items() if v}


def family_truth(tied_rows, truth_all, family):
    """{read: (class, truth copy)} of every tied read of the family that has a truth row -- including the ones that never
    aligned to the anchor and so have no call (an abstention; Amendment 1 of PREREG_samplecopy_hg002_2026-10-19)."""
    return {r["read"]: (truth_all[r["read"]]["class"], truth_all[r["read"]]["truth"]) for r in tied_rows
            if r["family"] == family and r["read"] in truth_all}


def cmd_combine(truth_p, out_dir, world, families, out_p, tied_p=None):
    """Per family and pooled: the sample copies alone, v14 alone (WORLD/graph/copies.integv.m2.tsv) and v14 + sample copies."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import importlib.util
    spec = importlib.util.spec_from_file_location("missing_graph_summary_sc", os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary.py"))
    S = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S)
    v14 = S.world_calls(world, "copies.integv.m2.tsv")["integrated"]
    truth_all = {r["read"]: r for r in csv.DictReader(open(truth_p), delimiter="\t")}
    tied_rows = list(csv.DictReader(open(tied_p), delimiter="\t")) if tied_p else []
    res, pooled = {}, collections.defaultdict(collections.Counter)
    for f in families:
        rows = list(csv.DictReader(open(f"{out_dir}/{f}.calls.tsv"), delimiter="\t"))
        truth = (family_truth(tied_rows, truth_all, f) if tied_p else
                 {r["read"]: (truth_all[r["read"]]["class"], truth_all[r["read"]]["truth"]) for r in rows if r["read"] in truth_all})
        sc = {r["read"]: (None if r["call"] == "-" else r["call"]) for r in rows}
        v = {q: v14.get(q, {}).get(f) for q in truth}
        both = {q: combine(v[q], sc.get(q)) for q in truth}
        res[f] = {name: fates(c, truth) for name, c in (("samplecopy", sc), ("v14", v), ("v14+samplecopy", both))}
        for name, d in res[f].items():
            pooled[name].update(d)
        print(f"{f}: " + " | ".join(f"{k} {dict(sorted(d.items()))}" for k, d in res[f].items()), flush=True)
    res["pooled"] = {k: dict(v) for k, v in pooled.items()}
    print("POOLED: " + " | ".join(f"{k} {dict(sorted(d.items()))}" for k, d in res["pooled"].items()), flush=True)
    json.dump(res, open(out_p, "w"), indent=1)
    return 0


def _flag(argv, name):
    """(whether the flag is given, argv without it)."""
    return name in argv, [a for a in argv if a != name]


def main(argv):
    male, argv = _flag(argv, "--male")
    if argv[:1] == ["combine"] and "--tied" in argv:
        i = argv.index("--tied")
        tied_p, argv = argv[i + 1], argv[:i] + argv[i + 2:]
        return cmd_combine(argv[1], argv[2], argv[3], argv[4:-1], argv[-1], tied_p)
    if len(argv) >= 6 and argv[0] == "combine":
        return cmd_combine(argv[1], argv[2], argv[3], argv[4:-1], argv[-1])
    if argv[:1] == ["run"] and (len(argv) == 9 or len(argv) == 11 and argv[9] == "--margins"):
        return cmd_run(*argv[1:9], margins_p=argv[10] if len(argv) == 11 else None, male=male)
    if len(argv) == 9 and argv[0] == "splithalf":
        return cmd_splithalf(*argv[1:], male=male)
    if len(argv) == 6 and argv[0] == "margins":
        return cmd_margins(*argv[1:])
    if len(argv) >= 4 and argv[0] == "score":
        return cmd_score(argv[1], argv[2], argv[3:])
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
