"""The design file of `rustle usage` (src/usage.rs), for tools/family_compare.py; goes with it."""
import os, sys


def die(msg):
    sys.exit("diff_usage: " + msg)


def read_design(path, columns):
    """-> {condition: [samples]} in file order, {sample: bam}, covariate names, {sample: [covariate values]}"""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    if not rows or rows[0][:2] != ["sample", "condition"] or "bam" in rows[0][3:] or len(set(rows[0])) != len(rows[0]):
        die(f"{path}: the first line must be `sample condition [bam] [covariate ...]` (bam, when there, third; names once)")
    hb = rows[0][2:3] == ["bam"]
    covn = rows[0][2 + hb:]
    cond, bam, cov = {}, {}, {}
    for r in rows[1:]:
        if len(r) != len(rows[0]):
            die(f"{path}: line `{' '.join(r)}` has {len(r)} fields, the header {len(rows[0])}")
        if r[0] not in columns:
            die(f"{path}: sample {r[0]} is not a column of the count table ({', '.join(columns)})")
        if any(r[0] in v for v in cond.values()):
            die(f"{path}: sample {r[0]} is listed twice")
        cond.setdefault(r[1], []).append(r[0])
        cov[r[0]] = r[2 + hb:]
        if hb:
            if not os.path.exists(r[2] + ".bai"):
                die(f"{path}: no {r[2]}.bai (the BAM of {r[0]} must exist and be indexed)")
            bam[r[0]] = r[2]
    return cond, bam, covn, cov
