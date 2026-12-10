#!/usr/bin/env python3
"""Names of the reads WITHOUT a second place within W ms of their best, from a BAM's score table (`as_table`).
    untied_names.py BAM.as_table.tsv [W=10] > names.txt      (row 2310: the low end of the transcript counts)"""
import sys
w = float(sys.argv[2]) if len(sys.argv) > 2 else 10
with open(sys.argv[1]) as f:
    b, s = 6, 7          # best_ms, second_ms (src/as_table.rs; the table has a '#' line, no header)
    n = k = 0
    for l in f:
        if l[0] == "#":
            continue
        c = l.rstrip("\n").split("\t"); n += 1
        if c[s] == "NA" or float(c[b]) - float(c[s]) > w:
            k += 1; print(c[0])
print(f"untied_names: {k} of {n} reads kept (no second place within {w:g} ms)", file=sys.stderr)
