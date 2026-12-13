#!/usr/bin/env python3
"""A junction_test.py result as a count table for usage_test.py: unit = intron at a site, "gene" = the site.
    junction_table.py JX.tsv TABLE.tsv A1,A2 B1,B2      (library names in the order of inc_a, inc_b)
Sites that keep one unit are left out (nothing to compare the intron with). The site total is over the kept units."""
import collections, sys
lines = open(sys.argv[1]).read().splitlines(); h = lines[0].split("\t")
rows = [l.split("\t") for l in lines[1:]]
site = lambda r: "|".join([r[0], r[1], r[4], r[2] if (r[4] == "donor") == (r[1] == "+") else r[3]])
n = collections.Counter(site(r) for r in rows)
with open(sys.argv[2], "w") as f:
    f.write("transcript_id\tgene_id\t" + "\t".join(sys.argv[3].split(",") + sys.argv[4].split(",")) + "\n")
    for r in rows:
        if n[site(r)] >= 2:
            f.write(":".join(r[:5]) + "\t" + site(r) + "\t" + "\t".join(r[h.index("inc_a")].split(",") + r[h.index("inc_b")].split(",")) + "\n")
print(f"junction_table: {sum(n[site(r)] >= 2 for r in rows)} of {len(rows)} units in sites with >= 2 units")
