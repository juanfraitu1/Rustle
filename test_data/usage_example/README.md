# Usage example: four small libraries, reads to differential usage

`run.sh [OUT_DIR] [THREADS]` maps the four libraries, assembles them together and runs the usage tests (1 to 3 minutes).
Expected numbers and the explanation of each step: `docs/WALKTHROUGH.md`, section 2.

| file | content |
|---|---|
| `lung_d1.fq.gz`, `lung_d2.fq.gz` | lower lobe of left lung, donors 1 and 2 (ENCODE ENCSR261GOA, ENCSR986WKB) |
| `atrium_d1.fq.gz`, `atrium_d2.fq.gz` | right cardiac atrium, donors 1 and 2 (ENCODE ENCSR553SVP, ENCSR435UUS) |
| `genome.fa.gz` | CHM13v2.0 chr2:237,800,000-239,300,000 as contig `chr2_part` |

PacBio reads (oriented, primers and tails removed) whose primary alignment on CHM13 lies in that region: 2,941, 909,
1,949 and 715 reads.
