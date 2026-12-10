# PREREG: time, memory and disk of five assemblers on human libraries at a laptop's thread count (row 2224, 2026-12-08)

User question: does Rustle need a cluster, or can it run on a laptop; compare the five assemblers on human datasets for memory, time
and other aspects of use, as a page of scatterplots and bars. Written before any run.

Workspace `r2224_resource_usage` (`run.sbatch`, `meas.py`, `bambu_meas.R`).

**Data** (`r1880_ranked_vs_rivals/sets.tsv`, all on CHM13): WTC11 r2 (cell line, 2.7 GB BAM, 8.4 M records), A119b (testis, 90 GB,
68 M), HG002 Kinnex (138 GB, 206 M). The BAMs are the ones every earlier comparison used (minimap2 `-N 50 -p 0.1`, secondaries kept).

**Arms**, without annotation, 8 threads each, each pinned to its own 8 cores of one node (`taskset`), all at once:
Rustle `assemble` (the like-for-like arm: BAM to transcripts); Rustle `all` (whole pipeline: assembly, families, o2, flag; shown
apart); StringTie `-L`; IsoQuant `-d pacbio_ccs`; bambu (read classes + one discovery call at its default cut); FLAIR (`bam2bed` +
`collapse`; getting the reads back out of the BAM is measured apart and not counted). Stopped after 23 h.
Each tool reads the BAM through its own link, so no cache beside the real BAM is reused.

**Measures** (`meas.py`): wall time; CPU time; peak of the summed resident memory of the tool's processes, sampled every 2 s (an
upper bound: shared pages count once per process); peak size of the tool's working folder (temporary files + output); exit status.
Also: size on disk of each tool's installation.

**Reading, fixed now.** "Runs on a laptop" for a library = finishes with exit 0, peak memory under 16 GB, under 12 h at 8 threads.
Stated for each tool and library; 32 GB shown as a second line.

**Prediction (mine).** P1 Rustle `assemble` stays under 32 GB on all three and under 16 GB on WTC11 r2. P2 StringTie has the
lowest peak memory and shortest wall time on all three. P3 Rustle `assemble` is faster than IsoQuant and FLAIR on all three.
P4 Rustle `all` does not meet the laptop reading on HG002.

**Limits.** Mapping (minimap2, about 12-16 GB for a human genome index) is not measured: all five need it. Six runs share one node,
so memory bandwidth and the file system are shared; times are a little longer than alone. One run per cell, no repeats. A cluster
node's CPU and local disk are not a laptop's: wall times transfer only roughly, memory and disk transfer well.
