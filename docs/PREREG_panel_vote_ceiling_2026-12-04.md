# PREREG row 2100: the ceiling of a vote across separately mapped references (2026-12-04, step 0)

Registered before any count. `bench/o2_truth/own_genome_sim.py panelceil` (self-test passes) on the 17 read tables of
rows 2096-2099 (workspace `r2096_reference_choice`); results in `~/ws/r2100_panel_vote_ceiling`. No new mapping.

## Where the idea comes from
ThesisVault, inspected 2026-12-04 on the user's `/goal`: Guitart 2024 (TBC1D3) and Dishuck 2025 (NPIP) map the reads
SEPARATELY to many haplotype assemblies and compare the primaries across mappings; Nurk 2022 notes that where a read
lands depends on which copies the reference holds. Every other read-placing idea of the vault is closed in the
register (rows 1351-1359, 1648, 1823, 2047, 2051, 2089, 2098). Not tested before: row 2033 put other humans' copies
into ONE reference as extra paths (they attract reads); row 1353 tested a score margin on one reference.

## Why it could work, and what this row is
On the truth by place a primary is wrong only because the reference differs from the individual, and part of that is
specific to one assembly (row 2086: of 28 families failing on some reference, 12 fail on fewer than half). A vote
would place a read where most other assemblies place it, carried over to the target.
This row does NOT build the vote. It counts its ceiling: per target reference, for the same HG002 reads,
- recoverable = the primary is WRONG on the target and RIGHT on more than half of the other 16 references;
- at risk = the primary is RIGHT on the target and WRONG on more than half of the others.
A read counts when at least half of the other references score it. A real vote can do no better than this: it also
needs the others to agree on ONE place and that place to be carried over to the target correctly.

## Seen and unseen
Seen: each reference's share of right primaries, per-family shares per reference (row 2086), every count of rows
2094-2099. Not seen: any cross-tabulation of one read's class across references.

## Bars, on the 8 newer references as targets (the panel is always the other 16)
- V1: recoverable >= 1/3 of the wrong primaries, on >= 6 of 8.
- V2: at risk <= half of recoverable, on >= 6 of 8.
Both hold -> the vote gets its own registered test (place tables between references are built then).
Either fails -> closed with the numbers.
Reported: the same on the 9 development references; the share right if every recoverable read were moved and every
read at risk lost; the reads whose copy the target lacks (absent, off a copy) that are right on most others (what a
"this reference lacks the copy" flag could rest on).

## Prediction
V1 HOLDS (about half of the wrong primaries are right on most other references). V2 HOLDS (few reads are right on one
reference and wrong on most others). CHM13 as a target, reported: little to recover.

## Limits
A ceiling, not a method. The panel holds both haplotypes of each individual, the target's sister haplotype included.
One individual's reads. Needs several assemblies of the same species at analysis time: possible for humans, not for
most apes today.

## Current state (2026-12-04, 31 s)
| target | group | primary right | wrong primaries | recoverable | share | at risk | ceiling: share right | absent or off a copy | of them right on most others |
|---|---|---|---|---|---|---|---|---|---|
| CHM13 | dev | 0.9946 | 597 | 403 | 0.675 | 170 | 0.9964 | 84 | 22 |
| HG00438.maternal | dev | 0.9722 | 1362 | 886 | 0.651 | 48 | 0.9791 | 2023 | 1900 |
| HG00438.paternal | dev | 0.9812 | 2116 | 1584 | 0.749 | 79 | 0.9933 | 214 | 112 |
| HG02257.maternal | dev | 0.9815 | 1988 | 1733 | 0.872 | 210 | 0.9938 | 300 | 168 |
| HG02257.paternal | dev | 0.9872 | 1287 | 934 | 0.726 | 48 | 0.9944 | 289 | 191 |
| HG03516.maternal | dev | 0.9890 | 909 | 741 | 0.815 | 115 | 0.9947 | 304 | 144 |
| HG03516.paternal | dev | 0.9799 | 2240 | 1879 | 0.839 | 130 | 0.9944 | 188 | 85 |
| HG01891.maternal | dev | 0.9907 | 895 | 751 | 0.839 | 203 | 0.9952 | 247 | 124 |
| HG01891.paternal | dev | 0.9853 | 311 | 162 | 0.521 | 36 | 0.9863 | 1462 | 1347 |
| HG00621.maternal | new | 0.9896 | 1072 | 630 | 0.588 | 54 | 0.9943 | 205 | 60 |
| HG00621.paternal | new | 0.9875 | 679 | 244 | 0.359 | 58 | 0.9891 | 750 | 578 |
| HG01106.maternal | new | 0.9918 | 800 | 428 | 0.535 | 128 | 0.9942 | 213 | 106 |
| HG01106.paternal | new | 0.9644 | 2634 | 2462 | 0.935 | 23 | 0.9857 | 1439 | 1307 |
| HG02148.maternal | new | 0.9909 | 946 | 604 | 0.638 | 140 | 0.9947 | 163 | 74 |
| HG02148.paternal | new | 0.9881 | 1292 | 963 | 0.745 | 141 | 0.9948 | 179 | 51 |
| HG03540.maternal | new | 0.9708 | 1948 | 907 | 0.466 | 145 | 0.9770 | 1644 | 1535 |
| HG03540.paternal | new | 0.9923 | 732 | 387 | 0.529 | 325 | 0.9928 | 237 | 111 |

**BOTH HOLD, as predicted.** V1: on 8 of 8 newer targets (and 9 of 9 development ones) at least a third of the wrong
primaries are right on most other references (0.36-0.94). V2: on 7 of 8 the reads at risk are at most half of the
recoverable ones (HG03540 paternal: 325 against 387).
This is a ceiling. A real vote also needs the other references to agree on one place and that place to be carried
over to the target; next = that test as its own row (2101).
