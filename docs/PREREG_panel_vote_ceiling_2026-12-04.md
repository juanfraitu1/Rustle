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
