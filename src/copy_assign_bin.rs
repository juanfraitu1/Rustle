//! De-novo multi-copy family DETECTION + per-read copy ASSIGNMENT CLI.
//!
//! Annotation-free, read-coherence pipeline: scan a region of a coordinate-sorted BAM, assemble de-novo
//! transcripts, detect co-located paralog families, and assign each read — including the hard multimappers
//! minimap2 leaves at MAPQ 0. A family IS one VARIATION GRAPH (copies = PATHS, PSV columns = BUBBLES); each
//! read is THREADED through it and scored to its maximum-likelihood copy-path — by its PSV bases + copy-
//! specific junctions — then significance-gated (assign-or-abstain, never 1/k). `--phase` emits the
//! materialized GFA with the reads threaded through it as walks (the Canzar shared-evidence flip, visualized).
//!
//! Writes `<out>.families.tsv` (per-family roster + two-pass + unique-mapper agreement stats) and
//! `<out>.assignments.tsv` (per-read copy assignment). A `.bai` next to the BAM makes the region read fast.

use anyhow::{Context, Result};
use clap::Parser;
use lru::LruCache;
use rustle::types::{DetHashMap, DetHashSet};
use std::io::Write;
use std::num::NonZeroUsize;
use std::sync::{Arc, Mutex};

use rayon::prelude::*;
use rustle::absent_copy::DnaNeedsRecord;
use rustle::catalog_input::{
    group_families, parse_copies_fa, parse_copies_tsv, parse_family_list, select_families,
    to_colocated, CatalogFamily, SeqIndex,
};
use rustle::copy_assign::copy_assign_pipeline::read_ref_end;
use rustle::copy_assign::em_copy_assign::em_assign_family;
use rustle::copy_assign::{AssignParams, AssignStatus, Assignment};
use rustle::denovo_assemble::longest_orf;
use rustle::denovo_assemble::{
    assemble_gate, assemble_gate_census, pass1_skeletons_widened_compat, reads_in_region,
    tied_secondary_reads_in_region, BamIndexCache, BamRead, PrimaryRead, GATE_MIN_READS,
};
use rustle::denovo_pipeline::{
    catalog_overlaps, detect_and_assign, ColocatedFamily, DenovoConfig, FallbackEdge,
    FamilyAssignment, OverlapKind,
};
use rustle::family_detect::collapse_loci_groups;
use rustle::genome::GenomeIndex;
use rustle::linearize::LinearizeCertificate;
use rustle::read_conflict::{as_evidence, ms_tied, AsEvidence};
use rustle::readonly_copy_number::{chi_h_with_junctions, depth_cn};

/// Read one GTF attribute out of an attribute string (`key "value";`). Used by `--productivity` to recover
/// the family and copy it already wrote, rather than threading them separately.
fn re_attr(attrs: &str, key: &str) -> Option<String> {
    let pat = format!("{key} \"");
    let i = attrs.find(&pat)? + pat.len();
    let j = attrs[i..].find('"')? + i;
    Some(attrs[i..j].to_string())
}

/// One assembled isoform (FLAIR-style intron-chain collapse), kept for the optional `--gtf` emit. `gene_tid`
/// is the locus this isoform collapses into (shared-junction gene); a family copy is its own gene, so a
/// family-copy gene_tid matches a `copy_tid` in the assignment output and is tagged `multicopy` in the GTF.
struct TranscriptRec {
    tid: String,
    gene_tid: String,
    chrom: String,
    start: u64,
    end: u64,
    strand: char,
    introns: Vec<(u64, u64)>,
    n_reads: u32,
}

/// The expensive, independent per-region work (BAM read + `detect_and_assign`, which holds the dominant
/// poasta alignment). Computed possibly in parallel across regions (any contig), then drained SERIALLY in the
/// original region order so `CAFAM` ids and every output row stay byte-identical to the serial sweep.
///
/// The heavy read SEQUENCES (`BamRead`) are dropped inside the worker — the output stage needs only the read
/// NAMES (everything else lives in `fams`) — so collecting all regions' results out-of-order is lightweight.
struct RegionWork {
    contig: String,
    lo: u64,
    hi: u64,
    read_names: Vec<String>,
    /// Primary-alignment MAPQ per read, parallel to `read_names`. Kept (the read sequences are dropped) so the
    /// output stage can compute the tie-break invariance certificate: `mapq > 0` = a unique mapper whose copy
    /// support survives any primary/secondary relabeling. See `anchored_support`.
    read_mapqs: Vec<u8>,
    /// Per-RECORD placement `(ref_start, ref_end, flags)`, parallel to `read_names`, with `flags` bit0 =
    /// secondary and bit1 = supplementary. `read_names` alone names the MOLECULE; this names the
    /// alignment RECORD a family's claim rests on, which is what distinguishes a molecule that SPANS two
    /// loci (one record, claimed by both families) from one placed independently at two disjoint loci
    /// (two records) — the whole of the cross-family reconciliation rule. Kept for the same reason
    /// `read_mapqs` is: the heavy `BamRead` sequences are dropped in the worker.
    read_spans: Vec<(u64, u64, u8)>,
    /// Aligned blocks per record (0-based half-open; `N` closes a block, `D` extends it), parallel to
    /// `read_names`. Kept so the output stage can say whether a read has an aligned BASE inside a copy —
    /// a read spliced OVER a copy is no evidence for it (§6es hygiene; ledger §6cm).
    read_blocks: Vec<Vec<(u64, u64)>>,
    /// Each record's OWN chromosome, parallel to `read_names`. For every region this binary ever swept
    /// before cross-chromosome family support, every record here shares `contig` — so this used to be
    /// redundant with the struct's own `contig` field and nothing read it. A cross-chromosome family's
    /// `RegionWork` pools records from several chromosomes into one work unit, and `contig` (kept for
    /// logging/back-compat) is then just one of them — `xfam_pass1`'s cross-family reconciliation needs
    /// each record's real chromosome, not the work unit's label, so it reads this instead.
    read_chrom: Vec<String>,
    /// Genomic strand per read, parallel to `read_names` — `ts:A` (transcript strand relative to the READ)
    /// flipped by alignment orientation (`BamRead::ts`'s own doc), falling back to the read's own FLAG 0x10
    /// when minimap2 emitted no `ts` (an unspliced read has no junction motif to read it from). Kept for
    /// `--rescue-singletons` (§6hw), whose emitted transcripts otherwise have no strand source of their own
    /// once `BamRead` is dropped.
    read_strand: Vec<char>,
    /// Alignment-score evidence per read, parallel to `read_names`. Reported, never decisive — see
    /// `read_conflict::AsEvidence` for why raw AS is length-confounded and `de` makes the call.
    as_ev: Vec<AsEvidence>,
    n_mapped: usize,
    fams: Vec<FamilyAssignment>,
    fallback: Vec<FallbackEdge>,
    dna_needs: Vec<DnaNeedsRecord>,
    /// Augment-and-linearize certificates (Task 4), one per Stage-2-admitted reference-absent copy:
    /// `(family_id, certificate, (chrom, start, end))`. Empty unless the opt-in is on (`--linearize` or
    /// `--linearize-gate`); written to `<out>.linearize.tsv` (Task 5) when set. Under `--linearize-gate`,
    /// a non-LINEARIZES verdict also demotes that candidate out of `admitted` in `detect_and_assign` (it
    /// appears here as a certificate row but not as an admitted copy).
    linearize_certs: Vec<(String, LinearizeCertificate, (String, u64, u64))>,
    transcripts: Vec<TranscriptRec>, // FLAIR-style isoforms for the --gtf emit (empty unless --gtf)
    /// `--gtf-copy-set`: the primaries the AS-tied gate dropped (unique / clear-best mappers) as
    /// (chrom, start, end, intron chain) — the EVIDENCE that places an isoform at a copy (§6hn)
    uniq_reads: Vec<(String, u64, u64, Vec<(u64, u64)>)>,
    /// O3: this family's raw (uncorrected) missing-copy pair statistics. Empty unless `--flag-missing-copies`.
    o3_raw_pairs: Vec<rustle::missing_copy::missing_copy_flag_pass::RawPair>,
    /// O3: candidate orphan-read loci outside every unit of this family. Empty unless `--flag-missing-copies`.
    o3_orphan_loci: Vec<rustle::missing_copy::missing_copy_flag_pass::OrphanLocus>,
    /// Read-seeded copy discovery: candidate new copies clustered from AS-tied reads' out-of-catalog
    /// placements. Empty unless `--discover-copies`. Report only (Task 4 drains this to
    /// `<out>.discovered_copies.tsv`) -- never feeds back into this run's own catalog or assignments.
    discovered: Vec<rustle::copy_graph::copy_discovery::DiscoveredCopy>,
    /// `--union-certificate`: what the union pass did in this region (its side-file rows + counts). Default
    /// (empty) unless the flag is on -- the pass runs INSIDE the worker because it needs the read sequences.
    union: rustle::denovo_pipeline::UnionSummary,
    /// `RUSTLE_READTHROUGH_JUNCTIONS`: this region's flagged junctions and pool removals. Default (empty,
    /// `rule` = `None`) unless the knob is set.
    readthrough: rustle::denovo_assemble::ReadthroughFlags,
    /// `--polish-tss`: this region's 5'-end evidence (`None` unless the option is on).
    tss: Option<rustle::denovo_assemble::TssEvidence>,
    /// `--bridge-regroup`: this region's read evidence (`None` unless the option is on).
    bridge: Option<rustle::bridge_regroup::BridgeEvidence>,
}

#[derive(Parser, Debug)]
#[command(
    name = "copy_assign",
    about = "De-novo multi-copy family detection + per-read copy assignment (PSV + copy-specific junctions)"
)]
struct Args {
    /// Coordinate-sorted BAM (a `.bai` next to it enables the fast indexed region query).
    #[arg(long)]
    bam: String,
    /// Genome FASTA (with a `.fai` so only the needed contig is loaded).
    #[arg(long)]
    fasta: String,
    /// A single region to scan as `chrom:start-end`.
    #[arg(long)]
    region: Option<String>,
    /// A regions FILE (one `chrom:start-end` per line; extra whitespace-separated columns ignored) for a
    /// genome-wide sweep. Regions are grouped by contig so each contig is loaded ONCE.
    #[arg(long)]
    regions: Option<String>,
    /// §6zb: sweep EVERY contig with mapped reads (from the BAM index), each as one region, in one process —
    /// meant for `--assemble-only`, whose streaming pass-1 keeps memory at O(distinct chains) per contig, so
    /// no batching script is needed. Mutually exclusive with `--region`/`--regions`.
    #[arg(long, default_value_t = false)]
    genome_wide: bool,
    /// §6zb: force the historical read-materialising path under `--assemble-only` (every record kept as
    /// `PrimaryRead` + `BamRead`, the O2 AS-tied gate run). Same transcripts; the only output difference is
    /// the O2-only `matched_reads` attribute (tied reads per transcript), which the streaming path reports as
    /// 0 because it never evaluates ties. Costs ~2.4 GB per million records and ~4× the wall time.
    #[arg(long, default_value_t = false)]
    materialize_reads: bool,
    /// Output prefix; writes `<out>.families.tsv` and `<out>.assignments.tsv`.
    #[arg(long)]
    out: String,
    /// ⭐ §6m5 / PREREG `docs/archive/2026-09/PREREG_assembler_widening_2026-09-18.md`: READ-ISOFORM WIDENING for the
    /// `--gtf` assembly. The assembler groups reads by EXACT intron chain and filters on that chain's own
    /// read count, so a junction carried by many reads spread over many chains produces no surviving group
    /// and the junction disappears (measured on NPIP: dropped junctions have a median largest-chain of 2
    /// reads vs 32 for kept ones; five dropped junctions carry 255-287 reads over 117-134 chains). With
    /// `k > 0` a chain is ALSO admitted when every one of its junctions has >= k reads supporting it,
    /// counted per junction over all spliced reads in the region. Chains are never concatenated. Port of
    /// `shared_definition::widen_with_read_isoforms`, which ships at k=5. **Default 0 = OFF, byte-identical.**
    #[arg(long, default_value_t = 0)]
    read_isoform_k: u32,

    /// COMPATIBLE-READ SUPPORT for the `--gtf` / `--assemble-only` assembly
    /// (`docs/archive/2026-11/LEDGER_O1.md:3055 (PREREG_assembler_compatible_support_2026-10-11.md)`). Reads are grouped by EXACT intron chain and a chain is
    /// admitted at `>= 2` reads, so the truncated reads of one isoform (each its own sub-chain) never pool. With this flag a
    /// chain short of the floor is also admitted when every one of its junctions is carried by enough reads COMPATIBLE
    /// with it: reads whose chain is a contiguous sub-chain of it and that stay inside its exons around that sub-chain.
    /// Only chains some read carries are candidates (no junctions are combined). **Default off = byte-identical.**
    #[arg(long, default_value_t = false)]
    compat_support: bool,

    /// DIRECT TRANSFRAGS, no network flow (`docs/archive/2026-11/LEDGER_O1.md:3131 (PREREG_direct_transfrags_2026-10-11.md)`). Each exact intron-chain group is
    /// a transfrag; a transfrag contained in a longer one (contiguous sub-chain, reads inside its exons) transfers its reads
    /// to the maximal transfrags containing it, split by their own reads, and only maximal transfrags whose abundance reaches
    /// the read floor become transcripts. Exclusive with `--compat-support`. **Default off = byte-identical.**
    #[arg(long, default_value_t = false, conflicts_with = "compat_support")]
    direct_transfrags: bool,

    /// DIRECT TRANSFRAGS + EXACT CHAINS (`docs/archive/2026-11/LEDGER_O1.md:3196 (PREREG_direct_transfrags_union_2026-10-11.md)`): every chain the default admits
    /// (identical reads at the floor) plus every maximal transfrag `--direct-transfrags` admits; a contained chain with its own
    /// reads is kept. Exclusive with `--compat-support` and `--direct-transfrags`. **Default off = byte-identical.**
    #[arg(long, default_value_t = false, conflicts_with_all = ["compat_support", "direct_transfrags"])]
    direct_transfrags_union: bool,

    /// How the reads of a transfrag contained in longer ones are credited under `--direct-transfrags` /
    /// `--direct-transfrags-union`: `split` (default) in proportion to the containers' own reads; `full` gives every
    /// container all of them (admission only), so a fragment can support each isoform it fits; `best` gives them ALL to ONE
    /// container (the fewest exonic bp, then the most own reads), as FLAIR's re-alignment gives each read one isoform
    /// (`docs/archive/2026-11/LEDGER_GENERAL.md:511 (PENDING_2026-10-11.md)`).
    #[arg(long, default_value = "split", value_parser = ["split", "full", "best"])]
    transfer_credit: String,

    /// FLAIR `--check_splice`, opt-in: a spliced read supports nothing unless, at every junction, at least 4 of the 6 exonic
    /// bases around it are aligned and no insertion over 3 bp sits among them. Streaming `--assemble-only` path only.
    #[arg(long)]
    check_splice: bool,

    /// The end condition of FLAIR's `--stringent` (25 bp there), opt-in: a spliced read supports nothing unless its first and
    /// last exons each span at least this many bp. 0 (default) = off. Streaming `--assemble-only` path only.
    #[arg(long, default_value_t = 0)]
    terminal_exon_anchor: u64,

    /// StringTie's greedy back / forward extension without flow, opt-in: every admitted chain is ALSO emitted extended,
    /// one junction at a time, along the junction pair the most reads link (at least the read floor), to an observed read
    /// start / end (`docs/archive/2026-11/LEDGER_GENERAL.md:511 (PENDING_2026-10-11.md)`).
    #[arg(long)]
    extend_transfrags: bool,

    /// Transcript ends from more reads, opt-in: a chain's start / end also count the reads that share its first / last
    /// junctions and fit inside it (as a splice graph's first / last exon spans every read through it).
    #[arg(long)]
    transfer_ends: bool,

    /// READ-LEVEL JUNCTION SNAP, opt-in: before reads are grouped by chain, a junction moves onto the junction within this many bp
    /// (at both donor and acceptor) that more reads carry, if at least 2 do. 0 (default) = off, byte-identical.
    #[arg(long, default_value_t = 0)]
    read_junction_snap: u64,

    /// Read floor for SPLICED intron chains in pass 1 (1 admits single-read chains, FLAIR-like). 0 (default) = the built-in
    /// floor (2), byte-identical; unspliced reads always keep the built-in floor.
    #[arg(long, default_value_t = 0)]
    min_chain_reads: u32,

    /// ⭐ ASSEMBLER-ONLY MODE (§6p6). Skip family detection, homology refinement and copy assignment
    /// entirely, and run ONLY the assembly path: reads -> intron-chain skeletons -> `assemble_gate` ->
    /// `collapse_loci_groups` -> GTF. This is the "define loci and cluster isoforms into transcripts"
    /// product, with none of the all-vs-all comparison work.
    ///
    /// It implies `--gtf` (the assembly IS the output) and leaves `<out>.families.tsv` /
    /// `<out>.assignments.tsv` empty by construction — there is no assignment in this mode, and an empty
    /// file is the honest record of that rather than a missing one.
    ///
    /// Composes with the assembly knobs: `--read-isoform-k`, `RUSTLE_JUNCTION_MAJORITY` (default ON since
    /// 2026-09-21; `=0` restores the old strict-canonicity behaviour), `RUSTLE_GTF_SECONDARY`,
    /// `RUSTLE_GATE_CENSUS`, and `RUSTLE_READTHROUGH_JUNCTIONS=off|r|rq1|r2|r3|list:<path>` (opt-in, unset/`off`
    /// byte-identical; `docs/archive/2026-09/PREREG_readthrough_ends_representatives_2026-09-25.md`): per region (= per contig under
    /// `--genome-wide`), junctions whose donor's transcripts mostly end inside the intron (`U >= 20*S`; `rq1` also
    /// needs B's own start cluster and first exon, `3*V1 >= 5*S`) are flagged from the primary reads, and every pool
    /// alignment carrying one leaves before pass 1; writes `<out>.readthrough_junctions.tsv` + `params.tsv` rows
    /// (`RUSTLE_READTHROUGH_JUNCTIONS_ALL=1` adds `<out>.readthrough_junctions.all.tsv`, every junction with S >= 2).
    /// `r2` (the v2 rule): `r`'s junctions minus alternative last exons (`2*L >= S` and `3*V1 < 5*S`, L = the reads
    /// whose last splice is J), plus own-promoter junctions (`U >= S` and `V1 >= 4*S`); its TSVs add `L` and `tier`.
    /// `r3` (the v3 rule): `r2` whose own-promoter tier also needs `V1 > N_span` (N_span = the spliced primaries from
    /// upstream of J's donor to beyond its acceptor, J's reads included); its TSVs add `L`, `tier` and `N`.
    /// `list:<path>` (the prereg's NULL arm) flags the junctions listed in a TSV instead (header naming contig|chrom,
    /// donor|intron_start_1b, acceptor|intron_end_1b, strand; 1-based inclusive intron: the scorer's
    /// `readthrough_eval.py null` list or an arm's own `<out>.readthrough_junctions.tsv`), same removal and outputs
    /// (`rule` = `list`).
    #[arg(long, default_value_t = false)]
    assemble_only: bool,

    /// ⭐ §6za JUNCTION MODE for the `--assemble-only` transcript product
    /// (`docs/archive/2026-09/PREREG_assembly_precision_levers_2026-09-23.md`): `strict` = every junction of a transcript
    /// must be canonical (GT-AG / GC-AG / AT-AC) on one strand; `majority` = the §6m8 family-recovery rule
    /// that tolerates a minority of short non-canonical junctions when a canonical majority fixes the
    /// strand. The majority rule was adopted for FAMILY recovery (NPIPB12); measured on the transcript
    /// product it admits chains that are annotation-exact at 1.2% (human chr20-22, 9.7% of the output)
    /// and 0.0% (gorilla NC_073244.2), against 16-37% for the rest (register 1069). Default `strict`
    /// under `--assemble-only`; ignored otherwise (the family paths keep `RUSTLE_JUNCTION_MAJORITY`'s
    /// default). An explicit `RUSTLE_JUNCTION_MAJORITY` in the environment always wins.
    #[arg(long, default_value = "strict")]
    assembly_junctions: String,

    /// ⭐ ASSEMBLY POLISH (§6p8). Post-assembly precision filters over the emitted GTF, using only the
    /// `reads "N"` attribute — no reference and no annotation, so this is legal in de novo mode.
    ///
    /// * `none` (default) — byte-identical to the unfiltered emit.
    /// * `mono` — the MONO-EXONIC SUPPORT FLOOR. A single-exon transcript carries no junction evidence at
    ///   all, so it must reach the upper quartile of the multi-exon read support in the same run
    ///   (`--polish-mono-quantile`). Self-tuning: the threshold is read off this run's own distribution.
    ///   Measured cost on chr20 and held-out chr11: **zero matching intron chains, zero sensitivity**;
    ///   gain: transcript precision 35.6 → 43.6 (chr20) and 34.8 → 41.5 (chr11).
    /// * `full` — `mono` plus the SUPPORT-AWARE ISM COLLAPSE: drop a transcript whose intron chain is a
    ///   contiguous sub-chain of another's on the same contig/strand, unless it carries at least as much
    ///   read support as its container. Adds ~6 more precision points but costs chains (345 → 337 on
    ///   chr20, 715 → 690 on chr11), so it is a deliberate recall/precision trade, not a free win.
    #[arg(long, default_value = "none", value_parser = ["none", "mono", "full"])]
    assembly_polish: String,

    /// Quantile of the multi-exon `reads` distribution used as the mono-exonic support floor under
    /// `--assembly-polish`. 0.75 reproduces the validated setting.
    #[arg(long, default_value_t = 0.75)]
    polish_mono_quantile: f64,

    /// §6q2 3'-ANCHORED ISM for `--assembly-polish full`. Collapse a sub-chain fragment ONLY when it
    /// shares the container's 3' end — i.e. its chain is a suffix of the container's on `+` and a prefix
    /// on `-`. §6p4 localised the artifact as 5' truncation specifically (TBC1D3's 5'UTR 75.3% covered
    /// against 100% of its 3'UTR), so a fragment that is 3'-anchored is the truncation signature, while a
    /// fragment sitting in the middle of a chain, or sharing only the 5' end, is a distinct short isoform
    /// the collapse should not absorb.
    ///
    /// ⛔**REFUTED as a default (register row 861):** 19-21 of 30 cells against 28/30 with the
    /// unrestricted collapse. Mid-chain and 5'-anchored fragments are junk at a similar rate to
    /// 3'-anchored ones, so restricting the collapse to the truncation signature keeps the rest.
    #[arg(long, default_value_t = false)]
    polish_ism_3p: bool,

    /// ⭐ §6q6 FUZZY JUNCTION TOLERANCE for `--assembly-polish` — the mechanism `isoseq collapse` calls
    /// `--max-fuzzy-junction` (its default is 5). Two intron chains count as the SAME chain when they have
    /// the same number of junctions and every corresponding donor/acceptor is within N bp.
    ///
    /// ⛔**REFUTED as a default at isoseq's own setting (register row 866).** 0 and 2 bp are 28/30 cells
    /// against StringTie; **5 bp collapses to 15/30, costing 81 matching intron chains** over six
    /// chromosomes for +0.24 points of transcript precision. Our pass-1 already enforces canonical GT-AG
    /// motifs, so a sub-5 bp junction difference that survives into our GTF is a real tandem splice site
    /// rather than alignment noise — on chr20 the modal offset among the pairs 5 bp merges is **3 bp, the
    /// NAGNAG signature** — and the merge deletes whichever variant has less read support, which is not
    /// always the annotated one. `isoseq collapse` needs the tolerance because it collapses raw
    /// alignments without a motif constraint; we do not.
    ///
    /// Duplicates are merged into the best-supported member, whose `reads` attribute is left untouched
    /// (the polish never rewrites support, only removes rows). By default the tolerance applies ONLY to
    /// that near-duplicate merge; `--polish-fuzzy-ism` extends it to the ISM sub-chain test as well.
    #[arg(long, default_value_t = 0)]
    polish_fuzzy_junction: i64,

    /// Extend `--polish-fuzzy-junction` to the ISM sub-chain containment test, which is what `isoseq
    /// collapse` does. Measured as a near no-op on top of the merge — the two halves cost the same
    /// (register row 866), so the damage is the merge itself, not the containment test.
    #[arg(long, default_value_t = false)]
    polish_fuzzy_ism: bool,

    /// JUNCTION SNAP for `--assembly-polish`, the fuzzy-junction merge that keeps real splice sites. It runs per
    /// contig on the polish INPUT, before every polish step (so `--polish-fuzzy-junction`, ISM, the floors, the
    /// fraction and retained-intron rules and `--polish-tss` all see the snapped set). Two junctions K and J are a
    /// near pair when they sit in the same locus (`gene_id`) on the same strand with |Δdonor| <= 10 and
    /// |Δacceptor| <= 10 bp (the `--polish-subchain` tolerance). A snap re-places K onto J in every transcript of that
    /// locus that carries K, unless the move would empty an exon. Transcripts that end up with the same
    /// (contig, strand, intron chain) then collapse into the member with the most reads (ties: first `transcript_id`
    /// in byte order). That member keeps its id and exon ends, takes the SUM of the reads (pass 1 gives every read
    /// to one chain, so TPM stays normalised) and gets `snapped_from "<ids>"`. A surviving transcript whose own
    /// exons moved gets `snapped "1"`.
    ///
    /// * `off` (default): byte-identical to a run without this flag.
    /// * `equiv`: K is snapped only when it is SEQUENCE-EQUIVALENT to J (the same shift s on both sides, the s
    ///   moved bases a direct repeat, so the spliced sequence is identical). The representative J is the canonical
    ///   class first (GT-AG > GC-AG > AT-AC > other), then pooled read support, then leftmost. Under the default
    ///   `--assembly-junctions strict` this never fires: on the three dev contigs 0 near pairs are equivalent,
    ///   because the equivalent position is non-canonical and pass 1 already rejects it. It can act only on
    ///   `majority` output (not measured).
    /// * `reads`: the READ-EQUIVALENT snap (a SEQUENCE-EQUIVALENT pair is still snapped as under `equiv`, with no read test, and counted in `polish_junction_snap_equivalent`; under `strict` that never fires). Unlike
    ///   `equiv`, it CHANGES the spliced sequence by the shift: it is the reads, not the sequence, that fail to tell
    ///   K from J. Take J in order of pooled support (the summed `reads` of the
    ///   contig's transcripts carrying it, per strand), then canonical class, then leftmost. K is snapped onto J
    ///   when support(J) >= support(K), fewer than 2 (the pass-1 read floor) of K's own reads PROVE K, and at least 2
    ///   of J's reads prove J. A read proves its junction X against a partner Y when its own bases (+-25 bp around
    ///   the junction point in the read, StringTie's long-read `sserror`) align with strictly fewer edits to the
    ///   spliced reference at X than at Y (+-40 bp windows, HW infix edit distance). Evidence comes from primary
    ///   records (`-F 2308`) carrying X exactly, at most 400 per junction in BAM order, re-read in one indexed pass
    ///   per contig over the span of its near pairs (needs the `.bai`). K needs at least one such read. A snapped
    ///   junction never absorbs, and a junction that absorbed one is never snapped. No support ratio is used.
    ///
    /// ⚠ Designed on the three dev contigs only (fj_design, in-sample). There, `reads` left gffcompare's matching
    /// intron chains unchanged on human chr20 and chr16 (+0/-0). On gorilla NC_073244.2 the count was unchanged too,
    /// but one reference chain was swapped for another (+1/-1): all 10 reads of that annotated GT donor align
    /// better at the GC donor 4 bp upstream. `j` fell by 8 / 34 / 12 and precision rose by 0.04 / 0.36 / 0.03 pt.
    /// Every support-ratio merge measured there costs chains, which is why none is offered. Cost: the BAM re-read
    /// around near pairs took dev wall time 5.4 -> 14.9 s (chr20) and 11.6 -> 22.3 s (chr16). Writes `params.tsv`
    /// rows and one log line per contig only when not `off`. Driver: `RUSTLE_POLISH_JUNCTION_SNAP`.
    #[arg(long, default_value = "off", value_parser = ["off", "equiv", "reads"])]
    polish_junction_snap: String,

    /// ⭐ §6r5 TPM IN THE GTF. Add `cov` and `TPM` to every transcript line, from the `reads` support the
    /// assembler already records. **Count-based, NOT length-normalised**: a long read is one molecule, so
    /// `TPM_i = reads_i / sum(reads) * 1e6`. Measured on chr20 against StringTie's own TPM over the 507
    /// intron chains both tools call: count-based **rho 0.879**, length-normalised only **0.714** — so the
    /// short-read convention is the wrong one here and is not offered. Against FLAIR's isoform counts,
    /// rho 0.755 (388 shared chains). `cov` is reads per kb of spliced length, for orientation only.
    ///
    /// Default off: with it unset the GTF is byte-identical to a run without this flag.
    #[arg(long, default_value_t = false)]
    gtf_tpm: bool,

    /// ⭐ RG3 REGROUP AFTER POLISH (`docs/archive/2026-09/PREREG_locus_representatives_2026-09-26.md` §2.1; reference
    /// implementation `rg3.py` ec17e540, to which the GTF is byte-identical on the dev contigs). A `gene_id`
    /// is the assembler's PRE-polish shared-junction component, named after its representative's non-unique
    /// base tid. The polish can leave one holding transcripts that no longer belong together: a GHOST (the
    /// only bridging transcript of a readthrough-fused pair was dropped, so two genes keep one name) or a
    /// COLLISION (two pre-polish components whose representatives share `DN_<chrom>_<start>_<n_exon>`).
    /// After every polish step, re-derive the grouping from the SURVIVING transcripts: the pieces of a
    /// `gene_id` are the connected components of its transcripts under "same contig, same strand, >= 1
    /// shared exonic base" (a shared junction implies a shared donor base, so this adjacency contains the
    /// assembler's; shifted junctions never split a gene; a mono-exonic transcript joins whatever it
    /// overlaps). It can only split. The piece whose representative (max reads, then span, then earliest
    /// transcript line) is best keeps the name; the others become `<gene_id>.rg<k>`, k = 2.. in
    /// representative-line order. Only the `gene_id` attribute of the relabelled transcripts' lines changes:
    /// no line is added, removed or reordered, intron chains are invariant. Dev (chr16 / chr20 / gorilla
    /// NC_073244.2, BASE): 19 / 10 / 4 gene_ids split, +19 / +10 / +4 loci, 171 / 30 / 12 transcripts
    /// relabelled; NPIPB2 and NPIPB6 emerge from GSPT1~NPIPB2 and NPIPB6~EIF3CL. Writes `params.tsv` rows
    /// and one log line only when set; default off = byte-identical products. Driver: `RUSTLE_GTF_REGROUP=1`.
    #[arg(long, default_value_t = false)]
    gtf_regroup: bool,

    /// ⭐ BRIDGE-AWARE REGROUPING (`family::bridge_regroup`, the port of the frozen `bench/f1_bridge.py` 37ee8e77
    /// and `f1v2.py` b4e788ad, byte-identical to them on their held-out inputs). A BRIDGE is a transcript whose intron
    /// J is the only link between the other transcripts of its `gene_id` upstream and downstream of J, when the
    /// upstream side has a PAS-proven 3' cluster of reads ending inside J's intron (`--polish-tes`'s cluster rule) and
    /// the downstream side reads starting inside it at their own promoter (the readthrough filter's V1 >= 1).
    /// `f1`: every bridge (`docs/archive/2026-09/PREREG_f1_bridge_locus_2026-09-28.md`: EFFECTIVE on gorilla, ~40 annotated genes cut
    /// per sample, fails on human A119b). `f1v2`: only bridges carrying fewer reads than EACH side they separate,
    /// share < 1/2 (`docs/archive/2026-09/PREREG_f1v2_readshare_2026-09-29.md`: EFFECTIVE on both human libraries). The other
    /// transcripts of a bridged `gene_id` split into exon-overlap pieces named as `--gtf-regroup` names them (so it
    /// replaces `--gtf-regroup`, and the two are exclusive); bridges become `<gene_id>.fus<k>` with `fusion_of` /
    /// `fusion_junction` attributes. Runs LAST, on the final lines; no line added, removed or moved, chains unchanged.
    /// Writes `<out>.families.gtf` (the GTF without the bridges: the families input), `<out>.bridge_junctions.tsv`
    /// (every structural junction with its evidence), `<out>.bridges.tsv` (f1v2: each bridge's reads and decision)
    /// and `params.tsv` rows. Needs `--assemble-only` and one region per contig.
    /// **Default `f1v2` under `--assemble-only`** (2026-09-29, the user's decision on the F1v2 held-out Outcome and
    /// its family-level side result, `docs/archive/2026-09/PREREG_o1_cover_growth_2026-09-29.md` Outcome); `--bridge-regroup off`
    /// restores the 2026-09-25 products byte for byte (no families GTF, no side tables, no `params.tsv` rows).
    /// Outside `--assemble-only`, or with `--families`, the default is off and an explicit arm is refused.
    /// `f1units` (OPT-IN, `docs/archive/2026-09/PREREG_container_units_v2_dev_2026-09-30.md` Part C): F1's bridge junctions with NO
    /// read-share rule, and instead of leaving each bridge transcript T out of the families input it is REPLACED there
    /// by its UNITS `<T>.U1 ..` (the exon runs between its bridge introns, in transcription order, T's `reads`, the
    /// attributes `fusion_of` / `fusion_unit` / `fusion_junction` / `fusion_locus` / `fusion_gene` / `fusion_detector` /
    /// `fusion_evidence`); the gene_ids of the families input are re-derived with the assembler's own junction-sharing
    /// locus rule inside the input gene_ids that hold a unit (single-exon units attached by exon overlap, names
    /// `<g>` / `<g>.nat<k>`) and stay RG3's elsewhere. `<out>.gtf` is exactly what `f1` writes: the transcripts that were cut
    /// stay whole there and are the only ones tagged `fusion_of` / `fusion_junction`. `<out>.families.gtf` holds the units;
    /// `<out>.bridge_units.tsv` lists them. Read the families with `mcl_families --emit-relations`.
    /// Driver: `RUSTLE_BRIDGE_REGROUP=off|f1|f1v2|f1units` (unset = f1v2).
    #[arg(long, value_parser = ["off", "f1", "f1v2", "f1units"])]
    bridge_regroup: Option<String>,

    /// `--bridge-regroup f1units` only: the transcripts to cut into units and where, read from this tab-separated file
    /// (header with a `tid` and a `junctions` column; `S-E` or `CONTIG:S-E:STRAND` introns, `,` or `;` separated; `#`
    /// lines skipped) instead of from F1's read evidence, which is then not consulted at all (no `bridge_junctions.tsv`,
    /// no evidence pass). The pluggable detector: in GUIDED mode annotation overlap, `bench/units_from_annotation.py`.
    /// Every listed intron must be an intron of its transcript in the assembled GTF and the list must name at least one
    /// of its transcripts. A list with no transcript row is an error (a sample with no annotated fusion: run without the
    /// flag). The units' detector is `list:<file name>`. Driver: `RUSTLE_BRIDGE_UNITS_LIST`.
    #[arg(long)]
    bridge_units_list: Option<String>,

    /// §6r2 ABSOLUTE FLOOR EXEMPTION for `--polish-isoform-fraction`: never drop a transcript carrying at
    /// least this many reads for being a minor fraction of its locus. Distinct from
    /// `--polish-fraction-exempt`, whose bar is the run's `--polish-mono-quantile` of multi-exon support
    /// (≈12 reads on a deep library) and which therefore recovers nothing here. 0 = off.
    #[arg(long, default_value_t = 0)]
    polish_fraction_min_reads: u64,

    /// ⭐ §6za RETAINED-INTRON FILTER for `--assembly-polish` (`docs/archive/2026-09/PREREG_assembly_precision_levers_2026-09-23.md`).
    /// Drop a transcript when a junction of ANOTHER transcript at its locus (same `gene_id`, same strand)
    /// lies strictly inside one of its exons and that junction's support — the reads of every surviving
    /// transcript at the locus that carries it — is at least this many times the transcript's own reads.
    /// The simulation of r1070 showed the aligner reading through a short exon consistently across the
    /// reads of one molecule, which yields exactly such a chain at ≥ 2 reads; genuine retained-intron
    /// isoforms carry a substantial share of their locus and survive at a high ratio. Reads-only, so legal
    /// de novo. Held-out gorilla at 10: intron-chain precision 33.1 → 34.3, matching chains −0.42%, the
    /// dropped set 3.4% annotation-exact against 34.2% for the kept set. **Default 10 (2026-09-23,
    /// user's call)**; 0 = off (the pre-2026-09-23 output).
    #[arg(long, default_value_t = 10.0)]
    polish_retained_ratio: f64,

    /// ⭐ §6q4 FRACTION EXEMPTION for `--assembly-polish`. Exempt a transcript from
    /// `--polish-isoform-fraction` when its OWN read support reaches the run's `--polish-mono-quantile`
    /// level of multi-exon support. The fraction test is purely relative, so at a deep locus it discards
    /// isoforms that carry plenty of absolute evidence merely because the dominant isoform is deeper
    /// still; the exemption makes the filter say "a minor flow AND thinly supported" instead of "a minor
    /// flow". It reuses the existing quantile, so it adds no new constant.
    #[arg(long, default_value_t = false)]
    polish_fraction_exempt: bool,

    /// ⭐ §6q3 ISM SUPPORT RATIO for `--assembly-polish full`. Keep a sub-chain fragment when its read
    /// support reaches this fraction of its container's. 1.0 (the default) demands parity; a genuine
    /// shorter isoform typically carries a substantial share of its locus, while a 5'-truncation artifact
    /// carries a small one, so the ratio separates them **independently of library depth** — unlike
    /// `--polish-ism-escape`, whose absolute bar rises with coverage.
    #[arg(long, default_value_t = 1.0)]
    polish_ism_ratio: f64,

    /// READ RATIO FOR SUB-CHAINS CUT AT THE 3' SIDE ONLY, in the sub-chain collapse of `--assembly-polish full` (register
    /// 1843, opt-in; negative = off = the default). A multi-exon transcript is 3'-only when its chain is a contiguous part of
    /// a longer chain of its contig and strand and NO such container has introns upstream of its first intron (5' by the
    /// strand): it only ends early. For such a transcript the collapse uses this ratio in place of `--polish-ism-ratio`
    /// (0 = spared outright). Chains cut at the 5' side or at both sides are judged as before. Unlike `--polish-ism-3p` it
    /// does not spare pieces from the middle of a chain. Not applied under `--polish-fuzzy-ism`.
    #[arg(long, default_value_t = -1.0, allow_negative_numbers = true)]
    polish_ism_ratio_3p: f64,

    /// §6q1 ISM ABSOLUTE ESCAPE for `--assembly-polish full`. Keep a sub-chain fragment when its own read
    /// support reaches the run's `--polish-mono-quantile` level of multi-exon support, even if its
    /// container is deeper still. The ISM collapse gets harsher as coverage grows, and the deepest
    /// chromosome measured (chr5, 519,887 records) is the only one where it pushes matching intron chains
    /// below StringTie's (473 vs 476).
    ///
    /// ⚠**Not a good default, and measured as such (register row 858):** turning it on recovers chr5's
    /// chains (473 → 476, a tie) but costs chr11 its precision lead (50.3 → 49.9 intron-chain, 50.1 → 49.7
    /// transcript), for a net 27/30 against 28/30 with it off. It is a deliberate recall/precision dial
    /// with both endpoints measured, not an improvement. Reuses the existing quantile, so it adds no new
    /// constant.
    #[arg(long, default_value_t = false)]
    polish_ism_escape: bool,

    /// ⭐ §6q0 SHADOW RULE for `--assembly-polish`: a single-exon transcript that lies in a spliced gene's
    /// shadow is that gene's unspliced, intronic or antisense signal, not an independent single-exon gene.
    /// Unlike the ISM host rule it needs neither containment nor a support test. Drop a single-exon
    /// transcript when it
    ///   * overlaps any EXON of a multi-exon transcript, on EITHER strand (a mono read pile has no splice
    ///     motif, so its strand label carries no evidence and antisense overlap is not informative of
    ///     independence), or
    ///   * overlaps the SPAN of a multi-exon transcript on the SAME strand (its own gene's introns).
    ///
    /// Measured on chr20 (development): of 175 single-exon predictions that match no reference transcript
    /// it removes a large share, and of the single-exon predictions that survive the read floor AND match
    /// a reference transcript it removes **none** — the one chr20 survivor has only an anti-strand SPAN
    /// overlap, which is deliberately not a criterion.
    #[arg(long, default_value_t = false)]
    polish_mono_shadow: bool,

    /// SUPPORT TEST for `--polish-mono-shadow`, opt-in (r1801): a single-exon transcript in a shadow is kept when its
    /// reads are at least this many times those of the best-supported multi-exon transcript shadowing it (taken
    /// over the merged overlapping exons / spans). Without it a 2-read spliced artefact removes the unspliced
    /// transcript it lies in (the unspliced SIRV spike-ins: 4 of 15 lost). 0 (default) = no support test,
    /// byte-identical.
    #[arg(long, default_value_t = 0.0)]
    polish_mono_shadow_ratio: f64,

    /// PAIRING for `--polish-mono-shadow`, opt-in (row 1897): the shadow drops a single-exon transcript only when it
    /// overlaps an EXON of a multi-exon transcript on ITS OWN strand, i.e. when it can be a piece of that transcript
    /// (a 3' fragment, an exon body, unspliced precursor across an exon end). A single-exon transcript that lies wholly in
    /// an intron of its strand's gene, or that only an opposite-strand gene covers, is kept. Row 1897: those match
    /// annotated single-exon genes 6-43% of the time on four real libraries against 1.5-3.7% for the pieces, and still
    /// less often than the single-exon transcripts the default keeps: a recall option, off by default, byte-identical off.
    #[arg(long, default_value_t = false)]
    polish_mono_shadow_spare: bool,

    /// DEAD SHADOW for `--polish-mono-shadow`, opt-in (row 2378): after the last polish step, a single-exon transcript
    /// the shadow rule dropped is kept when no multi-exon transcript that SURVIVED the polish shadows it (the one that
    /// did was dropped by the isoform-fraction or retained-intron step). It does not pass the isoform-fraction step
    /// again; the internal-priming rule still sees it. Off by default, byte-identical off.
    #[arg(long, default_value_t = false)]
    polish_mono_shadow_dead: bool,

    /// PAIRING TAG, opt-in (row 1897): every multi-exon transcript gets `frag3_models "N"; frag3_reads "R";` when N
    /// single-exon transcripts dropped by the polish (R reads together) lie inside its last exon with their
    /// 3' end within 50 bp of its own: the 3' fragments of that transcript. An attribute only; no transcript changes.
    #[arg(long, default_value_t = false)]
    polish_mono_pair: bool,

    /// SPLICED SHARE for `--assembly-polish`, opt-in (r1801): before every polish step, drop a multi-exon transcript
    /// when one of its introns is spliced by less than this share of the primary reads that reach across it
    /// (spliced / (spliced + through); through = a primary read aligned across the whole intron with 10 bp to
    /// spare on both sides, no N and no deletion >= 20 bp inside; every BAM record counts, coordinate duplicates
    /// too). An intron no primary read splices gives no verdict. Removes full-length reads with an internal
    /// deletion read as an intron (unspliced SIRV spike-ins: 3 reads splice, 1,500 read through). Needs the
    /// indexed `--bam`. 0 (default) = off, byte-identical.
    #[arg(long, default_value_t = 0.0)]
    polish_spliced_share: f64,
    /// POLISH REASONS, opt-in (2026-11-24): write one row per transcript that the polishing removed, with the rule that
    /// removed it, to this file: `transcript  contig  strand  exons  reads  rule`. `exons` = 1-based closed `a-b,a-b`, as
    /// the transcript stood when the rules ran (after --polish-junction-snap). Rules: `spliced_share`, the steps of the
    /// drop set (`fuzzy`, `ism`, `ism_mono`, `floor`, `shadow`, `frac`, `ret`), `mono_primed`, and `collapsed_or_other`
    /// for a transcript that left by another route (its chain re-placed onto another's by --polish-junction-ratio, a 5'
    /// split). A transcript the 5' rescue re-admitted is not listed. No other output changes.
    #[arg(long)]
    polish_reasons: Option<String>,

    /// JUNCTION REPLACEMENT BY SUPPORT RATIO for `--assembly-polish`, opt-in (register 1819): after every polish step
    /// of a contig, an intron K is re-placed by the best-supported intron J of the same strand whose donor and
    /// acceptor lie within 10 bp of K's when J's support is at least this many times K's (support = summed `reads`
    /// of the contig's transcripts that carry the intron); transcripts whose chains become identical collapse with
    /// summed reads. The default `--polish-junction-snap reads` moves only junctions their own reads do not prove;
    /// this moves the ones left by read count alone, so it also removes real alternative sites a few bases apart
    /// when one is >= R times rarer (20 in register 1819: >= 0.995 of the correct chains kept on seven datasets).
    /// No BAM pass. 0 (default) = off, byte-identical.
    #[arg(long, default_value_t = 0.0)]
    polish_junction_ratio: f64,

    /// ⭐ §6p9 LOCUS ISOFORM FRACTION for `--assembly-polish`. Drop a transcript whose read support is
    /// below this fraction of the BEST-supported transcript at the same `gene_id`; the dominant isoform of
    /// a locus is never dropped. This is StringTie's `-f` criterion (fraction of the locus maximum), and it
    /// is the lever that closes the class-`j` gap — on held-out chr11 we emitted 589 "novel junction
    /// combination" transcripts against StringTie's 481, which is the whole of our precision deficit there.
    ///
    /// Distinct from `--min-isoform-fraction`, which is a fraction of the locus TOTAL and only tags
    /// `low_confidence`; this one removes rows. Default 0.0 = off.
    #[arg(long, default_value_t = 0.0)]
    polish_isoform_fraction: f64,

    /// SUB-CHAIN TAG / DROP over the emitted GTF (`--gtf`, `--assemble-only`). A multi-exon transcript y is
    /// flagged when it is **an end-compatible contiguous sub-chain of a longer emitted transcript of the same
    /// locus with >= 1/2 its reads**: some x with the same `gene_id`, contig and strand has a strictly longer
    /// intron chain, y's chain is the contiguous exact block `x.chain[k..k+m]`, y's first exon starts no more
    /// than 10 bp before x's exon k and y's last exon ends no more than 10 bp after x's exon k+m, and
    /// `2*reads(x) >= reads(y)`. Among qualifying x the one with the most reads is named (ties: the first
    /// `transcript_id` in byte order). Mono-exonic transcripts and the longest chain of a locus are never
    /// flagged, and every flag is decided on the input set (a flagged x can still name, or be named).
    /// Reads-only, so legal de novo. Port of `compat_collapse.py` e14c5646 without a guard.
    ///
    /// * `off` (default): byte-identical to a run without this flag.
    /// * `tag`: output-only. The transcript line of each flagged y ends with
    ///   `subchain_of "<x>"; subchain_missing "5p"|"3p"|"both";`, where `subchain_missing` names the ends of
    ///   x's chain that y lacks, in transcript orientation (a `-` strand flips genomic left/right). Every
    ///   other byte is unchanged. The tag does NOT say y is incomplete: on dev, 8 of 864 tagged
    ///   transcripts are annotation-exact (`=`).
    /// * `drop`: removes every flagged transcript, before `--gtf-tpm`, so TPM stays normalised. No locus and
    ///   no mono-exon transcript is lost. Measured on dev only, in-sample (the rule was selected on these
    ///   contigs; no held-out test was run), species kept apart: human chr20 gffcompare `c` 5.7 -> 2.8% of
    ///   multi-exon queries, '=' precision +1.02 pt, 2 '=' queries lost, 7 genes (1.46%) lose their only
    ///   '='/'c' query against 3 for a matched random drop, 74 `j` dropped; human chr16 6.3 -> 3.1%, +1.07 pt,
    ///   3, 9 (1.15%) vs 7, 171 `j`; gorilla NC_073244.2 5.4 -> 3.1%, +1.23 pt, 3, 7 (0.79%) vs 5, 21 `j`.
    ///   A matched random drop of the same size gets 78-91% of that precision gain, so the gain is mostly
    ///   fewer transcripts, not better ones. A deliberate trade, hence opt-in.
    ///
    /// Applied after `--assembly-polish` (it runs with or without it). The key includes the contig, so a
    /// `--genome-wide` run flags exactly the union of its per-contig runs. Writes `params.tsv` rows and one
    /// log line only when not `off`. Driver pass-through: `RUSTLE_POLISH_SUBCHAIN=tag|drop`.
    #[arg(long, default_value = "off", value_parser = ["off", "tag", "drop"])]
    polish_subchain: String,

    /// NASCENT TAG / DROP over the emitted GTF (register 1635; StringTie's `mark_if_nascent`, its `-N`). A transcript is
    /// flagged when a better-supported transcript with more exons on its strand has its introns as first introns from
    /// the 5' end and the flagged one runs on into the following intron. `tag` appends `nascent_of "<n>";`, `drop` removes
    /// it. Decided after `--polish-subchain`, on what that left. **Default off = byte-identical.**
    /// Driver pass-through: `RUSTLE_POLISH_NASCENT=tag|drop`.
    #[arg(long, default_value = "off", value_parser = ["off", "tag", "drop"])]
    polish_nascent: String,

    /// READ-PROVEN TSS (`--gtf`, `--assemble-only`; needs `--assembly-polish` mono|full). A 5' end counts as a
    /// transcription start site only when the run's own reads PROVE it. Reads only, per contig; the only constants
    /// are alpha = 0.05 and TOL = 10 bp (the `--polish-subchain` tolerance; window W = 2*TOL+1).
    ///
    /// EVIDENCE (pass 1): every primary spliced record (no secondary, supplementary, QC-fail), deduplicated on
    /// (strand, start, end, chain); its oriented 5' end and whether its 5'-most CIGAR op is a 1-3 bp soft clip of
    /// G only (read orientation), the non-templated G template-switching RT adds opposite an m7G cap.
    ///
    /// NULL: a constant 5'-truncation hazard, window count ~ negative binomial (mean h * sum N(t), Var = mu + a mu^2),
    /// N(t) = reads crossing t on their way to the junction; h and a fitted on the internal exons of this contig's
    /// polished multi-exon transcripts; STRATIFIED at splice acceptors: within TOL of an acceptor c (every acceptor
    /// through which reads enter the exon, plus the container's exon start) the hazard is h * r(t - c), r(d) the
    /// observed start excess at offset d from the same internal exons' acceptors (truncated molecules whose
    /// upstream-exon bases are soft-clipped pile at d = -2: 83-114x on dev). CAP SIGNAL (per contig, label-free):
    /// yes iff capped reads are a majority at the run's proven first-exon TSS clusters AND a minority among the
    /// starts inside internal-exon bodies (two one-sided exact binomial tests against 1/2 at alpha). With a cap
    /// signal a window or cluster counts only when most of its reads are capped. WITHOUT one (gorilla OR6737 on
    /// dev) `rescue` and `split` do NOTHING on that contig (tss_critique A2/B1: the NB count excess alone proves
    /// truncation piles): its output is exactly `tag`'s, the log line says so and `polish_tss_applied` records it.
    ///
    /// CASE A (short form y = the 3'-flush intron chain of a longer x of the same locus): proven iff the best
    /// W-window of y's first-junction 5' ends over [min(y 5', x exon-k start), y's first donor] has
    /// p * ceil(L/W) * |candidates| < alpha, and in scope iff that window lies downstream of x's upstream exon.
    /// CASE B (one chain, several TSSs): significant windows over the chain's own first exon (family = the
    /// contig's polished multi-exon transcripts), merged, kept apart only across a valley (a window between them
    /// with observed <= expected).
    ///
    /// * `off` (default): byte-identical to a run without this flag; no evidence is collected.
    /// * `tag`: output-only. Each multi-exon transcript with >= 1 proven cluster ends with
    ///   `tss_clusters "<pos>:<capped>/<n>,...";` (5'->3'; pos = the cluster's mode, 1-based genomic).
    /// * `rescue`: tag + case A. A proven, in-scope short form that the polish dropped at the ISM, isoform-fraction
    ///   or retained-intron step is kept (`tss_rescued "<step>";`), every other decision of the polish unchanged,
    ///   so the output contains every `off` transcript unchanged (monotone). Its 5' end is a MODE taken among ITS OWN
    ///   reads (exact-chain deduplicated primaries): the most-started own position inside the proven window (ties
    ///   5'-most), never the outermost single read. A form with no own start inside the proven window (the window's
    ///   reads all belong to other chains sharing its first junction) is neither rescued nor protected: the window
    ///   proves another chain's TSS, not its own.
    /// * `split`: rescue + case B. A chain with >= 2 cap-proven clusters is emitted once per cluster
    ///   (`<tid>_tss<i>`, `tss_split "<i>/<k>";`), each 5' end at its cluster's mode (the cluster is built from the
    ///   chain's own reads, so the mode is an own start; it is NOT the cluster's first read), each with its own
    ///   reads (the downstream segments' deduplicated primaries; the first keeps the rest, so the sum and TPM
    ///   normalisation are unchanged). NOT monotone: the chain itself (piece 1) moves its 5' end to its first
    ///   cluster's mode and changes `reads`.
    /// * `--polish-subchain` is decided on the FINAL set (after rescue / split and any `--polish-tes` end move), so a
    ///   rescued form or a split piece carries its own correct `subchain_of`; `drop` spares the proven in-scope short
    ///   forms (only where rescue / split acted). A rescued form can therefore also become the container that flags
    ///   an `off` transcript (none on the dev contigs), so monotonicity under `drop` is measured, not guaranteed.
    ///
    /// ⚠ Designed and measured on the three dev contigs only (in-sample; no held-out test). The proven forms are
    /// annotated at a rate BELOW the output's own chain precision (tss_design / tss_critique), so this is a recall /
    /// precision trade, not an improvement. gffcompare folds a split's same-chain records into one intron chain.
    /// Writes `params.tsv` rows and one log line per contig only when not `off`. Driver: `RUSTLE_POLISH_TSS`.
    #[arg(long, default_value = "off", value_parser = ["off", "tag", "rescue", "split"])]
    polish_tss: String,

    /// READ-CONSENSUS 5' ENDS (register 1487, PREREG ASSEMBLY ENDS E3; needs `--polish-tss` tag|rescue|split, whose evidence it
    /// reads). On each contig's final transcripts (after `--polish-tss`), every multi-exon transcript that `--polish-tss` did
    /// not rescue or split has its 5' end moved to the lower median of its own starts: deduplicated primary spliced records
    /// with its exact intron chain whose 5' end lies inside its first exon (>= 2 needed). Pass 1 emits the most upstream read
    /// start; IsoCon / FLAIR place an end where most reads start. Nothing else changes (chain, 3' end, `reads`, the set).
    /// * `off` (default): byte-identical to a run without this flag. * `median`: the move above, one log line per contig.
    #[arg(long, default_value = "off", value_parser = ["off", "median"])]
    polish_tss_end: String,

    /// READ + GENOME PROVEN TES (`--gtf`, `--assemble-only`; needs `--assembly-polish` mono|full). The 3' mirror of
    /// `--polish-tss` with the genome in place of the cap (tesfus_design §1): per contig, for every multi-exon
    /// transcript of the output (after `--polish-tss`), its OWN 3' ends (exact-chain, same-strand deduplicated
    /// primary spliced records, the `--polish-tss` evidence) over its last exon are clustered by single linkage
    /// (a gap > W = 2*TOL+1 = 21 bp starts a new cluster); a cluster needs >= 2 reads (the pass-1 floor); its mode is
    /// the most-ended position (ties 3'-most). A cluster is PAS-PROVEN when a canonical AATAAA or ATTAAA lies wholly
    /// inside [mode-35, mode-10] (transcript orientation) and the mode is not INTERNALLY PRIMED (>= 60% A in the 20
    /// bp downstream, or an A6 run there: r1064's instrument). No p-value, no fitted constant.
    ///
    /// * `off` (default): byte-identical to a run without this flag; no evidence is collected for it.
    /// * `tag`: output-only. Each multi-exon transcript ends with `tes_clusters "<n PAS-proven clusters>";
    ///   tes_pas "<yes|no>"; tes_primed "<yes|no>";` (the last two: canonical PAS / internal priming at the EMITTED
    ///   3' end, which pass 1 takes from the single most-3' read).
    /// * `pas-end`: tag + when the emitted 3' end is internally primed AND the chain has >= 1 PAS-proven cluster, the
    ///   3' end moves to the most-3' proven cluster's mode (an own read's end, so never beyond the transcript's own
    ///   reads; always upstream of the primed end), with `tes_end_moved_from "<old 1-based genomic>";`; `tes_pas` /
    ///   `tes_primed` then describe the new end. No rescue, no split: the transcript set and `reads` are unchanged
    ///   (the moved length changes `cov`); `--polish-subchain` sees the moved ends, so a shortened transcript can
    ///   become an end-compatible sub-chain (2 per dev contig).
    ///
    /// ⚠ Designed on the three dev contigs only (in-sample). The PAS separates real ends from internal-exon piles
    /// 27x on chr20 but only 5.2x on gorilla (tesfus_design §1.2). Writes `params.tsv` rows and one log line per
    /// contig only when not `off`. Driver: `RUSTLE_POLISH_TES`.
    #[arg(long, default_value = "off", value_parser = ["off", "tag", "pas-end"])]
    polish_tes: String,

    /// 3' UTR EXTENSION (register 1488, PREREG ASSEMBLY ENDS E4; needs `--polish-tss` tag|rescue|split, whose evidence pass it
    /// extends with the primary UNSPLICED records). On each contig's final transcripts (after `--polish-tss`,
    /// `--polish-tss-end`, `--polish-tes`), a multi-exon transcript's 3' end E moves to the most distal `--polish-tes`
    /// PAS-proven cluster mode M of the unspliced records on its strand with E < M <= E + 20 kb, when every base of (E, M]
    /// is covered by >= 2 of them and (E, M] overlaps no exon of another gene_id on the strand. Unspliced reads that reach a
    /// long 3' UTR are 5'-truncated molecules pass 1 never joins to the spliced model. Nothing else changes.
    /// * `off` (default): byte-identical to a run without this flag (no unspliced evidence is held). * `on`: the move above.
    #[arg(long, default_value = "off", value_parser = ["off", "on"])]
    polish_tes_extend: String,

    /// SINGLE-EXON MODELS FROM END CLUSTERS (register 1489, PREREG ASSEMBLY ENDS E5; needs `--polish-tss` tag|rescue|split, whose
    /// evidence pass holds the primary unspliced records). As the last step of each contig's final transcripts, every single-exon
    /// transcript is removed and replaced by clusters of >= 3 deduplicated unspliced reads whose starts and ends agree within 50 bp
    /// (greedy, in (start, end) order), at their lower median start / end, kept when the model overlaps no exon of a multi-exon
    /// transcript on its strand and its 3' end has a canonical PAS and is not internally primed. Pass 1 otherwise emits a single-exon
    /// model as the union of overlapping unspliced reads (a median 17x longer than the CAT single-exon transcript it overlaps, chr20).
    /// * `off` (default): byte-identical to a run without this flag. * `cluster`: the replacement above.
    #[arg(long, default_value = "off", value_parser = ["off", "cluster"])]
    mono_model: String,

    /// `--polish-mono-primed`: drop a single-exon transcript when >= 80% of its reads are internally primed — the
    /// genomic form of StringTie's long-read poly-A filter (rlink.cpp `genome_polyA_terminated`, applied to unspliced
    /// reads only). Reads = unspliced primary records (`-F 2820`) overlapping >= 50% of the transcript; a read is primed
    /// when the 20 bp past its aligned end hold >= 60% A or an A6 run, or the 20 bp before its aligned start hold >= 60%
    /// T or a T6 run (the strand of an unspliced read is unknown). StringTie's own read-sequence test flags 4 of 458
    /// on dev chr20. Runs last on each contig's polished transcripts; multi-exon transcripts are never touched.
    ///
    /// Held-out PASS (`bench/stgaps/PREREG_mono_primed_2026-10-26.md`, A119b chr11 / chr12): 838 / 852 flagged vs 42 /
    /// 32 with read ends shifted 1 kb, 0 / 1 single-exon `=` lost, transcript precision 19.0 -> 20.5 / 16.7 -> 17.9,
    /// chains unchanged. Gorilla OR6737 dev has ~10 single-exon transcripts, so it is inert there. Writes
    /// `params.tsv` rows and one log line per contig only when on.
    /// **Default ON (user decision 2026-10-26)**; `--no-polish-mono-primed` restores the output before the flip.
    #[arg(long, default_value_t = true)]
    polish_mono_primed: bool,
    /// Escape hatch: keep internally primed single-exon transcripts (the behaviour before 2026-10-26).
    #[arg(long, default_value_t = false)]
    no_polish_mono_primed: bool,

    /// Minimum copies for a co-located family. Two-copy homologous families are the majority and were
    /// invisible to assignment at the old default of 3; lowering it to 2 changes default family detection
    /// on its own, independently of `--homology-primary`.
    #[arg(long, default_value_t = 2)]
    min_copies: usize,
    /// poasta→minimap2 fallback length cap (bp) for the INTRON-RETENTION PSV discovery
    /// (`discover_intron_psvs`, opt-in via `RUSTLE_INTRON_PSV=1`): above this a copy pair's genomic span
    /// uses minimap2, not poasta (which is exact but O(n^2)). Threaded to the use site via `RUSTLE_POA_CAP`
    /// (an env var, not a struct field — the const sits many call frames below `main`; see the module doc at
    /// its use site). Default 20000 matches the prior hard-coded constant exactly, so leaving this flag
    /// unset is byte-identical to before it existed.
    #[arg(long, default_value_t = 20_000)]
    poa_cap: usize,
    /// Per-family multimapper read-pool cap (`o2_materialize::READ_CAP`, `MaterializeConfig::read_cap`).
    /// EXPOSED HERE FOR AUDITABILITY ONLY: `o2_materialize` is a Rust byte-parity port of the Python
    /// genome-wide-catalog materializer (`bench/o2_vg_visualization.py::materialize_family`) that no
    /// `src/*.rs` binary — including this one — imports, so this flag is currently a NO-OP in
    /// `copy_assign` (parses so `RUSTLE_READ_CAP`/CLI usage never hard-errors; a non-default value warns at
    /// startup rather than silently doing nothing). Default 6000 matches the constant.
    #[arg(long, default_value_t = 6_000)]
    read_cap: usize,
    /// Co-located window (bp): copies must cluster within this span.
    #[arg(long, default_value_t = 5_000_000)]
    win: u64,
    /// BAM-reading threads.
    #[arg(long, default_value_t = 4)]
    threads: usize,
    /// REGION-PARALLEL sweep: process this many regions (independent families) concurrently, ACROSS contigs.
    /// Each family is an independent unit (`detect_and_assign` is pure; `BamIndexCache`/genome are read-only),
    /// so the heavy per-family poasta alignments of N families — even on different chromosomes — overlap on N
    /// cores; a bounded LRU cache of loaded contig genomes (capacity ≈ N) avoids reloads and caps resident
    /// chromosomes. Output is collected and `CAFAM` ids assigned in the SAME (serial) order afterward, so the
    /// result is BYTE-IDENTICAL to the serial run. Peak memory ≈ N regions' reads + ≈N contig genomes (raise N
    /// for speed on a many-core box, lower it if memory-bound; the documented genome-wide OOM is why this is
    /// opt-in). `1` (default) = the exact serial path. The pool is sized to N and shared with the inner
    /// per-copy alignment parallelism. Speedup ceiling = the single heaviest family (already internally
    /// parallel); on a full genome-wide sweep this approaches ~N×.
    #[arg(long, default_value_t = 1)]
    region_threads: usize,
    /// FLAIR-LIKE ASSEMBLY emit: also write `<out>.gtf` — every de-novo isoform in the swept regions as a
    /// transcript+exon GTF (IGV-loadable), grouped into genes by shared junctions. Multi-copy family copies
    /// appear as separate genes at their own loci, tagged `family_id`/`copy_index`/`multicopy "true"`; all
    /// other loci are ordinary isoforms (`multicopy "false"`). Annotation-free (intron-chain collapse + the
    /// canonical-junction gate; no short-read junction correction). Independent of the assignment outputs;
    /// default off. Pair with `bench/igv_tracks.py` for the copy-coloured reads.
    #[arg(long, default_value_t = false)]
    gtf: bool,
    /// ⭐ §6hn/§6ho (PREREG 95409846): with `--gtf`, emit the GTF O2 BELIEVES. Family isoforms are grouped
    /// across copies by lifting their intron chains through copy-to-copy alignments (minimap2 asm20 on the
    /// copy spans); a group's addresses are the copies with EVIDENCE (a unique mapper whose primary lies
    /// there, or a certificate-assigned read); transcripts at copies without evidence are dropped (phantoms),
    /// a certified read whose copy has no transcript gets a LIFTED placement, and an isoform with no evidence
    /// anywhere is emitted ONCE with `copies "A,B[,outside]"` = the AS-tied placement set of its reads.
    /// Non-family and single-intron transcripts pass through. ⭐ DEFAULT ON (user, 2026-09-09 §6hp);
    /// `--no-gtf-copy-set` restores the aligner-placed GTF byte-for-byte.
    #[arg(long, default_value_t = true)]
    gtf_copy_set: bool,
    /// Escape for the 2026-09-09 default: the aligner-placed GTF with the old copy attributes (pre-§6hp).
    #[arg(long, default_value_t = false)]
    no_gtf_copy_set: bool,
    /// ⭐ (`docs/OPEN_ITEMS_2026-09-09.md`, 09-10, user request): with `--gtf`, write
    /// `<out>.read_provenance.tsv` — one row per AS-tied alignment record, naming exactly which transcript
    /// it contributed to (gate-passed or rescued) or exactly why it did not (excluded_ambiguous,
    /// excluded_tied, excluded_chain_at_unassigned_locus, excluded_supplementary, ...). "Complete, not
    /// necessarily good": every record this region's O2 saw gets exactly one row. Default off.
    #[arg(long, default_value_t = false)]
    read_provenance: bool,
    /// ⭐ B2 (`docs/OPEN_ITEMS_2026-09-09.md`, 09-10): with `--gtf`, emit a low-support (`support "N"`,
    /// N < 3) transcript for any certificate-ASSIGNED read whose own exon chain does not otherwise reach
    /// `assemble_gate`'s min-reads floor — a real, resolvable read the GTF currently drops on the floor
    /// entirely (measured: 220/290 such contested-but-uncarried molecules are singletons, §6hh row 798).
    /// Default off, byte-identical when unset.
    #[arg(long, default_value_t = false)]
    rescue_singletons: bool,
    /// O3 (`docs/superpowers/specs/2026-09-10-o3-flag-pass-integration-design.md`): port of
    /// `bench/missing_copy_flag_pass.py`'s missing-copy detector. Requires `--families`. Adds `missing_copy_flag`/`missing_copy_class`/
    /// `missing_copy_rate_per_kb`/`missing_copy_p`/`missing_copy_n_rejected` columns to `<out>.family_join.tsv` and writes
    /// `<out>.missing_copy_loci.tsv`. Default off, byte-identical when unset.
    #[arg(long, default_value_t = false)]
    flag_missing_copies: bool,
    /// O3 in the advisor's definition (`docs/superpowers/specs/2026-10-15-o3-unexplained-multimappers-design.md`): after the run, cluster the
    /// reads O2 placed on each copy (every row of `<out>.assignments.tsv`) by read-derived variant sites and call the clusters no copy explains
    /// (`rustle::missing_copy::psv_clusters`). Requires `--families` and `--copies-fa`; use with `--no-as-tied-only` so the absorbed unique
    /// mappers are placed too. Writes `<out>.psv_clusters.tsv` and `<out>.psv_cluster_reads.tsv`. Default off, byte-identical when unset.
    #[arg(long, default_value_t = false)]
    psv_clusters: bool,
    /// O3, with `--psv-clusters`: a read enters a family's clustering only when the family holds one of its BEST alignments — a
    /// primary or secondary record with the read's highest AS (ties count wherever the primary went) and an aligned base in a copy of
    /// the family. A read the genome explains better at another locus is not evidence of a copy missing from this family. Reads
    /// the hosts' secondary records too. Default off, byte-identical when unset.
    #[arg(long, default_value_t = false)]
    psv_family_best: bool,
    /// O3: Bonferroni alpha for the genome-wide missing-copy threshold (`alpha / n_pairs`).
    #[arg(long, default_value_t = 0.001)]
    missing_copy_alpha: f64,
    /// O3: cap on reads realigned per side (test/control) per candidate copy, for wall-clock control.
    #[arg(long, default_value_t = 500)]
    missing_copy_max_reads: usize,
    /// ⭐ A3 (`docs/OPEN_ITEMS_2026-09-09.md`, 09-10): append `sibling_identity` and `n_cols_vs_sibling` to
    /// `.assignments.tsv` — the whole-family PSV identity between an assigned copy and the competitor
    /// governing its p_value, and how many distinguishing positions this read spans against it. Reporting
    /// only; changes no decision. Default off, byte-identical schema when unset.
    #[arg(long, default_value_t = false)]
    sibling_report: bool,
    /// ⭐ §6u6: append the EICHLER-STYLE AS-margin call beside ours, for the head-to-head the advisor
    /// asks for. The rule he cites: assign a multi-mapper to its best alignment iff no rival scores
    /// within T units of it, else discard as ambiguous. Two columns are appended:
    /// `eichler_call` (`assign`/`discard`) and `eichler_same_copy` (1/0/NA — whether OUR assigned copy
    /// is the read's best-AS placement, decidable only where both rules assign).
    ///
    /// ⚠ The two rules barely share a subject and the counts are NOT comparable without saying so:
    /// under the default AS-tied gate every surviving read has margin 0, so the margin rule discards 100% of
    /// them by construction. Run with `--no-as-tied-only` for the honest comparison — measured on the
    /// Y ampliconic genes, 69.8% of reads have margin 0 and his rule discards 83.7% of the
    /// multi-mapping population, which is precisely O2's subject (`docs/archive/2026-09/EICHLER_COMPARISON_2026-09-21.md`).
    ///
    /// ⚠ T is a convention, not a constant: 4,687 assignments at T=1 vs 1,588 at T=20 on that substrate.
    /// Reporting only; changes no decision. Default off, byte-identical schema when unset.
    #[arg(long)]
    eichler_margin: Option<i32>,
    /// ⭐ §6hq/PREREG fd894558: StringTie-style per-locus relative-depth demotion. Per `gene_tid`
    /// (the locus `collapse_loci_groups` already assigns), `isoform_fraction = n_reads / max(n_reads in the
    /// locus)`; below this floor a transcript is tagged `low_confidence "true"` and, under `--gtf-copy-set`,
    /// excluded from evidence/grouping (it never seeds or extends a copy's span) — StringTie's flow
    /// decomposition reports the identical readthrough at copy 4 as a minor isoform (coverage 6.1 vs the
    /// dominant 50.5); we collapsed by exact chain with one flat `min_reads` floor, so a 2-read and a
    /// 50-read chain at the same locus were both just "a transcript." Default `0.0` = off, byte-identical.
    #[arg(long, default_value_t = 0.0)]
    min_isoform_fraction: f64,
    /// ⭐ §6hr/PREREG 35e290a9: the locus-boundary outlier test. Per `gene_tid` group, bucket members by
    /// their outer boundary (50 bp); a transcript in the FARTHEST bucket is `boundary_low_confidence` iff
    /// (a) that bucket sits > `--min-boundary-gap` bp past the next-farthest bucket, AND (b) the farthest
    /// bucket's read total is < this fraction of the group's total reads. Narrower than
    /// `--min-isoform-fraction` (which over-flagged ordinary heterogeneity, row 808): BOTH depth AND a clear
    /// positional gap are required, matching the copy-4 readthrough (18.4 kb gap, 2/41 = 4.9 % reads) without
    /// catching routine alternative-TSS/TES variants that cluster closely. ⭐ DEFAULT `0.10` (user,
    /// 2026-09-10 §6hs): measured clean on both species (human 1.03 %, gorilla 0.5 % flagged, 0 false
    /// positives on hand inspection at the paired `--min-boundary-gap` default). `--min-boundary-fraction 0`
    /// is the escape (byte-identical to pre-§6hs).
    #[arg(long, default_value_t = 0.10)]
    min_boundary_fraction: f64,
    /// Minimum gap (bp) from a group's farthest boundary bucket to its next-farthest, before
    /// `--min-boundary-fraction` even considers flagging it. ⭐ 5000, not the originally pre-registered 1000
    /// (PREREG 35e290a9 outcome): at 1000, 2 of 9 human MCL0 flags were ordinary smooth-tail heterogeneity
    /// (a continuum of alternative termini whose last two points happened to sit > 1000 bp apart by chance,
    /// not an isolated outlier) — copies 9 and 25, gaps 1400/1150 bp. At 5000 both drop out and the
    /// remaining 7 are all clean, isolated single-or-few-transcript outliers 10.5–40 kb from a well-
    /// supported majority cluster.
    #[arg(long, default_value_t = 5000)]
    min_boundary_gap: u64,
    /// Lift tolerance (bp) per intron boundary when matching an isoform across copies (`--gtf-copy-set`).
    #[arg(long, default_value_t = 5)]
    gtf_lift_tol: u64,
    /// ⭐ PRODUCTIVITY (§6gp), with `--gtf`: every transcript gains `orf_aa` — the longest ORF over its
    /// strand-oriented exon-sum — and `productive`, true when that ORF reaches **half the best ORF among the
    /// transcripts assigned to the same family**. The bar is relative on purpose: an absolute amino-acid cut
    /// discarded 26 % of protein-coding units when it was tried on the core rule (§6gb, register 746).
    /// Also writes `<out>.productivity.tsv`, one row per copy. flair predicts productivity per ISOFORM; doing
    /// it per COPY is the part flair cannot reach, because it cannot attribute an isoform to a copy.
    /// Default off.
    #[arg(long, default_value_t = false)]
    productivity: bool,
    /// poasta memory threshold (bp) for POA homology confirmation. A candidate family pair whose larger
    /// transcript exceeds this is confirmed via the linear-memory longest-common-substring FALLBACK instead of
    /// poasta (which OOMs on long sequences); those edges are recorded in `<out>.fallback.tsv`. Lower it (e.g.
    /// 8000) on dense/large-gene regions to keep poasta off the big operands. Default 20000 matches the python.
    #[arg(long, default_value_t = 20_000)]
    max_poa_len: usize,
    /// Recover COLLAPSED copies: feed AS-tied SECONDARY reads (a copy whose reads minimap2 flagged secondary
    /// because it picked a sibling as primary) into the rescue, so the starved copy can clear the support gate.
    /// Additive to the rescue only; default OFF (primary-only, byte-identical).
    #[arg(long, default_value_t = false)]
    recover_copies: bool,
    /// AS-tie ratio for --recover-copies: a secondary counts only if its AS >= ratio * the read's best AS
    /// (1.0 = exact tie; 0.98 admits a 2% margin). Guards against homology-shadow spillover.
    #[arg(long, default_value_t = 0.98)]
    as_ratio: f64,

    /// ⭐ O2 SCOPE (user, 2026-09-09; DEFAULT ON by user decision the same day): copy assignment runs on
    /// **AS-TIED MULTIMAPPERS ONLY** — the molecules the aligner could not place (≥2 placements in the region
    /// with runner-up AS ≥ `--as-tie-ratio` × best). Everything else is dropped **before the certificate**:
    /// no read-star, no assignment, no row. The advisor's definition: "O2 takes all the ambiguous reads —
    /// same AS, a coin toss which is best — and infers their copy; uniquely mapped transcripts are
    /// irrelevant to O2." Measured before the gate existed, 4,969 of gorilla MCL1's 6,142 "assigned"
    /// molecules were single-placement uncontested reads (§6gv, PREREG_as_tied_only_2026-09-09.md).
    ///
    /// The `--families` contract check and the `--gtf` assembly still see every read: a GTF is judged on the
    /// hard transcripts but is not forbidden the easy ones (ADVISOR_QUESTIONS Part 0h). ⚠ Region-local:
    /// placements on other contigs are invisible, so a molecule tied only across contigs is (conservatively)
    /// dropped. This flag is the ESCAPE: it restores the pre-2026-09-09 behaviour byte-for-byte.
    #[arg(long)]
    no_as_tied_only: bool,

    /// Tie width for the AS-tied gate. 1.0 = exact tie (the runner-up scores exactly the best, i.e. the
    /// aligner's primary pick was a coin toss); 0.98 admits a 2 % margin. Reported at both widths before
    /// any default is proposed.
    #[arg(long, default_value_t = 1.0)]
    as_tie_ratio: f64,

    /// Register 1509: ALSO admit a molecule whose runner-up placement is within W of the best on `ms:i`, the score
    /// minimap2 ranks placements by (no intron cost), whatever its AS margin. The r1508 census: AS and ms are one unit
    /// per record, but a molecule's two margins differ whenever primary and rival differ in splice shape, so a near
    /// tie must be read on both. Adds `ms_best`, `ms_second`, `ms_margin` columns to the assignments table.
    #[arg(long)]
    tie_ms: Option<i32>,
    /// Register 1514: a molecule enters the tie gate only if one of its records in the family's windows is a PRIMARY.
    /// Seen through secondaries alone, its best placement is outside this family (an uncatalogued parent gene, another
    /// family) and the PSV model cannot test that origin: 77 % of r1510's held-out assignments were such reads.
    #[arg(long)]
    primary_on_family: bool,
    /// Register 1542: under `--tie-ms` the primary-on-family guard is ON; this is the escape (restores r1510's gate).
    #[arg(long)]
    no_primary_on_family: bool,

    /// ⭐ §6hd (user 2026-09-09): widen the gate to ALIGNER SELF-DISAGREEMENT — admit a molecule whose PRIMARY
    /// record sits in one supplied-family unit while its best-AS record sits in a DIFFERENT one, even with no
    /// AS tie. minimap2's chaining stage (which picks the primary) and its base-level scoring (AS) disagree
    /// about the copy: by construction the aligner cannot reliably tell, the "coin toss" of O2's definition
    /// in a stronger form. Found while auditing the origin-drop-indels assignments: a real 58 bp insertion
    /// costs ~50–70 AS in gap penalties, so the TRUE copy (the primary) scores below a wrong copy; when the
    /// wrong copy's AS is unique there is no tie and the gate skipped the read as a "clear best". Human MCL0:
    /// 2,278 such molecules, 64 % carrying ≥ 50 bp of insertion in the primary placement, and `--as-tie-ratio`
    /// does not reach them (0.98 admits 42 %). Default OFF; a gate-only column `aligner_disagreement` marks them.
    ///
    /// ⚠⚠ A7 (`docs/OPEN_ITEMS_2026-09-09.md`, register row 791): REFUTED for the reason it was built. PREREG
    /// 58a5496b predicted this recovers the §6hc blind spot as real assignments; measured 33% assigned
    /// (<40% predicted), median margin 13.8 (<20 predicted) — most of the widening lands on PSV dead heats
    /// (margin 0, 830 of the admitted set) or a copy worse than the primary by AS, not the SV-shape mechanism
    /// it was named for. Kept as a flag (not deleted) only so the PREREG's own negative result stays
    /// reproducible on request; do not enable it expecting the row-306/791 mechanism to fire.
    #[arg(long)]
    admit_aligner_disagreement: bool,
    /// Also dump the per-read PSV GENOTYPE MATRIX — `<out>.psv_reads.tsv` (each read's base at every PSV column
    /// + its assignment), `<out>.psv_copies.tsv` (each copy's PSV alleles), `<out>.psv_cols.tsv` (column →
    /// genome position). The raw per-molecule evidence behind each assignment, for the proof visualization.
    #[arg(long, default_value_t = false)]
    dump_psv: bool,
    /// Cluster AS-tied reads' out-of-catalog placements into candidate new copies, written to
    /// `<out>.discovered_copies.tsv`. Report only -- never mutates the input catalog or this run's own
    /// assignments (two-pass: inspect the report, append accepted rows to the catalog by hand, re-run).
    /// Default off; unset, output is byte-identical to a run without this flag.
    #[arg(long, default_value_t = false)]
    discover_copies: bool,
    /// ⭐ UNION CERTIFICATE (register rows 1092/1093, 2026-09-24). With `--families`, every AS-tied molecule
    /// whose tied placements touch copies of >= 2 supplied families and/or >= 1 locus outside every supplied
    /// unit gets ONE certificate over the UNION of those candidates — all copies of every family touched,
    /// plus one pseudo-copy per outside locus built from `--fasta` over the placement's aligned blocks — and
    /// the verdict is applied to every family's row for it: the winning family's row `assigned` (with the
    /// union's evidence), every other family's row `tied`; an outside winner or a union abstention ties /
    /// abstains every row. Cures the per-family table's cross-family double claims (904 foreign `assigned`
    /// rows on the chr16 truth simulation) and the §6gz demotion of correct votes whose outside tie partner
    /// was merely never scored. A molecule with a tied placement in another region (its primary record not
    /// loaded in the worker) is counted and left as today. Requires `--families` and the AS-tied gate.
    /// Writes `<out>.union_certificate.tsv` (+ a `union_certificate` row in `params.tsv`); default off =
    /// every existing output byte-identical. What the pass changes is `fa.assignments` (every status emit
    /// site) and the touched families' `assigned_*`/`resolvable_*` counters; what it does NOT recompute:
    /// `quant.tsv` `abundance`/`ci` and the `--prior abundance` weighting (the per-family EM, pre-union),
    /// `n_hard` (counts `best_copy` regardless of status, so a union-tied row still counts at its per-family
    /// best copy), `uniq`/`uniq_agree`, `--dump-star` proofs and `readthrough_into` (registered by the
    /// per-family pass). Read `n_soft` and the statuses under this flag, not those columns.
    ///
    /// ⚠ 2026-10-02 behaviour change (spec docs/superpowers/specs/2026-10-02-o3-candidates-design.md §6, §9b): the
    /// union certificate matches each tied record only to the candidates on its OWN chromosome (`read_chroms`).
    /// Before, it compared coordinates alone, so a record could overlap a copy or an outside pseudo-copy on another
    /// chromosome at the same numbers; its tables can differ from earlier runs of the same inputs. The `--families`
    /// help lists the other changes of that date (R3, R15).
    #[arg(long, default_value_t = false)]
    union_certificate: bool,
    /// One-flag IGV bundle: implies `--dump-psv` (the PSV genotype matrix), so a subsequent
    /// `bench/igv_tracks.py --assignments <out>.assignments.tsv --bam <bam> --regions <regions> --out <out>`
    /// emits `<out>.tagged.bam` (reads coloured by assigned copy), `<out>.copies.bed`, and `<out>.psv.vcf`
    /// (PSVs as an IGV variant track, copies as samples) — everything IGV needs to SEE each assignment.
    #[arg(long, default_value_t = false)]
    igv: bool,
    /// Decisive-margin τ: the minimum log-likelihood-ratio over the runner-up copy to call a read ASSIGNED
    /// (else AMBIGUOUS); the single calibrated knob that replaces the vote-count (min_psv, margin) integers.
    /// τ = ln((1−p)/p) for a target per-read misassignment p (τ=6.9 default ≈ p 1e-3, the adapted-Eichler AS≥10
    /// analog; τ=2.0 ≈ p 0.12). The identifiability gate (n_decisive≥1) is independent of τ and always applied.
    #[arg(long, default_value_t = 6.9)]
    margin: f64,
    /// Per-base PSV error rate used in the likelihood when a read carries no per-base quality (HiFi ~0.003).
    #[arg(long, default_value_t = 0.003)]
    error_rate: f64,
    /// IsoCon significance level α for the DEFAULT gate: assign iff the per-read certificate p < α/(n−1)
    /// (Bonferroni over the n−1 competitors) AND the read is the strict MLE. α is the FAMILY-WIDE
    /// misassignment rate over assigned reads (1e-3 ≈ the τ=6.9 / adapted-Eichler AS≥10 precision point). Ignored
    /// when `--margin-gate` is set.
    #[arg(long, default_value_t = 1e-3)]
    alpha: f64,
    /// Use the LEGACY τ-margin gate (the `--margin` knob) instead of the IsoCon significance gate. For
    /// reproducing pre-significance-gate numbers and the gate A/B comparison.
    #[arg(long, default_value_t = false)]
    margin_gate: bool,
    /// Disable the RNA-editing filter (Clair3-RNA): by default, A↔G PSV columns showing within-copy
    /// heterogeneity are flagged as A-to-I editing sites and downweighted in the certificate so an edited
    /// base cannot fake copy-support. This reverts to trusting every PSV column uniformly.
    /// Applies to the record-level path (`--no-molecule-observations`) only: the default pooled molecule
    /// observations take no editing columns (audit round 66), and `params.tsv` records `false` there.
    #[arg(long, default_value_t = false)]
    no_editing_filter: bool,
    /// ⭐ O2-8a (§6ej): abstain on junction/PSV CONFLICT — a read whose own splice junctions fit another copy
    /// strictly better than its PSV-best copy is `ambiguous`, never `assigned` (on NPIP's LCR16a cores 4 of 11
    /// junction-anchored assignments contradicted the junction at min_p 1e-16..1e-35). Writes
    /// `<out>.conflicts.tsv`. Likelihoods untouched; default OFF ⟹ byte-identical
    #[arg(long, default_value_t = false)]
    junction_conflict_abstain: bool,

    /// ⭐ §6eu / register 689: the read-support PSV filter (`read_supported_columns`: keep a copy-vs-copy column
    /// only if two alleles each reach two reads). It cannot tell a mis-assembled base from an UNEXPRESSED
    /// paralogue — both are monomorphic pileups — and on ZSCAN5 it kept 4 of 216 columns and produced 11
    /// confident wrong calls. **Default OFF (user decision 2026-09-05)**; on the 35-family sweep OFF raised
    /// assignments 18 % and MAPQ-60 agreement 95.3 → 96.0 %. `--psv-read-filter` turns it back on;
    /// `RUSTLE_PSV_READFILTER=0|1`, when set, overrides the flag (the pre-2026-09-05 escape).
    #[arg(long, default_value_t = false)]
    psv_read_filter: bool,

    /// ⭐ O2-9 / D3 (PREREG adj/d3, register 691): pool every BAM record of a molecule into ONE observation
    /// vector — "the read is the star" (§6fa): the molecule's sequence aligned to every copy's unit, its own
    /// columns, an origin certificate — instead of scoring each BAM record and abstaining on contradiction
    /// (which masked wrong column positions, rows 700–702). **Default ON (user decision 2026-09-05)**;
    /// `--no-molecule-observations` restores the record-level path byte-for-byte.
    #[arg(long, default_value_t = true)]
    molecule_observations: bool,
    /// Escape hatch: the record-level observation path (every catalog before 2026-09-05 §6fa).
    #[arg(long, default_value_t = false)]
    no_molecule_observations: bool,
    /// ⭐ §6fc: the origin certificate counts SUBSTITUTIONS only (indels = isoform structure, not origin). Higher
    /// yield (NPIP 175 → 442 assigned) at 1 wrong of 20 audited anchors and 98.6 % MAPQ-60 agreement; the
    /// default counts every edit and made no wrong anchor call. Opt-in.
    #[arg(long, default_value_t = false)]
    origin_substitutions_only: bool,
    /// ⭐ §6hc (traced from the `best_by_psv` fix, §6ha): in the GENOMIC origin certificate, drop indels
    /// from the edit count — test substitutions + unaligned bases only, keeping the "must explain the
    /// whole read" requirement `--origin-substitutions-only` drops. 20 of 40 human MCL0 molecules newly
    /// origin-rejected by the `best_by_psv` fix share one best copy with X=2–5 substitutions (inside error
    /// tolerance) but I=57–66 — a recurring ~60 bp indel, not evidence of the wrong copy; measured 32/40
    /// flip REJECT→pass, the other 8 (dominated by 14–327 unaligned bases) correctly stay rejected. Default
    /// off (byte-identical); takes a back seat to `--origin-substitutions-only` if both are set.
    /// ⭐ DEFAULT ON (user, 2026-09-09 step 2, §6hf): sequence-confirmed on both mechanisms, excision 97.4 % /
    /// 100 %, indel PSV columns measured separately and kept off. `--no-origin-drop-indels` is the escape.
    #[arg(long, default_value_t = true)]
    origin_drop_indels: bool,
    /// Escape for the 2026-09-09 default: the origin certificate counts I+D bases again (pre-§6hf, byte-identical).
    #[arg(long, default_value_t = false)]
    no_origin_drop_indels: bool,
    /// ⭐ A6 (`docs/OPEN_ITEMS_2026-09-09.md`, register row 790, 09-10): with `--gtf-copy-set`, name an
    /// undecided isoform's outside tie partner by its own locus (`outside:chrom:start-end`) instead of the
    /// bare `outside` bareword — e.g. the EIF3C/EIF3CL class, 8,944 human molecules, previously unnamed and
    /// unactionable. Default off, byte-identical `copies_undecided` schema when unset.
    #[arg(long, default_value_t = false)]
    name_outside_tie: bool,
    /// ⭐ A2 (`docs/OPEN_ITEMS_2026-09-09.md`, register row 799): before calling a read `origin_rejected`
    /// (foreign to the family), also test every other candidate, not only the PSV-duel winner. A read that
    /// fails the certificate at its best copy but is origin-consistent with another candidate is reported
    /// `Ambiguous` instead of `origin_rejected` — both abstain, only the stronger label changes. Default
    /// off (byte-identical); this WIDENS which reads get the milder label, moving the `origin_rejected`
    /// count and the contested denominator that's built from it (measured: 27 human reads).
    #[arg(long, default_value_t = false)]
    origin_consistency_check: bool,
    /// ⭐ PREREG 021446fb: indel PSV columns in read-star — I/D events ≥ `--indel-psv-min-len` bp, clustered
    /// within 20 bp along the read, one column per cluster, the same per-column error as substitution
    /// columns. Default off (byte-identical).
    ///
    /// ⚠⚠ A7 (`docs/OPEN_ITEMS_2026-09-09.md`, register rows 793-794): REFUTED for the reason it was built,
    /// AND carries a known artifact class it does not exclude. Measured: 0/397 convertible human `tied`
    /// molecules convert, 0/23 gorilla MCL1, 0/5 MCL7 — reference copies this similar do not differ by an
    /// indel inside one read's span, so indels strengthen a margin but never break a genuine tie. Separately,
    /// columns within 20bp of a read END contradict the substitution-best copy 34% of the time (an aligner
    /// end-gap placement artifact, not real copy evidence) — this flag does not guard against that class.
    /// Kept as a flag only so the PREREG's negative result stays reproducible; do not enable it expecting it
    /// to resolve ties.
    #[arg(long, default_value_t = false)]
    indel_psv: bool,
    #[arg(long, default_value_t = 3)]
    indel_psv_min_len: u32,
    /// ⭐ §6fc: splice junctions as pairwise evidence in read-star (opt-in: +4 points of assignment at −0.3 points
    /// of MAPQ-60 agreement on the paired 35 families).
    #[arg(long, default_value_t = false)]
    read_star_junctions: bool,
    /// ⭐ §6fd: read-star against each candidate's GENOMIC locus (unit extent padded by the family's longest
    /// read), splice-aware; the origin certificate counts X + I + D + unaligned read bases over the read length.
    /// **Default ON (user decision 2026-09-05; PREREG adj/gstar held: 0 wrong anchors, 100 % placement
    /// agreement on the paired 35)**. `--read-star-unit` restores the spliced-unit form of §6fc (10× faster).
    #[arg(long, default_value_t = true)]
    read_star_genomic: bool,
    /// Escape hatch: read-star against the spliced UNITS (§6fc), the default before 2026-09-05 §6fd.
    #[arg(long, default_value_t = false)]
    read_star_unit: bool,
    /// Escape hatch (L2): ignore the catalog's `locus_start`/`locus_end` columns and pad each unit's extent by
    /// the family's longest molecule (the §6fd rule). Without the columns both arms are byte-identical.
    #[arg(long, default_value_t = false)]
    read_star_pad_locus: bool,
    /// Accepted for old command lines; it is the default since 2026-11-13 (see `--sole-candidate`).
    #[arg(long, default_value_t = false)]
    no_sole_candidate: bool,
    /// Opt-in (L3, §6fi; the default before 2026-11-13): report a contested molecule with exactly one candidate copy
    /// as `assigned` with `sole_candidate = 1` when that candidate passes the origin certificate. Default (user rulings
    /// 2026-11-13, registers 787 / 1656 / 1695): such a molecule is `tied`, with or without `--tie-ms` or
    /// `--union-certificate`: its tie partner is outside the catalog and no site decides it.
    #[arg(long, default_value_t = false, conflicts_with = "no_sole_candidate")]
    sole_candidate: bool,
    /// ⭐ §6ha (user 2026-09-09; PREREG_best_by_psv_score_2026-09-09.md): escape hatch — pick read-star's BEST
    /// candidate (`bk`) by alignment (aligned bases − substitutions over the whole read), the pre-2026-09-09
    /// choice, instead of by PSV score (Σ ±1 over the columns the pairwise certificate itself uses). The
    /// alignment choice can prefer a copy that aligns more of the read at the cost of more substitutions over
    /// one that matches the read exactly wherever both are covered, ties it against the true best, and reports
    /// `Tied` — human MCL0: 12 of 343 in-family `tied` molecules had a unique PSV-perfect candidate whose LLR
    /// margin toward it was −48…−62. Required for `--no-as-tied-only` to reproduce the pre-2026-09-09 output.
    #[arg(long, default_value_t = false)]
    best_by_alignment: bool,
    /// ⭐ PREREG 819c1615: the read-star best = the candidate whose WORST pairwise duel (the certificate's own
    /// LLR over the columns both carry) is best — a candidate that beats every rival wins; twins fall through
    /// to the column-count score. Fixes the non-pairwise `psv_score` (§6he: 65 of 1,143 human contested rows
    /// had a best that loses a duel). Governs even with `--best-by-alignment`. ⭐ DEFAULT ON (user, 2026-09-09
    /// §6hk: +32 human assignments, 0 regressions, excision 21/23); `--no-best-by-duel` is the escape.
    #[arg(long, default_value_t = true)]
    best_by_duel: bool,
    /// Escape for the 2026-09-09 default: the read-star best by the column-count score again (pre-§6hk, byte-identical).
    #[arg(long, default_value_t = false)]
    no_best_by_duel: bool,
    /// L6: write `<out>.star_reads.tsv` — per molecule its read-star proof: the read positions of its columns,
    /// its base there and every candidate's base (the assignment-proof figure's source). Default OFF. Since
    /// 2026-10-12 (spec population-fixed-psvs) a 10th column `positions`: per column, the candidates' 0-based genome
    /// positions in `candidates` order joined by `/` (`.` = none: the candidate has no base at that column, or the
    /// proof is off the two-form path), columns joined by `,`; each candidate's chrom is its copy's in
    /// `<out>.family_join.tsv`.
    #[arg(long, default_value_t = false)]
    dump_star: bool,
    /// spec 2026-10-12-population-fixed-psvs: a `psv_population.tsv` (bench/popfix/table.py). Writes
    /// `<out>.population_tier.tsv`, one row per (molecule, family) that goes through the read-star certificate — on the
    /// default path every AS-tied molecule, contested (primary MAPQ < 60) or not; under `--no-as-tied-only` every
    /// molecule, including the uncontested ones that then fall back to their placement (see `--psv-fixed-only`) — plus
    /// any contested row that never reached the certificate (no candidate), written `NA`/`NA`/`0`. Columns:
    /// `status_all`/`copy_all` = the emitted assignments.tsv row's call; `status_fixed`/`copy_fixed` = the read-star
    /// certificate on population-FIXED PSV columns only (a column counts for a pair of candidates only where both
    /// candidates' genome positions are FIXED; `n_dec_fixed` = its decisive columns); `tier` PORTABLE = both assign the
    /// same copy, REFERENCE_ONLY = the run assigns but the fixed-only certificate does not (or picks another copy),
    /// UNASSIGNED = the run does not assign. Requires `--families` and the default read-star path (genomic, two-form,
    /// pooled molecules); refused with `--absent-copies`, `--iterative-prune` (they run the certificate more than once
    /// per molecule or remap calls after it), `--indel-psv` (an indel column could count as FIXED) and
    /// `--union-certificate` (it rewrites calls after the closure). Table sanity before any read: a table with no FIXED
    /// site is an error; FIXED sites none of which lies inside a catalog copy's span (chrom + [start, end)) are a
    /// warning (chrom naming, reference build, another catalog?), an error under `--psv-fixed-only`; the count is
    /// printed. Default OFF: without it no output changes except two metadata rows in params.tsv (`psv_population`
    /// `NONE`, `psv_fixed_only` `false`); separately, `--dump-star`'s `star_reads.tsv` now always carries a 10th
    /// `positions` column.
    #[arg(long)]
    psv_population: Option<String>,
    /// With `--psv-population`: the read-star certificate on population-FIXED PSV columns only IS the decision for
    /// every molecule that goes through the certificate (the molecules `--psv-population` lists); the later gates
    /// (origin certificate, tie-outside) still apply after it, and a sole candidate is never promoted (it rests on no
    /// PSV). The full-column certificate plays no part in the call, so this flag can ASSIGN a molecule the
    /// full-column certificate abstained on (and abstain on, or move, one it assigned): `assigned` in assignments.tsv
    /// means "decided on FIXED columns". The tier file's PORTABLE means the emitted call and the fixed-only certificate
    /// agree — in a run without this flag, that both certificates agree; under it the emitted call is already the
    /// fixed-only one, so PORTABLE marks a fixed-only call that survived the later gates. The `posterior`,
    /// `sibling_identity` and `n_cols_vs_nearest_sibling` outputs still reflect all columns. With `--no-as-tied-only`
    /// it needs `--no-placement-assign` (R31): there the uncontested molecules (primary MAPQ >= 60) go through the
    /// certificate too, but the placement fallback would assign the ones the fixed-only certificate does not (a sole
    /// candidate is Tied under this flag) and `--placement-first` would override it, writing `assigned` rows no FIXED
    /// column backs; with placement off every call is the fixed-only certificate's. Refused together with
    /// `--vg-realign`, `--vg-realign-correct` and `--union-certificate` (they rewrite the best copy / status after the
    /// read-star closure). Under this flag the
    /// `readthrough_into` column and the `readthrough_explained` count can differ from a non-strict run for molecules
    /// whose best copy moved (the read-through credit is withdrawn, fail-closed).
    #[arg(long, default_value_t = false)]
    psv_fixed_only: bool,
    /// Escape hatch (§6fm): count every read-star hit for a candidate even when it does not overlap the
    /// candidate's unit inside the target (the §6fd behaviour).
    #[arg(long, default_value_t = false)]
    no_read_star_hit_in_unit: bool,
    /// Escape hatch (§6fp): certify against the genomic locus alone (the §6fd form) instead of the better of
    /// locus and expressed chain per candidate.
    #[arg(long, default_value_t = false)]
    read_star_genomic_only: bool,
    /// Escape hatch (§6fq): do NOT assign uncontested molecules (primary MAPQ ≥ 60) to their placement; run the
    /// certificate machinery on every molecule as before.
    #[arg(long, default_value_t = false)]
    no_placement_assign: bool,
    /// §6fq variant: the placement OVERRIDES the machinery's certified call on uncontested molecules (the pure
    /// "any assembler would" rule). Default is certified-first with the placement as the fallback.
    #[arg(long, default_value_t = false)]
    placement_first: bool,
    /// Escape hatch (§6ft): no read-through certificate — every unaligned base counts against the candidate.
    #[arg(long, default_value_t = false)]
    no_readthrough_certificate: bool,
    /// ⭐ O2-8c (§6eo): discover PSV columns on the GENOMIC alignment of the copies' spans (exons + introns,
    /// reverse-complement retry for inverted duplications) instead of their spliced sequences. Read-chain units
    /// of unequal exon composition sent the spliced star projection to min_p 3e-270 on a wrong call (register
    /// 683); SEDEF core hulls are collinear genomic segments. Default OFF ⟹ byte-identical
    #[arg(long, default_value_t = false)]
    psv_genomic: bool,
    /// εⱼ used for an editing-flagged PSV column in the certificate (the rate a base shows the other allele
    /// by editing rather than sequencing error). Default 0.2.
    #[arg(long, default_value_t = 0.2)]
    edit_rate: f64,
    /// IsoCon-style iterative copy pruning: after assignment, repeatedly merge copies that have no read with
    /// significant evidence distinguishing them from their nearest neighbor, reassigning reads until all
    /// surviving copies are defensible. Default OFF (byte-identical baseline).
    #[arg(long, default_value_t = false)]
    iterative_prune: bool,
    /// RE-EXPRESS THE COPY ASSIGNMENT IN PHASING VOCABULARY (PS/HP tags + a GFA). This runs NO phasing
    /// algorithm of its own: it is a RELABELING of the assignment this binary already computed —
    /// phase set = family, haplotype = the assigned copy, unphased (-1) = abstained (ambiguous/tied).
    /// Measured: over 6 historical runs / 119,524 read-rows the multiset of
    /// `(read_name, family, haplotype)` equals `(read_name, family, assigned_copy-if-assigned-else -1)`
    /// EXACTLY, symmetric difference 0. (Compare per read NAME and you get a spurious mismatch — read
    /// names repeat within a family; the identity is only visible as a multiset.)
    /// Writes `<out>.phase_blocks.tsv` (one PHASE SET per family), `<out>.phased_haplotypes.tsv` (each
    /// copy's `pos:allele` PSV string), `<out>.phased_reads.tsv` (read → copy, with `n_psv_spanned` =
    /// `n_decisive` and `margin` = the assignment's log-LR margin), and `<out>.phase.gfa`.
    /// Block ≙ PS tag, haplotype ≙ HP tag, so downstream phasing tooling can consume it.
    /// ⚠ HISTORICAL NOTE: this help previously claimed a "min-path-cover over the PSV graph". No such
    /// computation exists in the O2 path — see `docs/copy_assignment_definition.md` §9.4.
    #[arg(long, default_value_t = false)]
    phase: bool,

    /// Optional gene annotation (GFF3/GTF/BED) to tag in-genome copies annotated vs unannotated in the
    /// --phase copy graph. Without it, in-genome copies are tagged `annotation-unknown`.
    #[arg(long)]
    gff: Option<String>,

    /// Skip the POA homology DIAGNOSTIC pass. It is the dominant per-region cost (the poasta all-pairs
    /// alignment over candidate rep pairs — ~85% of wall-clock on dense families) but is purely diagnostic:
    /// families come from the de-tie conflict graph, so the emitted families/assignments/abundance are
    /// BYTE-IDENTICAL with or without it. Only the `.fallback.tsv` report and the POA edge counts in the log
    /// are lost. STRONGLY recommended for genome-wide sweeps (measured ~6.8× faster on the heaviest family).
    /// Equivalent to setting `RUSTLE_SKIP_POA_DIAGNOSTIC=1`.
    #[arg(long, default_value_t = false)]
    skip_poa_diagnostic: bool,


    /// GENOME-WIDE MEMORY (`docs/archive/2026-11/LEDGER_O1.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)`): read each region twice — first every record LIGHT (name,
    /// scores, span; no sequence), decide the AS-tied molecules exactly as the AS-tied gate does, then load FULL records for
    /// those molecules only. The gate keeps exactly those records anyway, so families, assignments and abundance are unchanged;
    /// peak memory follows the tied reads instead of every read in the copy windows. Refused with the options that read every
    /// record (`--no-as-tied-only`, `--recover-copies`, `--tied-seed`, `--gtf`, `--flag-missing-copies`,
    /// `--admit-aligner-disagreement`, `--assemble-only`, `RUSTLE_READTHROUGH_JUNCTIONS`).
    #[arg(long)]
    tied_prefilter: bool,

    /// Discover reference-ABSENT (collapsed) copies from reads and re-thread the abstain pool against them
    /// (two-stage freeze; default OFF = byte-identical). Candidates failing the admission gate are written
    /// to `<out>.dna_needs.tsv`.
    #[arg(long, default_value_t = false)]
    absent_copies: bool,

    /// EXPERIMENT-ONLY override of the reference-absent admission gate's cluster floor
    /// (`absent_copy.rs` gate 1, `n_clusters >= min_clusters`). Unset = the shipping default 3, and
    /// output is byte-identical to a build without this flag.
    ///
    /// Gate 1 is an identifiability claim, NOT a tuning knob: below three co-varying clusters a
    /// second COPY is indistinguishable from a heterozygous ALLELE without DNA copy-number data.
    /// Lowering it in production manufactures false positives. The one legitimate use is a
    /// removal-recovery ablation (V4b), where a known copy is DELETED from the assembly, so copy
    /// status holds BY CONSTRUCTION and the gate is re-asking a question the design already
    /// answered — and where it is unreachable anyway (deleting one copy of a 3-copy family leaves
    /// at most 2 clusters). Such a run is interpretable ONLY beside the identical INTACT-assembly
    /// control at the same value: if the control also admits a copy, the recovery is an artefact.
    ///
    /// A value that is not a positive integer falls back to 3 (a typo must not disable the gate).
    #[arg(long, value_name = "N")]
    absent_min_clusters: Option<usize>,

    /// Opt-in augment-and-linearize REPORT (requires --absent-copies; no-op otherwise): compute a
    /// `LinearizeCertificate` for every Stage-2-admitted reference-absent candidate and write it to
    /// `<out>.linearize.tsv`. This costs one minimap2 realign-pool subprocess per admitted candidate, so it
    /// is OFF by default — plain `--absent-copies` keeps its prior admission cost and emits no certificate
    /// file (byte-identical to the pre-feature `--absent-copies` output). `--linearize-gate` implies this.
    #[arg(long, default_value_t = false)]
    linearize: bool,

    /// Opt-in augment-and-linearize GATE (implies --linearize; requires --absent-copies; no-op otherwise): a
    /// Stage-2 candidate whose `LinearizeCertificate` verdict is NOT `Linearizes` (its MAPQ-0 read pool does
    /// not land on it distinguishably more often than on a dinucleotide-shuffled decoy) is DEMOTED — written
    /// to `<out>.dna_needs.tsv` instead of admitted as a copy. Because it turns the certificate into an
    /// admission decision it also enables the certificate computation + `<out>.linearize.tsv` report (as if
    /// `--linearize` were set). Default OFF: admission is unchanged (byte-identical to plain --absent-copies).
    #[arg(long, default_value_t = false)]
    linearize_gate: bool,

    /// Emit `<out>.posterior.tsv`: per read, the soft per-copy POSTERIOR and the consistent ZONE (the genomic
    /// region of the copies it is compatible with) — the Bayesian complement to the hard assign/abstain, so an
    /// unassignable (Tied) read is localized to a zone with a distribution instead of a bare flag. The prior is
    /// uniform by default; set `RUSTLE_POSTERIOR_PRIOR=abundance` to weight by the EM copy abundance. Default off.
    #[arg(long, default_value_t = false)]
    posterior: bool,

    /// Run the EM soft-relaxation (Vollger 2019 PSV correlation-clustering, maximum-likelihood soft
    /// version) over each family's PSV evidence and emit `<out>.em.tsv` (per-read soft posterior +
    /// K-frontier label) and `<out>.em_abundance.tsv` (per-copy recovered abundance). This is a
    /// PSV-only reduction of the gate likelihood (editing-filtered; junctions and per-base quality
    /// are NOT used), so per-read labels may differ from the hard `.assignments.tsv` gate on
    /// junction/quality-resolvable reads; the abundance estimate is robust to these. `.em_abundance.tsv`
    /// is the convergent, gate-likelihood EM (the estimator the consistency theorem describes); it
    /// uses `error_rate` and a convergence gate, so its `pi_hat` can differ from the legacy
    /// `.quant.tsv` (`soft_quantify_em`, fixed error 0.01 / 100 iters) -- prefer `.em_abundance.tsv`
    /// for the theorem's estimator. Additive: leaves `.assignments.tsv`/`.families.tsv`/`.quant.tsv`
    /// byte-identical. Default off.
    #[arg(long, default_value_t = false)]
    em: bool,
    /// Max E/M sweeps for `--em`.
    #[arg(long, default_value_t = 500)]
    em_max_iter: usize,
    /// EM convergence tolerance (absolute+relative on the observed-data log-likelihood) for `--em`.
    #[arg(long, default_value_t = 1e-6)]
    em_eps: f64,

    /// Reference-free RNA single-copy expression floor (lambda_global): the genome-wide median
    /// n_reads over single-copy transcripts, precomputed by
    /// `bench/rna_copy_number_depth.py::global_single_copy_anchor` -- an RNA-only quantity, NOT
    /// genomic. When given, enables the `depth_cn` column of `<out>.famcn_readonly.tsv` (else
    /// `NA`); this file is ALWAYS written (additive; independent of every other output).
    #[arg(long)]
    lambda_global: Option<f64>,

    /// Read lambda_global from a `gw_family_catalog --single-copy-baseline` `<prefix>.lambda_global.tsv`
    /// instead of passing the scalar by hand. `--lambda-global <f64>` (if given) takes precedence. This makes
    /// the copy-number normalizer an in-binary quantity rather than an external-script number.
    #[arg(long)]
    lambda_file: Option<String>,

    /// VG re-align supplement (opt-in): for every co-located family, re-align each poor-fit/candidate
    /// read (low MAPQ, heavy clipping, or high divergence — `vg_realign::is_candidate`) to the family's
    /// copy-paths and record the decision (`reassigned` / `rejected` / `novel-candidate`) to
    /// `<out>.vg_realign.tsv`. FEEDS BACK into the assignment: BOTH the correction leg (re-thread + reassign
    /// among existing copies) AND the admission leg (admit novel-read pools as NEW copies — genome-touching,
    /// widens the roster). Default off; when off, every output is byte-identical. Use `--vg-realign-correct`
    /// for the correction leg WITHOUT the FP-risk admission.
    #[arg(long, default_value_t = false)]
    vg_realign: bool,

    /// VG re-align CORRECTION leg ONLY (opt-in): re-thread hard reads through the family copy-paths and
    /// correct their assignments among the EXISTING copies, WITHOUT admitting novel copies (no genome touch,
    /// no roster widening). The safe VG-native assignment leg. Off by default; byte-identical when off.
    #[arg(long, default_value_t = false)]
    vg_realign_correct: bool,

    /// Define family MEMBERSHIP by E_r transcript homology instead of the E_c read-conflict graph. The
    /// conflict graph links two copies only when reads map ambiguously between them, so a copy whose reads
    /// all map uniquely is dropped from its family and its reads come back `tied` — not because they are
    /// unassignable, but because their true copy was never admitted. Conflict, PSVs, and chi(H) remain
    /// within-family. Admitting a dropped copy enlarges the copy set, so the Bonferroni certificate
    /// alpha/(K-1) tightens and existing assignments shift; this is why the mode is opt-in. Requires
    /// minimap2 (honors RUSTLE_MINIMAP2); aborts rather than falling back to the conflict graph.
    #[arg(long, default_value_t = false)]
    homology_primary: bool,

    /// DISABLE the mutual-homology + distinct-locus family gate. Refinement is ON BY DEFAULT: each co-located
    /// family must have its copies MUTUALLY HOMOLOGOUS (the shared E_r primary tier -- `-k 11 -w 5` at
    /// `sensitive_identity` 0.60 by default since X.4, `-x asm20` at 0.80 under `RUSTLE_ER_SENSITIVE_ONLY=0`
    /// -- cov-of-shorter>=0.50)
    /// across >= 2 distinct loci.
    /// ⚠ This is NOT "the same criterion `gw_family_catalog` refines by" and the two paths do NOT
    /// automatically agree — that claim was false from D1 (2026-08-09) onward and is corrected here
    /// (O-4). `gw_family_catalog`'s DEFAULT homology catalog does not call refine at all
    /// (`refine_enabled` = `refine_flag || !o1_homology`), so it applies no such gate; and where refine
    /// DOES run it additionally UNIONS a genomic-span tier in (see `additive_genomic_tier`), which the
    /// catalog's own E_r site never does. Both facts are certified per run: `additive_genomic_tier` in
    /// `<prefix>.rule.tsv` and `n_edges_genomic_tier_added` in `<prefix>.refine.params.tsv`.
    /// Without this gate the conflict oracle admits large-gene mis-chains (PBX1) and
    /// repeat-bridges as families (`bench/GW_CATALOG_FP_AUDIT.md`). `--no-refine` assigns the raw families and
    /// needs no minimap2.
    #[arg(long, default_value_t = false)]
    no_refine: bool,

    /// Keep unspliced readthrough transcripts as candidate copies. A single-exon de-novo transcript that
    /// engulfs >= 5 distinct splice junctions (each with >= 2 reads) is intronic pileup / unspliced pre-mRNA,
    /// not an mRNA, and is dropped by default. Validated on 15 such transcripts (minimum 14 engulfed
    /// junctions) against 260 expressed intronless genes (maximum 4), including the EEF1A1 retrocopy whose
    /// spliced parent cross-maps onto it. Pass this to disable the filter and reproduce the old behaviour.
    #[arg(long, default_value_t = false)]
    keep_readthrough: bool,

    /// EXPERIMENTAL, OFF BY DEFAULT. Admit a single-rep locus whose reads are ambiguously placed (MAPQ 0) at a
    /// rate incompatible with a unique locus as a multi-copy family with `n_copies = chi(H)`, reads certified
    /// tied, no per-copy sequence materialised.
    ///
    /// ⚠ The instrument detects unresolvable PARALOGY, not collapse. It fires on EEF1A1, whose MAPQ-0 reads
    /// align to processed pseudogenes on other chromosomes, and reports chi(H) = 7 for a one-copy locus. A copy
    /// genuinely absent from the reference would pile reads on at HIGH mapq, giving depth excess and no
    /// ambiguity -- which is why SDA detects collapses by depth. Do not use for copy number.
    #[arg(long, default_value_t = false)]
    collapse_gate: bool,

    /// NO-OP in copy_assign: this flag parses here but has no consumer in this binary. The
    /// collapse-enumeration gate (re-admitting near-identical <2-RNA-loci families as K0_COLLAPSED
    /// copy NUMBER, `<out>.collapsed.tsv`) runs only in `gw_family_catalog` -- use `--collapse-enumerate`
    /// there instead. Kept here only so `RUSTLE_COLLAPSE_ENUMERATE`/CLI parsing doesn't hard-error;
    /// NOT wired into copy_assign's per-read assignment path (that would violate the
    /// COPY-NUMBER-ONLY contract of this feature).
    #[arg(long, default_value_t = false)]
    collapse_enumerate: bool,

    /// Background per-read ambiguity rate for the collapse test (fraction of PRIMARY reads at MAPQ 0
    /// genome-wide). Must be a genome-wide quantity: a region-local estimate is degenerate, since in a
    /// collapsed window the reads outside the assembled rep are precisely the ambiguous ones. Default is the
    /// value measured on GGO_mm.bam (5785 / 4404440 = 0.001313). Recompute per sample with:
    ///   `echo $(( $(samtools view -c -F 2308 b.bam) - $(samtools view -c -F 2308 -q 1 b.bam) ))`
    #[arg(long)]
    eps_amb: Option<f64>,

    /// Apply the assemble gate's `min_reads` per ISOFORM (the pre-fix behaviour) instead of per LOCUS.
    /// Diagnostic: use to isolate the effect of junction-incidence pooling.
    #[arg(long, default_value_t = false)]
    no_pool_locus_support: bool,

    /// §6z6 (`docs/archive/2026-09/PREREG_primary_dedupe_2026-09-22.md`): keep PRIMARY reads that share
    /// (chrom, start, end, intron chain) with another read of the region instead of collapsing them to one.
    /// The historical key (default) was written to drop a record fetched twice from two overlapping copy
    /// windows, but it also collapses DISTINCT molecules with identical coordinates — 25-32% of primary
    /// records on A119b, ~23% of its 2-read chains pushed below pass-1's floor. With this flag a record is
    /// dropped only if it overlaps a window already fetched for the region (a true double-fetch).
    /// ⛔ Not the default: the shipped polish was fitted on de-duplicated counts and loses more matching
    /// chains than the raw assembly gains (human dev −147, gorilla held-out −1,096 at +3.2 pts precision).
    /// Byte-identical when unset.
    #[arg(long, default_value_t = false)]
    keep_coordinate_duplicates: bool,

    /// Seed candidate loci from AS-tied secondary reads that share an intron chain, even with no primary
    /// (recovers covered-but-tied K=0 copies as detected-but-unassignable). Implies fetching tied secondaries.
    #[arg(long, default_value_t = false)]
    tied_seed: bool,

    /// CONSUME the O1 catalog: a `gw_family_catalog` `<out>.copies.tsv`. Those rows ARE the copy set for the
    /// swept regions — this binary then detects NOTHING. Reads still come from `--bam`; only the copy set is
    /// supplied.
    ///
    /// # Why
    /// O1 and O2 share one node type, one edge engine and one admission primitive BY FUNCTION CALL and
    /// nothing BY FILE, so each binary re-derived its own families and the two tables had no join key
    /// (`GWFAM{i}` vs `CAFAM{i}`, assigned independently). Measured at defaults, they built different
    /// objects: the GSTM catalog has 4 copies where `copy_assign` found 0 families on 6031 reads. With
    /// `--families` the two copy sets agree BY CONSTRUCTION, and every emitted row carries the catalog's own
    /// `family_id` (so `family_id` here IS `GWFAM{i}`, not `CAFAM{i}`) plus a `<out>.family_join.tsv`
    /// mapping each assigned copy back to its `(family_id, copy_idx, tid)` catalog row.
    ///
    /// # What is switched OFF (documented, not silent)
    /// Family CONSTRUCTION, in full: pass-1 skeletons, the assemble gate, locus collapse, the membership
    /// oracle (E_c conflict graph / E_r homology), the POA diagnostic, co-location, the REFINE gate
    /// (`--no-refine` becomes moot), and the thin-locus RESCUE leg (it ADDS copies below the assembly read
    /// floor). Anything else that would change the roster is REFUSED rather than silently applied:
    /// `--absent-copies`, `--vg-realign` (admission leg), `--iterative-prune`, `--collapse-gate`,
    /// `--tied-seed`, `--recover-copies`. `--vg-realign-correct` is allowed (it only re-threads reads among
    /// the given copies). `--min-copies`/`--win` are not applied: the catalog already decided membership.
    ///
    /// # Contract (all loud, none silent)
    /// Every supplied copy must (a) be named by the `copies.tsv` header columns, (b) fall inside some
    /// `--region`/`--regions` entry on its OWN chromosome (c) have a sequence (see `--copies-fa`), and
    /// (d) have at least one overlapping read in the BAM, unless its row says `n_reads` 0 or `member_status`
    /// `partner` or `candidate` (an O3 candidate copy, spec 2026-10-02 §7). A violation aborts the run.
    ///
    /// A CROSS-CHROMOSOME family (RABL2's 5 contigs) is not truncated to whichever copies happen to fall
    /// in one region (2026-09-15): its reads are gathered directly from every one of its copies' own
    /// (chromosome, span) windows and pooled before assignment, via a synthetic `~xchrom~<family_id>`
    /// sweep key (see `catalog_input::group_families`/`load_supplied_families`). `detect_and_assign` then hands
    /// the family the reads on EVERY chromosome carrying one of its copies and matches each read only to the
    /// copies on its OWN chromosome (`read_chroms`), so coinciding coordinates on different chromosomes no longer
    /// cross-attribute. Still chromosome-blind for such a family: the read-through cut, the mosaic breakpoint
    /// stamp, and `in_copy`/`primary_local` (compared with the sweep key, so they read false).
    ///
    /// ⚠ 2026-10-02 behaviour changes (spec docs/superpowers/specs/2026-10-02-o3-candidates-design.md §9b): (R3) a
    /// cross-chromosome family is assigned the reads on EVERY chromosome carrying one of its copies, each matched only
    /// to the copies of its own chromosome (before: the reads of its first chromosome only), so its rows differ from
    /// earlier runs; (R15) a sweep bound to no family whose region holds a read window of a cross-chromosome family
    /// no longer registers its AS-tied molecules as tied outside the catalog (§6gz), which had demoted that family's
    /// own `assigned` verdicts to `tied`. A catalog without cross-chromosome families gives the same rows as before.
    #[arg(long)]
    families: Option<String>,

    /// The `gw_family_catalog` `<out>.copies.fa` beside `--families`. When given, each copy's spliced
    /// sequence is the catalog's OWN emitted bytes (checked against its `copies.tsv` row: chrom, span,
    /// strand, exon count) — so O2 assigns against exactly the sequence O1 defined the family with, with no
    /// reconstruction step that could differ. Without it the sequence is rebuilt from `--fasta` at the
    /// catalog's exon coordinates through the SAME `build_spliced_seq` the catalog used, and the strand it
    /// derives from the junction motifs must match the strand the catalog recorded (a mismatch means the
    /// FASTA is not the assembly the catalog was built against, and aborts). Prefer `--copies-fa`.
    #[arg(long)]
    copies_fa: Option<String>,

    /// Assign only the `--families` families whose ids FILE lists (one id per line, blank lines ignored). The rows
    /// are selected right after the table is parsed and BEFORE every contract check, so the checks (regions, sequences,
    /// reads) apply to exactly the families assigned. An id the table does not hold aborts the run, as does a selection
    /// that keeps no family. With `--skip-families` too, a family must be listed here and not there. For the driver's
    /// two-run O2 split (spec 2026-10-02 §7): the families with an O3 candidate copy on the augmented genome and BAM,
    /// the others on the originals. Unset: the table as given, byte-identical.
    #[arg(long)]
    only_families: Option<String>,

    /// Assign every `--families` family EXCEPT those whose ids FILE lists (one id per line); same contract as
    /// `--only-families` (unknown ids abort; nothing left aborts). Unset: the table as given, byte-identical.
    #[arg(long)]
    skip_families: Option<String>,
}

fn status_str(s: AssignStatus) -> &'static str {
    match s {
        AssignStatus::Assigned => "assigned",
        AssignStatus::Ambiguous => "ambiguous",
        AssignStatus::Tied => "tied",
    }
}

/// spec 2026-10-12-population-fixed-psvs: the flag combinations `--psv-population` / `--psv-fixed-only` can run
/// under. The fixed-only certificate lives in the pooled (molecule-observation) genomic two-form read-star path —
/// the only path that computes genome positions per column — so a request under any escape flag that leaves that
/// path would silently produce no tiers; refuse it and name the flag instead.
fn check_population_flags(
    population: bool,
    fixed_only: bool,
    two_form_genomic: bool,
    molecule_pool: bool,
) -> Result<(), String> {
    if fixed_only && !population {
        return Err("--psv-fixed-only needs --psv-population FILE".into());
    }
    if population && !two_form_genomic {
        return Err("--psv-population needs the default read-star path (genomic, two-form); drop --read-star-unit / --read-star-genomic-only".into());
    }
    if population && !molecule_pool {
        return Err("--psv-population needs the pooled read-star path; drop --no-molecule-observations".into());
    }
    Ok(())
}

/// Final review R30: what `--psv-population` (strict or not) needs and refuses. It needs `--families`: the tiers are keyed
/// by the catalog's copies and the table is checked against their spans (`population_table_check`). It refuses the levers
/// that run the certificate more than once per molecule or rewrite a call after the read-star closure, since
/// `population_tier.tsv` pairs each emitted row with the FIRST tier its molecule registered. `--absent-copies` and
/// `--iterative-prune` are already refused with `--families` (`load_supplied_families`); the guard is explicit anyway so
/// the population contract does not rest on another flag's.
fn check_population_scope(
    population: bool,
    families: bool,
    absent_copies: bool,
    iterative_prune: bool,
    indel_psv: bool,
    union_certificate: bool,
) -> Result<(), String> {
    if !population {
        return Ok(());
    }
    if !families {
        return Err(
            "--psv-population requires --families: the tiers are keyed by the catalog's copies and the table is checked against their spans"
                .into(),
        );
    }
    for (on, flag, why) in [
        (
            absent_copies,
            "--absent-copies",
            "re-threads abstained molecules through a second certificate pass, so a molecule registers several tiers and population_tier.tsv would pair the first",
        ),
        (
            iterative_prune,
            "--iterative-prune",
            "merges copies and remaps their molecules after the certificate, promoting a call to assigned on the full-column posterior (>= 0.9 of its mass), outside the fixed-only rule",
        ),
        (
            indel_psv,
            "--indel-psv",
            "adds indel columns whose genome positions would be looked up as substitution sites (an indel column could count as FIXED)",
        ),
        (
            union_certificate,
            "--union-certificate",
            "rewrites the status after the read-star closure, so population_tier.tsv would pair the per-family tier with the union's call",
        ),
    ] {
        if on {
            return Err(format!("--psv-population cannot be combined with {flag}: it {why}"));
        }
    }
    Ok(())
}

/// R30 table sanity: how many of the table's FIXED sites (0-based `(chrom, pos)`) fall inside some catalog copy's span
/// (`chrom` + half-open `[start, end)`). Spans are merged per chrom, so a site in two overlapping copies counts once.
fn count_fixed_in_spans<'a>(
    fixed: impl IntoIterator<Item = &'a (String, u64)>,
    spans: &[(String, u64, u64)],
) -> usize {
    let mut by_chrom: std::collections::HashMap<&str, Vec<(u64, u64)>> = std::collections::HashMap::new();
    for (c, s, e) in spans {
        if s < e {
            by_chrom.entry(c.as_str()).or_default().push((*s, *e));
        }
    }
    for v in by_chrom.values_mut() {
        v.sort_unstable();
        let mut merged: Vec<(u64, u64)> = Vec::with_capacity(v.len());
        for &(s, e) in v.iter() {
            match merged.last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        *v = merged;
    }
    fixed
        .into_iter()
        .filter(|(c, p)| {
            by_chrom.get(c.as_str()).map_or(false, |v| {
                let i = v.partition_point(|&(s, _)| s <= *p); // intervals starting at or before p
                i > 0 && *p < v[i - 1].1
            })
        })
        .count()
}

/// R30 table sanity verdict for `--psv-population PATH`: the stderr lines to print, or the error. `n_fixed` = the table's
/// FIXED sites, `n_in_span` = those inside a catalog copy's span (`count_fixed_in_spans`). No FIXED site at all is an
/// error; none on a catalog copy is a warning naming the likely causes, an error under `--psv-fixed-only` (no molecule
/// could be assigned).
fn population_table_check(path: &str, n_fixed: usize, n_in_span: usize, strict: bool) -> Result<Vec<String>, String> {
    if n_fixed == 0 {
        return Err(format!("--psv-population: no FIXED sites in {path}"));
    }
    let mut lines = vec![format!(
        "[copy_assign] --psv-population {path}: {n_fixed} FIXED sites, {n_in_span} inside a catalog copy's span{}",
        if strict { " (decide on FIXED PSVs only)" } else { "" }
    )];
    if n_in_span == 0 {
        let what = format!(
            "0 of {n_fixed} FIXED sites lie inside a catalog copy's span (chrom + [start, end)); check the chrom naming (e.g. chr1 vs 1), the reference build the table was made on, and that it was made for this catalog"
        );
        if strict {
            return Err(format!(
                "--psv-population {path}: {what}; under --psv-fixed-only no molecule could be assigned"
            ));
        }
        lines.push(format!(
            "[copy_assign] WARNING: --psv-population {path}: {what}; no molecule can be PORTABLE"
        ));
    }
    Ok(lines)
}

/// The read-star path switches exactly as `AssignParams` receives them; shared with `population_guards`, which runs
/// before the parameters are built.
fn read_star_genomic_on(a: &Args) -> bool {
    a.read_star_genomic && !a.read_star_unit
}
fn read_star_two_form_on(a: &Args) -> bool {
    !a.read_star_genomic_only
}
fn molecule_pool_on(a: &Args) -> bool {
    a.molecule_observations && !a.no_molecule_observations
}

/// Every `--psv-population` / `--psv-fixed-only` flag guard, from the arguments alone (R30: before any file or BAM is read).
/// What `--rescue-singletons` groups reads by: the intron chain, and for an unspliced read (no chain) the copy it was
/// assigned to. Audit round 70: every unspliced read shared the empty chain, so reads of copies far apart became one
/// transcript from the smallest start to the largest end.
/// `catalog_idx` is numbered per family, so the family is part of the key (copy 0 of two families was one transcript).
fn rescue_key(chain: &[(u64, u64)], family_id: &str, catalog_idx: &str) -> (Vec<(u64, u64)>, String) {
    (chain.to_vec(), if chain.is_empty() { format!("{family_id}\t{catalog_idx}") } else { String::new() })
}

/// `--posterior`'s zone: the span, on the top copy's contig, of the copies above the floor (`idx`, best first).
fn posterior_zone(spans: &[(String, u64, u64)], idx: &[usize]) -> (String, u64, u64) {
    let Some(top) = idx.iter().find_map(|&c| spans.get(c)) else { return (String::new(), 0, 0) };
    let on = || idx.iter().filter_map(|&c| spans.get(c)).filter(|s| s.0 == top.0);
    (top.0.clone(), on().map(|s| s.1).min().unwrap_or(0), on().map(|s| s.2).max().unwrap_or(0))
}

fn population_guards(a: &Args) -> Result<()> {
    for (on, flag) in [(a.union_certificate, "--union-certificate"), (a.phase, "--phase"), (a.posterior, "--posterior"), (a.em, "--em")] {
        anyhow::ensure!(!(a.assemble_only && on), "{flag} reads the assignment, which --assemble-only does not run");
    }
    anyhow::ensure!(
        !(a.read_star_junctions && read_star_genomic_on(a)),
        "--read-star-junctions needs --read-star-unit: the genomic read-star builds no junction list, so the flag would decide nothing"
    );
    check_population_flags(
        a.psv_population.is_some(),
        a.psv_fixed_only,
        read_star_genomic_on(a) && read_star_two_form_on(a),
        molecule_pool_on(a),
    )
    .map_err(|e| anyhow::anyhow!(e))?;
    check_population_scope(
        a.psv_population.is_some(),
        a.families.is_some(),
        a.absent_copies,
        a.iterative_prune,
        a.indel_psv,
        a.union_certificate,
    )
    .map_err(|e| anyhow::anyhow!(e))?;
    check_fixed_only_escapes(a.psv_fixed_only, a.vg_realign, a.vg_realign_correct, a.union_certificate)
        .map_err(|e| anyhow::anyhow!(e))?;
    check_fixed_only_placement(a.psv_fixed_only, a.no_as_tied_only, a.no_placement_assign)
        .map_err(|e| anyhow::anyhow!(e))?;
    check_family_best(a.psv_family_best, a.psv_clusters).map_err(|e| anyhow::anyhow!(e))?;
    Ok(())
}

/// `--psv-family-best` filters the reads of the `--psv-clusters` pass and does nothing without it: refuse it alone, at startup
/// rather than after the run.
fn check_family_best(psv_family_best: bool, psv_clusters: bool) -> Result<(), String> {
    if psv_family_best && !psv_clusters {
        return Err("--psv-family-best filters the reads of the --psv-clusters pass; add --psv-clusters".into());
    }
    Ok(())
}

/// R31: under `--no-as-tied-only` the §6fq placement fallback assigns the uncontested molecules the certificate did not
/// (and `--placement-first` overrides it), so a strict run would write `assigned` rows no FIXED column backs — a sole
/// candidate, Tied under strict by R24, is then assigned by placement. Refuse `--psv-fixed-only` there unless
/// `--no-placement-assign` switches the placement path off. Non-strict `--psv-population` is not affected.
fn check_fixed_only_placement(fixed_only: bool, no_as_tied_only: bool, no_placement_assign: bool) -> Result<(), String> {
    if fixed_only && no_as_tied_only && !no_placement_assign {
        return Err(
            "--psv-fixed-only cannot be combined with --no-as-tied-only while placement is on: the placement fallback \
             (and --placement-first) assigns uncontested molecules the fixed-only certificate did not (a sole candidate is \
             Tied under --psv-fixed-only), so assignments.tsv would hold calls no FIXED column backs; add \
             --no-placement-assign"
                .into(),
        );
    }
    Ok(())
}

/// `--psv-fixed-only` makes the read-star certificate's fixed-only verdict THE decision. These three levers rewrite
/// the best copy / status AFTER the read-star closure, outside that rule, so a strict run under them would report
/// calls that are not fixed-only calls; refuse the combination and name the flag.
fn check_fixed_only_escapes(
    fixed_only: bool,
    vg_realign: bool,
    vg_realign_correct: bool,
    union_certificate: bool,
) -> Result<(), String> {
    if !fixed_only {
        return Ok(());
    }
    for (on, flag) in [
        (vg_realign, "--vg-realign"),
        (vg_realign_correct, "--vg-realign-correct"),
        (union_certificate, "--union-certificate"),
    ] {
        if on {
            return Err(format!(
                "--psv-fixed-only cannot be combined with {flag}: it rewrites the best copy / status after the read-star closure, outside the fixed-only rule"
            ));
        }
    }
    Ok(())
}

/// Tier-join sanity for `population_tier.tsv`: the stderr line and whether to warn. `n_na_rows` = contested rows written
/// without a tier; the only expected cause is the orphan early return (a molecule with no candidate never reaches the
/// certificate), so more NA rows than orphans means some registered tier did not join its assignments row.
fn tier_join_summary(n_registered: usize, n_tier_rows: usize, n_na_rows: usize, n_orphans: usize) -> (String, bool) {
    (
        format!(
            "tiers registered {n_registered}, rows written with a tier {n_tier_rows}, contested rows written as NA {n_na_rows}, orphan contested rows {n_orphans}"
        ),
        n_na_rows > n_orphans,
    )
}

/// The portability tier of a molecule from the run's call and the fixed-only certificate's.
fn tier_name(s_all: AssignStatus, c_all: usize, s_fixed: AssignStatus, c_fixed: usize) -> &'static str {
    match (s_all, s_fixed) {
        (AssignStatus::Assigned, AssignStatus::Assigned) if c_all == c_fixed => "PORTABLE",
        (AssignStatus::Assigned, _) => "REFERENCE_ONLY",
        _ => "UNASSIGNED",
    }
}

/// Parse an emitted row's status string (`status_str`) back to the enum; anything but the two non-tied words is
/// `Tied` (the only other value `status_str` emits).
fn status_from_str(s: &str) -> AssignStatus {
    match s {
        "assigned" => AssignStatus::Assigned,
        "ambiguous" => AssignStatus::Ambiguous,
        _ => AssignStatus::Tied,
    }
}

/// One `population_tier.tsv` line for an emitted assignments row (R25). `status_all`/`copy_all` are the EMITTED row's
/// (XFAM reconcile / placement escape can change them after the read-star closure that registered the tier);
/// `status_fixed`/`copy_fixed`/`n_dec_fixed` are the tier's. A contested molecule with no tier (an early return
/// that never reached the certificate) is written as a fixed-only Tied with no evidence: `NA`/`NA`/`0`.
fn tier_line(
    read_name: &str,
    family_id: &str,
    status: &str,
    assigned_copy: usize,
    tier: Option<&rustle::copy_assign::copy_assign_pipeline::PopulationTier>,
) -> String {
    let s_all = status_from_str(status);
    match tier {
        Some(t) => format!(
            "{read_name}\t{family_id}\t{status}\t{assigned_copy}\t{}\t{}\t{}\t{}",
            status_str(t.status_fixed),
            t.copy_fixed,
            t.n_dec_fixed,
            tier_name(s_all, assigned_copy, t.status_fixed, t.copy_fixed)
        ),
        None => format!(
            "{read_name}\t{family_id}\t{status}\t{assigned_copy}\tNA\tNA\t0\t{}",
            tier_name(s_all, assigned_copy, AssignStatus::Tied, 0)
        ),
    }
}

// ---- CROSS-FAMILY RECONCILIATION (RUSTLE_XFAM_RECONCILE) -------------------------------------------
//
// THE DEFECT. Every family is genotyped INDEPENDENTLY, and a molecule whose records fall in two
// families' read pools is put through both significance gates with no communication between them. On
// `mec` (12 supplied families, 2 regions, one NPIP-region BAM) that produces 79,175 assignment rows over
// 77,372 distinct molecules; 1,587 molecules are genotyped in >=2 families and 517 come back `assigned`
// in >=2 families at once, for 519 assigned-copy pairs. 210 of those pairs name copy intervals that are
// DISJOINT (median separation 16,341 bp, min 4,797 bp) — and a single molecule cannot originate from two
// disjoint loci, so at least one member of each such pair is wrong. Nothing downstream reconciled them.
// MEASURED split of the 519 (report arm, in-binary and authoritative): 309 `shared_locus`,
// 99 `readthrough_span`, 111 `cross_family_contradiction`; abstaining demotes 221/53,715 = 0.0041 of
// assigned rows, 110 molecules, and 221/1,035 = 0.2135 of CONTESTED rows — the third rate being the one
// that matters, since a rule that only fires on multi-placement molecules is selection-biased by
// construction. ⚠ ONE BAM, 2 regions, 6 family pairs, 170/210 disjoint pairs involving GWFAM111 alone
// and all 309 overlaps from 2 copy pairs: these COUNTS are not claimed to transport, only the mechanism.
//
// THE RULE, in three strata, and only the third one abstains:
//
//   `shared_locus`             the two claimed copy intervals OVERLAP. Two nominally different families
//                              claim one locus. That is an O1 PARTITION artifact (the same thing
//                              `catalog_overlaps` already warns about, below), not an O2 assignment
//                              error: the molecule really does come from that one interval, and both
//                              families name it. Reported, never demoted — demoting it would charge an
//                              O1 defect to O2's abstention rate and gut real copies of their support
//                              (MEASURED on `mec`, double-claimed/assigned: GWFAM113 copy0 141/141,
//                              GWFAM111 copy1 168/179, GWFAM112 copy12 141/153, GWFAM96 copy11
//                              168/234 — the same two flagged copy pairs `catalog_overlaps` reports).
//   `readthrough_span`         the two copies are disjoint but ONE alignment record is claimed by both —
//                              a molecule whose N-gap spans both loci. "A molecule cannot come from two
//                              disjoint loci" does not apply to a molecule that demonstrably spans both,
//                              so this stratum is reported, never demoted.
//   `cross_family_contradiction`  the two copies are disjoint AND the two claims rest on DIFFERENT
//                              alignment records. Two independent placements naming disjoint loci: the
//                              molecule has one origin, so at least one claim is false and there is no
//                              admissible way to tell which. This is exactly O2's assign-or-abstain
//                              contract at cross-family scope, so under `abstain` the molecule is
//                              demoted to `Ambiguous` in EVERY family it is assigned in.
//
// WHY NO ARBITRATION (a "keep the better one" arm was never built, deliberately). At cross-family scope
// none of the certificate fields is comparable (all MEASURED on `mec`, 519 contested pairs over 12
// families): the median assigned margin per family spans 9.9 to 10,745.2 (1,085x), `p_value` is 0.0 on
// BOTH sides of 434/519 = 0.8362 of contested pairs and is gated against a family-size-dependent
// `alpha/(n-1)`, and the margin winner is simply the larger-`n_decisive` side in 385/519 = 0.7418 (with
// 0 n_decisive ties). AS is byte-identical on both rows in 519/519, so an AS tie-break IS minimap2's
// primary flag in disguise — the defect that retired `uniq_agree` — and the primary flag itself agrees
// with the margin winner in only 61/109 = 0.5596 of the pairs where exactly one side is primary
// (chance, and underpowered). Abstention is
// therefore the whole of the intervention: it demotes ALL of a contradicting molecule's claims, because
// choosing which side to keep IS the arbitration being refused.
//
// WHAT THIS DOES NOT FIX (stated here and repeated above the `.quant.tsv` write). A demotion changes
// STATUS only. `n_reads_hard` counts `fa.assignments` by argmax `best_copy` with NO status filter, and
// `abundance`/`ci95` come from `soft_quantify_em` inside the per-family pipeline whose `obs_for_em` is
// populated regardless of status — so `.quant.tsv` is byte-identical between `report` and `abstain` and
// the row inflation there is untouched. Removing a molecule from a family's EM is a two-pass
// architecture change and a separate decision. Anyone claiming this fixes the abundance double-count is
// wrong.
//
// DEFAULT OFF. Under `off` (or unset) the detector does not run, nothing new is written beyond the
// unconditional `<out>.params.tsv`, `demote` is empty and every status emit site returns `status_str`
// verbatim — the OFF arm is byte-identical BY CONSTRUCTION, not by inspection.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum XfamMode {
    /// unset / `off`: the detector does not run and no side file is written (byte-identical arm).
    Off,
    /// `report`: write `<out>.xfam_conflicts.tsv` + a stderr summary; change no existing byte.
    Report,
    /// `abstain`: additionally demote every claim of a `cross_family_contradiction` molecule to `Ambiguous`.
    Abstain,
}

impl XfamMode {
    /// The EFFECTIVE value recorded in `<out>.params.tsv`. An unrecognized value is an error, not a
    /// silent `off`: a typo'd flag that quietly disables the pass is how an ON arm gets reported as OFF.
    fn from_env() -> Result<Self> {
        match std::env::var("RUSTLE_XFAM_RECONCILE").ok().as_deref() {
            None | Some("") | Some("off") => Ok(XfamMode::Off),
            Some("report") => Ok(XfamMode::Report),
            Some("abstain") => Ok(XfamMode::Abstain),
            Some(other) => {
                anyhow::bail!("RUSTLE_XFAM_RECONCILE={other:?} is not one of off|report|abstain")
            }
        }
    }
    fn as_str(self) -> &'static str {
        match self {
            XfamMode::Off => "off",
            XfamMode::Report => "report",
            XfamMode::Abstain => "abstain",
        }
    }
}

/// A REGION-INDEPENDENT alignment-record key: `(contig, ref_start, ref_end, flags)` with
/// `flags` bit0 = secondary, bit1 = supplementary.
///
/// `fa.assignments` already carries the region-global `bam_reads` index (`idx_map[r.read_index]` in
/// `denovo_pipeline`), so the record a family's claim rests on is known exactly — but two REGIONS have
/// independent index spaces, so the index alone cannot be compared across them. This key can. Two records
/// at identical contig/start/end/flags are the same placement; collapsing them is correct and
/// conservative (it can only move a pair OUT of `cross_family_contradiction`).
type RecKey = (String, u64, u64, u8);

/// One family's `assigned` claim on one molecule: which (region, family) made it, which copy interval it
/// names, and which alignment record it rests on.
struct XfamClaim<'a> {
    g: usize,
    f: usize,
    fid: &'a str,
    copy: usize,
    span: (String, u64, u64),
    rec: RecKey,
}

/// One contested pair, as written to `<out>.xfam_conflicts.tsv`.
struct XfamConflict {
    read_name: String,
    stratum: &'static str,
    fid_a: String,
    copy_a: usize,
    span_a: (String, u64, u64),
    fid_b: String,
    copy_b: usize,
    span_b: (String, u64, u64),
    same_record: bool,
    sep_bp: u64,
    demoted: bool,
}

/// PASS 1: read-only sweep over every region's assignments, classifying every molecule claimed
/// `assigned` by two or more families.
///
/// Deterministic by construction: `BTreeMap`/`BTreeSet` keyed on `(read_name, region ordinal, family
/// ordinal)` with insertion-ordered inner vectors, and no `DetHashMap` iteration anywhere — so the output
/// does not depend on region-thread scheduling.
fn xfam_pass1(
    works: &[RegionWork],
    named_families: bool,
) -> (
    Vec<XfamConflict>,
    std::collections::BTreeSet<(String, usize, usize)>,
) {
    use std::collections::{BTreeMap, BTreeSet};
    // The family ids the DRAIN will mint, recomputed here with the same counter so the side file names
    // families exactly as `.assignments.tsv` does. Declared before `by_read` so it outlives the borrow.
    let mut gfam = 0usize;
    let mut fids: Vec<Vec<String>> = Vec::with_capacity(works.len());
    for work in works.iter() {
        let mut here = Vec::with_capacity(work.fams.len());
        for fa in &work.fams {
            here.push(if named_families {
                fa.family_id.clone()
            } else {
                format!("CAFAM{gfam}")
            });
            gfam += 1;
        }
        fids.push(here);
    }
    let mut by_read: BTreeMap<&str, Vec<XfamClaim>> = BTreeMap::new();
    for (g, work) in works.iter().enumerate() {
        for (f, fa) in work.fams.iter().enumerate() {
            for (ri, a) in &fa.assignments {
                if !matches!(a.status, AssignStatus::Assigned) {
                    continue;
                }
                let Some(span) = fa.copy_spans.get(a.best_copy).cloned() else {
                    continue;
                };
                let (rs, re, fl) = work.read_spans.get(*ri).copied().unwrap_or((0, 0, 0));
                by_read
                    .entry(work.read_names[*ri].as_str())
                    .or_default()
                    .push(XfamClaim {
                        g,
                        f,
                        fid: fids[g][f].as_str(),
                        copy: a.best_copy,
                        span,
                        rec: (
                            work.read_chrom
                                .get(*ri)
                                .cloned()
                                .unwrap_or_else(|| work.contig.clone()),
                            rs,
                            re,
                            fl,
                        ),
                    });
            }
        }
    }
    let mut conflicts: Vec<XfamConflict> = Vec::new();
    let mut demote: BTreeSet<(String, usize, usize)> = BTreeSet::new();
    for (name, claims) in by_read.iter() {
        // ">= 2 DISTINCT (region, family)" is the contest condition. There is at most one row per
        // (read, family) today, but the guard is stated on the key, not on the count.
        let distinct: BTreeSet<(usize, usize)> = claims.iter().map(|c| (c.g, c.f)).collect();
        if distinct.len() < 2 {
            continue;
        }
        let mut contradicts = false;
        let mut here: Vec<XfamConflict> = Vec::new();
        for i in 0..claims.len() {
            for j in (i + 1)..claims.len() {
                let (a, b) = (&claims[i], &claims[j]);
                if (a.g, a.f) == (b.g, b.f) {
                    continue; // same family: the intra-family reduction already owns this case
                }
                let overlaps = a.span.0 == b.span.0 && a.span.1 < b.span.2 && b.span.1 < a.span.2;
                let same_record = a.rec == b.rec;
                let stratum = if overlaps {
                    "shared_locus"
                } else if same_record || (a.rec.3 & 1 == 0 && b.rec.3 & 1 == 0) {
                    // one record, or the primary and a supplementary of one molecule: it spans both loci
                    "readthrough_span"
                } else {
                    contradicts = true;
                    "cross_family_contradiction"
                };
                let sep_bp = if overlaps || a.span.0 != b.span.0 {
                    0
                } else {
                    a.span.1.max(b.span.1) - a.span.2.min(b.span.2)
                };
                here.push(XfamConflict {
                    read_name: (*name).to_string(),
                    stratum,
                    fid_a: a.fid.to_string(),
                    copy_a: a.copy,
                    span_a: a.span.clone(),
                    fid_b: b.fid.to_string(),
                    copy_b: b.copy,
                    span_b: b.span.clone(),
                    same_record,
                    sep_bp,
                    demoted: false,
                });
            }
        }
        if contradicts {
            // CONTRADICTION IS A PROPERTY OF THE MOLECULE, so every claim it makes abstains — not only
            // the two in the contradicting pair. Abstaining one side would be arbitration, which is
            // exactly what is refused here.
            for c in claims {
                demote.insert(((*name).to_string(), c.g, c.f));
            }
            for c in here.iter_mut() {
                c.demoted = true;
            }
        }
        conflicts.extend(here);
    }
    (conflicts, demote)
}

/// GFA W-line SampleId sanitizer (a walk id must be a whitespace-free GFA token).
fn sanitize_gfa_id(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-' | ':') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// Per-copy status shared by `build_copy_graph` (v1, PSV-bubble graph) and `build_exon_graph` (v2,
/// exon presence/absence graph) — the single source of truth for the in-genome/absent axis so the two
/// graph builders can never disagree about a copy's status.
///
/// A copy is ABSENT iff at least one read assigned to it is `discovery_coupled` — i.e. the copy exists only
/// because absent-copy discovery (`--absent-copies`) admitted it. This is the EXACT v1 rule, unchanged:
/// `copy_map_identity` feeds the `MI:f:` tag ONLY and must NEVER drive the absent/ST status (a copy admitted
/// via `--absent-copies` carries a remap identity but is not absent unless a `discovery_coupled` read pins
/// it). (The `collapsed_copies`/`rescued_copies` fields are diagnostic COUNTS, NOT per-`copy_tids` absence
/// markers — `collapsed_copies` can exceed `n_copies` — so they must NOT drive absence either.) An absent
/// copy is `AbsentCollapsed` when its genomic span OVERLAPS a non-absent (in-genome) copy of the same
/// family — a hidden CO-LOCATED haplotype — else `AbsentDivergent` (dispersed, or spans unavailable).
/// Non-absent in-genome copies are tagged by `annotation_status`: `InGenomeAnnotated`/`InGenomeUnannotated`
/// when `--gff` was given, else `AnnotationUnknown` (we never claim "unannotated" unchecked).
fn copy_status(
    fa: &rustle::denovo_pipeline::FamilyAssignment,
    ci: usize,
    ann: Option<&[(String, u64, u64)]>,
) -> rustle::copy_graph::CopyStatus {
    use rustle::copy_graph::CopyStatus;
    let n = fa.copy_tids.len();
    let is_coupled = |k: usize| -> bool {
        fa.assignments
            .iter()
            .any(|(_, a)| a.discovery_coupled && a.best_copy == k)
    };
    if !is_coupled(ci) {
        return annotation_status(fa, ci, ann);
    }
    // Half-open genomic-span overlap of two copies (same chrom): distinguishes an absent copy that is a
    // hidden CO-LOCATED haplotype (AbsentCollapsed) from a dispersed one (AbsentDivergent).
    let span_overlap = |i: usize, j: usize| match (fa.copy_spans.get(i), fa.copy_spans.get(j)) {
        (Some((ci, si, ei)), Some((cj, sj, ej))) => ci == cj && si < ej && sj < ei,
        _ => false,
    };
    // AbsentCollapsed iff this absent copy's span overlaps some IN-GENOME (non-coupled) copy — a hidden
    // co-located haplotype; else it is dispersed / unlocalized => AbsentDivergent.
    let collapsed = (0..n).any(|k| k != ci && !is_coupled(k) && span_overlap(ci, k));
    if collapsed {
        CopyStatus::AbsentCollapsed
    } else {
        CopyStatus::AbsentDivergent
    }
}

/// Build one family's copy-graph (`--phase`): the REFERENCE walk + every copy as a tagged, corroborable
/// PATH + every read as a threaded WALK, over the family's usable PSV columns (those with both a genome
/// position and a fetchable reference base). Pure w.r.t. the caller except for `ref_base` (injected so this
/// is unit-testable without genome I/O — see `build_copy_graph_maps_family_to_graph`). Per-copy status is
/// `copy_status` (shared with `build_exon_graph` — see its doc for the absence rule).
/// `eff` is the EFFECTIVE per-row status, parallel to `fa.assignments` — `a.status` verbatim unless the
/// cross-family reconciliation demoted that row (see `XfamMode`). Passed in rather than read off
/// `a.status` so the graph's `Assigned` filters cannot disagree with `.assignments.tsv`.
fn build_copy_graph(
    fid: &str,
    fa: &rustle::denovo_pipeline::FamilyAssignment,
    ref_base: impl Fn(&str, u64) -> Option<u8>,
    bam_reads: &[String],
    ann: Option<&[(String, u64, u64)]>,
    eff: &[AssignStatus],
) -> rustle::copy_graph::CopyGraph {
    use rustle::copy_graph::*;
    // usable columns (both a genome position and a reference base), remembering the original index.
    let mut cols: Vec<PsvColumn> = Vec::new();
    let mut keep: Vec<usize> = Vec::new();
    for (j, p) in fa.psv_col_pos.iter().enumerate() {
        if let Some(pos) = p {
            if let Some(rb) = ref_base(&fa.chrom, *pos) {
                cols.push(PsvColumn {
                    col: j,
                    genome_pos: Some(*pos),
                    ref_allele: Some(rb),
                });
                keep.push(j);
            }
        }
    }
    let sel = |row: &Vec<Option<u8>>| {
        keep.iter()
            .map(|&j| row.get(j).copied().flatten())
            .collect::<Vec<_>>()
    };
    let backbone = vec![b"NNNNNNNNNN".to_vec(); cols.len() + 1];

    let n = fa.copy_tids.len();
    let copies = (0..n)
        .map(|ci| {
            let status = copy_status(fa, ci, ann);
            let reads = fa
                .assignments
                .iter()
                .zip(eff.iter())
                .filter(|((_, a), s)| a.best_copy == ci && matches!(s, AssignStatus::Assigned))
                .count() as u32;
            CopyPath {
                id: format!("{}_copy{}", fid, ci),
                alleles: fa
                    .copy_psv_alleles
                    .get(ci)
                    .map(|r| sel(r))
                    .unwrap_or_default(),
                status,
                corrob: Corrob {
                    reads: Some(reads),
                    suns: None,
                    map_identity: fa.copy_map_identity.get(ci).copied().flatten(),
                },
            }
        })
        .collect();

    let reads = fa
        .assignments
        .iter()
        .zip(fa.read_psv_obs.iter())
        .enumerate()
        .map(|(k, ((ri, a), obs))| {
            let st = eff.get(k).copied().unwrap_or(a.status);
            ReadWalk {
                name: sanitize_gfa_id(&format!("{}_{}", fid, bam_reads[*ri])),
                obs: sel(obs),
                assigned_copy: if matches!(st, AssignStatus::Assigned) {
                    Some(a.best_copy)
                } else {
                    None
                },
                cert: Some(ReadCert {
                    p_value: a.p_value,
                    min_p_value: a.min_p_value,
                    status: st,
                }),
            }
        })
        .collect();

    CopyGraph {
        family: fid.to_string(),
        columns: cols,
        backbone,
        copies,
        reads,
    }
}

/// Build one family's exon presence/absence graph (`--phase` v2): reconstructs each copy's genomic exon
/// chain from `copy_introns` + `copy_spans` (donor/acceptor intron chain -> exon intervals) and folds it
/// through `ExonGraph::from_copies` — the exon-level sibling of `build_copy_graph`'s PSV-bubble graph.
/// Per-copy status reuses `copy_status` (DRY with `build_copy_graph`), threading the same `--gff`
/// annotation overlay (`ann`) so in-genome copies come back `InGenomeAnnotated`/`InGenomeUnannotated`
/// under `--gff`, exactly as v1's `.phase.gfa`. The per-exon reference sequence is fetched later, by the
/// caller, via `ExonGraph::to_gfa`'s own `exon_seq` closure at write time (this builder lays out intervals
/// only, never sequence — no genome I/O here).
/// `eff` — see `build_copy_graph`.
fn build_exon_graph(
    fid: &str,
    fa: &rustle::denovo_pipeline::FamilyAssignment,
    ann: Option<&[(String, u64, u64)]>,
    eff: &[AssignStatus],
) -> rustle::copy_graph::ExonGraph {
    use rustle::copy_graph::*;
    let n = fa.copy_tids.len();
    let copies: Vec<(String, CopyStatus, Corrob, String, Vec<(u64, u64)>)> = (0..n)
        .map(|ci| {
            // Guard: `.get(ci)` never panics on a length-0/short fixture — missing span/introns => an
            // empty-exon copy (still walks zero classes; from_copies skips zero-length intervals anyway).
            let (chrom, start, end) = fa
                .copy_spans
                .get(ci)
                .cloned()
                .unwrap_or_else(|| (fa.chrom.clone(), 0, 0));
            let introns = fa.copy_introns.get(ci).cloned().unwrap_or_default();
            // genomic exons from the intron chain + outer span bounds:
            let mut exons = Vec::with_capacity(introns.len() + 1);
            let mut prev = start;
            for (d, a) in &introns {
                exons.push((prev, *d));
                prev = *a;
            }
            exons.push((prev, end));
            let reads = fa
                .assignments
                .iter()
                .zip(eff.iter())
                .filter(|((_, a), s)| a.best_copy == ci && matches!(s, AssignStatus::Assigned))
                .count() as u32;
            let status = copy_status(fa, ci, ann);
            let corrob = Corrob {
                reads: Some(reads),
                suns: None,
                map_identity: fa.copy_map_identity.get(ci).copied().flatten(),
            };
            (format!("{}_copy{}", fid, ci), status, corrob, chrom, exons)
        })
        .collect();
    ExonGraph::from_copies(fid, &copies)
}

/// In-genome annotation axis: overlap of copy `ci`'s span with any annotated interval.
/// `None` intervals => AnnotationUnknown (we never claim "unannotated" unchecked).
fn annotation_status(
    fa: &rustle::denovo_pipeline::FamilyAssignment,
    ci: usize,
    ann: Option<&[(String, u64, u64)]>,
) -> rustle::copy_graph::CopyStatus {
    use rustle::copy_graph::CopyStatus;
    let Some(ann) = ann else {
        return CopyStatus::AnnotationUnknown;
    };
    let Some((c, s, e)) = fa.copy_spans.get(ci) else {
        return CopyStatus::AnnotationUnknown;
    };
    let hit = ann
        .iter()
        .any(|(ac, as_, ae)| ac == c && *as_ < *e && *s < *ae);
    if hit {
        CopyStatus::InGenomeAnnotated
    } else {
        CopyStatus::InGenomeUnannotated
    }
}

/// Parse a gene annotation file (`--gff`) into `(chrom, start0, end)` intervals: accepts BED (0-based, cols
/// 0/1/2) and GFF3/GTF (1-based, cols 0/3/4 -> start converted to 0-based). Lines starting with `#` and blank
/// lines are skipped; malformed lines (wrong column count or non-numeric coords) are skipped, never panic.
///
/// Format is decided from the FILE EXTENSION first — a BED6/BED12 line whose NAME column (col 3) is numeric
/// (`chr1\t1000\t2000\t5\t0\t+`) would otherwise be silently misread as GFF, yielding the wrong interval.
/// `.bed` => BED; `.gff`/`.gff2`/`.gff3`/`.gtf` => GFF/GTF. An unknown extension falls back to the per-line
/// numeric heuristic (GFF cols 3/4 preferred, else BED cols 1/2) for best-effort on mislabeled files.
fn parse_annotation(path: &str) -> anyhow::Result<Vec<(String, u64, u64)>> {
    enum Fmt {
        Bed,
        Gff,
        Auto,
    }
    let lower = path.to_ascii_lowercase();
    let fmt = if lower.ends_with(".bed") {
        Fmt::Bed
    } else if lower.ends_with(".gff")
        || lower.ends_with(".gff2")
        || lower.ends_with(".gff3")
        || lower.ends_with(".gtf")
    {
        Fmt::Gff
    } else {
        Fmt::Auto
    };
    let mut out = Vec::new();
    for line in std::fs::read_to_string(path)?.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let bed = |f: &[&str], out: &mut Vec<(String, u64, u64)>| {
            if f.len() < 3 {
                return;
            }
            let (Ok(s), Ok(e)) = (f[1].parse::<u64>(), f[2].parse::<u64>()) else {
                return;
            }; // BED 0-based
            out.push((f[0].to_string(), s, e));
        };
        let gff = |f: &[&str], out: &mut Vec<(String, u64, u64)>| {
            if f.len() < 5 {
                return;
            }
            let (Ok(s), Ok(e)) = (f[3].parse::<u64>(), f[4].parse::<u64>()) else {
                return;
            }; // GFF/GTF 1-based
            out.push((f[0].to_string(), s.saturating_sub(1), e));
        };
        match fmt {
            Fmt::Bed => bed(&f, &mut out),
            Fmt::Gff => gff(&f, &mut out),
            // unknown extension: prefer the GFF shape (5+ cols, numeric 3/4), else BED (3+ cols, numeric 1/2).
            Fmt::Auto => {
                let before = out.len();
                gff(&f, &mut out);
                if out.len() == before {
                    bed(&f, &mut out);
                }
            }
        }
    }
    Ok(out)
}

fn parse_region(s: &str) -> Result<(String, u64, u64)> {
    let tok = s.split_whitespace().next().context("empty region")?;
    // the LAST ':' — a contig name may hold ':' (GRCh38 HLA contigs `HLA-A*01:01:01:01`), as noodles parses it
    let (chrom, range) = tok
        .rsplit_once(':')
        .context("region must be chrom:start-end")?;
    let (lo_s, hi_s) = range
        .split_once('-')
        .context("region must be chrom:start-end")?;
    Ok((
        chrom.to_string(),
        lo_s.parse().context("bad region start")?,
        hi_s.parse().context("bad region end")?,
    ))
}

/// Every `(contig, lo, hi)` from `--region`/`--regions` becomes its own independently-swept `RegionWork`
/// (own BAM query, own certificate). Two overlapping windows on the same contig would each independently
/// see and report the physical alignment records in the overlap — silently duplicating rows in
/// `--read-provenance` (and, unaudited, possibly other per-record outputs). Half-open `[lo, hi)`: touching
/// (one ends exactly where the next starts) is NOT an overlap.
fn validate_no_overlapping_regions(
    by_contig: &std::collections::BTreeMap<String, Vec<(u64, u64)>>,
) -> Result<()> {
    for (contig, windows) in by_contig {
        let mut sorted = windows.clone();
        sorted.sort_unstable();
        for w in sorted.windows(2) {
            let (a_lo, a_hi) = w[0];
            let (b_lo, b_hi) = w[1];
            if b_lo < a_hi {
                anyhow::bail!(
                    "overlapping --regions on {contig}: {contig}:{a_lo}-{a_hi} and {contig}:{b_lo}-{b_hi} \
                     would each independently see records in the overlap and duplicate them in \
                     --read-provenance (and possibly other per-record outputs); merge them into one region"
                );
            }
        }
    }
    Ok(())
}

/// A swept region, keyed exactly as the sweep iterates it.
type RegionKey = (String, u64, u64);
/// `--families`: the supplied catalog families BOUND to the region that will assign them.
type RegionFamilies = std::collections::BTreeMap<RegionKey, Vec<CatalogFamily>>;
/// Flank loaded around each supplied copy when gathering a dispersed family's reads (§6dh). Comfortably
/// above any long read, so a read reaching into a copy from outside its span is still collected.
const COPY_READ_PAD: u64 = 50_000;
/// Padded read-fetch windows for a swept region: `(chrom, lo, hi)` rather than bare `(lo, hi)` because a
/// CROSS-CHROMOSOME family's windows are not all on the region key's own contig — see `load_supplied_families`.
/// For every other region this is a redundant per-window copy of the key's own contig (harmless: `compute`
/// fetches each window from its own tagged chrom either way, and for those windows that is always `contig`).
type RegionWindows = std::collections::BTreeMap<RegionKey, Vec<(String, u64, u64)>>;
/// `--families`: catalog `tid` -> `(catalog family_id, catalog copy_idx)`. The JOIN KEY. Built from the
/// supplied table (never from the assignment output), so `<out>.family_join.tsv` reports the catalog's own
/// identity for a copy rather than an index this binary re-derived.
type CatalogIndex = DetHashMap<String, (String, usize)>;

fn build_catalog_index(rf: &RegionFamilies) -> CatalogIndex {
    let mut ix = CatalogIndex::default();
    for fams in rf.values() {
        for f in fams {
            for c in &f.copies {
                ix.insert(c.tid.clone(), (c.family_id.clone(), c.copy_idx));
            }
        }
    }
    ix
}

/// Reference-block overlap between an alignment and `[s, e)`, mirroring pysam's `get_blocks()` (used by
/// `bench/missing_copy_flag_pass.py`'s `truth` dict, lines 88-90: `sum(min(b1,e)-max(b0,s) for b0,b1 in
/// a.get_blocks() if b1>s and b0<e)`): only `M`/`=`/`X` runs count as aligned reference bases; `D`/`N`
/// advance the reference position without contributing overlap. A large intron (`N`) that merely SPANS
/// a target window contributes zero here, unlike `read_ref_end`'s span (`ref_start..ref_end`),
/// which would wrongly count the whole intron as covering it -- Task 7's reproduction-gate fix.
fn block_overlap(read: &rustle::copy_split::AlignedRead, s: u64, e: u64) -> u64 {
    rustle::copy_graph::copy_discovery::aligned_blocks(read)
        .into_iter()
        .map(|(b0, b1)| {
            let (lo, hi) = (b0.max(s), b1.min(e));
            if hi > lo {
                hi - lo
            } else {
                0
            }
        })
        .sum()
}

/// The first of `units` (chrom, start, end) that an aligned block of `br` touches. Blocks, not the span: a placement
/// whose intron merely crosses a unit does not lie on it (audit round 66; the tie-outside gate used the span).
fn unit_under(units: &[(String, u64, u64)], br: &rustle::denovo_assemble::BamRead) -> Option<usize> {
    units.iter().position(|(c, a, b)| *c == br.chrom && block_overlap(&br.read, *a, *b) > 0)
}

/// The O3 detector's "truth" table: for every primary-aligned read, the family's own candidate copy
/// whose span the read's PRIMARY alignment overlaps MOST (by [`block_overlap`]), independent of O2's own
/// (possibly MAPQ-0-ambiguous) `catalog_copy_idx` call -- mirrors `bench/missing_copy_flag_pass.py`'s `truth` dict
/// (lines 84-90: `for a in BAM.fetch(...): ... if o > 0 and (name not in truth or o > truth[name][1]):
/// truth[name] = (i, o)`). Ties keep the FIRST-seen candidate (Python's strict `>` compare over
/// `cp.items()`'s insertion order, i.e. `copy_spans`' iteration order here). A candidate copy with no
/// entry in `catalog_index` (or no `catalog_index` at all) is silently skipped for that read.
///
/// Returns `(cf, cidx)` -- the TRUE catalog family id AND copy idx, not bare `cidx` alone (final
/// whole-branch-review fix round, follow-up): `copy_spans`/`copy_tids` here are `fa`'s ENTIRE co-located
/// copy set, which can span more than one true catalog family (Fix 1's own finding). Bare `cidx` is not
/// unique across that whole set -- two copies from DIFFERENT catalog families sharing a bare index would
/// make the caller's `*truth_cidx == cidx` comparison succeed for the wrong reason whenever a read's true
/// best-overlap copy is one of that colliding pair and O2's own `assignment.best_copy` names the other.
/// Confirmed live: Task 8's real data has 3 local families/arm with exactly this bare-cidx collision.
///
/// Extracted out of `main()`'s per-family loop so the tie-break is directly unit-testable.
fn best_overlap_truth_copy<'a>(
    bam_reads: &'a [BamRead],
    copy_spans: &[(String, u64, u64)],
    copy_tids: &[String],
    catalog_index: Option<&CatalogIndex>,
) -> DetHashMap<&'a str, ((String, String), u64)> {
    let mut truth_copy: DetHashMap<&str, ((String, String), u64)> = DetHashMap::default();
    for br in bam_reads
        .iter()
        .filter(|br| !br.is_secondary && !br.is_supplementary)
    {
        let end = read_ref_end(&br.read); // cheap span bound, to skip non-overlapping copies fast
        for (ci, (c, s, e)) in copy_spans.iter().enumerate() {
            if br.chrom != *c || end <= *s || br.read.ref_start >= *e {
                continue;
            }
            let ov = block_overlap(&br.read, *s, *e);
            if ov == 0 {
                continue;
            }
            let Some(tid) = copy_tids.get(ci) else {
                continue;
            };
            let Some((cf, cidx)) = catalog_index.and_then(|ix| ix.get(tid)) else {
                continue;
            };
            match truth_copy.get(br.name.as_str()) {
                Some((_, best_ov)) if *best_ov >= ov => {}
                _ => {
                    truth_copy.insert(br.name.as_str(), ((cf.clone(), cidx.to_string()), ov));
                }
            }
        }
    }
    truth_copy
}

/// `--discover-copies`: the candidate new copies ONE family's own AS-tied reads point at.
///
/// ⚠ Fix (final whole-branch review, Critical): the pre-fix code inlined this in the `fams.iter()`
/// closure and passed the WHOLE region's tied-read list to EVERY family, so one identical out-of-catalog
/// site -- identical read-name list and all -- was reported under 3-8 different `family_id` values in real
/// output. The design spec's own step 3 says clustering happens "across all reads IN A FAMILY". The read
/// set a family actually considered is exactly `fa.assignments`, whose `usize` is the region-global
/// `bam_reads` index (see the `RecKey` doc comment above), so this restricts `tied` to those names first.
///
/// ⚠ Second half of the same fix: `existing_copies` used to come from a `colocated.iter().find(|cf|
/// cf.family_id == fa.family_id)` join, which silently yielded an EMPTY exclusion list (`unwrap_or_default`)
/// whenever no `ColocatedFamily` carried that id -- and `fa` can bundle more than one true catalog family
/// (see the O3 block's own Fix 1 comment in `main`), so the join can and does fail on real input, making
/// every catalog copy invisible to `inside_any_copy`. `fa.copy_spans` / `fa.copy_tids` are parallel arrays
/// already assembled on `FamilyAssignment` -- the copies THIS family was assigned against, no join needed.
///
/// Residual, deliberately unchanged: the reported `family_id` is `fa.family_id`, the LOCAL co-located
/// group's id. When one `fa` bundles several true catalog families that label is one group, not one catalog
/// family -- but then `existing_copies` spans all of them too, so the exclusion stays conservative (a
/// candidate is only reported when it is outside EVERY copy the group holds).
fn discover_copies_for_family(
    fa: &FamilyAssignment,
    bam_reads: &[BamRead],
    tied: &[(
        String,
        Vec<rustle::copy_graph::copy_discovery::TiePlacement>,
    )],
) -> Vec<rustle::copy_graph::copy_discovery::DiscoveredCopy> {
    let considered: DetHashSet<&str> = fa
        .assignments
        .iter()
        .filter_map(|&(ri, _)| bam_reads.get(ri).map(|br| br.name.as_str()))
        .collect();
    let mine: Vec<(
        String,
        Vec<rustle::copy_graph::copy_discovery::TiePlacement>,
    )> = tied
        .iter()
        .filter(|(name, _)| considered.contains(name.as_str()))
        .cloned()
        .collect();
    let existing_copies: Vec<(String, u64, u64, String)> = fa
        .copy_spans
        .iter()
        .zip(fa.copy_tids.iter())
        .map(|((chrom, start, end), tid)| (chrom.clone(), *start, *end, tid.clone()))
        .collect();
    rustle::copy_graph::copy_discovery::cluster_tie_partners(
        &mine,
        &fa.family_id,
        &existing_copies,
        rustle::copy_graph::copy_discovery::TIE_PARTNER_MERGE_DISTANCE_BP,
        rustle::copy_graph::copy_discovery::TIE_PARTNER_MIN_SUPPORT,
    )
}

/// Load, VALIDATE and region-bind the `--families` catalog (see the flag's help for the contract).
///
/// Returns `(None, None, None)` when `--families` was not given — the historical path, untouched.
///
/// Everything here is a hard error. The one thing this function must never do is drop a supplied copy:
/// a copy silently missing from O2's roster is indistinguishable, downstream, from a copy O2 legitimately
/// found no evidence for, and that ambiguity is the exact defect class this contract exists to remove.
fn load_supplied_families(
    args: &Args,
    by_contig: &std::collections::BTreeMap<String, Vec<(u64, u64)>>,
) -> Result<(
    Option<RegionFamilies>,
    Option<SeqIndex>,
    Option<RegionWindows>,
)> {
    if args.em && molecule_pool_on(args) {
        // the read-star (default) leaves every read's PSV row empty, so the EM would print 1/K for every read and copy
        anyhow::bail!("--em needs --no-molecule-observations (under the read-star the family EM has no observations)");
    }
    let Some(path) = args.families.as_deref() else {
        if args.copies_fa.is_some() {
            anyhow::bail!("--copies-fa is only meaningful with --families (it supplies the copies' sequences)");
        }
        if args.only_families.is_some() || args.skip_families.is_some() {
            anyhow::bail!("--only-families / --skip-families are only meaningful with --families (they select its families)");
        }
        if args.flag_missing_copies {
            anyhow::bail!("--flag-missing-copies requires --families (it tests catalog copies for a missing sibling)");
        }
        if args.union_certificate {
            anyhow::bail!("--union-certificate requires --families (the union is over the supplied families' copies)");
        }
        return Ok((None, None, None));
    };
    // Roster-CHANGING legs are refused, not silently applied: with --families the copy set must be exactly
    // the supplied one, and each of these adds or removes copies. --vg-realign-correct is deliberately NOT
    // here: it re-threads reads among the GIVEN copies and never touches the roster.
    for (on, flag, why) in [
        (
            args.absent_copies,
            "--absent-copies",
            "admits reference-absent copies",
        ),
        (
            args.vg_realign,
            "--vg-realign",
            "admits novel read pools as new copies",
        ),
        (
            args.iterative_prune,
            "--iterative-prune",
            "merges/drops copies",
        ),
        (
            args.collapse_gate,
            "--collapse-gate",
            "admits collapsed loci as extra copies",
        ),
        (
            args.tied_seed,
            "--tied-seed",
            "seeds additional loci as copies",
        ),
        (
            args.recover_copies,
            "--recover-copies",
            "feeds tied secondaries into copy rescue",
        ),
    ] {
        if on {
            anyhow::bail!(
                "--families is incompatible with {flag}: it {why}, so the assigned copy set would no longer \
                 be the supplied catalog. Drop {flag}, or run without --families."
            );
        }
    }
    if args.no_refine {
        eprintln!(
            "[copy_assign] NOTE: --no-refine is moot under --families (no family construction runs at all)."
        );
    }
    if args.homology_primary {
        eprintln!(
            "[copy_assign] NOTE: --homology-primary is moot under --families (the membership oracle is the \
             supplied catalog, not E_c or E_r)."
        );
    }
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading --families {path}"))?;
    let rows = parse_copies_tsv(&text).with_context(|| format!("parsing --families {path}"))?;
    // --only-families / --skip-families: select the rows BEFORE every check below, so the contract binds exactly the
    // families assigned. Neither given: `select_families` returns the rows untouched and nothing is printed.
    let read_list =
        |flag: &str, p: &Option<String>| -> Result<Option<std::collections::BTreeSet<String>>> {
            p.as_deref()
                .map(|p| {
                    std::fs::read_to_string(p)
                        .with_context(|| format!("reading {flag} {p}"))
                        .map(|t| parse_family_list(&t))
                })
                .transpose()
        };
    let (only, skip) = (
        read_list("--only-families", &args.only_families)?,
        read_list("--skip-families", &args.skip_families)?,
    );
    let n_listed = rows
        .iter()
        .map(|c| c.family_id.as_str())
        .collect::<std::collections::BTreeSet<_>>()
        .len();
    let rows = select_families(rows, only.as_ref(), skip.as_ref())
        .with_context(|| format!("selecting from --families {path}"))?;
    if only.is_some() || skip.is_some() {
        let kept = rows
            .iter()
            .map(|c| c.family_id.as_str())
            .collect::<std::collections::BTreeSet<_>>()
            .len();
        eprintln!(
            "[copy_assign] --families {path}: {kept} of {n_listed} families selected ({})",
            [
                ("--only-families", &args.only_families),
                ("--skip-families", &args.skip_families)
            ]
            .iter()
            .filter_map(|(f, p)| p.as_deref().map(|p| format!("{f} {p}")))
            .collect::<Vec<_>>()
            .join(", ")
        );
    }
    let fams = group_families(rows)?;
    let seqs = match args.copies_fa.as_deref() {
        Some(p) => {
            let t =
                std::fs::read_to_string(p).with_context(|| format!("reading --copies-fa {p}"))?;
            Some(parse_copies_fa(&t).with_context(|| format!("parsing --copies-fa {p}"))?)
        }
        None => None,
    };
    // Cross-chromosome families (2026-09-15) never bind to a single swept region — see `cross_chrom` below
    // and its own containment check, per chromosome. Only single-chromosome families go through the
    // region-binding contract that follows, unchanged from every catalog built before this date.
    let (same_chrom, cross_chrom): (Vec<CatalogFamily>, Vec<CatalogFamily>) =
        fams.into_iter().partition(|f| !f.is_cross_chrom());
    // Which single real region (if exactly one) contains `[start, end)` on `chrom`. Shared by the
    // same-chromosome path (checked once for the whole family span) and the cross-chromosome path
    // (checked once per chromosome the family touches) — same containment contract either way.
    let contained_in = |chrom: &str, start: u64, end: u64| -> Vec<(u64, u64)> {
        by_contig
            .get(chrom)
            .map(|rs| {
                rs.iter()
                    .copied()
                    .filter(|&(lo, hi)| start >= lo && end <= hi)
                    .collect()
            })
            .unwrap_or_default()
    };
    // Bind each family to the ONE swept region that contains it. Containment (not overlap) is required:
    // a family straddling a region boundary would be assigned against the reads of only part of its own
    // span, which is the truncation this mode exists to prevent.
    let mut bound: RegionFamilies = RegionFamilies::new();
    // Per-family, per-chromosome clip bounds: the (lo, hi) of the one real region each chromosome's span
    // falls inside, keyed by the region key the family is BOUND to (same-chrom: its one real key;
    // cross-chrom: its one synthetic key) so the window builder below can look them up uniformly.
    let mut clip_bounds: std::collections::BTreeMap<
        RegionKey,
        std::collections::BTreeMap<String, (u64, u64)>,
    > = std::collections::BTreeMap::new();
    for f in same_chrom {
        let hits = contained_in(&f.chrom, f.start, f.end);
        match hits.len() {
            0 => anyhow::bail!(
                "--families: {} ({}:{}-{}) lies outside every --region/--regions entry, so its reads would \
                 never be read. Add a region containing it, or remove it from the catalog.",
                f.family_id, f.chrom, f.start, f.end
            ),
            1 => {
                let key: RegionKey = (f.chrom.clone(), hits[0].0, hits[0].1);
                clip_bounds.entry(key.clone()).or_default().insert(f.chrom.clone(), hits[0]);
                bound.entry(key).or_default().push(f);
            }
            n => anyhow::bail!(
                "--families: {} ({}:{}-{}) is contained in {n} different swept regions, so which reads it \
                 would be assigned against is ambiguous. De-duplicate the region list.",
                f.family_id, f.chrom, f.start, f.end
            ),
        }
    }
    // CROSS-CHROMOSOME FAMILIES (2026-09-15): each of this family's per-chromosome spans (`chrom_spans`)
    // must individually sit inside some supplied region on ITS OWN chromosome — the same containment
    // contract as above, just checked once per chromosome instead of once for the whole (meaningless,
    // multi-chromosome) family span. There is no single real region to bind such a family to, so it is
    // bound instead to a SYNTHETIC region key (`~xchrom~<family_id>`, guaranteed not to collide with a
    // real contig name — no FASTA/BAM contig starts with `~`) that `main` adds to the swept list
    // alongside the real ones. `compute` fetches each of that key's windows from the window's OWN tagged
    // chromosome (see `RegionWindows`'s doc) rather than the key's, so the same assignment logic that
    // runs per real region pools this family's reads across every chromosome it touches and compares them
    // against its FULL copy set — never a truncated one.
    let mut n_cross_chrom = 0usize;
    for f in cross_chrom {
        let key: RegionKey = (format!("~xchrom~{}", f.family_id), 0, 0);
        let mut per_chrom_bounds: std::collections::BTreeMap<String, (u64, u64)> =
            std::collections::BTreeMap::new();
        for (chrom, (start, end)) in f.chrom_spans() {
            let hits = contained_in(&chrom, start, end);
            match hits.len() {
                0 => anyhow::bail!(
                    "--families: {} ({chrom}:{start}-{end}, one of its {} chromosomes) lies outside every \
                     --region/--regions entry, so its reads on {chrom} would never be read. Add a region \
                     containing it, or remove it from the catalog.",
                    f.family_id,
                    f.chrom_spans().len()
                ),
                1 => {
                    per_chrom_bounds.insert(chrom, hits[0]);
                }
                n => anyhow::bail!(
                    "--families: {} ({chrom}:{start}-{end}) is contained in {n} different swept regions on \
                     {chrom}, so which reads it would be assigned against is ambiguous. De-duplicate the \
                     region list.",
                    f.family_id
                ),
            }
        }
        eprintln!(
            "[copy_assign] --families: {} spans {} chromosomes ({}) — {} copies will be assigned together \
             via the cross-chromosome pass (key {:?}), not truncated to one region.",
            f.family_id,
            f.chrom_spans().len(),
            f.chrom_spans().keys().cloned().collect::<Vec<_>>().join(","),
            f.copies.len(),
            key.0
        );
        n_cross_chrom += 1;
        clip_bounds.insert(key.clone(), per_chrom_bounds);
        bound.entry(key).or_default().push(f);
    }
    // ⭐ DISPERSED-FAMILY READ WINDOWS (§6dh). A family binds to the ONE region containing its whole
    // span, but a genuinely DISPERSED family (NPIP: 38 copies over 89.5 Mb) makes that region enormous
    // and loading it whole costs 254,726 primaries to assign copies occupying a few hundred kb — it OOMs.
    // A read that overlaps NO copy can never be assigned to one, so the region's reads are gathered from
    // the union of the copies' own neighbourhoods instead. The anti-truncation guarantee is preserved:
    // every copy's reads are still loaded in full. Each window carries its OWN chrom (`c.chrom`, not the
    // region key's) so a cross-chrom family's windows on different chromosomes are never merged together,
    // and is clipped to the bounds of the one real region THAT chromosome's span was found inside (never
    // the key's own bounds, which for a cross-chrom family's synthetic key are meaningless placeholders).
    let mut windows: RegionWindows = std::collections::BTreeMap::new();
    for (k, fs) in &bound {
        let bounds_for = clip_bounds.get(k);
        let mut w: Vec<(String, u64, u64)> = fs
            .iter()
            .flat_map(|f| f.copies.iter())
            .filter_map(|c| {
                let (rlo, rhi) = *bounds_for?.get(&c.chrom)?;
                let (lo, hi) = (
                    c.start.saturating_sub(COPY_READ_PAD).max(rlo),
                    (c.end + COPY_READ_PAD).min(rhi),
                );
                (lo < hi).then_some((c.chrom.clone(), lo, hi))
            })
            .collect();
        w.sort_unstable();
        let mut merged: Vec<(String, u64, u64)> = Vec::with_capacity(w.len());
        for (chrom, lo, hi) in w {
            match merged.last_mut() {
                Some(last) if last.0 == chrom && lo <= last.2 => last.2 = last.2.max(hi),
                _ => merged.push((chrom, lo, hi)),
            }
        }
        windows.insert(k.clone(), merged);
    }
    let n_fam: usize = bound.values().map(|v| v.len()).sum();
    let n_copy: usize = bound.values().flatten().map(|f| f.copies.len()).sum();
    eprintln!(
        "[copy_assign] --families {path}: {n_fam} famil{} / {n_copy} copies bound to {} region(s) ({} \
         cross-chromosome); sequences from {}",
        if n_fam == 1 { "y" } else { "ies" },
        bound.len(),
        n_cross_chrom,
        if seqs.is_some() { "--copies-fa (the catalog's own bytes)" } else { "--fasta (rebuilt at the catalog's exon coordinates)" },
    );
    Ok((Some(bound), seqs, Some(windows)))
}

/// Alignment-score evidence for every read in the region, indexed like the region's `bam_reads`.
///
/// Each `BamRead` is ONE alignment record, so a multimapper contributes several records under one name.
/// We group by name, so `best`/`second` are that READ's top two placements anywhere in the region — the
/// familiar "AS of the best hit vs the next best hit". Purely reported; `de` decides.
/// `exclude_supplementary` is true under the AS-tied gate (a supplementary is another segment of the read,
/// not an alternative placement) and false on the `--no-as-tied-only` escape, which must reproduce the
/// pre-2026-09-09 columns byte-for-byte.
/// The pooling `compute`'s window loop applies to a region's windows, on records fetched elsewhere: primaries kept once
/// per (chrom, span, intron chain) — or, with `keep_dups`, dropped when they overlap an earlier window of the region
/// (`window(i)` = the i-th window's (chrom, lo, hi)) — and BAM records once per (name, chrom, start). The one copy of
/// the rule.
fn pool_windows(
    windows: Vec<(Vec<PrimaryRead>, Vec<BamRead>)>,
    keep_dups: bool,
    window: impl Fn(usize) -> (String, u64, u64),
) -> (Vec<PrimaryRead>, Vec<BamRead>) {
    let mut pr: Vec<PrimaryRead> = Vec::new();
    let mut br: Vec<BamRead> = Vec::new();
    let mut seen = DetHashSet::default();
    let mut fetched: Vec<(String, u64, u64)> = Vec::new();
    for (i, (p, b)) in windows.into_iter().enumerate() {
        for x in p {
            let keep = if keep_dups {
                !fetched.iter().any(|(c, l, h)| c == &x.chrom && x.ref_start < *h && x.ref_end > *l)
            } else {
                seen.insert((x.chrom.clone(), x.ref_start, x.ref_end, x.introns.clone()))
            };
            if keep {
                pr.push(x);
            }
        }
        br.extend(b);
        fetched.push(window(i));
    }
    let mut bseen = DetHashSet::default();
    br.retain(|x| bseen.insert((x.name.clone(), x.chrom.clone(), x.read.ref_start)));
    (pr, br)
}

fn as_evidence_per_read(bam_reads: &[BamRead], exclude_supplementary: bool) -> Vec<AsEvidence> {
    let aligned_len = |br: &BamRead| -> u32 {
        br.read
            .cigar
            .iter()
            .filter(|(op, _)| matches!(op, 'M' | '=' | 'X'))
            .map(|(_, n)| *n)
            .sum::<u64>() as u32
    };
    // ⚠ A SUPPLEMENTARY record is another SEGMENT of the same read (a split/chimeric alignment), not an
    // alternative placement of it, so it can never be a tie partner: a primary + supplementary with equal
    // AS is one MAPQ-60 read in two pieces, and counting it as a tie let one such molecule through the
    // AS-tied gate and into `placement_assign` (§6gz addendum). Only primary + secondary records vote.
    let mut by_name: DetHashMap<&str, Vec<(i32, u32, i32)>> = DetHashMap::default();
    let mut has_primary: DetHashSet<&str> = DetHashSet::default();
    for br in bam_reads
        .iter()
        .filter(|br| !(exclude_supplementary && br.is_supplementary))
    {
        by_name
            .entry(br.name.as_str())
            .or_default()
            .push((br.as_score, aligned_len(br), br.ms));
        if !br.is_secondary && !br.is_supplementary {
            has_primary.insert(br.name.as_str());
        }
    }
    bam_reads
        .iter()
        .map(|br| {
            // a molecule seen ONLY through supplementary records has no placement evidence of its own
            let fallback = vec![(br.as_score, aligned_len(br), br.ms)];
            let placements = by_name.get(br.name.as_str()).unwrap_or(&fallback);
            let mut e = as_evidence(placements).expect("read is its own placement, so the slice is non-empty");
            e.has_primary = has_primary.contains(br.name.as_str());
            e
        })
        .collect()
}

/// ⭐ O2 SCOPE (user, 2026-09-09). An **AS-TIED MULTIMAPPER**: ≥2 placements in the region whose runner-up
/// alignment score reaches `ratio` × the best. This is the population copy assignment exists for — the reads
/// where the aligner's primary/secondary label is a coin toss. A single-placement read, or one with a clear
/// best, had nothing for O2 to decide. ⚠ Region-local: placements on other contigs are not counted, so this
/// means "tied among the placements O2 was handed", not genome-wide multi-mapping.
static GATE_MOL_ALL: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static GATE_MOL_TIED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static GATE_REC_ALL: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static GATE_REC_TIED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static GATE_MOL_OUTSIDE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
/// `--gtf-copy-set`: per AS-tied molecule, the CATALOG copy indices at its tied placements and whether a tied
/// placement lies outside every unit (the copy SET an undecided isoform is emitted with).
static TIE_SET: std::sync::OnceLock<
    Mutex<DetHashMap<String, (std::collections::BTreeSet<String>, bool)>>,
> = std::sync::OnceLock::new();
fn tie_set_of(name: &str) -> Option<(std::collections::BTreeSet<String>, bool)> {
    TIE_SET
        .get_or_init(Default::default)
        .lock()
        .unwrap()
        .get(name)
        .cloned()
}

/// One minimap2 fragment between two copy spans as blocks `(q_lo, q_hi, t_lo, sign)`: `q ∈ [q_lo, q_hi)` maps
/// to `t_lo + (q − q_lo)` (sign +) or `t_lo + (q_hi − 1 − q)` (sign −). The inverse of a block is
/// `(t_lo, t_lo + n, q_lo, sign)` under the same formula. Span-relative, 0-based (§6hn).
struct LiftBlocks {
    blocks: Vec<(u64, u64, u64, i8)>,
}
impl LiftBlocks {
    fn from_cigar(qs: u64, qe: u64, ts: u64, minus: bool, cg: &str) -> LiftBlocks {
        let mut blocks = Vec::new();
        let (mut q, mut t) = (if minus { qe } else { qs }, ts);
        let mut num: u64 = 0;
        for ch in cg.bytes() {
            if ch.is_ascii_digit() {
                num = num * 10 + (ch - b'0') as u64;
                continue;
            }
            match ch {
                b'=' | b'X' | b'M' => {
                    if minus {
                        blocks.push((q - num, q, t, -1i8));
                        q -= num;
                    } else {
                        blocks.push((q, q + num, t, 1i8));
                        q += num;
                    }
                    t += num;
                }
                b'I' => {
                    if minus {
                        q -= num
                    } else {
                        q += num
                    }
                }
                b'D' | b'N' => t += num,
                _ => {}
            }
            num = 0;
        }
        blocks.sort_unstable();
        LiftBlocks { blocks }
    }
    fn inverse(&self) -> LiftBlocks {
        let mut blocks: Vec<(u64, u64, u64, i8)> = self
            .blocks
            .iter()
            .map(|&(ql, qh, tl, s)| (tl, tl + (qh - ql), ql, s))
            .collect();
        blocks.sort_unstable();
        LiftBlocks { blocks }
    }
    /// `(mapped position, distance to the nearest aligned base)`; `None` when the fragment has no block.
    fn map(&self, q: u64) -> Option<(u64, u64)> {
        let at = |&(ql, qh, tl, s): &(u64, u64, u64, i8), x: u64| -> u64 {
            if s > 0 {
                tl + (x - ql)
            } else {
                tl + (qh - 1 - x)
            }
        };
        let i = self.blocks.partition_point(|b| b.0 <= q);
        if i > 0 {
            let b = self.blocks[i - 1];
            if q < b.1 {
                return Some((at(&b, q), 0));
            }
        }
        let mut best: Option<(u64, u64)> = None;
        for j in [i.wrapping_sub(1), i] {
            if let Some(b) = self.blocks.get(j) {
                for edge in [b.0, b.1 - 1] {
                    let d = edge.abs_diff(q);
                    if best.map_or(true, |(_, bd)| d < bd) {
                        let base = at(b, edge) as i64 + (q as i64 - edge as i64) * (b.3 as i64);
                        best = Some((base.max(0) as u64, d));
                    }
                }
            }
        }
        best
    }
}
/// All-vs-all copy-span lifts: `(a, b)` → the fragments mapping span `a` (relative) into span `b` (relative).
fn copy_span_lifts(
    spans: &[(String, u64, u64)],
    gi: &GenomeIndex,
    tag: &str,
) -> anyhow::Result<DetHashMap<(usize, usize), Vec<LiftBlocks>>> {
    // errors propagate: an empty result here silently degraded the default cross-copy grouping (audit 2026-11-07)
    let mut out: DetHashMap<(usize, usize), Vec<LiftBlocks>> = DetHashMap::default();
    let fa = format!("{tag}.copyset_spans.fa");
    {
        let mut fh = std::io::BufWriter::new(
            std::fs::File::create(&fa).map_err(|e| anyhow::anyhow!("copy-span lifts: cannot write {fa}: {e}"))?,
        );
        for (i, (c, s0, e0)) in spans.iter().enumerate() {
            let seq = gi.fetch_sequence(c, *s0, *e0).unwrap_or_default();
            writeln!(fh, ">{i}")?;
            fh.write_all(&seq)?;
            fh.write_all(b"\n")?;
        }
        fh.flush()?;
    }
    let mm2 = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".to_string());
    let res = std::process::Command::new(&mm2)
        .args(["-c", "-x", "asm20", "--eqx", "-X", "-t", "4"])
        .arg(&fa)
        .arg(&fa)
        .stderr(std::process::Stdio::piped())
        .output();
    let _ = std::fs::remove_file(&fa);
    let res = res.map_err(|e| anyhow::anyhow!("copy-span lifts: cannot start {mm2} (set RUSTLE_MINIMAP2): {e}"))?;
    anyhow::ensure!(
        res.status.success(),
        "copy-span lifts: {mm2} failed ({}): {}",
        res.status,
        String::from_utf8_lossy(&res.stderr).lines().last().unwrap_or("")
    );
    for line in String::from_utf8_lossy(&res.stdout).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            continue;
        }
        let (Ok(qi), Ok(qs), Ok(qe), Ok(ti), Ok(ts)) = (
            f[0].parse::<usize>(),
            f[2].parse::<u64>(),
            f[3].parse::<u64>(),
            f[5].parse::<usize>(),
            f[7].parse::<u64>(),
        ) else {
            continue;
        };
        if qi == ti {
            continue;
        }
        let Some(cg) = f[12..]
            .iter()
            .copied()
            .find_map(|t| t.strip_prefix("cg:Z:"))
        else {
            continue;
        };
        let fwd = LiftBlocks::from_cigar(qs, qe, ts, f[4] == "-", cg);
        out.entry((ti, qi)).or_default().push(fwd.inverse());
        out.entry((qi, ti)).or_default().push(fwd);
    }
    Ok(out)
}
static GATE_MOL_DISAGREE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
/// §6hd: molecules admitted to the gate by aligner self-disagreement rather than an AS tie.
static DISAGREE: std::sync::OnceLock<std::sync::Mutex<DetHashSet<String>>> =
    std::sync::OnceLock::new();
fn register_disagreement(n: &str) {
    DISAGREE
        .get_or_init(Default::default)
        .lock()
        .unwrap()
        .insert(n.to_string());
}
fn is_disagreement(n: &str) -> bool {
    DISAGREE
        .get()
        .map_or(false, |m| m.lock().unwrap().contains(n))
}

/// An AS tie is never 0 vs 0: records without `AS:i` read as 0, and 0 vs 0 would admit every multi-placement molecule of a
/// foreign BAM. A negative AS (a long read's DP score can be) ties at ratio 1 as before (round-23 audit: a `best > 0` guard
/// dropped 51 real -AS ties on OR6737). The window is `(1 - ratio) * |best|` below best, so a lower ratio is a wider window
/// for a negative best too (`ratio * best` lies ABOVE a negative best: 0.98 tied fewer than 1.0; round-24 audit).
fn as_tied(ev: &AsEvidence, ratio: f64) -> bool {
    match ev.second {
        Some(second) if ev.best != 0 || second != 0 => rustle::denovo_pipeline::as_within(second, ev.best, ratio),
        _ => false,
    }
}

/// Register 1542: the guard is on under `--tie-ms` unless `--no-primary-on-family`; `--primary-on-family` alone keeps it on.
/// Register 1542: the guard is on under `--tie-ms` unless `--no-primary-on-family`; `--primary-on-family` alone keeps it on.
fn guard_on(primary_on_family: bool, tie_ms: Option<i32>, no_primary_on_family: bool) -> bool {
    primary_on_family || (tie_ms.is_some() && !no_primary_on_family)
}

/// The gate: AS-tied at `ratio`, or (`--tie-ms W`) ms-tied within `W` (register 1509).
fn gate_tied(ev: &AsEvidence, ratio: f64, tie_ms: Option<i32>, primary_on_family: bool) -> bool {
    if primary_on_family && !ev.has_primary {
        return false;
    }
    gate_tied_scores(ev, ratio, tie_ms)
}

/// The score part of the gate: an AS tie at `ratio`, or (under `--tie-ms`) an ms margin within the window.
fn gate_tied_scores(ev: &AsEvidence, ratio: f64, tie_ms: Option<i32>) -> bool {
    as_tied(ev, ratio) || tie_ms.map_or(false, |w| ms_tied(ev, w))
}

/// One gene id per locus group (`groups[i]` = the representative index of isoform `i`): the representative's tid, with
/// `.2`, `.3`, ... for a later group whose representative has the same tid. Tids are `DN_<chrom>_<start>_<n_exon>` and
/// collide (§6gl); two separate genes sharing one gene_id were pooled by the per-gene polish (isoform fraction, boundary
/// test), so the weaker gene's isoforms were dropped against the other gene's depth (round-9 audit 2026-11-07).
fn unique_gene_names<'a>(groups: &[usize], tid_of: impl Fn(usize) -> &'a str) -> DetHashMap<usize, String> {
    let mut seen: DetHashMap<&str, usize> = DetHashMap::default();
    let mut out: DetHashMap<usize, String> = DetHashMap::default();
    for &g in groups {
        if out.contains_key(&g) {
            continue;
        }
        let tid = tid_of(g);
        let n = seen.entry(tid).or_insert(0);
        *n += 1;
        out.insert(g, if *n == 1 { tid.to_string() } else { format!("{tid}.{n}") });
    }
    out
}

use rustle::denovo_pipeline::is_tied_placement;

/// `NA` for an absent runner-up (single-placement read); otherwise the formatted value.
fn opt_i32(v: Option<i32>) -> String {
    v.map_or_else(|| "NA".to_string(), |x| x.to_string())
}
fn opt_f32(v: Option<f32>) -> String {
    v.map_or_else(|| "NA".to_string(), |x| format!("{x:.3}"))
}
/// `NA` for an absent distance (`--discover-copies`: a candidate on a chromosome this family has no copy
/// on), otherwise the value. Same convention as [`opt_i32`].
fn opt_u64(v: Option<u64>) -> String {
    v.map_or_else(|| "NA".to_string(), |x| x.to_string())
}
/// `--read-provenance`: a record's own intron chain as `d1-a1,d2-a2,...`, or `none` for an unspliced record.
fn fmt_chain(chain: &[(u64, u64)]) -> String {
    if chain.is_empty() {
        "none".to_string()
    } else {
        chain
            .iter()
            .map(|(d, a)| format!("{d}-{a}"))
            .collect::<Vec<_>>()
            .join(",")
    }
}

/// One assignment-table row (resolved while the region's reads are in scope).
struct AssignRow {
    read_name: String,
    family_id: String,
    assigned_copy: usize,
    status: &'static str,
    n_decisive: usize,
    margin: f64,
    p_value: f64,
    min_p_value: f64,
    /// Reported alignment-score evidence (see `as_evidence_per_read`). Never feeds the decision.
    as_ev: AsEvidence,
    junction_conflict: bool,
    origin_rejected: bool,
    n_candidates: usize,
    /// The read has an aligned BASE inside a copy of its family (§6es hygiene): rows with `false` are reads
    /// gathered from the copies' neighbourhoods that overlap no copy; report O2 on `in_copy == true`.
    in_copy: bool,
    /// ⭐ register 734: the molecule has a PRIMARY alignment overlapping a copy of this family. `in_copy`
    /// fires on any aligned block, so a genome-wide multimapper that only visits as a SECONDARY satisfies it
    /// and inflates every per-family rate — on DAZ, 16,257 of 18,192 rows were such visitors and the assigned
    /// fraction read 3.7 % instead of 34.7 %. **Every per-family read rate must be taken over this column.**
    primary_local: bool,
    /// the molecule's primary overlaps the ASSIGNED copy (not just any copy of the family): `eichler_same_copy`
    primary_on_assigned: bool,
    /// §6fq: the molecule's primary MAPQ < 60 — the aligner could not place it; the certificate machinery
    /// decided this row. `false` = assigned to its placement (the certificate only reported).
    contested: bool,
    /// §6ft: the partner copy (catalog idx) whose alignment explained this molecule's unaligned tail, `cut` when
    /// only the mis-chain cut explained it, `-` otherwise.
    readthrough_into: String,
    /// The catalog `copy_idx` of `assigned_copy` under `--families` (copy_assign SORTS copies and reports its
    /// own index; `family_join.tsv` carries the same map). `NA` without a catalog.
    catalog_copy_idx: String,
    /// A3 (`docs/OPEN_ITEMS_2026-09-09.md`): whole-family PSV identity between `assigned_copy` and its
    /// nearest sibling (the competitor governing `p_value`). Emitted only with `--sibling-report`.
    sibling_identity: f64,
    /// A3: how many distinguishing PSV/junction positions this read spans against that nearest sibling.
    n_cols_vs_nearest_sibling: usize,
}
/// One family-table row.
struct FamilyRow {
    family_id: String,
    chrom: String,
    n_copies: usize,
    n_reads: usize,
    psv_cols: usize,
    resolvable_psv: usize,
    resolvable_j: usize,
    junction_only: usize,
    assigned_j: usize,
    uniq_agree: usize,
    uniq: usize,
    collapsed_copies: usize,
    rescued_copies: usize,
}
/// One per-copy soft-quantification row.
struct QuantRow {
    family_id: String,
    copy_index: usize,
    copy_tid: String,
    /// Genomic span of the copy. Emitted so a catalog can be audited for the same-locus artifact:
    /// two copies of one family whose spans overlap are one locus admitted twice, not two copies.
    copy_chrom: String,
    copy_start: u64,
    copy_end: u64,
    abundance: f64,
    ci: f64,
    n_hard: usize,
    /// L4: Σ posterior over molecules the certificate did not reject (a sole candidate counts 1, a K = 0 tie
    /// 1/k, an uncertified pair its softmax). Under the read-star this is the abundance's numerator.
    n_soft: f64,
    /// Tie-break invariance certificate: reads assigned to this copy that map UNIQUELY (`mapq > 0`), so their
    /// support survives any primary/secondary relabeling of tied reads. See `anchored_support`.
    anchored: usize,
    /// `anchored >= GATE_MIN_READS`: the copy exists under every tie-break (adversarially invariant) via unique
    /// mappers. FALSE = not guaranteed by unique mappers alone (may still be junction-defined, e.g. DAZ2).
    ///
    /// ⚠ A5 (`docs/OPEN_ITEMS_2026-09-09.md`, register row 786): NEAR-VACUOUS under the default AS-tied gate.
    /// `anchored` counts exactly the unique (MAPQ>0) mappers the gate removes BEFORE the certificate ever
    /// runs — measured on gorilla MCL1, 52/80 copies "true" by this column collapse to 2/80 once the gate is
    /// on, because the population this column certifies over has mostly left the certificate's business
    /// entirely. Kept (not removed) because `junction_invariant` — the OTHER half of the reported OR,
    /// `n_inv` below — is NOT vacuous the same way (copy-specific splice structure survives the gate); do
    /// not read a high `tie_invariant` count under `--no-as-tied-only` as evidence of anything under the
    /// default gate.
    tie_invariant: bool,
    /// `copy_junction_support >= GATE_MIN_READS`: the copy is pinned by >= 3 reads carrying a copy-specific
    /// JUNCTION (identifies it by splice structure regardless of the primary label) — the DAZ2-rescue mechanism.
    /// A copy is invariant overall if `tie_invariant || junction_invariant`.
    junction_invariant: bool,
}
/// One family-confirmed gene-conversion row.
struct MosaicRow {
    family_id: String,
    copy_a: usize,
    copy_b: usize,
    bp_lo: u64,
    bp_hi: u64,
    n_reads: usize,
    dispersion: u64,
    confirmed: bool,
}
/// One reference-free per-family copy-number row (Task R1: `chi_h` + `depth_cn`, no genome/assembly).
struct FamCnRow {
    family_id: String,
    chrom: String,
    n_copies: usize,
    n_reads: usize,
    chi_h: usize,
    depth_cn: f64, // NaN when --lambda-global was not given
    regime: &'static str,
}
/// One COPY-level historical gene-conversion row (a copy that is a mosaic of two others).
struct CopyConvRow {
    family_id: String,
    copy_c: String,
    copy_a: usize,
    copy_b: usize,
    bp_lo: u64,
    bp_hi: u64,
    n_decisive: usize,
}

/// Read the `lambda_global` scalar from a `lambda_global.tsv` (header + one data row, first column). `None` if
/// missing, unreadable, or the value is `NA`.
fn read_lambda_file(path: &str) -> Option<f64> {
    let text = std::fs::read_to_string(path).ok()?;
    let data = text.lines().nth(1)?; // skip header
    data.split('\t').next()?.trim().parse::<f64>().ok()
}

/// Resolve lambda: explicit scalar > file > none.
/// Anchored (tie-break-invariant) support for a copy: assigned reads that map UNIQUELY (`mapq > 0`) and whose
/// `best_copy == ci`. minimap2 sets `mapq = 0` exactly when the primary is tied/arbitrary, so a `mapq > 0` read
/// is never a candidate for primary/secondary relabeling — its support for `ci` is fixed under every tie-break.
/// A copy with `anchored >= GATE_MIN_READS` therefore exists under EVERY relabeling (adversarially invariant).
/// `best_copies` and `mapqs` are parallel over the family's assignments. Reproduces, in-binary, the experiment's
/// `samtools view -c -F 2308 -q 1 <copy_span>` bound.
fn anchored_support(best_copies: &[usize], mapqs: &[u8], ci: usize) -> usize {
    best_copies
        .iter()
        .zip(mapqs.iter())
        .filter(|(&bc, &mq)| bc == ci && mq > 0)
        .count()
}

fn resolve_lambda(explicit: Option<f64>, from_file: Option<f64>) -> Option<f64> {
    explicit.or(from_file)
}

fn verdict_str(v: rustle::linearize::Verdict) -> &'static str {
    use rustle::linearize::Verdict::*;
    match v {
        Linearizes => "LINEARIZES",
        Not => "NOT",
        Undetermined => "UNDETERMINED",
    }
}

/// One `<out>.linearize.tsv` row for a single Stage-2-admitted reference-absent candidate's
/// augment-and-linearize certificate (Task 4's `linearize_certs`). `NA` for NaN fracs/perm_p
/// (the `n_pool < min_pool` short-circuit in `linearize_certificate`).
fn linearize_tsv_row(fam: &str, loc: (&str, u64, u64), c: &LinearizeCertificate) -> String {
    let f = |x: f64| {
        if x.is_nan() {
            "NA".to_string()
        } else {
            format!("{:.3}", x)
        }
    };
    format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        fam,
        loc.0,
        loc.1,
        loc.2,
        c.n_pool,
        f(c.linearized_frac_real),
        f(c.mean_frac_decoy),
        f(c.delta),
        if c.perm_p.is_nan() {
            "NA".to_string()
        } else {
            format!("{:.4}", c.perm_p)
        },
        verdict_str(c.verdict)
    )
}

/// `--gtf-regroup` (RG3): the counts of one regroup pass (the log line and `params.tsv`).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct RegroupStats {
    /// distinct input `gene_id`s (over the transcripts that carry one)
    gene_ids: usize,
    /// input `gene_id`s whose surviving transcripts form >= 2 pieces
    gene_ids_split: usize,
    /// new `gene_id`s = loci added = sum over the split `gene_id`s of (pieces - 1)
    pieces_added: usize,
    /// transcripts whose `gene_id` changed
    transcripts_relabelled: usize,
    /// lines rewritten (every line carrying a relabelled transcript's `transcript_id`)
    lines_changed: usize,
}

/// ⭐ `--gtf-regroup` — RG3, "regroup after polish" (`docs/archive/2026-09/PREREG_locus_representatives_2026-09-26.md` §2.1). The
/// frozen reference implementation is `rg3.py` ec17e540; this port is byte-identical to it on the dev contigs, and
/// the rule below is its docstring.
///
///   * A transcript = a `transcript` line (index i = its order among transcript lines; strand = column 7; exons =
///     its `exon` lines, 1-based closed, sorted; reads = its `reads` attribute, absent = 0; span = end - start + 1
///     of the transcript line).
///   * The PIECES of one `gene_id` are the connected components of its transcripts, two transcripts adjacent iff they
///     are on the same contig and the same strand and share >= 1 exonic base (exons [a1,b1], [a2,b2] with
///     max(a1,a2) <= min(b1,b2)). A shared junction implies a shared exonic base (the donor base), so on one strand
///     this adjacency CONTAINS the assembler's exact-junction one: shifted junctions never split a gene. A
///     single-exon transcript joins whatever it overlaps; an exon inside another transcript's intron is not overlap.
///   * Piece representative = max (reads, span, -i), i.e. the earliest transcript line on ties.
///   * A `gene_id` that is ONE piece is untouched. One split into m >= 2 pieces: the piece whose representative is
///     max (reads, span, -i) keeps the `gene_id`; the other m - 1 become `<gene_id>.rg<k>`, k = 2..m in the order
///     of their representative's index.
///   * Output = the input with `gene_id "<old>"` (its first occurrence) replaced by `gene_id "<new>"` on every line
///     of a renamed transcript. No line is added, removed or reordered; nothing else changes.
///
/// It can only split, never merge. It runs over the whole emitted GTF at once: the adjacency key holds the contig,
/// and an emitted `gene_id` embeds its contig (`DN_<chrom>_...`), so a `--genome-wide` run equals the concatenation
/// of its per-contig runs. Transcript lines without a `gene_id` are never regrouped or relabelled.
///
/// The transcript record, the parser and the pieces-and-names rule are `rustle::bridge_regroup`'s
/// `parse` and `rg3_pieces`, the same functions `--bridge-regroup` applies to a gene's non-bridge transcripts:
/// without a bridge that flag's names are this flag's by construction. This function adds rg3.py's asserts, the
/// stats and the rewrite.
///
/// Errors (rg3.py's asserts and the shared parser's checks, all impossible for an emitted GTF): a duplicate
/// `transcript` line, an `exon` line before its `transcript` line, a transcript without an exon line or with
/// overlapping exons, or a new name equal to an input `gene_id` or `transcript_id` (emitted names end in
/// `_<digits>` or `.<digits>`, never `.rg<digits>`).
fn regroup_gtf_lines(lines: &mut [String]) -> Result<RegroupStats> {
    use rustle::bridge_regroup::{parse, rg3_pieces};

    // ---- parse (rg3.py `parse`) ----
    let txs = parse(lines, "--gtf-regroup")?;
    let mut genes: Vec<&str> = Vec::new(); // input gene_ids in first-line order
    let mut members: DetHashMap<&str, Vec<usize>> = DetHashMap::default();
    for (i, t) in txs.iter().enumerate() {
        if let Some(g) = t.gene.as_deref() {
            members
                .entry(g)
                .or_insert_with(|| {
                    genes.push(g);
                    Vec::new()
                })
                .push(i);
        }
    }

    // ---- pieces and naming (rg3.py `pieces`, adj = "exon", + `regroup`), one gene_id at a time ----
    let mut st = RegroupStats {
        gene_ids: genes.len(),
        ..Default::default()
    };
    let mut new: Vec<Option<String>> = vec![None; txs.len()]; // each transcript's output gene_id
                                                              // assert 3: no new name equals an input gene_id or transcript_id; asserts 2/4: every output gene_id holds
                                                              // exactly one piece of exactly one input gene_id (split-only)
    let inputs: DetHashSet<&str> = genes
        .iter()
        .copied()
        .chain(txs.iter().map(|t| t.tid.as_str()))
        .collect();
    let mut owner: DetHashSet<String> = DetHashSet::default();
    for g in &genes {
        let (comps, names) = rg3_pieces(&txs, g, &members[g]);
        if comps.len() >= 2 {
            st.gene_ids_split += 1;
            st.pieces_added += comps.len() - 1;
        }
        for (c, n) in comps.iter().zip(&names) {
            if n != g && inputs.contains(n.as_str()) {
                anyhow::bail!(
                    "--gtf-regroup: the new name {n} equals an input gene_id or transcript_id"
                );
            }
            if !owner.insert(n.clone()) {
                anyhow::bail!("--gtf-regroup: output gene_id {n} would hold two pieces");
            }
            for &t in c {
                new[t] = Some(n.clone());
            }
        }
    }
    st.transcripts_relabelled = txs
        .iter()
        .enumerate()
        .filter(|(i, t)| t.gene.is_some() && new[*i].as_deref() != t.gene.as_deref())
        .count();
    let new_of: DetHashMap<&str, &str> = txs
        .iter()
        .enumerate()
        .filter_map(|(i, t)| new[i].as_deref().map(|n| (t.tid.as_str(), n)))
        .collect();

    // ---- rewrite (rg3.py `rewrite`): gene_id "<old>" -> gene_id "<new>", first occurrence, relabelled lines only ----
    for line in lines.iter_mut() {
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let (Some(tid), Some(old)) = (re_attr(f[8], "transcript_id"), re_attr(f[8], "gene_id"))
        else {
            continue;
        };
        let Some(&nv) = new_of.get(tid.as_str()) else {
            continue;
        };
        if nv == old {
            continue;
        }
        let attrs = f[8].replacen(
            &format!("gene_id \"{old}\""),
            &format!("gene_id \"{nv}\""),
            1,
        );
        let mut out: Vec<&str> = f.clone();
        out[8] = &attrs;
        *line = out.join("\t");
        st.lines_changed += 1;
    }
    Ok(st)
}

/// §6p8 assembly polish: drop low-evidence transcripts from an emitted GTF using only the `reads "N"`
/// attribute. `mode` is "none" (no-op), "mono" (mono-exonic support floor) or "full" (floor + the
/// support-aware ISM collapse). Returns (ism_dropped, mono_dropped, floor) for the log line.
///
/// Validated in `bench/ASSEMBLY_POLISH.md` against `docs/archive/2026-09/PREREG_assembly_polish_2026-09-19.md`: the mono
/// floor costs zero matching intron chains on both chr20 and the held-out chr11; the ISM collapse trades
/// chains for precision.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn polish_gtf_lines(
    lines: &mut Vec<String>,
    mode: &str,
    mono_quantile: f64,
    isoform_fraction: f64,
    mono_shadow: bool,
    ism_absolute_escape: bool,
    ism_3p_anchored: bool,
    ism_ratio: f64,
    fraction_exempt: bool,
    fuzzy: i64,
    fuzzy_ism: bool,
    fraction_min_reads: u64,
    retained_ratio: f64,
) -> (usize, usize, usize, u64, usize) {
    let (drop, _sites, counts) = polish_drop_set(
        lines,
        mode,
        mono_quantile,
        isoform_fraction,
        mono_shadow,
        ism_absolute_escape,
        ism_3p_anchored,
        ism_ratio,
        fraction_exempt,
        fuzzy,
        fuzzy_ism,
        fraction_min_reads,
        retained_ratio,
    );
    retain_transcripts(lines, &drop);
    counts
}

/// Remove every line of the transcripts in `drop` (lines without a `transcript_id` stay).
/// `--polish-mono-pair` (row 1897): the attribute strings of the multi-exon transcripts that own 3' fragments. A fragment
/// = a single-exon transcript the polish dropped as a single-exon one (step `ism_mono`, `floor` or `shadow`: under a spliced
/// transcript with too few reads, under the read floor, or in a shadow) with at least 90% of its length inside the
/// LAST exon of a kept multi-exon transcript of its contig and strand and its 3' end within 50 bp of that transcript's.
/// A fragment in the last exon of several isoforms is counted for each of them. Coordinates as in the GTF lines.
fn mono_pair_attrs(
    lines: &[String],
    drop: &DetHashSet<String>,
    sites: &DetHashMap<String, &'static str>,
) -> std::collections::BTreeMap<String, String> {
    let mut exons: DetHashMap<String, Vec<(i64, i64)>> = DetHashMap::default();
    let mut key: DetHashMap<String, (String, String)> = DetHashMap::default();
    let mut reads: DetHashMap<String, u64> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else { continue };
        if let Some(r) = re_attr(f[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
            let e = reads.entry(tid.clone()).or_insert(0);
            *e = (*e).max(r);
        }
        if f[2] != "exon" {
            continue;
        }
        let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) else { continue };
        exons.entry(tid.clone()).or_default().push((a, b));
        key.entry(tid).or_insert_with(|| (f[0].to_string(), f[6].to_string()));
    }
    // last exons of the kept multi-exon transcripts, per contig and strand, sorted by start
    let mut last: DetHashMap<(&str, &str), Vec<(i64, i64, &str)>> = DetHashMap::default();
    for ex in exons.values_mut() {
        ex.sort_unstable();
    }
    for (t, ex) in exons.iter() {
        if ex.len() < 2 || drop.contains(t) {
            continue;
        }
        let Some(k) = key.get(t) else { continue };
        let l = if k.1 == "-" { ex[0] } else { ex[ex.len() - 1] };
        last.entry((k.0.as_str(), k.1.as_str())).or_default().push((l.0, l.1, t.as_str()));
    }
    let mut longest: DetHashMap<(&str, &str), i64> = DetHashMap::default();
    for (k, v) in last.iter_mut() {
        v.sort_unstable();
        longest.insert(*k, v.iter().map(|x| x.1 - x.0 + 1).max().unwrap_or(0));
    }
    let mut got: std::collections::BTreeMap<&str, (u64, u64)> = std::collections::BTreeMap::new();
    let mut frags: Vec<&String> = exons
        .iter()
        .filter(|(t, ex)| ex.len() == 1 && drop.contains(*t) && matches!(sites.get(*t).copied(), Some("shadow" | "ism_mono" | "floor")))
        .map(|(t, _)| t)
        .collect();
    frags.sort();
    for t in frags {
        let Some(k) = key.get(t) else { continue };
        let (a, b) = exons[t][0];
        let kk = (k.0.as_str(), k.1.as_str());
        let Some(v) = last.get(&kk) else { continue };
        let reach = longest.get(&kk).copied().unwrap_or(0);
        let hi = v.partition_point(|x| x.0 <= b);
        for x in v[..hi].iter().rev().take_while(|x| x.0 >= a - reach) {
            let ov = (b.min(x.1) - a.max(x.0) + 1).max(0);
            let end_ok = if k.1 == "-" { (a - x.0).abs() <= 50 } else { (b - x.1).abs() <= 50 };
            if end_ok && 10 * ov >= 9 * (b - a + 1) {
                let e = got.entry(x.2).or_insert((0, 0));
                e.0 += 1;
                e.1 += reads.get(t).copied().unwrap_or(0);
            }
        }
    }
    got.into_iter()
        .map(|(t, (n, r))| (t.to_string(), format!(" frag3_models \"{n}\"; frag3_reads \"{r}\";")))
        .collect()
}

/// `--polish-reasons`: transcript -> (strand, exons as 1-based closed pairs sorted, reads) of the GTF lines of one contig.
fn tx_snapshot(lines: &[String]) -> DetHashMap<String, (String, Vec<(i64, i64)>, u64)> {
    let mut out: DetHashMap<String, (String, Vec<(i64, i64)>, u64)> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        let e = out.entry(tid).or_insert_with(|| (f[6].to_string(), Vec::new(), 0));
        if let Some(r) = re_attr(f[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
            e.2 = e.2.max(r);
        }
        if f[2] == "exon" {
            if let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) {
                e.1.push((a, b));
            }
        }
    }
    for v in out.values_mut() {
        v.1.sort_unstable();
    }
    out
}

fn retain_transcripts(lines: &mut Vec<String>, drop: &DetHashSet<String>) {
    if !drop.is_empty() {
        lines.retain(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 9 {
                return true;
            }
            match re_attr(f[8], "transcript_id") {
                Some(t) => !drop.contains(&t),
                None => true,
            }
        });
    }
}

/// The body of [`polish_gtf_lines`]: which transcripts the polish drops, and at which step (`fuzzy`, `ism`, `ism_mono`,
/// `floor`, `shadow`, `frac`, `ret`), without touching `lines`. Also the counts `polish_gtf_lines` returns.
#[cfg(test)]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn polish_drop_set(
    lines: &[String],
    mode: &str,
    mono_quantile: f64,
    isoform_fraction: f64,
    mono_shadow: bool,
    ism_absolute_escape: bool,
    ism_3p_anchored: bool,
    ism_ratio: f64,
    fraction_exempt: bool,
    fuzzy: i64,
    fuzzy_ism: bool,
    fraction_min_reads: u64,
    retained_ratio: f64,
) -> (
    DetHashSet<String>,
    DetHashMap<String, &'static str>,
    (usize, usize, usize, u64, usize),
) {
    polish_drop_set_with(
        lines, mode, mono_quantile, isoform_fraction, mono_shadow, ism_absolute_escape, ism_3p_anchored, ism_ratio,
        fraction_exempt, fuzzy, fuzzy_ism, fraction_min_reads, retained_ratio, 0.0, -1.0, false,
    )
}

/// [`polish_drop_set_dead`] without the dead-shadow step (the polish as it was before row 2378).
#[allow(clippy::too_many_arguments)]
fn polish_drop_set_with(
    lines: &[String],
    mode: &str,
    mono_quantile: f64,
    isoform_fraction: f64,
    mono_shadow: bool,
    ism_absolute_escape: bool,
    ism_3p_anchored: bool,
    ism_ratio: f64,
    fraction_exempt: bool,
    fuzzy: i64,
    fuzzy_ism: bool,
    fraction_min_reads: u64,
    retained_ratio: f64,
    shadow_ratio: f64,
    ratio_3p: f64,
    shadow_spare: bool,
) -> (
    DetHashSet<String>,
    DetHashMap<String, &'static str>,
    (usize, usize, usize, u64, usize),
) {
    polish_drop_set_dead(
        lines, mode, mono_quantile, isoform_fraction, mono_shadow, ism_absolute_escape, ism_3p_anchored, ism_ratio,
        fraction_exempt, fuzzy, fuzzy_ism, fraction_min_reads, retained_ratio, shadow_ratio, ratio_3p, shadow_spare, false,
    )
}

/// `--polish-ism-ratio-3p` (register 1843): the multi-exon transcripts whose chain is a contiguous part of a longer chain of
/// their contig and strand ('+' or '-') while no such container has introns upstream of their first intron.
fn ism_3p_only(
    chain: &DetHashMap<String, Vec<(i64, i64)>>,
    key: &DetHashMap<String, (String, String)>,
) -> DetHashSet<String> {
    // (contig, strand, intron) -> every (transcript, position of that intron in its chain)
    let mut at: DetHashMap<(&str, &str, (i64, i64)), Vec<(&String, usize)>> = DetHashMap::default();
    for (t, c) in chain.iter() {
        let Some(k) = key.get(t) else { continue };
        for (i, j) in c.iter().enumerate() {
            at.entry((k.0.as_str(), k.1.as_str(), *j)).or_default().push((t, i));
        }
    }
    let mut out: DetHashSet<String> = DetHashSet::default();
    for (y, cy) in chain.iter() {
        let Some(k) = key.get(y) else { continue };
        let minus = match k.1.as_str() {
            "+" => false,
            "-" => true,
            _ => continue,
        };
        let n = cy.len();
        if n == 0 {
            continue;
        }
        let (mut in5, mut in3) = (false, false);
        for (x, i) in at.get(&(k.0.as_str(), k.1.as_str(), cy[0])).into_iter().flatten() {
            let cx = &chain[*x];
            if cx.len() > n && i + n <= cx.len() && cx[*i..*i + n] == cy[..] {
                let (left, right) = (*i > 0, *i + n < cx.len());
                in5 |= if minus { right } else { left };
                in3 |= if minus { left } else { right };
            }
        }
        if in3 && !in5 {
            out.insert(y.clone());
        }
    }
    out
}

/// [`polish_drop_set`] with `--polish-mono-shadow-ratio`: at `shadow_ratio` > 0 the shadow rule spares a single-exon
/// transcript whose reads reach `shadow_ratio` times those of the best-supported multi-exon transcript among the
/// overlapping (merged) exons / spans that shadow it. 0 = the rule without a support test.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn polish_drop_set_dead(
    lines: &[String],
    mode: &str,
    mono_quantile: f64,
    isoform_fraction: f64,
    mono_shadow: bool,
    ism_absolute_escape: bool,
    ism_3p_anchored: bool,
    ism_ratio: f64,
    fraction_exempt: bool,
    fuzzy: i64,
    fuzzy_ism: bool,
    fraction_min_reads: u64,
    retained_ratio: f64,
    shadow_ratio: f64,
    ratio_3p: f64,
    shadow_spare: bool,
    shadow_dead: bool,
) -> (
    DetHashSet<String>,
    DetHashMap<String, &'static str>,
    (usize, usize, usize, u64, usize),
) {
    if mode == "none" {
        return (
            DetHashSet::default(),
            DetHashMap::default(),
            (0, 0, 0, 0, 0),
        );
    }
    // the step that dropped each transcript, recorded after every step (no step's decision reads it)
    let mut sites: DetHashMap<String, &'static str> = DetHashMap::default();
    let mark = |drop: &DetHashSet<String>,
                sites: &mut DetHashMap<String, &'static str>,
                step: &'static str| {
        for t in drop.iter() {
            if !sites.contains_key(t) {
                sites.insert(t.clone(), step);
            }
        }
    };
    // exons per transcript, in genomic order, plus the transcript's read support
    let mut exons: DetHashMap<String, Vec<(i64, i64)>> = DetHashMap::default();
    let mut key: DetHashMap<String, (String, String)> = DetHashMap::default(); // tid -> (contig, strand)
    let mut reads: DetHashMap<String, u64> = DetHashMap::default();
    let mut gene: DetHashMap<String, String> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        if let Some(r) = re_attr(f[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
            let e = reads.entry(tid.clone()).or_insert(0);
            *e = (*e).max(r);
        }
        if let Some(g) = re_attr(f[8], "gene_id") {
            gene.entry(tid.clone()).or_insert(g);
        }
        if f[2] != "exon" {
            continue;
        }
        let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) else {
            continue;
        };
        exons.entry(tid.clone()).or_default().push((a - 1, b));
        key.entry(tid)
            .or_insert_with(|| (f[0].to_string(), f[6].to_string()));
    }
    let mut chain: DetHashMap<String, Vec<(i64, i64)>> = DetHashMap::default();
    let mut span: DetHashMap<String, (i64, i64)> = DetHashMap::default();
    for (tid, ex) in exons.iter_mut() {
        ex.sort_unstable();
        chain.insert(
            tid.clone(),
            (0..ex.len().saturating_sub(1))
                .map(|i| (ex[i].1, ex[i + 1].0))
                .collect(),
        );
        span.insert(tid.clone(), (ex[0].0, ex[ex.len() - 1].1));
    }

    // §6q1 the run's own "well-supported transcript" level: the mono_quantile-th percentile of multi-exon
    // read support. It is the mono-exonic floor AND the ISM pass's absolute escape, so a run with deep
    // coverage does not lose well-supported short isoforms merely because their containers are deeper.
    let mut multi_all: Vec<u64> = chain
        .iter()
        .filter(|(_, c)| !c.is_empty())
        .map(|(t, _)| reads.get(t).copied().unwrap_or(0))
        .collect();
    multi_all.sort_unstable();
    let support_level = if multi_all.is_empty() || mono_quantile <= 0.0 {
        0
    } else {
        multi_all[((mono_quantile * multi_all.len() as f64) as usize).min(multi_all.len() - 1)]
    };

    // §6q6 fuzzy junction comparison (isoseq's `--max-fuzzy-junction`): equality and sub-chain
    // containment up to a per-junction tolerance.
    let near =
        |a: (i64, i64), b: (i64, i64)| (a.0 - b.0).abs() <= fuzzy && (a.1 - b.1).abs() <= fuzzy;
    let chain_eq = |x: &[(i64, i64)], y: &[(i64, i64)]| -> bool {
        x.len() == y.len() && x.iter().zip(y.iter()).all(|(&a, &b)| near(a, b))
    };

    let mut drop: DetHashSet<String> = DetHashSet::default();

    // §6q6 pass 0: merge near-duplicate chains into their best-supported member. Runs before the ISM
    // collapse so a wobbled duplicate cannot act as a container, and before the mono floor so it cannot
    // shift the support quantile.
    if fuzzy > 0 {
        let mut buckets: DetHashMap<(&str, &str, usize), Vec<&String>> = DetHashMap::default();
        for (t, c) in chain.iter() {
            if c.is_empty() {
                continue;
            }
            if let Some(k) = key.get(t) {
                buckets
                    .entry((k.0.as_str(), k.1.as_str(), c.len()))
                    .or_default()
                    .push(t);
            }
        }
        let mut keys: Vec<_> = buckets.keys().copied().collect();
        keys.sort();
        for bk in keys {
            let mut ts = buckets.remove(&bk).unwrap();
            // best-supported first, ties by id, so the kept representative is deterministic
            ts.sort_by(|a, b| {
                reads
                    .get(*b)
                    .copied()
                    .unwrap_or(0)
                    .cmp(&reads.get(*a).copied().unwrap_or(0))
                    .then_with(|| a.cmp(b))
            });
            for i in 0..ts.len() {
                if drop.contains(ts[i]) {
                    continue;
                }
                for j in (i + 1)..ts.len() {
                    if !drop.contains(ts[j]) && chain_eq(&chain[ts[i]], &chain[ts[j]]) {
                        drop.insert(ts[j].clone());
                    }
                }
            }
        }
    }
    let n_fuzzy = drop.len();
    mark(&drop, &mut sites, "fuzzy");

    if mode == "full" {
        // --polish-ism-ratio-3p (register 1843): the transcripts contained in a longer chain of their contig and strand
        // that no container reaches upstream of (5' by the strand)
        let only_3p = if ratio_3p >= 0.0 && !(fuzzy_ism && fuzzy > 0) {
            ism_3p_only(&chain, &key)
        } else {
            DetHashSet::default()
        };
        // a fragment survives if it carries at least as much support as the chain that contains it, OR if
        // it is itself a well-supported transcript by this run's own standard
        let supported = |frag: &str, cont: &str| -> bool {
            let ism_ratio = if only_3p.contains(frag) { ratio_3p } else { ism_ratio };
            let rf = reads.get(frag).copied().unwrap_or(0);
            if ism_absolute_escape && support_level > 0 && rf >= support_level {
                return true;
            }
            let rc = reads.get(cont).copied().unwrap_or(0);
            rc > 0 && (rf as f64) >= ism_ratio * rc as f64
        };
        let mut groups: DetHashMap<(String, String), Vec<String>> = DetHashMap::default();
        for (tid, k) in key.iter() {
            groups.entry(k.clone()).or_default().push(tid.clone());
        }
        for (_, tids) in groups.iter() {
            // deterministic: longest chain first, ties broken by transcript id. Both the container
            // scan and the mono-exonic host search depend on this order, so it must not come from a
            // DetHashMap's iteration order.
            let mut multi: Vec<&String> = tids.iter().filter(|t| !chain[*t].is_empty()).collect();
            multi.sort_by(|a, b| chain[*b].len().cmp(&chain[*a].len()).then_with(|| a.cmp(b)));
            // §6zb: the container scan is O(m²) over every multi-exon transcript of the contig+strand (chr1:
            // ~30k ⇒ ~10⁹ pair tests, 240 s of a 306 s run). A contiguous sub-chain's FIRST junction is one of
            // the container's junctions, so indexing candidates by first junction visits exactly the pairs
            // the full scan would drop, in the same `multi` order — byte-identical at tolerance 0. A fuzzy ISM
            // (tolerance > 0) cannot use exact-junction buckets and keeps the full scan.
            let exact_index = !(fuzzy_ism && fuzzy > 0);
            let mut by_first: DetHashMap<(i64, i64), Vec<&String>> = DetHashMap::default();
            if exact_index {
                for y in multi.iter() {
                    by_first.entry(chain[*y][0]).or_default().push(y);
                }
            }
            for x in multi.iter() {
                if drop.contains(*x) {
                    continue;
                }
                let cx = &chain[*x];
                let candidates: Vec<&String> = if exact_index {
                    cx.iter()
                        .flat_map(|j| by_first.get(j).into_iter().flatten().copied())
                        .collect()
                } else {
                    multi.clone()
                };
                for y in candidates.iter() {
                    if x == y || drop.contains(*y) {
                        continue;
                    }
                    let cy = &chain[*y];
                    if cy.len() >= cx.len() {
                        continue;
                    }
                    // a contiguous sub-chain; under `ism_3p_anchored` only the one flush with the
                    // container's 3' end (suffix on '+', prefix on '-') counts as a truncation
                    let offsets: Vec<usize> = if ism_3p_anchored {
                        match key.get(*y).map(|k| k.1.as_str()) {
                            Some("-") => vec![0],
                            _ => vec![cx.len() - cy.len()],
                        }
                    } else {
                        (0..=cx.len() - cy.len()).collect()
                    };
                    let tol = if fuzzy_ism { fuzzy } else { 0 };
                    let sub = offsets.iter().any(|&k| {
                        cx[k..k + cy.len()]
                            .iter()
                            .zip(cy.iter())
                            .all(|(&a, &b)| (a.0 - b.0).abs() <= tol && (a.1 - b.1).abs() <= tol)
                    });
                    if sub && !supported(y, x) {
                        drop.insert((*y).clone());
                    }
                }
            }
            // §6zb: the mono-exonic host search was a linear scan of `multi` per single-exon transcript (O(mono ×
            // multi), the other half of chr1's 240 s). Host = the FIRST surviving multi in `multi` order whose span
            // contains the mono's span. Offline: monos by end descending, multis inserted by end descending into
            // a prefix-min Fenwick over their (sorted) starts holding their `multi` rank; the query is the min
            // rank among starts ≤ mono.start. Same host as the scan, so byte-identical.
            let alive: Vec<(usize, (i64, i64))> = multi
                .iter()
                .enumerate()
                .filter(|(_, m)| !drop.contains(**m))
                .map(|(r, m)| (r, span[*m]))
                .collect();
            let mut starts: Vec<i64> = alive.iter().map(|(_, s)| s.0).collect();
            starts.sort_unstable();
            starts.dedup();
            let nfen = starts.len();
            let mut fen: Vec<usize> = vec![usize::MAX; nfen + 1];
            let mut by_end: Vec<(i64, usize, i64)> =
                alive.iter().map(|(r, s)| (s.1, *r, s.0)).collect();
            by_end.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            let mut tids: Vec<&String> = tids.iter().collect();
            tids.sort();
            let mut monos: Vec<(&String, (i64, i64))> = tids
                .iter()
                .filter(|t| chain[**t].is_empty() && !drop.contains(**t))
                .map(|t| (*t, span[*t]))
                .collect();
            monos.sort_by(|a, b| b.1 .1.cmp(&a.1 .1).then_with(|| a.0.cmp(b.0)));
            let mut p = 0usize;
            for (t, s) in monos {
                while p < by_end.len() && by_end[p].0 >= s.1 {
                    let mut i = starts.partition_point(|&x| x < by_end[p].2) + 1;
                    while i <= nfen {
                        fen[i] = fen[i].min(by_end[p].1);
                        i += i & i.wrapping_neg();
                    }
                    p += 1;
                }
                let mut i = starts.partition_point(|&x| x <= s.0);
                let mut best = usize::MAX;
                while i > 0 {
                    best = best.min(fen[i]);
                    i -= i & i.wrapping_neg();
                }
                if best != usize::MAX {
                    let h = multi[best];
                    if !supported(t, h) {
                        drop.insert(t.clone());
                    }
                }
            }
        }
    }
    let n_ism = drop.len() - n_fuzzy;
    for t in drop.iter() {
        if !sites.contains_key(t) {
            sites.insert(
                t.clone(),
                if chain.get(t).is_some_and(|c| !c.is_empty()) {
                    "ism"
                } else {
                    "ism_mono"
                },
            );
        }
    }

    // mono-exonic support floor, read off this run's own multi-exon distribution
    let mut multi_reads: Vec<u64> = chain
        .iter()
        .filter(|(t, c)| !c.is_empty() && !drop.contains(*t))
        .map(|(t, _)| reads.get(t).copied().unwrap_or(0))
        .collect();
    multi_reads.sort_unstable();
    // computed over the SURVIVORS of the ISM pass, which is why it can differ from `support_level`
    let floor = if multi_reads.is_empty() || mono_quantile <= 0.0 {
        0
    } else {
        multi_reads
            [((mono_quantile * multi_reads.len() as f64) as usize).min(multi_reads.len() - 1)]
    };
    if floor > 0 {
        for (t, c) in chain.iter() {
            if c.is_empty() && !drop.contains(t) && reads.get(t).copied().unwrap_or(0) < floor {
                drop.insert(t.clone());
            }
        }
    }
    mark(&drop, &mut sites, "floor");
    // §6q0 same-strand shadow: a single-exon transcript on a spliced gene's own footprint is that gene's
    // unspliced signal, not a gene. Anti-strand overlap is deliberately NOT a criterion.
    // the single-exon transcripts of `mono` that lie in the shadow of a multi-exon transcript not in `drop`
    let shadowed = |drop: &DetHashSet<String>, mono: Vec<&String>| -> Vec<String> {
        let mut out_drop: Vec<String> = Vec::new();
        // multi-exon EXONS keyed by contig alone (either strand), and multi-exon SPANS keyed by
        // contig+strand (same strand only)
        let mut exons_any: DetHashMap<&str, Vec<(i64, i64, u64)>> = DetHashMap::default();
        let mut spans_same: DetHashMap<(&str, &str), Vec<(i64, i64, u64)>> = DetHashMap::default();
        // --polish-mono-shadow-spare (row 1897): multi-exon EXONS of the same strand, the only shadow then
        let mut exons_same: DetHashMap<(&str, &str), Vec<(i64, i64, u64)>> = DetHashMap::default();
        for (t, c) in chain.iter() {
            if c.is_empty() || drop.contains(t) {
                continue;
            }
            let Some(k) = key.get(t) else { continue };
            let r = reads.get(t).copied().unwrap_or(0);
            if shadow_spare {
                if let Some(ex) = exons.get(t) {
                    exons_same
                        .entry((k.0.as_str(), k.1.as_str()))
                        .or_default()
                        .extend(ex.iter().map(|&(a, b)| (a, b, r)));
                }
            }
            spans_same
                .entry((k.0.as_str(), k.1.as_str()))
                .or_default()
                .push((span[t].0, span[t].1, r));
            if let Some(ex) = exons.get(t) {
                exons_any
                    .entry(k.0.as_str())
                    .or_default()
                    .extend(ex.iter().map(|&(a, b)| (a, b, r)));
            }
        }
        // merge each interval list so the overlap probe is a single sorted scan
        let merge = |v: &mut Vec<(i64, i64, u64)>| {
            v.sort_unstable();
            let mut out: Vec<(i64, i64, u64)> = Vec::with_capacity(v.len());
            for &(a, b, r) in v.iter() {
                match out.last_mut() {
                    Some(last) if a <= last.1 => {
                        last.1 = last.1.max(b);
                        last.2 = last.2.max(r);
                    }
                    _ => out.push((a, b, r)),
                }
            }
            *v = out;
        };
        for v in exons_any.values_mut() {
            merge(v);
        }
        for v in spans_same.values_mut() {
            merge(v);
        }
        for v in exons_same.values_mut() {
            merge(v);
        }
        // merged and disjoint (ends ascend with starts): the intervals overlapping [s, e] are the last ones starting
        // at or before `e` that end at or after `s`; the reads of the best-supported transcript among them
        let hits = |v: &Vec<(i64, i64, u64)>, s: i64, e: i64| -> Option<u64> {
            let hi = v.partition_point(|&(a, _, _)| a <= e);
            v[..hi].iter().rev().take_while(|x| x.1 >= s).map(|x| x.2).max()
        };
        for t in mono {
            let Some(k) = key.get(t) else { continue };
            let (s, e) = span[t];
            let exon_hit = exons_any.get(k.0.as_str()).and_then(|v| hits(v, s, e));
            let span_hit = spans_same
                .get(&(k.0.as_str(), k.1.as_str()))
                .and_then(|v| hits(v, s, e));
            let shadow = if shadow_spare {
                exons_same
                    .get(&(k.0.as_str(), k.1.as_str()))
                    .and_then(|v| hits(v, s, e))
            } else {
                exon_hit.max(span_hit)
            };
            if let Some(top) = shadow {
                let own = reads.get(t).copied().unwrap_or(0) as f64;
                if !(shadow_ratio > 0.0 && own >= shadow_ratio * top as f64) {
                    out_drop.push(t.clone());
                }
            }
        }
        out_drop
    };
    if mono_shadow {
        let mut mono: Vec<&String> = chain
            .iter()
            .filter(|(t, c)| c.is_empty() && !drop.contains(*t))
            .map(|(t, _)| t)
            .collect();
        mono.sort();
        let d = shadowed(&drop, mono);
        drop.extend(d);
    }
    let n_mono = drop.len() - n_ism - n_fuzzy;
    mark(&drop, &mut sites, "shadow");

    // §6p9 locus isoform fraction: a transcript far below the best-supported isoform of its own locus is
    // a minor-flow artifact. The locus dominant is never dropped, so no locus is ever emptied.
    if isoform_fraction > 0.0 {
        let mut best: DetHashMap<&str, u64> = DetHashMap::default();
        for (t, g) in gene.iter() {
            if drop.contains(t) {
                continue;
            }
            let r = reads.get(t).copied().unwrap_or(0);
            let e = best.entry(g.as_str()).or_insert(0);
            *e = (*e).max(r);
        }
        let mut candidates: Vec<&String> = gene.keys().filter(|t| !drop.contains(*t)).collect();
        candidates.sort();
        for t in candidates {
            let Some(g) = gene.get(t) else { continue };
            let b = best.get(g.as_str()).copied().unwrap_or(0);
            if b == 0 {
                continue;
            }
            let r = reads.get(t).copied().unwrap_or(0);
            if fraction_exempt && support_level > 0 && r >= support_level {
                continue;
            }
            if fraction_min_reads > 0 && r >= fraction_min_reads {
                continue;
            }
            if r < b && (r as f64) < isoform_fraction * b as f64 {
                drop.insert(t.clone());
            }
        }
    }
    let n_frac = drop.len() - n_ism - n_mono - n_fuzzy;
    mark(&drop, &mut sites, "frac");

    // §6za retained-intron filter, over the survivors of every step above, in one pass (support and the
    // candidate junction sets are fixed before any drop, so the result does not depend on order).
    let mut n_ret = 0usize;
    if retained_ratio > 0.0 {
        let mut support: DetHashMap<(&str, &str, (i64, i64)), u64> = DetHashMap::default();
        let mut gj: DetHashMap<(&str, &str), Vec<(i64, i64)>> = DetHashMap::default();
        for (t, c) in chain.iter() {
            if drop.contains(t) {
                continue;
            }
            let Some(k) = key.get(t) else { continue };
            let r = reads.get(t).copied().unwrap_or(0);
            for &j in c.iter() {
                *support.entry((k.0.as_str(), k.1.as_str(), j)).or_insert(0) += r;
            }
            if let Some(g) = gene.get(t) {
                gj.entry((g.as_str(), k.1.as_str()))
                    .or_default()
                    .extend(c.iter().copied());
            }
        }
        for v in gj.values_mut() {
            v.sort_unstable();
            v.dedup();
        }
        let mut cands: Vec<&String> = chain.keys().filter(|t| !drop.contains(*t)).collect();
        cands.sort();
        let mut newly: DetHashSet<String> = DetHashSet::default();
        for t in cands {
            let (Some(g), Some(k), Some(ex)) = (gene.get(t), key.get(t), exons.get(t)) else {
                continue;
            };
            let Some(js) = gj.get(&(g.as_str(), k.1.as_str())) else {
                continue;
            };
            let own: DetHashSet<(i64, i64)> = chain[t].iter().copied().collect();
            let rt = reads.get(t).copied().unwrap_or(0);
            for &j in js.iter() {
                if own.contains(&j) {
                    continue;
                }
                let inside = ex.iter().any(|&(a, b)| a < j.0 && j.1 < b);
                if inside
                    && (support
                        .get(&(k.0.as_str(), k.1.as_str(), j))
                        .copied()
                        .unwrap_or(0) as f64)
                        >= retained_ratio * rt as f64
                {
                    newly.insert(t.clone());
                    break;
                }
            }
        }
        n_ret = newly.len();
        drop.extend(newly);
    }
    mark(&drop, &mut sites, "ret");
    // --polish-mono-shadow-dead (row 2378): a multi-exon transcript that a later step dropped casts no shadow
    let mut n_back = 0usize;
    if shadow_dead && mono_shadow {
        let mut mono: Vec<&String> = sites.iter().filter(|(_, s)| **s == "shadow").map(|(t, _)| t).collect();
        mono.sort();
        let still: DetHashSet<String> = shadowed(&drop, mono.clone()).into_iter().collect();
        let back: Vec<String> = mono.into_iter().filter(|t| !still.contains(*t)).cloned().collect();
        n_back = back.len();
        for t in back {
            drop.remove(&t);
            sites.remove(&t);
        }
    }
    (drop, sites, (n_ism + n_fuzzy, n_mono - n_back, n_frac, floor, n_ret))
}

/// `--polish-subchain` end tolerance (bp) on y's first-exon start and last-exon end. Declared, not derived.
const SUBCHAIN_TOL_BP: i64 = 10;

/// A GTF attribute at an attribute boundary (the start of column 9 or right after "; ") with an all-digit
/// value: `(?:^|; )key "(\d+)"`. The first such occurrence wins; `None` when there is none.
fn gtf_attr_digits(attrs: &str, key: &str) -> Option<u64> {
    let pat = format!("{key} \"");
    let mut from = 0usize;
    while let Some(p) = attrs[from..].find(&pat) {
        let at = from + p;
        from = at + 1;
        if at != 0 && !attrs[..at].ends_with("; ") {
            continue;
        }
        let v0 = at + pat.len();
        let Some(len) = attrs[v0..].find('"') else {
            continue;
        };
        let v = &attrs[v0..v0 + len];
        if !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()) {
            if let Ok(n) = v.parse::<u64>() {
                return Some(n);
            }
        }
    }
    None
}

/// `--polish-subchain`: every multi-exon transcript y of `lines` that is an end-compatible contiguous
/// sub-chain of a longer emitted transcript x of the same locus (`gene_id`, contig, strand) with >= 1/2 its
/// reads (`2*reads(x) >= reads(y)`, ends within `SUBCHAIN_TOL_BP`), mapped to (x, the ends of x's chain y
/// lacks in transcript orientation: "5p", "3p" or "both"). x = the qualifying container with the most reads,
/// ties to the first `transcript_id` in byte order. Decided on the input set: nothing is removed here.
/// Port of `compat_collapse.py` e14c5646 (unguarded); the key includes the contig, so one call over many
/// contigs equals the per-contig calls concatenated. Also returns the number of multi-exon transcripts.
/// `RUSTLE_SHARED_CATALOG=1`: per-sample assign on a catalog built from pooled samples (zero-read copies allowed).
fn shared_catalog() -> bool {
    rustle::env_on("RUSTLE_SHARED_CATALOG")
}

fn subchain_flags(
    lines: &[String],
) -> (
    std::collections::BTreeMap<String, (String, &'static str)>,
    usize,
) {
    use std::collections::BTreeMap;
    // transcript line: (gene_id, contig, strand, reads); exons (0-based half-open) per transcript_id
    let mut info: DetHashMap<String, (String, String, String, u64)> = DetHashMap::default();
    let mut exons: DetHashMap<String, Vec<(i64, i64)>> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        if f[2] == "transcript" {
            let Some(g) = re_attr(f[8], "gene_id") else {
                continue;
            };
            let r = gtf_attr_digits(f[8], "reads").unwrap_or(0);
            info.insert(tid, (g, f[0].to_string(), f[6].to_string(), r));
        } else if f[2] == "exon" {
            let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) else {
                continue;
            };
            exons.entry(tid).or_default().push((a - 1, b));
        }
    }
    for e in exons.values_mut() {
        e.sort_unstable();
    }
    let mut chain: BTreeMap<&str, Vec<(i64, i64)>> = BTreeMap::new();
    for (t, e) in exons.iter() {
        if info.contains_key(t) {
            chain.insert(
                t.as_str(),
                (0..e.len().saturating_sub(1))
                    .map(|i| (e[i].1, e[i + 1].0))
                    .collect(),
            );
        }
    }
    // junction -> (transcript, its index in that transcript's chain), per locus key
    let mut by_j: DetHashMap<(&str, &str, &str, (i64, i64)), Vec<(&str, usize)>> =
        DetHashMap::default();
    for (&t, c) in chain.iter() {
        let (g, ctg, s, _) = &info[t];
        for (i, &j) in c.iter().enumerate() {
            by_j.entry((g.as_str(), ctg.as_str(), s.as_str(), j))
                .or_default()
                .push((t, i));
        }
    }
    for v in by_j.values_mut() {
        v.sort_unstable();
    }
    let mut flags: BTreeMap<String, (String, &'static str)> = BTreeMap::new();
    for (&y, cy) in chain.iter() {
        if cy.is_empty() {
            continue;
        }
        let (g, ctg, s, ry) = &info[y];
        let m = cy.len();
        let (ey0, ey1) = (exons[y][0].0, exons[y][exons[y].len() - 1].1);
        let mut best: Option<(&str, u64, &'static str)> = None;
        for &(x, k) in by_j
            .get(&(g.as_str(), ctg.as_str(), s.as_str(), cy[0]))
            .into_iter()
            .flatten()
        {
            let cx = &chain[x];
            if x == y || cx.len() <= m || k + m > cx.len() || cx[k..k + m] != cy[..] {
                continue;
            }
            let ex = &exons[x];
            if ey0 < ex[k].0 - SUBCHAIN_TOL_BP || ey1 > ex[k + m].1 + SUBCHAIN_TOL_BP {
                continue;
            }
            let rx = info[x].3;
            if 2 * rx < *ry {
                continue;
            }
            // junctions of x's chain left out on the genomic left (k) and right; `-` reads right to left
            let (left, right) = (k, cx.len() - m - k);
            let (m5, m3) = if s != "-" {
                (left, right)
            } else {
                (right, left)
            };
            let missing = if m3 == 0 {
                "5p"
            } else if m5 == 0 {
                "3p"
            } else {
                "both"
            };
            if best.map_or(true, |b| rx > b.1) {
                best = Some((x, rx, missing));
            }
        }
        if let Some((x, _, missing)) = best {
            flags.insert(y.to_string(), (x.to_string(), missing));
        }
    }
    let n_multi = chain.values().filter(|c| !c.is_empty()).count();
    (flags, n_multi)
}

/// `--polish-nascent` (register 1635): StringTie's `mark_if_nascent` (rlink.cpp, `-N`) over the emitted GTF. Transcript p is
/// a nascent of n (same contig and strand, more exons, more reads) when p's introns are n's first introns from the 5' end,
/// p starts no later than the end of n's first exon and p runs past the end of n's next exon into the following intron.
/// Returns p -> n (the best-supported n, ties to the smaller id).
fn nascent_flags(lines: &[String]) -> std::collections::BTreeMap<String, String> {
    use std::collections::BTreeMap;
    let mut info: BTreeMap<String, (String, String, u64)> = BTreeMap::new();
    let mut exons: DetHashMap<String, Vec<(i64, i64)>> = DetHashMap::default();
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else { continue };
        if f[2] == "transcript" {
            info.insert(tid, (f[0].to_string(), f[6].to_string(), gtf_attr_digits(f[8], "reads").unwrap_or(0)));
        } else if f[2] == "exon" {
            if let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) {
                exons.entry(tid).or_default().push((a, b));
            }
        }
    }
    // 5' first on both strands: a '-' transcript is mirrored
    type Tx<'a> = (&'a str, Vec<(i64, i64)>, u64);
    let mut by: BTreeMap<(&str, &str), Vec<Tx>> = BTreeMap::new();
    for (tid, (c, st, reads)) in &info {
        let Some(e) = exons.get(tid) else { continue };
        let mut e = e.clone();
        e.sort_unstable();
        match st.as_str() {
            "+" => {}
            "-" => e = e.iter().rev().map(|&(a, b)| (-b, -a)).collect(),
            _ => continue,
        }
        by.entry((c.as_str(), st.as_str())).or_default().push((tid.as_str(), e, *reads));
    }
    let mut flags = BTreeMap::new();
    for txs in by.values() {
        // multi-exon transcripts by the end of their first exon
        let mut first: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
        for (i, (_, e, _)) in txs.iter().enumerate() {
            if e.len() > 1 {
                first.entry(e[0].1).or_default().push(i);
            }
        }
        for (tid, p, reads) in txs {
            let k = p.len() - 1;
            // a single-exon p must cross n's first donor; a spliced p shares it
            let range = if k == 0 { p[0].0 + 1..p[0].1 } else { p[0].1..p[0].1 + 1 };
            let mut best: Option<(u64, &str)> = None;
            for &i in first.range(range).flat_map(|(_, v)| v) {
                let (ntid, n, nreads) = &txs[i];
                if n.len() <= p.len() || nreads <= reads || p[0].0 >= n[0].1 || p[k].1 <= n[k].1 {
                    continue;
                }
                if (0..k).any(|j| p[j].1 != n[j].1 || p[j + 1].0 != n[j + 1].0) {
                    continue;
                }
                if best.map_or(true, |(r, t)| (*nreads, std::cmp::Reverse(*ntid)) > (r, std::cmp::Reverse(t))) {
                    best = Some((*nreads, ntid));
                }
            }
            if let Some((_, n)) = best {
                flags.insert(tid.to_string(), n.to_string());
            }
        }
    }
    flags
}

/// `--polish-nascent drop` removes every line of a flagged transcript; `tag` appends `nascent_of "<n>";` to its transcript line.
fn nascent_apply(lines: &mut Vec<String>, flags: &std::collections::BTreeMap<String, String>, drop: bool) {
    if flags.is_empty() {
        return;
    }
    let of = |line: &str| {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 { None } else { re_attr(f[8], "transcript_id").and_then(|t| flags.get(&t)).map(|n| (f[2] == "transcript", n.clone())) }
    };
    if drop {
        lines.retain(|l| of(l).is_none());
    } else {
        for l in lines.iter_mut() {
            if let Some((true, n)) = of(l) {
                l.push_str(&format!(" nascent_of \"{n}\";"));
            }
        }
    }
}

/// `--polish-subchain drop`: remove every line of a flagged transcript.
fn subchain_drop(
    lines: &mut Vec<String>,
    flags: &std::collections::BTreeMap<String, (String, &'static str)>,
) {
    if flags.is_empty() {
        return;
    }
    lines.retain(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            return true;
        }
        match re_attr(f[8], "transcript_id") {
            Some(t) => !flags.contains_key(&t),
            None => true,
        }
    });
}

/// `--polish-subchain tag`: append `subchain_of "<x>"; subchain_missing "<5p|3p|both>";` to the transcript
/// line of every flagged transcript; every other byte is unchanged.
fn subchain_tag(
    lines: &mut [String],
    flags: &std::collections::BTreeMap<String, (String, &'static str)>,
) {
    if flags.is_empty() {
        return;
    }
    for line in lines.iter_mut() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "transcript" {
            continue;
        }
        let Some(t) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        if let Some((x, missing)) = flags.get(&t) {
            line.push_str(&format!(
                " subchain_of \"{x}\"; subchain_missing \"{missing}\";"
            ));
        }
    }
}

/// §6r5: add `cov` and `TPM` to every transcript line of an emitted GTF, from its `reads` attribute.
///
/// Count-based by design — `TPM_i = reads_i / sum_j(reads_j) * 1e6` — because a long read is one molecule,
/// so dividing by transcript length would down-weight long transcripts that were sequenced end to end.
/// Measured against StringTie's TPM on chr20 (507 shared intron chains): count-based rho 0.879,
/// length-normalised 0.714. Returns the number of transcript lines annotated.
fn annotate_tpm(lines: &mut [String]) -> usize {
    let reads_of = |line: &str| -> Option<f64> {
        let f: Vec<&str> = line.split('\t').collect();
        // a transcript lifted to another copy repeats its source's reads: the same molecules, not counted twice
        if f.len() < 9 || f[2] != "transcript" || f[8].contains("lifted_from \"") {
            return None;
        }
        re_attr(f[8], "reads").and_then(|v| v.parse::<f64>().ok())
    };
    let total: f64 = lines.iter().filter_map(|l| reads_of(l)).sum();
    if total <= 0.0 {
        return 0;
    }
    // spliced length per transcript id, from its exon lines
    let mut len: DetHashMap<String, i64> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let (Some(t), Ok(a), Ok(b)) = (
            re_attr(f[8], "transcript_id"),
            f[3].parse::<i64>(),
            f[4].parse::<i64>(),
        ) else {
            continue;
        };
        *len.entry(t).or_insert(0) += b - a + 1;
    }
    let mut n = 0;
    for line in lines.iter_mut() {
        let Some(r) = reads_of(line) else { continue };
        let tid = {
            let f: Vec<&str> = line.split('\t').collect();
            re_attr(f[8], "transcript_id")
        };
        let l = tid.and_then(|t| len.get(&t).copied()).unwrap_or(0).max(1) as f64;
        line.push_str(&format!(
            " cov \"{:.6}\"; TPM \"{:.6}\";",
            r / (l / 1000.0),
            r / total * 1e6
        ));
        n += 1;
    }
    n
}

// ================================================================================== --polish-junction-snap
// The read-equivalent junction snap (`--polish-junction-snap`, docs in the flag's help; design fj_design.md). It
// reads and rewrites the polish INPUT lines of ONE contig. A junction is the polish's chain key: the 0-based
// half-open intron [donor, acceptor), i.e. (end of exon i, start of exon i+1 - 1) in 1-based GTF coordinates.

/// A junction: the 0-based half-open intron `[donor, acceptor)`.
type SnapJn = (i64, i64);
/// `--polish-junction-snap` pair window (bp) on the donor AND on the acceptor: the `--polish-subchain` tolerance.
const SNAP_TOL_BP: i64 = SUBCHAIN_TOL_BP;
/// Read bases on each side of the junction point that a read contributes (StringTie's long-read `sserror`).
const SNAP_FLANK: usize = 25;
/// Extra reference bases on each side of the spliced window, so an indel near the junction still fits.
const SNAP_PAD: usize = 15;
/// Reads per junction examined, in BAM order.
const SNAP_CAP: u32 = 400;

/// One contig's `--polish-junction-snap` statistics (params.tsv, the log line).
#[derive(Clone, Debug, Default)]
struct SnapStats {
    /// distinct junction pairs within the window in one locus and strand
    near_pairs: usize,
    /// junctions re-placed because they are sequence-equivalent to their representative
    equivalent: usize,
    /// junctions re-placed because their own reads do not prove them and the representative's reads prove it
    read_snapped: usize,
    /// transcripts whose exons moved (collapsed ones included)
    rewritten: usize,
    /// transcripts removed by the collapse into an identical chain
    collapsed: usize,
    /// primary reads that contributed evidence, and the BAM records the indexed pass returned
    evidence_reads: usize,
    records: usize,
}

/// A transcript of the polish input, as the snap sees it: exons 1-based inclusive, sorted.
struct SnapTx {
    tid: String,
    gene: String,
    strand: String,
    exons: Vec<(i64, i64)>,
    reads: u64,
}

impl SnapTx {
    fn chain(&self) -> Vec<SnapJn> {
        self.exons
            .windows(2)
            .map(|w| (w[0].1, w[1].0 - 1))
            .collect()
    }
}

/// The transcripts of `lines`, in order of first appearance. `reads` and `gene_id` are read the way the polish
/// reads them (the largest `reads` of any of the transcript's lines, the first `gene_id`).
fn snap_parse(lines: &[String]) -> Vec<SnapTx> {
    let mut order: Vec<SnapTx> = Vec::new();
    let mut at: DetHashMap<String, usize> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        let k = *at.entry(tid.clone()).or_insert_with(|| {
            order.push(SnapTx {
                tid,
                gene: String::new(),
                strand: String::new(),
                exons: Vec::new(),
                reads: 0,
            });
            order.len() - 1
        });
        let t = &mut order[k];
        if let Some(r) = re_attr(f[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
            t.reads = t.reads.max(r);
        }
        if t.gene.is_empty() {
            if let Some(g) = re_attr(f[8], "gene_id") {
                t.gene = g;
            }
        }
        if f[2] == "exon" {
            if let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) {
                t.exons.push((a, b));
                t.strand = f[6].to_string();
            }
        }
    }
    for t in order.iter_mut() {
        t.exons.sort_unstable();
    }
    order
}

/// `seq[a..b]`, or `None` when the range leaves the contig.
fn snap_slice(seq: &[u8], a: i64, b: i64) -> Option<&[u8]> {
    (a >= 0 && a <= b && b as usize <= seq.len()).then(|| &seq[a as usize..b as usize])
}

/// Is moving the intron `j1` to `j2` sequence-neutral? True iff both ends shift by the same s != 0 and the s bases
/// moved across the boundary are a direct repeat (`g[d:d+s] == g[a:a+s]` for s > 0, mirrored for s < 0), so the
/// spliced sequence is identical.
fn snap_equivalent(seq: &[u8], j1: SnapJn, j2: SnapJn) -> bool {
    let s = j2.0 - j1.0;
    if s == 0 || j2.1 - j1.1 != s {
        return false;
    }
    let (d, a) = j1;
    let (x, y) = if s > 0 {
        (snap_slice(seq, d, d + s), snap_slice(seq, a, a + s))
    } else {
        (snap_slice(seq, d + s, d), snap_slice(seq, a + s, a))
    };
    matches!((x, y), (Some(x), Some(y)) if x == y)
}

/// Canonical class of intron `j` in transcript orientation: 0 = GT-AG, 1 = GC-AG, 2 = AT-AC, 3 = anything else.
fn snap_motif_rank(seq: &[u8], j: SnapJn, strand: &str) -> u8 {
    let (Some(don), Some(acc)) = (snap_slice(seq, j.0, j.0 + 2), snap_slice(seq, j.1 - 2, j.1))
    else {
        return 3;
    };
    let m: Vec<u8> = if strand == "-" {
        let rc = rustle::seq_utils::reverse_complement;
        [rc(acc), rc(don)].concat()
    } else {
        [don, acc].concat()
    };
    match m.as_slice() {
        b"GTAG" => 0,
        b"GCAG" => 1,
        b"ATAC" => 2,
        _ => 3,
    }
}

/// The spliced reference around intron `j`: `SNAP_FLANK + SNAP_PAD` bases before the donor, then as many from the
/// acceptor (clipped at the contig ends).
fn snap_window(seq: &[u8], j: SnapJn) -> Vec<u8> {
    let w = (SNAP_FLANK + SNAP_PAD) as i64;
    let len = seq.len() as i64;
    let left = snap_slice(seq, (j.0 - w).clamp(0, len), j.0.clamp(0, len)).unwrap_or(&[]);
    let right = snap_slice(seq, j.1.clamp(0, len), (j.1 + w).clamp(0, len)).unwrap_or(&[]);
    [left, right].concat()
}

/// Evidence per ordered pair `(X, Y)`: `[reads of X examined, own placement better, tie, partner better]`.
type SnapEvidence = DetHashMap<(SnapJn, SnapJn), [u32; 4]>;

/// One primary read's evidence. `ops` are (SAM op letter, length) from `ref_start` (0-based). For every junction X
/// of `want` the read carries exactly (an `N` op spanning `[d, a)`) and while X has fewer than `SNAP_CAP` reads
/// examined, the read's own bases `+-SNAP_FLANK` around its junction point are aligned (HW: the read end to end,
/// the reference ends free) to `wins[X]` and to `wins[Y]` for every partner Y of X. True when the read was used.
#[allow(clippy::too_many_arguments)]
fn snap_tally_read(
    ref_start: i64,
    ops: &[(u8, i64)],
    read: &[u8],
    want: &DetHashSet<SnapJn>,
    wins: &DetHashMap<SnapJn, Vec<u8>>,
    partners: &std::collections::BTreeMap<SnapJn, Vec<SnapJn>>,
    nreads: &mut DetHashMap<SnapJn, u32>,
    ev: &mut SnapEvidence,
) -> bool {
    use rustle::seq_utils::hw_distance;
    let (mut pos, mut q) = (ref_start, 0usize);
    let mut hits: Vec<(SnapJn, usize)> = Vec::new();
    for &(op, len) in ops {
        match op {
            b'M' | b'=' | b'X' => {
                pos += len;
                q += len as usize;
            }
            b'I' | b'S' => q += len as usize,
            b'D' => pos += len,
            b'N' => {
                if want.contains(&(pos, pos + len)) {
                    hits.push(((pos, pos + len), q));
                }
                pos += len;
            }
            _ => {}
        }
    }
    let mut used = false;
    for (x, qx) in hits {
        let n = nreads.entry(x).or_insert(0);
        if *n >= SNAP_CAP {
            continue;
        }
        *n += 1;
        used = true;
        let seg =
            &read[qx.saturating_sub(SNAP_FLANK).min(read.len())..(qx + SNAP_FLANK).min(read.len())];
        let own = hw_distance(seg, &wins[&x]);
        for &y in partners.get(&x).map(|v| v.as_slice()).unwrap_or(&[]) {
            let other = hw_distance(seg, &wins[&y]);
            let e = ev.entry((x, y)).or_insert([0; 4]);
            e[0] += 1;
            e[if own < other {
                1
            } else if own == other {
                2
            } else {
                3
            }] += 1;
        }
    }
    used
}

/// `--polish-spliced-share`: a block reads "through" an intron when it covers it with this many bases to spare on
/// both sides; a deletion at least SHARE_SPLIT_DEL long ends a block (a read deleted across the intron did not read
/// through it).
const SHARE_FLANK_BP: i64 = 10;
const SHARE_SPLIT_DEL: i64 = 20;

/// One read's aligned blocks `[s, e)` (split at every N and every deletion >= SHARE_SPLIT_DEL) and its junctions
/// `[d, a)`, from `ops` = (SAM op letter, length) starting at `ref_start` (0-based).
#[allow(clippy::type_complexity)]
fn read_blocks(ref_start: i64, ops: &[(u8, i64)]) -> (Vec<(i64, i64)>, Vec<(i64, i64)>) {
    let (mut pos, mut b0) = (ref_start, ref_start);
    let (mut blocks, mut juncs) = (Vec::new(), Vec::new());
    for &(op, len) in ops {
        match op {
            b'M' | b'=' | b'X' => pos += len,
            b'D' if len < SHARE_SPLIT_DEL => pos += len,
            b'D' | b'N' => {
                if op == b'N' {
                    juncs.push((pos, pos + len));
                }
                if pos > b0 {
                    blocks.push((b0, pos));
                }
                pos += len;
                b0 = pos;
            }
            _ => {}
        }
    }
    if pos > b0 {
        blocks.push((b0, pos));
    }
    (blocks, juncs)
}

/// One read into `out[i]` = (reads that splice exactly `introns[i]`, reads with a block through it); `introns`
/// sorted and unique. Blocks of one read are disjoint, so a read counts at most once per intron.
fn spliced_share_tally(introns: &[(i64, i64)], out: &mut [(u32, u32)], blocks: &[(i64, i64)], juncs: &[(i64, i64)]) {
    for j in juncs {
        if let Ok(i) = introns.binary_search(j) {
            out[i].0 += 1;
        }
    }
    for &(s, e) in blocks {
        let first = introns.partition_point(|x| x.0 < s + SHARE_FLANK_BP);
        for (i, &(d, a)) in introns.iter().enumerate().skip(first) {
            if d >= e {
                break;
            }
            if a + SHARE_FLANK_BP <= e {
                out[i].1 += 1;
            }
        }
    }
}

/// [`spliced_share_tally`] over reads given as (blocks, junctions).
#[cfg(test)]
#[allow(clippy::type_complexity)]
fn spliced_share_count(
    introns: &[(i64, i64)],
    reads: impl IntoIterator<Item = (Vec<(i64, i64)>, Vec<(i64, i64)>)>,
) -> Vec<(u32, u32)> {
    let mut out = vec![(0u32, 0u32); introns.len()];
    for (blocks, juncs) in reads {
        spliced_share_tally(introns, &mut out, &blocks, &juncs);
    }
    out
}

/// The introns `[d, a)` of the multi-exon transcripts of `lines`, sorted and unique.
fn spliced_share_introns(lines: &[String]) -> Vec<(i64, i64)> {
    let mut v: Vec<(i64, i64)> = snap_parse(lines).iter().flat_map(|t| t.chain()).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// `--polish-spliced-share`: the transcripts with an intron that fewer than `min_share` of the primary reads
/// reaching across it splice (`counts[i]` = (spliced, through) of `introns[i]`). An intron no primary read splices
/// gives no verdict.
fn spliced_share_drop(
    lines: &[String],
    introns: &[(i64, i64)],
    counts: &[(u32, u32)],
    min_share: f64,
) -> DetHashSet<String> {
    let low = |j: &(i64, i64)| {
        introns.binary_search(j).is_ok_and(|i| {
            let (n, t) = counts[i];
            n > 0 && (n as f64) < min_share * (n as f64 + t as f64)
        })
    };
    snap_parse(lines).into_iter().filter(|t| t.chain().iter().any(low)).map(|t| t.tid).collect()
}

/// The indexed BAM `--polish-junction-snap reads` re-reads over the near pairs (opened once per run).
struct SnapBam {
    reader: noodles_bam::io::Reader<
        noodles_bgzf::MultithreadedReader<std::io::BufReader<std::fs::File>>,
    >,
    header: noodles_sam::Header,
    index: std::sync::Arc<noodles_bam::bai::Index>,
}

/// `--polish-mono-primed`: readers per contig for the evidence pass (r1565).
const MONO_PRIMED_CHUNKS: usize = 8;
/// `--polish-mono-primed`: the read window past each aligned end, and the share of primed reads that drops a transcript.
const MONO_PRIMED_BP: usize = 20;
const MONO_PRIMED_SHARE: f64 = 0.8;

/// >= TES_PRIME_FRAC of `w` is `b`, or `w` holds a run of six `b` (case-insensitive; empty = false).
fn mono_primed_rich(w: &[u8], b: u8) -> bool {
    let n = w.iter().filter(|x| x.to_ascii_uppercase() == b).count();
    !w.is_empty()
        && (n as f64 >= TES_PRIME_FRAC * w.len() as f64
            || w.windows(6).any(|x| x.iter().all(|y| y.to_ascii_uppercase() == b)))
}

/// A read aligned to [a, b) of `seq` is internally primed on either strand.
fn mono_primed_read(seq: &[u8], a: usize, b: usize) -> bool {
    let n = seq.len();
    let dn = &seq[b.min(n)..(b + MONO_PRIMED_BP).min(n)];
    let up = &seq[a.saturating_sub(MONO_PRIMED_BP).min(n)..a.min(n)];
    mono_primed_rich(dn, b'A') || mono_primed_rich(up, b'T')
}

/// `--polish-mono-primed` counts: for each `[s, e)` of `monos` (sorted by start), (reads `[a, b)` overlapping >= half of
/// it, how many of them are primed). Shared by the BAM pass and the sweep's in-memory evidence (r1566).
fn mono_primed_count(seq: &[u8], monos: &[(i64, i64)], reads: impl IntoIterator<Item = (i64, i64)>) -> Vec<(u32, u32)> {
    let mut out = vec![(0u32, 0u32); monos.len()];
    let max_len = monos.iter().map(|m| m.1 - m.0).max().unwrap_or(0);
    for (a, b) in reads {
        let first = monos.partition_point(|m| m.0 < a - max_len);
        let last = monos.partition_point(|m| m.0 < b);
        let mut primed: Option<bool> = None;
        for (i, &(s, e)) in monos.iter().enumerate().take(last).skip(first) {
            if ((e.min(b) - s.max(a)) as f64) < 0.5 * (e - s) as f64 {
                continue;
            }
            let p = *primed.get_or_insert_with(|| mono_primed_read(seq, a as usize, b as usize));
            out[i].0 += 1;
            out[i].1 += u32::from(p);
        }
    }
    out
}

impl SnapBam {
    /// `--polish-mono-primed` evidence: for each `[s, e)` of `monos` (sorted by start), (unspliced primary reads
    /// overlapping >= half of it, how many of them are primed). [min s, max e] is split into MONO_PRIMED_CHUNKS
    /// sub-ranges, each on its own reader (r1565: one reader decoding whole chromosomes was ~1,000 s of assemble);
    /// a record counts in the sub-range holding its start (the first also takes starts before it), so every record
    /// of the single query is seen once and the per-record sums are unchanged.
    fn mono_primed(bam: &str, chrom: &str, seq: &[u8], monos: &[(i64, i64)]) -> Result<Vec<(u32, u32)>> {
        let mut out = vec![(0u32, 0u32); monos.len()];
        let (Some(lo), Some(hi)) = (monos.iter().map(|m| m.0).min(), monos.iter().map(|m| m.1).max()) else {
            return Ok(out);
        };
        let n = (MONO_PRIMED_CHUNKS as i64).min(hi - lo).max(1); // every sub-range non-empty
        let cut = |k: i64| lo + (hi - lo) * k / n;
        let parts: Vec<Result<Vec<(u32, u32)>>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..n)
                .map(|k| {
                    sc.spawn(move || {
                        let keep = |a: i64| (k == 0 || a >= cut(k)) && (k == n - 1 || a < cut(k + 1));
                        Self::open(bam)?.mono_primed_range(chrom, seq, monos, cut(k), cut(k + 1), keep)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().expect("mono-primed reader thread panicked")).collect()
        });
        for part in parts {
            for (o, x) in out.iter_mut().zip(part?) {
                o.0 += x.0;
                o.1 += x.1;
            }
        }
        Ok(out)
    }

    /// One reader's share of `mono_primed`: records overlapping [qlo, qhi) whose start passes `keep`.
    fn mono_primed_range(
        &mut self,
        chrom: &str,
        seq: &[u8],
        monos: &[(i64, i64)],
        qlo: i64,
        qhi: i64,
        keep: impl Fn(i64) -> bool,
    ) -> Result<Vec<(u32, u32)>> {
        let mut reads: Vec<(i64, i64)> = Vec::new();
        let region: noodles_core::Region = format!("{chrom}:{}-{}", qlo + 1, qhi).parse()?;
        for result in self.reader.query(&self.header, &*self.index, &region)? {
            let record = result?;
            let flags = record.flags();
            if flags.is_unmapped()
                || flags.is_secondary()
                || flags.is_supplementary()
                || flags.is_qc_fail()
            {
                continue;
            }
            let Some(start) = record.alignment_start() else {
                continue;
            };
            let a = usize::from(start?) as i64 - 1;
            if !keep(a) {
                continue;
            }
            let (mut span, mut spliced) = (0i64, false);
            for op in record.cigar().iter() {
                let op = op?;
                use noodles_sam::alignment::record::cigar::op::Kind;
                match op.kind() {
                    Kind::Skip => spliced = true,
                    Kind::Match | Kind::Deletion | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        span += op.len() as i64
                    }
                    _ => {}
                }
            }
            if spliced || span == 0 {
                continue;
            }
            reads.push((a, a + span));
        }
        Ok(mono_primed_count(seq, monos, reads))
    }

    /// `--polish-spliced-share` counts for `introns` (sorted, unique) of `chrom`: (primary reads that splice it,
    /// primary reads through it), every record counted (coordinate duplicates too). Readers and sub-ranges as in
    /// [`Self::mono_primed`]: a record counts in the sub-range holding its start.
    fn spliced_share(bam: &str, chrom: &str, introns: &[(i64, i64)]) -> Result<Vec<(u32, u32)>> {
        let mut out = vec![(0u32, 0u32); introns.len()];
        let (Some(lo), Some(hi)) = (introns.iter().map(|j| j.0).min(), introns.iter().map(|j| j.1).max()) else {
            return Ok(out);
        };
        let n = (MONO_PRIMED_CHUNKS as i64).min(hi - lo).max(1);
        let cut = |k: i64| lo + (hi - lo) * k / n;
        let parts: Vec<Result<Vec<(u32, u32)>>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..n)
                .map(|k| {
                    sc.spawn(move || {
                        let keep = |a: i64| (k == 0 || a >= cut(k)) && (k == n - 1 || a < cut(k + 1));
                        Self::open(bam)?.spliced_share_range(chrom, introns, cut(k), cut(k + 1), keep)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().expect("spliced-share reader thread panicked")).collect()
        });
        for part in parts {
            for (o, x) in out.iter_mut().zip(part?) {
                o.0 += x.0;
                o.1 += x.1;
            }
        }
        Ok(out)
    }

    /// One reader's share of `spliced_share`: primary records overlapping [qlo, qhi) whose start passes `keep`.
    fn spliced_share_range(
        &mut self,
        chrom: &str,
        introns: &[(i64, i64)],
        qlo: i64,
        qhi: i64,
        keep: impl Fn(i64) -> bool,
    ) -> Result<Vec<(u32, u32)>> {
        let mut out = vec![(0u32, 0u32); introns.len()];
        let mut ops: Vec<(u8, i64)> = Vec::with_capacity(256);
        let region: noodles_core::Region = format!("{chrom}:{}-{}", qlo + 1, qhi).parse()?;
        for result in self.reader.query(&self.header, &*self.index, &region)? {
            let record = result?;
            let flags = record.flags();
            if flags.is_unmapped() || flags.is_secondary() || flags.is_supplementary() || flags.is_qc_fail() {
                continue;
            }
            let Some(start) = record.alignment_start() else {
                continue;
            };
            let a = usize::from(start?) as i64 - 1;
            if !keep(a) {
                continue;
            }
            ops.clear();
            for op in record.cigar().iter() {
                let op = op?;
                use noodles_sam::alignment::record::cigar::op::Kind;
                let c = match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => b'M',
                    Kind::Deletion => b'D',
                    Kind::Skip => b'N',
                    _ => continue,
                };
                ops.push((c, op.len() as i64));
            }
            let (blocks, juncs) = read_blocks(a, &ops);
            spliced_share_tally(introns, &mut out, &blocks, &juncs);
        }
        Ok(out)
    }

    fn open(bam: &str) -> Result<Self> {
        // the assembler's own reader settings (`reads_in_region`): 1 MiB buffer, min(4, cores) inflate workers
        let workers = std::thread::available_parallelism()
            .map(|n| n.get().min(4))
            .unwrap_or(1)
            .max(1);
        let file = std::fs::File::open(bam).with_context(|| format!("opening {bam}"))?;
        let bgzf = noodles_bgzf::MultithreadedReader::with_worker_count(
            NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN),
            std::io::BufReader::with_capacity(1 << 20, file),
        );
        let mut reader = noodles_bam::io::Reader::from(bgzf);
        let header = reader.read_header()?;
        let index = rustle::bam::shared_bai(&format!("{bam}.bai")).with_context(|| format!("reading {bam}.bai"))?;
        Ok(Self {
            reader,
            header,
            index,
        })
    }

    /// Evidence for every junction of `partners` on `chrom` (see [`snap_tally_read`]) from an indexed pass over
    /// `[min donor, max donor]`: every read carrying a junction overlaps its donor, so it is in the pass, in BAM
    /// order. (Per-junction fetches give the same evidence but rescan the BAI's large bins, where spliced long reads
    /// sit, once per fetch: 20 s against about 3 s on chr20.) Primary records only (no unmapped, secondary or
    /// supplementary: `-F 2308`), with a sequence. Returns (evidence, reads used, records the pass returned).
    /// Audit 2026-12-05: the range is split into MONO_PRIMED_CHUNKS sub-ranges, each on its own reader, as in
    /// `spliced_share` (one reader was 215 s on chr1 of HG002). A record counts in the sub-range holding its start,
    /// so the sub-ranges in order ARE the BAM order; `SNAP_CAP` is applied at the merge, in that order, and the
    /// evidence is the single pass's.
    fn evidence(
        bam: &str,
        chrom: &str,
        seq: &[u8],
        partners: &std::collections::BTreeMap<SnapJn, Vec<SnapJn>>,
    ) -> Result<(SnapEvidence, usize, usize)> {
        let wins: DetHashMap<SnapJn, Vec<u8>> =
            partners.keys().map(|&j| (j, snap_window(seq, j))).collect();
        let want: DetHashSet<SnapJn> = partners.keys().copied().collect();
        let mut ev = SnapEvidence::default();
        let mut nreads: DetHashMap<SnapJn, u32> = DetHashMap::default();
        let (mut used, mut records) = (0usize, 0usize);
        let (Some(lo), Some(hi)) = (
            partners.keys().map(|j| j.0).min(),
            partners.keys().map(|j| j.0).max(),
        ) else {
            return Ok((ev, used, records));
        };
        let n = (MONO_PRIMED_CHUNKS as i64).min(hi + 1 - lo).max(1);
        let cut = |k: i64| lo + (hi + 1 - lo) * k / n;
        let (wins, want) = (&wins, &want);
        let parts: Vec<Result<(Vec<SnapEvidence>, usize)>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..n)
                .map(|k| {
                    sc.spawn(move || {
                        let keep = |a: i64| (k == 0 || a >= cut(k)) && (k == n - 1 || a < cut(k + 1));
                        Self::open(bam)?.evidence_range(chrom, want, wins, partners, cut(k), cut(k + 1), k == 0, keep)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().expect("junction-snap reader thread panicked")).collect()
        });
        for part in parts {
            let (reads, recs) = part?;
            records += recs;
            for one in reads {
                // the read's junctions in CIGAR order and their partners in list order: the single pass's order
                let mut xs: Vec<SnapJn> = one.keys().map(|k| k.0).collect();
                xs.sort_unstable();
                xs.dedup();
                let mut any = false;
                for x in xs {
                    let c = nreads.entry(x).or_insert(0);
                    if *c >= SNAP_CAP {
                        continue;
                    }
                    *c += 1;
                    any = true;
                    for &y in partners.get(&x).map(|v| v.as_slice()).unwrap_or(&[]) {
                        if let Some(v) = one.get(&(x, y)) {
                            let e = ev.entry((x, y)).or_insert([0; 4]);
                            for i in 0..4 {
                                e[i] += v[i];
                            }
                        }
                    }
                }
                used += usize::from(any);
            }
        }
        Ok((ev, used, records))
    }

    /// One reader's share of `evidence`: the records overlapping [qlo, qhi) whose start passes `keep`, in BAM order ->
    /// (one evidence map per read used, capped per junction within this sub-range; records counted). `first` also
    /// counts a record without a start.
    #[allow(clippy::too_many_arguments)]
    fn evidence_range(
        &mut self,
        chrom: &str,
        want: &DetHashSet<SnapJn>,
        wins: &DetHashMap<SnapJn, Vec<u8>>,
        partners: &std::collections::BTreeMap<SnapJn, Vec<SnapJn>>,
        qlo: i64,
        qhi: i64,
        first: bool,
        keep: impl Fn(i64) -> bool,
    ) -> Result<(Vec<SnapEvidence>, usize)> {
        let mut reads: Vec<SnapEvidence> = Vec::new();
        let mut nreads: DetHashMap<SnapJn, u32> = DetHashMap::default();
        let mut records = 0usize;
        let mut ops: Vec<(u8, i64)> = Vec::with_capacity(256);
        let mut read: Vec<u8> = Vec::new();
        let region: noodles_core::Region = format!("{chrom}:{}-{}", qlo + 1, qhi).parse()?;
        for result in self.reader.query(&self.header, &*self.index, &region)? {
            let record = result?;
            let Some(start) = record.alignment_start() else {
                records += usize::from(first);
                continue;
            };
            let ref_start = usize::from(start?) as i64 - 1;
            if !keep(ref_start) {
                continue;
            }
            records += 1;
            let flags = record.flags();
            if flags.is_unmapped() || flags.is_secondary() || flags.is_supplementary() {
                continue;
            }
            ops.clear();
            let mut carries = false;
            for op in record.cigar().iter() {
                let op = op?;
                use noodles_sam::alignment::record::cigar::op::Kind;
                let c = match op.kind() {
                    Kind::Match => b'M',
                    Kind::Insertion => b'I',
                    Kind::Deletion => b'D',
                    Kind::Skip => {
                        carries = true;
                        b'N'
                    }
                    Kind::SoftClip => b'S',
                    Kind::HardClip => b'H',
                    Kind::Pad => b'P',
                    Kind::SequenceMatch => b'=',
                    Kind::SequenceMismatch => b'X',
                };
                ops.push((c, op.len() as i64));
            }
            if !carries {
                continue;
            }
            let s = record.sequence();
            if s.len() == 0 {
                continue;
            }
            read.clear();
            read.extend(s.iter().map(|b| b.to_ascii_uppercase()));
            let mut one = SnapEvidence::default();
            if snap_tally_read(ref_start, &ops, &read, want, wins, partners, &mut nreads, &mut one) {
                reads.push(one);
            }
        }
        Ok((reads, records))
    }
}

/// The junction re-placement map of one contig, keyed `(strand, gene_id, K) -> J`, and how many entries came from
/// sequence equivalence and from reads. `support` is the pooled `reads` per (strand, junction); `pairs` holds each
/// locus's near-pair partners. `ev` is only read in `reads` mode (see the flag's help for both rules).
#[allow(clippy::type_complexity)]
fn snap_remap(
    mode: &str,
    seq: &[u8],
    groups: &std::collections::BTreeMap<
        (String, String),
        std::collections::BTreeMap<SnapJn, Vec<SnapJn>>,
    >,
    support: &DetHashMap<(String, SnapJn), u64>,
    ev: &SnapEvidence,
) -> (
    std::collections::BTreeMap<(String, String, SnapJn), SnapJn>,
    usize,
    usize,
) {
    use std::cmp::Reverse;
    let min_reads = rustle::denovo_assemble::PASS1_MIN_READS;
    let mut remap = std::collections::BTreeMap::new();
    let (mut n_eq, mut n_reads) = (0usize, 0usize);
    for ((strand, gene), near) in groups.iter() {
        let sup = |j: SnapJn| support.get(&(strand.clone(), j)).copied().unwrap_or(0);
        let mut order: Vec<SnapJn> = near.keys().copied().collect();
        if mode == "reads" {
            order.sort_by_key(|&j| (Reverse(sup(j)), snap_motif_rank(seq, j, strand), j));
        } else {
            order.sort_by_key(|&j| (snap_motif_rank(seq, j, strand), Reverse(sup(j)), j));
        }
        let rank: DetHashMap<SnapJn, usize> =
            order.iter().enumerate().map(|(i, &j)| (j, i)).collect();
        let mut absorbed: DetHashSet<SnapJn> = DetHashSet::default();
        let mut reps: DetHashSet<SnapJn> = DetHashSet::default();
        for &big in order.iter() {
            if absorbed.contains(&big) {
                continue;
            }
            let mut cands: Vec<SnapJn> = near[&big].clone();
            cands.sort_by_key(|k| rank[k]);
            for k in cands {
                if absorbed.contains(&k) || reps.contains(&k) {
                    continue;
                }
                let take = if mode == "reads" {
                    if sup(k) > sup(big) {
                        false
                    } else if snap_equivalent(seq, big, k) {
                        n_eq += 1;
                        true
                    } else {
                        // K needs reads of its own; it is snapped when fewer than the floor prove it and J's prove J
                        match ev.get(&(k, big)) {
                            Some(ek) if ek[0] > 0 => {
                                let j_proven = ev.get(&(big, k)).is_some_and(|e| e[1] >= min_reads);
                                let hit = ek[1] < min_reads && j_proven;
                                n_reads += hit as usize;
                                hit
                            }
                            _ => false,
                        }
                    }
                } else {
                    let hit = snap_equivalent(seq, big, k);
                    n_eq += hit as usize;
                    hit
                };
                if take {
                    absorbed.insert(k);
                    reps.insert(big);
                    remap.insert((strand.clone(), gene.clone(), k), big);
                }
            }
        }
    }
    (remap, n_eq, n_reads)
}

/// Replace the value of the attribute `re_attr` reads (the first `key "`) in `line`'s attribute column.
fn snap_set_attr(line: &mut String, key: &str, value: &str) {
    let Some(col) = line.match_indices('\t').nth(7).map(|(i, _)| i + 1) else {
        return;
    };
    let pat = format!("{key} \"");
    let Some(i) = line[col..].find(&pat).map(|p| col + p + pat.len()) else {
        return;
    };
    let Some(j) = line[i..].find('"').map(|p| i + p) else {
        return;
    };
    line.replace_range(i..j, value);
}

/// `--polish-junction-snap` on one contig's polish input `lines` (`mode` != "off"). `evidence` is called once, in
/// `reads` mode and only when there is a near pair, with every near-pair junction and its partners; it returns
/// (evidence, reads used, BAM records read).
fn junction_snap(
    lines: &mut Vec<String>,
    mode: &str,
    seq: &[u8],
    mut evidence: impl FnMut(
        &std::collections::BTreeMap<SnapJn, Vec<SnapJn>>,
    ) -> Result<(SnapEvidence, usize, usize)>,
) -> Result<SnapStats> {
    use std::collections::{BTreeMap, BTreeSet};
    let mut st = SnapStats::default();
    if mode == "off" {
        return Ok(st);
    }
    let txs = snap_parse(lines);
    // pooled support per (strand, junction) and each locus's junctions
    let mut support: DetHashMap<(String, SnapJn), u64> = DetHashMap::default();
    let mut loci: BTreeMap<(String, String), BTreeSet<SnapJn>> = BTreeMap::new();
    for t in txs.iter() {
        for j in t.chain() {
            *support.entry((t.strand.clone(), j)).or_insert(0) += t.reads;
            loci.entry((t.strand.clone(), t.gene.clone()))
                .or_default()
                .insert(j);
        }
    }
    // near pairs per locus, and the partners of every junction over the contig (evidence is per junction pair)
    let mut groups: BTreeMap<(String, String), BTreeMap<SnapJn, Vec<SnapJn>>> = BTreeMap::new();
    let mut partners: BTreeMap<SnapJn, BTreeSet<SnapJn>> = BTreeMap::new();
    for (key, js) in loci.iter() {
        let js: Vec<SnapJn> = js.iter().copied().collect();
        let mut near: BTreeMap<SnapJn, Vec<SnapJn>> = BTreeMap::new();
        for i in 0..js.len() {
            for &j2 in js[i + 1..].iter() {
                if j2.0 - js[i].0 > SNAP_TOL_BP {
                    break;
                }
                if (j2.1 - js[i].1).abs() <= SNAP_TOL_BP {
                    st.near_pairs += 1;
                    near.entry(js[i]).or_default().push(j2);
                    near.entry(j2).or_default().push(js[i]);
                    partners.entry(js[i]).or_default().insert(j2);
                    partners.entry(j2).or_default().insert(js[i]);
                }
            }
        }
        if !near.is_empty() {
            groups.insert(key.clone(), near);
        }
    }
    if groups.is_empty() {
        return Ok(st);
    }
    let ev = if mode == "reads" {
        let p: BTreeMap<SnapJn, Vec<SnapJn>> = partners
            .into_iter()
            .map(|(k, v)| (k, v.into_iter().collect()))
            .collect();
        let (ev, used, records) = evidence(&p)?;
        st.evidence_reads = used;
        st.records = records;
        ev
    } else {
        SnapEvidence::default()
    };
    let (remap, n_eq, n_reads) = snap_remap(mode, seq, &groups, &support, &ev);
    st.equivalent = n_eq;
    st.read_snapped = n_reads;
    if remap.is_empty() {
        return Ok(st);
    }
    snap_apply(lines, &txs, &remap, &mut st, "snapped", "snapped_from");
    Ok(st)
}

/// Re-place the junctions of `remap` ((strand, gene_id, junction) -> junction) in `lines` (the transcripts `txs` parsed
/// from them), then collapse the transcripts whose chains became identical: the best-supported one stays, with the
/// summed `reads` and the attribute `from_tag` listing the others; a moved transcript gets `moved_tag "1"`. A move that
/// would empty an exon is skipped. Sets `st.rewritten` and `st.collapsed`.
fn snap_apply(
    lines: &mut Vec<String>,
    txs: &[SnapTx],
    remap: &std::collections::BTreeMap<(String, String, SnapJn), SnapJn>,
    st: &mut SnapStats,
    moved_tag: &str,
    from_tag: &str,
) {
    use std::collections::BTreeMap;
    // re-place (a move that would empty an exon is skipped), then collapse identical chains
    let mut moved: DetHashMap<usize, Vec<(i64, i64)>> = DetHashMap::default();
    for (i, t) in txs.iter().enumerate() {
        if t.exons.len() < 2 {
            continue;
        }
        let mut ex = t.exons.clone();
        let mut changed = false;
        for (k, j) in t.chain().into_iter().enumerate() {
            let Some(&nj) = remap.get(&(t.strand.clone(), t.gene.clone(), j)) else {
                continue;
            };
            if nj == j {
                continue;
            }
            let (ne0, ns1) = (nj.0, nj.1 + 1);
            if ne0 < ex[k].0 || ns1 > ex[k + 1].1 {
                continue;
            }
            ex[k].1 = ne0;
            ex[k + 1].0 = ns1;
            changed = true;
        }
        if changed {
            moved.insert(i, ex);
        }
    }
    st.rewritten = moved.len();
    let chain_of = |i: usize| -> Vec<SnapJn> {
        let ex = moved.get(&i).unwrap_or(&txs[i].exons);
        ex.windows(2).map(|w| (w[0].1, w[1].0 - 1)).collect()
    };
    let mut same: BTreeMap<(String, Vec<SnapJn>), Vec<usize>> = BTreeMap::new();
    for (i, t) in txs.iter().enumerate() {
        if t.exons.len() >= 2 {
            same.entry((t.strand.clone(), chain_of(i)))
                .or_default()
                .push(i);
        }
    }
    let mut drop: DetHashSet<String> = DetHashSet::default();
    let mut new_reads: DetHashMap<String, u64> = DetHashMap::default();
    let mut tags: DetHashMap<String, String> = DetHashMap::default();
    for (_, mut members) in same.into_iter() {
        if members.len() < 2 || !members.iter().any(|i| moved.contains_key(i)) {
            continue;
        }
        // audit 2026-12-03: members that already shared one chain before the move are deliberate twins (the pieces of
        // `--polish-tss split`, which the ratio step runs after); moving both must not merge them back.
        // shortcut: a group that also holds a member of another chain still collapses whole; split it by original chain if that shows up.
        if members.iter().all(|&i| txs[i].chain() == txs[members[0]].chain()) {
            continue;
        }
        members.sort_by(|&a, &b| {
            txs[b]
                .reads
                .cmp(&txs[a].reads)
                .then_with(|| txs[a].tid.cmp(&txs[b].tid))
        });
        let rep = &txs[members[0]];
        new_reads.insert(rep.tid.clone(), members.iter().map(|&i| txs[i].reads).sum());
        let from: Vec<&str> = members[1..].iter().map(|&i| txs[i].tid.as_str()).collect();
        tags.insert(
            rep.tid.clone(),
            format!(" {from_tag} \"{}\";", from.join(",")),
        );
        drop.extend(from.iter().map(|s| s.to_string()));
    }
    st.collapsed = drop.len();
    // exon coordinate edits of the moved transcripts, keyed by their old exon
    let mut edits: DetHashMap<&str, DetHashMap<(i64, i64), (i64, i64)>> = DetHashMap::default();
    for (&i, ex) in moved.iter() {
        let t = &txs[i];
        if drop.contains(&t.tid) {
            continue;
        }
        edits.insert(
            t.tid.as_str(),
            t.exons
                .iter()
                .copied()
                .zip(ex.iter().copied())
                .filter(|(a, b)| a != b)
                .collect(),
        );
        let tag = tags.entry(t.tid.clone()).or_default();
        *tag = format!(" {moved_tag} \"1\";{tag}");
    }
    let mut out: Vec<String> = Vec::with_capacity(lines.len());
    for line in lines.drain(..) {
        // None = drop the line, Some(None) = keep it unchanged, Some(Some(s)) = replace it by s
        let action: Option<Option<String>> = {
            let f: Vec<&str> = line.split('\t').collect();
            match (f.len() >= 9)
                .then(|| re_attr(f[8], "transcript_id"))
                .flatten()
            {
                None => Some(None),
                Some(tid) if drop.contains(&tid) => None,
                Some(tid) if f[2] == "exon" => {
                    let old = (
                        f[3].parse::<i64>().unwrap_or(-1),
                        f[4].parse::<i64>().unwrap_or(-1),
                    );
                    Some(
                        edits
                            .get(tid.as_str())
                            .and_then(|m| m.get(&old))
                            .map(|&(a, b)| {
                                let (a, b) = (a.to_string(), b.to_string());
                                let mut g = f.clone();
                                g[3] = &a;
                                g[4] = &b;
                                g.join("\t")
                            }),
                    )
                }
                Some(tid)
                    if f[2] == "transcript"
                        && (new_reads.contains_key(&tid) || tags.contains_key(&tid)) =>
                {
                    let mut l = line.clone();
                    if let Some(r) = new_reads.get(&tid) {
                        snap_set_attr(&mut l, "reads", &r.to_string());
                    }
                    if let Some(tag) = tags.get(&tid) {
                        l.push_str(tag);
                    }
                    Some(Some(l))
                }
                Some(_) => Some(None),
            }
        };
        match action {
            None => {}
            Some(None) => out.push(line),
            Some(Some(l)) => out.push(l),
        }
    }
    *lines = out;
}

/// `--polish-junction-ratio R` on one contig's FINAL polished lines (register 1819; `ratio` <= 0: nothing). Support of
/// an intron = summed `reads` of the multi-exon transcripts of `lines` that carry it on its strand. An intron K is
/// re-placed by the best-supported intron J of the same strand with donor and acceptor within `SNAP_TOL_BP` of K's
/// when support(J) >= ratio x support(K) (ties: the first in coordinate order); replacements are not chained.
/// Transcripts whose chains become identical collapse (reads summed). No BAM pass, no annotation.
/// Returns the stats with `near_pairs` = introns replaced.
fn junction_ratio_replace(lines: &mut Vec<String>, ratio: f64) -> SnapStats {
    use std::collections::BTreeMap;
    let mut st = SnapStats::default();
    if ratio <= 0.0 {
        return st;
    }
    let txs = snap_parse(lines);
    let mut support: BTreeMap<(String, SnapJn), u64> = BTreeMap::new();
    for t in txs.iter().filter(|t| t.exons.len() >= 2) {
        for j in t.chain() {
            *support.entry((t.strand.clone(), j)).or_insert(0) += t.reads;
        }
    }
    let mut by_strand: BTreeMap<&str, Vec<(SnapJn, u64)>> = BTreeMap::new();
    for ((s, j), &n) in support.iter() {
        by_strand.entry(s.as_str()).or_default().push((*j, n));
    }
    let mut target: BTreeMap<(String, SnapJn), SnapJn> = BTreeMap::new();
    for (s, js) in by_strand.iter() {
        for &(k, nk) in js.iter() {
            let lo = js.partition_point(|x| x.0 .0 < k.0 - SNAP_TOL_BP);
            let mut best: Option<(SnapJn, u64)> = None;
            for &(j, nj) in js[lo..].iter() {
                if j.0 > k.0 + SNAP_TOL_BP {
                    break;
                }
                if j != k
                    && (j.1 - k.1).abs() <= SNAP_TOL_BP
                    && nj as f64 >= ratio * nk as f64
                    && nj > nk // ratio 1 (or 0 reads on both): two equal introns would replace each other
                    && best.map_or(true, |b| nj > b.1)
                {
                    best = Some((j, nj));
                }
            }
            if let Some((j, _)) = best {
                target.insert((s.to_string(), k), j);
            }
        }
    }
    st.near_pairs = target.len();
    if target.is_empty() {
        return st;
    }
    let mut remap: BTreeMap<(String, String, SnapJn), SnapJn> = BTreeMap::new();
    for t in txs.iter().filter(|t| t.exons.len() >= 2) {
        for j in t.chain() {
            if let Some(&nj) = target.get(&(t.strand.clone(), j)) {
                remap.insert((t.strand.clone(), t.gene.clone(), j), nj);
            }
        }
    }
    snap_apply(lines, &txs, &remap, &mut st, "junction_replaced", "replaced_from");
    st
}

// ============================================================================================ --polish-tss
// The read-proven TSS rule (`--polish-tss`, docs in the flag's help; design tss_design.md with the tss_critique.md
// fixes). Everything below reads the polish INPUT lines of ONE contig and that contig's 5'-end evidence
// (`denovo_assemble::TssEvidence`, deduplicated primary spliced records). Coordinates are ORIENTED: a 1-based genomic
// position p is `p` on `+` and `-p` on `-`, so "upstream" is always "smaller".

/// `--polish-tss` significance level (conventional; the only constant besides the tolerance).
const TSS_ALPHA: f64 = 0.05;
/// `--polish-tss` tolerance = the `--polish-subchain` end tolerance (declared, not derived): the acceptor stratum spans
/// offsets -TOL..=+TOL and the scan window is W = 2*TOL+1 bp.
const TSS_TOL: i64 = SUBCHAIN_TOL_BP;
const TSS_W: usize = (2 * TSS_TOL + 1) as usize;

/// ln Γ(x) for x > 0 (Lanczos, g = 7, 9 terms).
fn tss_ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_1,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * x).sin().ln() - tss_ln_gamma(1.0 - x)
    } else {
        let x = x - 1.0;
        let t = x + G + 0.5;
        let mut a = C[0];
        for (i, &c) in C.iter().enumerate().skip(1) {
            a += c / (x + i as f64);
        }
        0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
    }
}

/// Continued fraction of the incomplete beta (modified Lentz).
fn tss_betacf(a: f64, b: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=200_000u32 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-15 {
            break;
        }
    }
    h
}

/// Regularized incomplete beta I_x(a, b); `y` = 1 - x computed by the caller without cancellation.
fn tss_betai(a: f64, b: f64, x: f64, y: f64) -> f64 {
    tss_betai_ln(
        a,
        b,
        x,
        y,
        tss_ln_gamma(a + b) - tss_ln_gamma(a) - tss_ln_gamma(b),
    )
}

/// [`tss_betai`] with ln(1/B(a, b)) supplied (the NB tail sums it exactly for an integer `a`).
fn tss_betai_ln(a: f64, b: f64, x: f64, y: f64, ln_inv_beta: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if y <= 0.0 {
        return 1.0;
    }
    let lbt = ln_inv_beta + a * x.ln() + b * y.ln();
    if x < (a + 1.0) / (a + b + 2.0) {
        lbt.exp() * tss_betacf(a, b, x) / a
    } else {
        1.0 - lbt.exp() * tss_betacf(b, a, y) / b
    }
}

/// Regularized lower incomplete gamma P(s, x) (the Poisson upper tail P(X >= s) at mean x).
fn tss_gammp(s: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    if x <= 0.0 {
        return 0.0;
    }
    let lpre = -x + s * x.ln() - tss_ln_gamma(s);
    if x < s + 1.0 {
        let (mut ap, mut sum) = (s, 1.0 / s);
        let mut del = sum;
        for _ in 0..200_000 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-16 {
                break;
            }
        }
        sum * lpre.exp()
    } else {
        let mut b = x + 1.0 - s;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..200_000 {
            let an = -(i as f64) * (i as f64 - s);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        1.0 - lpre.exp() * h
    }
}

/// P(X >= o) for X ~ negative binomial with mean `mu` and Var = mu + a mu^2 (`a` <= 1e-12: the Poisson limit).
/// With r = 1/a it is I_{mu/(r+mu)}(o, r) (scipy `nbinom.sf(o - 1, r, r/(r+mu))`).
fn tss_nb_sf(o: u64, mu: f64, a: f64) -> f64 {
    if o == 0 {
        return 1.0;
    }
    if mu <= 0.0 {
        return 0.0;
    }
    if a <= 1e-12 {
        return tss_gammp(o as f64, mu);
    }
    let r = 1.0 / a;
    // ln Γ(o + r) - ln Γ(o) - ln Γ(r) = sum_{i<o} ln(r + i) - ln((o-1)!): exact where the lgamma difference would
    // cancel (r large, i.e. a small)
    let mut lib = 0.0f64;
    for i in 0..o {
        lib += (r + i as f64).ln();
        if i > 0 {
            lib -= (i as f64).ln();
        }
    }
    tss_betai_ln(o as f64, r, mu / (r + mu), r / (r + mu), lib)
}

/// P(Bin(n, 1/2) >= k).
fn tss_binom_half_sf(k: u64, n: u64) -> f64 {
    if k == 0 {
        1.0
    } else if k > n {
        0.0
    } else {
        tss_betai(k as f64, (n - k + 1) as f64, 0.5, 0.5)
    }
}

/// P(Bin(n, 1/2) <= k).
fn tss_binom_half_cdf(k: u64, n: u64) -> f64 {
    if k >= n {
        1.0
    } else {
        tss_betai((n - k) as f64, (k + 1) as f64, 0.5, 0.5)
    }
}

/// A transcript as the TSS rule reads it (from the polish input; parsed as `polish_drop_set` parses it).
#[derive(Clone, Debug)]
struct TssTx {
    minus: bool,
    gene: String,
    reads: u64,
    /// oriented exons (1-based inclusive), 5' -> 3'
    oex: Vec<(i64, i64)>,
    /// oriented introns, 5' -> 3'
    ochain: Vec<(i64, i64)>,
    /// `tss_chain_hash` of the genomic chain
    chain: u64,
}

fn tss_parse(lines: &[String]) -> std::collections::BTreeMap<String, TssTx> {
    use std::collections::BTreeMap;
    let mut exons: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
    let mut strand: DetHashMap<String, String> = DetHashMap::default();
    let mut reads: DetHashMap<String, u64> = DetHashMap::default();
    let mut gene: DetHashMap<String, String> = DetHashMap::default();
    for line in lines.iter() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let Some(tid) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        if let Some(r) = re_attr(f[8], "reads").and_then(|v| v.parse::<u64>().ok()) {
            let e = reads.entry(tid.clone()).or_insert(0);
            *e = (*e).max(r);
        }
        if let Some(g) = re_attr(f[8], "gene_id") {
            gene.entry(tid.clone()).or_insert(g);
        }
        if f[2] != "exon" {
            continue;
        }
        let (Ok(a), Ok(b)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) else {
            continue;
        };
        exons.entry(tid.clone()).or_default().push((a - 1, b));
        strand.entry(tid).or_insert_with(|| f[6].to_string());
    }
    let mut out = BTreeMap::new();
    for (tid, mut ex) in exons {
        ex.sort_unstable();
        let minus = strand.get(&tid).is_some_and(|s| s == "-");
        let mut oex: Vec<(i64, i64)> = ex
            .iter()
            .map(|&(s0, e0)| {
                if minus {
                    (-e0, -(s0 + 1))
                } else {
                    (s0 + 1, e0)
                }
            })
            .collect();
        oex.sort_unstable();
        let ochain: Vec<(i64, i64)> = (0..oex.len().saturating_sub(1))
            .map(|i| (oex[i].1 + 1, oex[i + 1].0 - 1))
            .collect();
        let gchain: Vec<(u64, u64)> = (0..ex.len().saturating_sub(1))
            .map(|i| (ex[i].1 as u64, ex[i + 1].0 as u64))
            .collect();
        let t = TssTx {
            minus,
            gene: gene.get(&tid).cloned().unwrap_or_default(),
            reads: reads.get(&tid).copied().unwrap_or(0),
            oex,
            ochain,
            chain: rustle::denovo_assemble::tss_chain_hash(&gchain),
        };
        out.insert(tid, t);
    }
    out
}

/// The contig's evidence, indexed: (minus, oriented intron) -> first-junction starts (o5, capped, chain) sorted by
/// o5, and -> the oriented acceptors through which reads carrying that intron as a NON-first intron enter its exon.
#[derive(Default)]
struct TssIndex {
    first5: DetHashMap<(bool, (i64, i64)), Vec<(i64, bool, u64)>>,
    links: DetHashMap<(bool, (i64, i64)), Vec<i64>>,
}

fn tss_index(recs: &[rustle::denovo_assemble::TssRead]) -> TssIndex {
    let mut ix = TssIndex::default();
    for r in recs {
        let Some(&j1) = r.oin.first() else { continue };
        ix.first5
            .entry((r.minus, j1))
            .or_default()
            .push((r.o5, r.capped, r.chain));
        for i in 1..r.oin.len() {
            ix.links
                .entry((r.minus, r.oin[i]))
                .or_default()
                .push(r.oin[i - 1].1 + 1);
        }
    }
    for v in ix.first5.values_mut() {
        v.sort_by_key(|e| e.0);
    }
    for v in ix.links.values_mut() {
        v.sort_unstable();
    }
    ix
}

/// 5'-end profile over the oriented interval [lo, hi]: `n`/`cap` = starts (capped starts) at each t among `starts`
/// (sorted by o5) that lie in the interval; `at` = N(t) = starts <= t (all of `starts`) + link acceptors <= t, i.e.
/// the reads that cover t on their way to the junction.
struct TssProf {
    n: Vec<u64>,
    cap: Vec<u64>,
    at: Vec<u64>,
}

fn tss_profile(starts: &[(i64, bool)], links: &[i64], lo: i64, hi: i64) -> TssProf {
    let len = (hi - lo + 1).max(0) as usize;
    let (mut n, mut cap, mut arr) = (vec![0u64; len], vec![0u64; len], vec![0u64; len]);
    let mut run =
        (starts.partition_point(|s| s.0 < lo) + links.partition_point(|&a| a < lo)) as u64;
    for &(o, c) in starts {
        if o >= lo && o <= hi {
            let i = (o - lo) as usize;
            n[i] += 1;
            arr[i] += 1;
            if c {
                cap[i] += 1;
            }
        }
    }
    for &a in links {
        if a >= lo && a <= hi {
            arr[(a - lo) as usize] += 1;
        }
    }
    let mut at = vec![0u64; len];
    for i in 0..len {
        run += arr[i];
        at[i] = run;
    }
    TssProf { n, cap, at }
}

/// The fitted null of one contig.
#[derive(Clone, Debug)]
struct TssNull {
    /// constant 5'-truncation hazard per covered bp
    h: f64,
    /// NB dispersion (Var = mu + a mu^2), method of moments on non-overlapping W-windows, floored at 0
    a: f64,
    /// acceptor stratum r(d), d = -TOL..=+TOL (index d + TOL): observed start hazard / h, floored at 1
    r: Vec<f64>,
    /// capped / all starts inside internal-exon bodies (offset > TOL from the acceptor): the truncation background
    bg_capped: u64,
    bg_n: u64,
}

/// Fit h, a and r(d) on the internal exons of `base` (the unprotected polish's multi-exon survivors), keyed (strand,
/// outgoing junction, exon start) and taken in that sorted order. `None` when they carry no at-risk read or no start.
/// NB: `a` is fitted under the UNSTRATIFIED mean h * sum N(t), so each exon's first window carries the acceptor
/// excess (r(0..+10) > 1) as extra variance, while the proof uses `a` with the stratified mean; `a` is therefore
/// slightly inflated, which is conservative (tss_review F5; as tss_design §1 specifies).
fn tss_fit_null(base: &[&TssTx], ix: &TssIndex) -> Option<TssNull> {
    let mut exons: std::collections::BTreeMap<(bool, (i64, i64), i64), i64> =
        std::collections::BTreeMap::new();
    for t in base {
        for j in 1..t.oex.len().saturating_sub(1) {
            exons.insert((t.minus, t.ochain[j], t.oex[j].0), t.oex[j].1);
        }
    }
    let empty_s: Vec<(i64, bool)> = Vec::new();
    let empty_l: Vec<i64> = Vec::new();
    let starts_of = |k: &(bool, (i64, i64))| -> Vec<(i64, bool)> {
        ix.first5
            .get(k)
            .map(|v| v.iter().map(|e| (e.0, e.1)).collect())
            .unwrap_or_default()
    };
    let (mut tn, mut tat) = (0u64, 0u64);
    let mut profs: Vec<TssProf> = Vec::with_capacity(exons.len());
    let mut strata: Vec<TssProf> = Vec::with_capacity(exons.len());
    let (mut bg_capped, mut bg_n) = (0u64, 0u64);
    for (&(minus, j, a), &b) in exons.iter() {
        let starts = starts_of(&(minus, j));
        let starts = if starts.is_empty() { &empty_s } else { &starts };
        let links = ix.links.get(&(minus, j)).unwrap_or(&empty_l);
        let p = tss_profile(starts, links, a, b);
        tn += p.n.iter().sum::<u64>();
        tat += p.at.iter().sum::<u64>();
        profs.push(p);
        strata.push(tss_profile(starts, links, a - TSS_TOL, b.min(a + TSS_TOL)));
        for &(o, c) in starts.iter() {
            if o > a + TSS_TOL && o <= b {
                bg_n += 1;
                bg_capped += u64::from(c);
            }
        }
    }
    if tn == 0 || tat == 0 {
        return None;
    }
    let h = tn as f64 / tat as f64;
    let (mut num, mut den) = (0.0f64, 0.0f64);
    for p in &profs {
        let mut i = 0usize;
        while i + TSS_W <= p.n.len() {
            let e = h * p.at[i..i + TSS_W].iter().sum::<u64>() as f64;
            let o = p.n[i..i + TSS_W].iter().sum::<u64>() as f64;
            num += (o - e) * (o - e) - e;
            den += e * e;
            i += TSS_W;
        }
    }
    let a = if den > 0.0 { (num / den).max(0.0) } else { 0.0 };
    let mut nd = vec![0u64; TSS_W];
    let mut atd = vec![0u64; TSS_W];
    for p in &strata {
        for i in 0..p.n.len() {
            nd[i] += p.n[i];
            atd[i] += p.at[i];
        }
    }
    let r = (0..TSS_W)
        .map(|i| {
            if atd[i] > 0 {
                (nd[i] as f64 / atd[i] as f64 / h).max(1.0)
            } else {
                1.0
            }
        })
        .collect();
    Some(TssNull {
        h,
        a,
        r,
        bg_capped,
        bg_n,
    })
}

/// Cumulative expected starts over [lo, lo + at.len()): ce[i+1] = ce[i] + h * rho(t) * N(t), rho(t) = the largest
/// r(t - c) over the `acceptors` c (sorted) within TOL of t, else 1.
fn tss_cum_expect(null: &TssNull, lo: i64, at: &[u64], acceptors: &[i64]) -> Vec<f64> {
    let mut ce = Vec::with_capacity(at.len() + 1);
    ce.push(0.0f64);
    for (i, &nt) in at.iter().enumerate() {
        let t = lo + i as i64;
        let j0 = acceptors.partition_point(|&c| c < t - TSS_TOL);
        let mut rho: Option<f64> = None;
        for &c in &acceptors[j0..] {
            if c > t + TSS_TOL {
                break;
            }
            let r = null.r[(t - c + TSS_TOL) as usize];
            if rho.map_or(true, |b| r > b) {
                rho = Some(r);
            }
        }
        let haz = null.h * rho.unwrap_or(1.0);
        let prev = ce[i];
        ce.push(prev + haz * nt as f64);
    }
    ce
}

fn tss_prefix(v: &[u64]) -> Vec<u64> {
    let mut c = Vec::with_capacity(v.len() + 1);
    c.push(0u64);
    for &x in v {
        let p = c[c.len() - 1];
        c.push(p + x);
    }
    c
}

/// The first position of the maximum of `n` over [i0, i1] (the mode; ties to the 5'-most).
fn tss_mode(n: &[u64], i0: usize, i1: usize) -> usize {
    let mut best = i0;
    for i in i0..=i1 {
        if n[i] > n[best] {
            best = i;
        }
    }
    best
}

/// One proven TSS cluster of a chain (oriented, inclusive span; its mode; its starts and capped starts).
#[derive(Clone, Debug, PartialEq)]
struct TssCluster {
    cs: i64,
    ce: i64,
    mode: i64,
    n: u64,
    capped: u64,
}

/// CASE B scan of one chain: its own (exact-chain) starts over its first exon [ta, tb]; N(t) = those starts <= t +
/// link acceptors <= t; significant W-windows at p * ceil(L/W) * `fam` < alpha, overlapping windows merged, and two
/// consecutive clusters kept apart only when some W-window strictly between them has observed <= expected (a valley).
fn tss_chain_clusters(t: &TssTx, ix: &TssIndex, null: &TssNull, fam: usize) -> Vec<TssCluster> {
    let Some(&j1) = t.ochain.first() else {
        return Vec::new();
    };
    let (ta, tb) = t.oex[0];
    let starts: Vec<(i64, bool)> = ix
        .first5
        .get(&(t.minus, j1))
        .map(|v| {
            v.iter()
                .filter(|e| e.2 == t.chain && e.0 >= ta && e.0 <= tb)
                .map(|e| (e.0, e.1))
                .collect()
        })
        .unwrap_or_default();
    if starts.is_empty() {
        return Vec::new();
    }
    let empty: Vec<i64> = Vec::new();
    let links = ix.links.get(&(t.minus, j1)).unwrap_or(&empty);
    let p = tss_profile(&starts, links, ta, tb);
    let mut acc: Vec<i64> = links.clone();
    acc.dedup();
    let ce = tss_cum_expect(null, ta, &p.at, &acc);
    let l = p.n.len();
    let w = TSS_W.min(l);
    let nwin = l.div_ceil(w);
    let cn = tss_prefix(&p.n);
    let cc = tss_prefix(&p.cap);
    let mut sig: Vec<usize> = Vec::new();
    for i in 0..=(l - w) {
        let o = cn[i + w] - cn[i];
        if o < 1 {
            continue;
        }
        let e = ce[i + w] - ce[i];
        if tss_nb_sf(o, e, null.a) * (nwin as f64) * (fam as f64) < TSS_ALPHA {
            sig.push(i);
        }
    }
    let mut cl: Vec<(usize, usize)> = Vec::new();
    for i in sig {
        match cl.last_mut() {
            Some(last) if i <= last.1 => last.1 = i + w - 1,
            _ => cl.push((i, i + w - 1)),
        }
    }
    let mut vm: Vec<(usize, usize)> = Vec::new();
    for c in cl {
        let Some(&(_, prev_end)) = vm.last() else {
            vm.push(c);
            continue;
        };
        let (lo, hi) = (prev_end + 1, c.0 as i64 - 1);
        let mut valley = false;
        let mut i = lo;
        while (i as i64) <= hi - w as i64 + 1 {
            let o = (cn[i + w] - cn[i]) as f64;
            let e = ce[i + w] - ce[i];
            if o <= e {
                valley = true;
                break;
            }
            i += 1;
        }
        if valley {
            vm.push(c);
        } else if let Some(last) = vm.last_mut() {
            last.1 = c.1;
        }
    }
    vm.into_iter()
        .map(|(s, e)| TssCluster {
            cs: ta + s as i64,
            ce: ta + e as i64,
            mode: ta + tss_mode(&p.n, s, e) as i64,
            n: cn[e + 1] - cn[s],
            capped: cc[e + 1] - cc[s],
        })
        .collect()
}

/// One contig's `--polish-tss` statistics (params.tsv, the log line).
#[derive(Clone, Debug, Default)]
struct TssStats {
    contig: String,
    fitted: bool,
    h: f64,
    a: f64,
    r: Vec<f64>,
    cap_signal: bool,
    pk_capped: u64,
    pk_n: u64,
    bg_capped: u64,
    bg_n: u64,
    multi: usize,
    candidates: usize,
    proven: usize,
    in_scope: usize,
    rescued_ism: usize,
    rescued_frac: usize,
    rescued_ret: usize,
    chains_clustered: usize,
    chains_ge2: usize,
    split_chains: usize,
    split_added: usize,
    /// rescue / split acted on this contig (`tag`, or a library with a cap signal); `false` = the no-cap gate (F1)
    applied: bool,
    /// what rescue / split would have done without the no-cap gate (diagnostic; 0 when applied)
    withheld_rescued: usize,
    withheld_split: usize,
    /// proven and in scope, but no own (exact-chain) start inside the proven window: not protected, not rescued
    proven_no_own_start: usize,
}

/// What `--polish-tss` decided for one contig.
#[derive(Default)]
struct TssOutcome {
    stats: TssStats,
    /// rescued short form -> (the polish step that dropped it, its new oriented 5' end: the most-started position
    /// among its OWN reads in the proven window, else over the scanned region, else its raw 5' end)
    rescued: std::collections::BTreeMap<String, (&'static str, i64)>,
    /// every proven in-scope short form (the `--polish-subchain drop` guard)
    protect: std::collections::BTreeSet<String>,
    /// split chain -> its pieces (oriented 5' end = the cluster's mode, reads); piece 0 is the transcript itself
    split: std::collections::BTreeMap<String, Vec<(i64, u64)>>,
    /// transcript -> its `tss_clusters` value (multi-exon transcripts of the output with >= 1 proven cluster)
    clusters: std::collections::BTreeMap<String, String>,
}

/// Decide `--polish-tss` for one contig: `lines` = the polish INPUT, `drop0`/`sites` = the unprotected polish's drops,
/// `recs` = the contig's evidence, `mode` = tag | rescue | split. Pure (nothing is written).
fn tss_decide(
    contig: &str,
    lines: &[String],
    drop0: &DetHashSet<String>,
    sites: &DetHashMap<String, &'static str>,
    recs: &[rustle::denovo_assemble::TssRead],
    mode: &str,
) -> TssOutcome {
    tss_decide_with(contig, lines, drop0, sites, recs, mode, None)
}

/// [`tss_decide`] with the null optionally given instead of fitted (tests: hand-computable p-values): the proof
/// ([`tss_prove_with`]) followed by the no-cap gate ([`tss_gate`]).
fn tss_decide_with(
    contig: &str,
    lines: &[String],
    drop0: &DetHashSet<String>,
    sites: &DetHashMap<String, &'static str>,
    recs: &[rustle::denovo_assemble::TssRead],
    mode: &str,
    null_given: Option<TssNull>,
) -> TssOutcome {
    tss_gate(
        tss_prove_with(contig, lines, drop0, sites, recs, mode, null_given),
        mode,
    )
}

/// The no-cap gate (tss_review F1; tss_critique A2 "where there is no signal, rescue nothing and say so", B1 "split
/// only when >= 2 clusters are cap-proven"): in a library WITHOUT a cap signal, `rescue` and `split` do nothing — the
/// outcome becomes exactly `tag`'s (the chains' `tss_clusters` only; no rescued form, no split, no drop guard) and
/// the counts they would have had are kept as `withheld_*` for the log and params.tsv.
fn tss_gate(mut out: TssOutcome, mode: &str) -> TssOutcome {
    out.stats.applied = mode == "tag" || out.stats.cap_signal || !out.stats.fitted;
    if out.stats.applied {
        return out;
    }
    out.stats.withheld_rescued = out.rescued.len();
    out.stats.withheld_split = out.split.len();
    for y in out.rescued.keys() {
        out.clusters.remove(y); // a rescued form is not a polished chain: its clusters were added for the rescue
    }
    out.rescued.clear();
    out.split.clear();
    out.protect.clear();
    let st = &mut out.stats;
    st.rescued_ism = 0;
    st.rescued_frac = 0;
    st.rescued_ret = 0;
    st.split_chains = 0;
    st.split_added = 0;
    out
}

/// The `--polish-tss` proof of one contig, WITHOUT the no-cap gate (what rescue / split would do on the NB proof alone
/// where the library has no cap signal). Tests exercise the proof's mechanics through it.
fn tss_prove_with(
    contig: &str,
    lines: &[String],
    drop0: &DetHashSet<String>,
    sites: &DetHashMap<String, &'static str>,
    recs: &[rustle::denovo_assemble::TssRead],
    mode: &str,
    null_given: Option<TssNull>,
) -> TssOutcome {
    use std::collections::BTreeMap;
    let mut out = TssOutcome {
        stats: TssStats {
            contig: contig.to_string(),
            ..Default::default()
        },
        ..Default::default()
    };
    let txs = tss_parse(lines);
    let ix = tss_index(recs);
    let base: Vec<(&String, &TssTx)> = txs
        .iter()
        .filter(|(tid, t)| !t.ochain.is_empty() && !drop0.contains(*tid))
        .collect();
    out.stats.multi = base.len();
    let base_tx: Vec<&TssTx> = base.iter().map(|(_, t)| *t).collect();
    let Some(null) = null_given.or_else(|| tss_fit_null(&base_tx, &ix)) else {
        return out;
    };
    out.stats.fitted = true;
    out.stats.h = null.h;
    out.stats.a = null.a;
    out.stats.r = null.r.clone();
    out.stats.bg_capped = null.bg_capped;
    out.stats.bg_n = null.bg_n;
    let fmt_clusters = |t: &TssTx, cl: &[TssCluster]| -> String {
        cl.iter()
            .map(|c| {
                format!(
                    "{}:{}/{}",
                    if t.minus { -c.mode } else { c.mode },
                    c.capped,
                    c.n
                )
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    // CASE B scan of every polished multi-exon chain (also the library's TSS peaks for the cap test)
    let mut chain_cl: BTreeMap<&String, Vec<TssCluster>> = BTreeMap::new();
    for (tid, t) in base.iter() {
        let cl = tss_chain_clusters(t, &ix, &null, base.len());
        if cl.is_empty() {
            continue;
        }
        out.stats.chains_clustered += 1;
        if cl.len() >= 2 {
            out.stats.chains_ge2 += 1;
        }
        for c in &cl {
            out.stats.pk_capped += c.capped;
            out.stats.pk_n += c.n;
        }
        chain_cl.insert(*tid, cl);
    }
    // CAP SIGNAL: capped reads a majority at the proven clusters and a minority in internal-exon bodies
    let cap = tss_binom_half_sf(out.stats.pk_capped, out.stats.pk_n) < TSS_ALPHA
        && tss_binom_half_cdf(out.stats.bg_capped, out.stats.bg_n) < TSS_ALPHA;
    out.stats.cap_signal = cap;
    // CASE A: y = the 3'-flush chain of a longer x (same gene_id, strand; x adds >= 1 upstream exon)
    let mut by_j: DetHashMap<(&str, bool, (i64, i64)), Vec<(&String, usize)>> =
        DetHashMap::default();
    for (tid, t) in txs.iter() {
        for (i, &j) in t.ochain.iter().enumerate() {
            by_j.entry((t.gene.as_str(), t.minus, j))
                .or_default()
                .push((tid, i));
        }
    }
    let mut cands: Vec<(&String, &String, usize)> = Vec::new();
    for (y, ty) in txs.iter() {
        let Some(&j1) = ty.ochain.first() else {
            continue;
        };
        let mut best: Option<(&String, usize)> = None;
        for &(x, k) in by_j
            .get(&(ty.gene.as_str(), ty.minus, j1))
            .into_iter()
            .flatten()
        {
            let tx = &txs[x];
            if x == y
                || k < 1
                || tx.ochain.len() != k + ty.ochain.len()
                || tx.ochain[k..] != ty.ochain[..]
            {
                continue;
            }
            let better = match best {
                None => true,
                Some((bx, _)) => (tx.reads, x) > (txs[bx].reads, bx),
            };
            if better {
                best = Some((x, k));
            }
        }
        if let Some((x, k)) = best {
            cands.push((y, x, k));
        }
    }
    out.stats.candidates = cands.len();
    let empty: Vec<i64> = Vec::new();
    for &(y, x, k) in &cands {
        let (ty, tx) = (&txs[y], &txs[x]);
        let j1 = ty.ochain[0];
        let (ya, yb) = ty.oex[0];
        let xa = tx.oex[k].0;
        let lo = ya.min(xa);
        let starts: Vec<(i64, bool)> = ix
            .first5
            .get(&(ty.minus, j1))
            .map(|v| v.iter().map(|e| (e.0, e.1)).collect())
            .unwrap_or_default();
        if starts.is_empty() {
            continue;
        }
        let links = ix.links.get(&(ty.minus, j1)).unwrap_or(&empty);
        let p = tss_profile(&starts, links, lo, yb);
        let mut acc: Vec<i64> = links.clone();
        acc.push(xa);
        acc.sort_unstable();
        acc.dedup();
        let ce = tss_cum_expect(&null, lo, &p.at, &acc);
        let l = p.n.len();
        let w = TSS_W.min(l);
        let nwin = l.div_ceil(w);
        let cn = tss_prefix(&p.n);
        let cc = tss_prefix(&p.cap);
        let mut best: Option<(f64, usize)> = None;
        for i in 0..=(l - w) {
            let o = cn[i + w] - cn[i];
            if o == 0 {
                continue;
            }
            if cap && 2 * (cc[i + w] - cc[i]) <= o {
                continue;
            }
            let pv = tss_nb_sf(o, ce[i + w] - ce[i], null.a);
            if best.map_or(true, |b| pv < b.0) {
                best = Some((pv, i));
            }
        }
        let Some((pv, i)) = best else { continue };
        let padj = (pv * nwin as f64).min(1.0);
        if !(padj * (cands.len() as f64) < TSS_ALPHA) {
            continue;
        }
        out.stats.proven += 1;
        // in scope: the proven window lies downstream of x's upstream exon (y differs from x only in its start)
        if lo + i as i64 <= tx.oex[k - 1].1 {
            continue;
        }
        // The proof pools every read whose first junction is J1, so the proven window can hold only other chains'
        // reads. A proven window proves y's TSS only when y has an OWN (exact-chain) start inside it; otherwise y is
        // neither protected nor rescued (tss_review F4, tss2_review G1).
        let mut own = vec![0u64; l];
        if let Some(v) = ix.first5.get(&(ty.minus, j1)) {
            for e in v
                .iter()
                .filter(|e| e.2 == ty.chain && e.0 >= lo && e.0 <= yb)
            {
                own[(e.0 - lo) as usize] += 1;
            }
        }
        if !own[i..i + w].iter().any(|&c| c > 0) {
            out.stats.proven_no_own_start += 1;
            continue;
        }
        out.stats.in_scope += 1;
        out.protect.insert(y.clone());
        if mode == "rescue" || mode == "split" {
            if let Some(&site) = sites.get(y) {
                if drop0.contains(y) && matches!(site, "ism" | "frac" | "ret") {
                    // the 5' end is the most-started own position inside the proven window (ties 5'-most)
                    let m = lo + tss_mode(&own, i, i + w - 1) as i64;
                    out.rescued.insert(y.clone(), (site, m));
                    match site {
                        "ism" => out.stats.rescued_ism += 1,
                        "frac" => out.stats.rescued_frac += 1,
                        _ => out.stats.rescued_ret += 1,
                    }
                }
            }
        }
    }
    // tss_clusters of the output's multi-exon transcripts: the polished chains, plus the rescued ones (their own first
    // exon, before the 5' end moves)
    for (tid, cl) in chain_cl.iter() {
        out.clusters
            .insert((*tid).clone(), fmt_clusters(&txs[*tid], cl));
    }
    for y in out.rescued.keys() {
        let cl = tss_chain_clusters(&txs[y], &ix, &null, base.len());
        if !cl.is_empty() {
            out.clusters.insert(y.clone(), fmt_clusters(&txs[y], &cl));
        }
    }
    // CASE B split: >= 2 proven clusters (each cap-supported where the library has a cap signal)
    if mode == "split" {
        for (tid, cl) in chain_cl.iter() {
            let t = &txs[*tid];
            let kept: Vec<&TssCluster> = cl.iter().filter(|c| !cap || 2 * c.capped > c.n).collect();
            if kept.len() < 2 {
                continue;
            }
            let j1 = t.ochain[0];
            let (ta, tb) = t.oex[0];
            let own: Vec<i64> = ix
                .first5
                .get(&(t.minus, j1))
                .map(|v| {
                    v.iter()
                        .filter(|e| e.2 == t.chain && e.0 >= ta && e.0 <= tb)
                        .map(|e| e.0)
                        .collect()
                })
                .unwrap_or_default();
            let mut pieces: Vec<(i64, u64)> = Vec::with_capacity(kept.len());
            let mut later = 0u64;
            for (j, c) in kept.iter().enumerate() {
                let hi = kept.get(j + 1).map(|n| n.cs).unwrap_or(i64::MAX);
                let r = own.iter().filter(|&&o| o >= c.cs && o < hi).count() as u64;
                if j > 0 {
                    later += r;
                }
                pieces.push((c.mode, r));
            }
            if later >= t.reads {
                continue; // the evidence exceeds the pooled support (a read-home table dropped primaries): keep T whole
            }
            pieces[0].1 = t.reads - later;
            out.stats.split_chains += 1;
            out.stats.split_added += pieces.len() - 1;
            out.split.insert((*tid).clone(), pieces);
        }
    }
    out
}

/// Rewrite one transcript's block of GTF lines: its 5' end (the oriented first exon's start) moves to oriented
/// position `o5` in the transcript line and in its 5'-most exon line; `reads` replaces the `reads` attribute; `rename`
/// replaces the `transcript_id`.
fn tss_rewrite_block(
    block: &[String],
    minus: bool,
    o5: i64,
    reads: Option<u64>,
    rename: Option<(&str, &str)>,
) -> Vec<String> {
    // the 5'-most exon line: the smallest start on `+`, the largest end on `-`
    let mut target: Option<(usize, i64)> = None;
    for (i, l) in block.iter().enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let v: i64 = if minus {
            f[4].parse().unwrap_or(i64::MIN)
        } else {
            -f[3].parse::<i64>().unwrap_or(i64::MAX)
        };
        if target.map_or(true, |(_, b)| v > b) {
            target = Some((i, v));
        }
    }
    let g = if minus { -o5 } else { o5 };
    block
        .iter()
        .enumerate()
        .map(|(i, l)| {
            let mut f: Vec<String> = l.split('\t').map(|x| x.to_string()).collect();
            if f.len() < 9 {
                return l.clone();
            }
            if f[2] == "transcript" || Some(i) == target.map(|t| t.0) {
                if minus {
                    f[4] = g.to_string();
                } else {
                    f[3] = g.to_string();
                }
            }
            if f[2] == "transcript" {
                if let Some(r) = reads {
                    f[8] = tss_set_reads(&f[8], r);
                }
            }
            if let Some((from, to)) = rename {
                f[8] = f[8].replacen(
                    &format!("transcript_id \"{from}\";"),
                    &format!("transcript_id \"{to}\";"),
                    1,
                );
            }
            f.join("\t")
        })
        .collect()
}

/// Replace the value of the `reads` attribute (at an attribute boundary, as `gtf_attr_digits` reads it).
fn tss_set_reads(attrs: &str, reads: u64) -> String {
    let pat = "reads \"";
    let mut from = 0usize;
    while let Some(p) = attrs[from..].find(pat) {
        let at = from + p;
        from = at + 1;
        if at != 0 && !attrs[..at].ends_with("; ") {
            continue;
        }
        let v0 = at + pat.len();
        let Some(len) = attrs[v0..].find('"') else {
            continue;
        };
        return format!("{}{}{}", &attrs[..v0], reads, &attrs[v0 + len..]);
    }
    attrs.to_string()
}

/// Apply a contig's `--polish-tss` outcome to its polished lines (the rescued transcripts are already in them): move
/// each rescued form's 5' end to its proven mode, and emit each split chain as its pieces (the twins right after it).
/// Returns the lines and the (twin -> parent) map.
fn tss_apply(
    lines: Vec<String>,
    out: &TssOutcome,
    txs: &std::collections::BTreeMap<String, TssTx>,
) -> (Vec<String>, Vec<(String, String)>) {
    let mut res: Vec<String> = Vec::with_capacity(lines.len());
    let mut twins: Vec<(String, String)> = Vec::new();
    let tid_of = |l: &str| -> Option<String> {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return None;
        }
        re_attr(f[8], "transcript_id")
    };
    let mut i = 0usize;
    while i < lines.len() {
        let Some(tid) = tid_of(&lines[i]) else {
            res.push(lines[i].clone());
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < lines.len() && tid_of(&lines[j]).as_deref() == Some(tid.as_str()) {
            j += 1;
        }
        let block = &lines[i..j];
        let minus = txs.get(&tid).is_some_and(|t| t.minus);
        if let Some(&(_, o5)) = out.rescued.get(&tid) {
            res.extend(tss_rewrite_block(block, minus, o5, None, None));
        } else if let Some(pieces) = out.split.get(&tid) {
            res.extend(tss_rewrite_block(
                block,
                minus,
                pieces[0].0,
                Some(pieces[0].1),
                None,
            ));
            for (k, &(o5, r)) in pieces.iter().enumerate().skip(1) {
                let name = format!("{tid}_tss{}", k + 1);
                res.extend(tss_rewrite_block(
                    block,
                    minus,
                    o5,
                    Some(r),
                    Some((tid.as_str(), name.as_str())),
                ));
                twins.push((name, tid.clone()));
            }
        } else {
            res.extend(block.iter().cloned());
        }
        i = j;
    }
    (res, twins)
}

/// Write `text` to `path` through `path.tmp` + rename, or remove `path` when `None` (a stale table from an earlier run).
fn write_or_remove(path: &str, text: Option<&str>) -> Result<()> {
    match text {
        Some(t) => {
            std::fs::write(format!("{path}.tmp"), t)?;
            std::fs::rename(format!("{path}.tmp"), path)?;
        }
        None => match std::fs::remove_file(path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => return Err(e.into()),
            _ => {}
        },
    }
    Ok(())
}

/// `--polish-tss-end median` (register 1487, PREREG ASSEMBLY ENDS E3): on one contig's final lines, move the 5' end of every
/// multi-exon transcript not in `skip` (the forms `--polish-tss` rescued or split, already at a proven mode) to the lower median
/// of its OWN starts: the deduplicated primary spliced records with the transcript's exact intron chain whose oriented 5' end
/// lies inside its oriented first exon. Needs >= 2 own starts; nothing else in the block changes. Returns (lines, moved).
fn tss_end_median(
    lines: &[String],
    recs: &[rustle::denovo_assemble::TssRead],
    skip: &DetHashSet<String>,
) -> (Vec<String>, usize) {
    let txs = tss_parse(lines);
    let mut starts: DetHashMap<(bool, u64), Vec<i64>> = DetHashMap::default();
    for r in recs {
        if !r.oin.is_empty() {
            starts.entry((r.minus, r.chain)).or_default().push(r.o5);
        }
    }
    let mut new5: DetHashMap<String, i64> = DetHashMap::default();
    for (tid, t) in txs.iter() {
        if t.ochain.is_empty() || skip.contains(tid) {
            continue;
        }
        let (_, first_end) = t.oex[0];
        let mut v: Vec<i64> = starts
            .get(&(t.minus, t.chain))
            .map(|v| v.iter().copied().filter(|&o| o >= t.oex[0].0 && o <= first_end).collect())
            .unwrap_or_default();
        if v.len() < 2 {
            continue;
        }
        v.sort_unstable();
        let m = v[(v.len() - 1) / 2];
        if m != t.oex[0].0 {
            new5.insert(tid.clone(), m);
        }
    }
    let tid_of = |l: &str| -> Option<String> {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return None;
        }
        re_attr(f[8], "transcript_id")
    };
    let mut res: Vec<String> = Vec::with_capacity(lines.len());
    let mut i = 0usize;
    while i < lines.len() {
        let Some(tid) = tid_of(&lines[i]) else {
            res.push(lines[i].clone());
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < lines.len() && tid_of(&lines[j]).as_deref() == Some(tid.as_str()) {
            j += 1;
        }
        match (new5.get(&tid), txs.get(&tid)) {
            (Some(&o5), Some(t)) => res.extend(tss_rewrite_block(&lines[i..j], t.minus, o5, None, None)),
            _ => res.extend(lines[i..j].iter().cloned()),
        }
        i = j;
    }
    let moved = new5.len();
    (res, moved)
}

/// The `--polish-tss` attributes of every transcript of one contig's outcome (tss_clusters; tss_rescued; tss_split).
fn tss_attr_strings(out: &TssOutcome) -> std::collections::BTreeMap<String, String> {
    let mut m: std::collections::BTreeMap<String, String> = std::collections::BTreeMap::new();
    for (tid, v) in &out.clusters {
        m.insert(tid.clone(), format!(" tss_clusters \"{v}\";"));
    }
    for (tid, (site, _)) in &out.rescued {
        m.entry(tid.clone())
            .or_default()
            .push_str(&format!(" tss_rescued \"{site}\";"));
    }
    for (tid, pieces) in &out.split {
        let base = m.get(tid).cloned().unwrap_or_default();
        let k = pieces.len();
        for j in 0..k {
            let name = if j == 0 {
                tid.clone()
            } else {
                format!("{tid}_tss{}", j + 1)
            };
            m.insert(name, format!("{base} tss_split \"{}/{k}\";", j + 1));
        }
    }
    m
}

/// One contig's `--polish-tss` lines from its polish INPUT `part`: (the lines emitted = the unprotected polish's survivors
/// plus the rescued forms, rewritten per `out`; the unprotected polish's lines; split twin -> its chain).
#[allow(clippy::type_complexity)]
fn tss_emit(
    part: &[String],
    drop0: &DetHashSet<String>,
    out: &TssOutcome,
) -> (Vec<String>, Vec<String>, Vec<(String, String)>) {
    let mut off = part.to_vec();
    retain_transcripts(&mut off, drop0);
    let mut keep_drop = drop0.clone();
    for y in out.rescued.keys() {
        keep_drop.remove(y);
    }
    let mut on = part.to_vec();
    retain_transcripts(&mut on, &keep_drop);
    let (on, twins) = tss_apply(on, out, &tss_parse(part));
    (on, off, twins)
}

/// `--polish-subchain` under `--polish-tss rescue|split` (flags decided on the final set, so a split piece has its own
/// flag): `drop` spares the proven short forms (`protect`); `tag` is structural. Returns how many flags were spared.
fn tss_subchain_guard(
    flags: &mut std::collections::BTreeMap<String, (String, &'static str)>,
    protect: &DetHashSet<String>,
    drop: bool,
) -> usize {
    let before = flags.len();
    if drop {
        flags.retain(|y, _| !protect.contains(y));
    }
    before - flags.len()
}

/// Append each transcript line's `--polish-tss` attributes (after TPM and any sub-chain tag: the last attributes).
fn tss_tag(lines: &mut [String], attrs: &DetHashMap<String, String>) {
    if attrs.is_empty() {
        return;
    }
    for line in lines.iter_mut() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 || f[2] != "transcript" {
            continue;
        }
        let Some(t) = re_attr(f[8], "transcript_id") else {
            continue;
        };
        if let Some(a) = attrs.get(&t) {
            line.push_str(a);
        }
    }
}

// ============================================================================================ --polish-tes
// The read + genome proven TES (`--polish-tes`, docs in the flag's help; design tesfus_design.md §1, measurements
// tesfus_measure.md §2). It reads the FINAL lines of one contig (after `--polish-tss`), the contig's end evidence (the
// same `TssEvidence`, its `o3`) and the contig's sequence. Coordinates are ORIENTED as in `--polish-tss`.

/// The canonical poly(A) signals (Proudfoot 2011; Beaudoing et al. 2000). Canonical-only was chosen label-free
/// (tesfus_measure §2.1: at internal-exon 3' piles the pair occurs .056 / .125 / .079 vs .211 / .250 / .247 for any of
/// the 16 hexamers).
const TES_PAS: [&[u8; 6]; 2] = [b"AATAAA", b"ATTAAA"];
/// The PAS window: the hexamer lies wholly inside oriented [c - 35, c - 10] of the cleavage position c.
const TES_PAS_FAR: i64 = 35;
const TES_PAS_NEAR: i64 = 10;
/// Internal priming: >= 60% A in the 20 bp downstream of c, or an A6 run there (r1064's instrument).
const TES_PRIME_BP: i64 = 20;
const TES_PRIME_FRAC: f64 = 0.6;
/// A 3' cluster needs >= 2 deduplicated primaries (the pass-1 floor), and single linkage joins ends <= W apart.
const TES_MIN_READS: usize = 2;

/// The oriented (5'->3') sequence of the oriented inclusive 1-based interval [olo, ohi] (clipped at the contig ends;
/// `-` = the reverse complement). A port of tesfus_measure `teslib.Genome.oseq`.
fn tes_oseq(seq: &[u8], minus: bool, olo: i64, ohi: i64) -> Vec<u8> {
    let (a, b) = if minus { (-ohi, -olo) } else { (olo, ohi) };
    let len = seq.len() as i64;
    let i = (a - 1).max(0).min(len);
    let j = b.max(0).min(len);
    if i >= j {
        return Vec::new();
    }
    let s = &seq[i as usize..j as usize];
    if minus {
        s.iter()
            .rev()
            .map(|&c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                b'a' => b't',
                b'c' => b'g',
                b'g' => b'c',
                b't' => b'a',
                x => x,
            })
            .collect()
    } else {
        s.to_vec()
    }
}

/// A canonical PAS wholly inside oriented [c - 35, c - 10] (c = the last transcribed base, oriented).
fn tes_pas(seq: &[u8], minus: bool, c: i64) -> bool {
    let w = tes_oseq(seq, minus, c - TES_PAS_FAR, c - TES_PAS_NEAR);
    w.windows(6).any(|h| TES_PAS.iter().any(|p| h == &p[..]))
}

/// The internal-priming signature at oriented c: >= 60% A in the 20 bp downstream, or an A6 run there (none when the
/// contig ends at c).
fn tes_primed(seq: &[u8], minus: bool, c: i64) -> bool {
    let d = tes_oseq(seq, minus, c + 1, c + TES_PRIME_BP);
    if d.is_empty() {
        return false;
    }
    let a = d.iter().filter(|&&b| b == b'A').count();
    a as f64 >= TES_PRIME_FRAC * d.len() as f64 || d.windows(6).any(|h| h == b"AAAAAA")
}

/// One 3' cluster of a transcript's own ends: (mode, reads, PAS-proven).
#[derive(Clone, Debug, PartialEq)]
struct TesCluster {
    mode: i64,
    n: usize,
    proven: bool,
}

/// Single-linkage clusters of sorted oriented 3' ends (a gap > W starts a new one) with >= `TES_MIN_READS` ends; the
/// mode is the most-ended position, ties to the 3'-most.
fn tes_clusters(ends: &[i64], seq: &[u8], minus: bool) -> Vec<TesCluster> {
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < ends.len() {
        let mut j = i + 1;
        while j < ends.len() && ends[j] - ends[j - 1] <= TSS_W as i64 {
            j += 1;
        }
        if j - i >= TES_MIN_READS {
            let (mut mode, mut best, mut k) = (ends[i], 0usize, i);
            while k < j {
                let mut e = k + 1;
                while e < j && ends[e] == ends[k] {
                    e += 1;
                }
                if e - k >= best {
                    best = e - k;
                    mode = ends[k];
                }
                k = e;
            }
            let proven = tes_pas(seq, minus, mode) && !tes_primed(seq, minus, mode);
            out.push(TesCluster {
                mode,
                n: j - i,
                proven,
            });
        }
        i = j;
    }
    out
}

/// `--polish-tes-extend`'s reach: the farthest a 3' end may move (oriented bp), and how far upstream of a transcript's end
/// an unspliced read may start and still be searched (no unspliced HiFi read is longer).
const TES_EXT_MAX: i64 = 20_000;
const TES_EXT_READ_MAX: i64 = 50_000;

/// `--polish-tes-extend on` (register 1488, PREREG ASSEMBLY ENDS E4) on one contig's final lines: every multi-exon transcript's
/// oriented 3' end E moves to the most distal PAS-proven cluster mode M of the unspliced records on its strand with
/// E < M <= E + 20 kb, when every base of (E, M] is covered by >= 2 of those records and (E, M] overlaps no exon of another
/// gene_id on the strand. `unsp` = (minus, oriented 5' end, oriented 3' end), deduplicated. Returns (lines, moved).
/// Returns the rewritten lines and, per moved transcript, `(minus, new oriented 3' end)` (so `--polish-tes` tags can follow).
fn tes_extend(lines: &[String], unsp: &[(bool, i64, i64)], seq: &[u8]) -> (Vec<String>, DetHashMap<String, (bool, i64)>) {
    let txs = tss_parse(lines);
    let mut by_strand: [Vec<(i64, i64)>; 2] = [Vec::new(), Vec::new()];
    for &(minus, o5, o3) in unsp {
        if o3 >= o5 {
            by_strand[usize::from(minus)].push((o5, o3));
        }
    }
    for v in by_strand.iter_mut() {
        v.sort_unstable();
    }
    // oriented exons of every transcript, per strand, with their gene
    let mut exons: [Vec<(i64, i64, &str)>; 2] = [Vec::new(), Vec::new()];
    for t in txs.values() {
        for &(a, b) in &t.oex {
            exons[usize::from(t.minus)].push((a, b, t.gene.as_str()));
        }
    }
    let mut new3: DetHashMap<String, i64> = DetHashMap::default();
    for (tid, t) in txs.iter() {
        if t.ochain.is_empty() {
            continue;
        }
        let e = t.oex[t.oex.len() - 1].1;
        let reads = &by_strand[usize::from(t.minus)];
        let lo = reads.partition_point(|r| r.0 < e - TES_EXT_READ_MAX);
        let hi = reads.partition_point(|r| r.0 <= e + TES_EXT_MAX);
        let near: Vec<(i64, i64)> = reads[lo..hi].iter().copied().filter(|r| r.1 > e).collect();
        if near.len() < 2 {
            continue;
        }
        let mut ends: Vec<i64> = near.iter().map(|r| r.1).filter(|&o| o <= e + TES_EXT_MAX).collect();
        ends.sort_unstable();
        let mut cands: Vec<i64> = tes_clusters(&ends, seq, t.minus)
            .into_iter()
            .filter(|c| c.proven && c.mode > e)
            .map(|c| c.mode)
            .collect();
        cands.sort_unstable_by(|a, b| b.cmp(a));
        let foreign = |m: i64| {
            exons[usize::from(t.minus)]
                .iter()
                .any(|&(a, b, g)| g != t.gene && a <= m && b > e)
        };
        for m in cands {
            // coverage over (e, m]: a difference array on the offsets 1..=m-e
            let n = (m - e) as usize;
            let mut d = vec![0i32; n + 2];
            for &(a, b) in &near {
                let s = (a.max(e + 1) - e) as usize;
                let t_ = (b.min(m) - e) as usize;
                if s <= t_ && s >= 1 {
                    d[s] += 1;
                    d[t_ + 1] -= 1;
                }
            }
            let mut c = 0i32;
            let covered = (1..=n).all(|i| {
                c += d[i];
                c >= 2
            });
            if covered && !foreign(m) {
                new3.insert(tid.clone(), m);
                break;
            }
        }
    }
    let tid_of = |l: &str| -> Option<String> {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return None;
        }
        re_attr(f[8], "transcript_id")
    };
    let mut res: Vec<String> = Vec::with_capacity(lines.len());
    let mut i = 0usize;
    while i < lines.len() {
        let Some(tid) = tid_of(&lines[i]) else {
            res.push(lines[i].clone());
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < lines.len() && tid_of(&lines[j]).as_deref() == Some(tid.as_str()) {
            j += 1;
        }
        match (new3.get(&tid), txs.get(&tid)) {
            (Some(&o3), Some(t)) => res.extend(tes_rewrite_block(&lines[i..j], t.minus, o3)),
            _ => res.extend(lines[i..j].iter().cloned()),
        }
        i = j;
    }
    let moved = new3.into_iter().filter_map(|(k, m)| txs.get(&k).map(|t| (k, (t.minus, m)))).collect();
    (res, moved)
}

/// `--mono-model cluster`'s constants (register 1489): end window and read floor of a single-exon cluster.
const MONO_W: i64 = 50;
const MONO_MIN_READS: usize = 3;
/// `RUSTLE_MONO_RULE=keep`: an existing single-exon model this long or longer is never kept (the span-chained blobs).
const MONO_KEEP_MAX_BP: i64 = 20_000;

/// `--mono-model cluster` (register 1489, PREREG ASSEMBLY ENDS E5) on one contig's final lines: remove every single-exon
/// transcript; cluster the deduplicated primary unspliced records `unsp` (minus, oriented 5', oriented 3') per strand,
/// greedily in (start, end) order (an unused record seeds; every unused record starting within MONO_W bp after the seed's
/// start with its end within MONO_W bp of the seed's end joins); a cluster of >= MONO_MIN_READS gives the model [lower median
/// start, lower median end], dropped when it overlaps an exon of a multi-exon transcript on its strand, when its 3' end is
/// internally primed or carries no canonical PAS (`--polish-tes`'s tests). Returns (lines, (removed, emitted)).
fn mono_models(lines: &[String], unsp: &[(bool, i64, i64)], seq: &[u8], chrom: &str) -> (Vec<String>, (usize, usize)) {
    mono_models_rule(lines, unsp, seq, chrom, &std::env::var("RUSTLE_MONO_RULE").unwrap_or_default())
}

/// `mono_models` under an explicit RUSTLE_MONO_RULE value ("" = the r1489 rule).
fn mono_models_rule(lines: &[String], unsp: &[(bool, i64, i64)], seq: &[u8], chrom: &str, rule: &str) -> (Vec<String>, (usize, usize)) {
    let txs = tss_parse(lines);
    let single: DetHashSet<String> = txs.iter().filter(|(_, t)| t.oex.len() == 1).map(|(k, _)| k.clone()).collect();
    // genomic exons of the multi-exon transcripts, per strand
    let mut multi: [Vec<(i64, i64)>; 2] = [Vec::new(), Vec::new()];
    for t in txs.values().filter(|t| t.oex.len() > 1) {
        for &(a, b) in &t.oex {
            multi[usize::from(t.minus)].push(if t.minus { (-b, -a) } else { (a, b) });
        }
    }
    // RUSTLE_MONO_RULE (register 1626, experimental; unset = the r1489 rule, byte-identical): comma list of
    //   keep   an existing single-exon model with < MONO_MIN_READS primary unspliced records on its strand and a span
    //          < MONO_KEEP_MAX_BP stays (it was built from other evidence; the clusters have nothing to say about it)
    //   pas    a cluster needs no canonical PAS (still dropped when internally primed)
    //   either a cluster is dropped only when it is BOTH internally primed and without a canonical PAS
    //   ends3  clusters are formed on the 3' end alone; the 5' end is the 5'-most start that max(2, 10%) of the reads reach
    let has = |k: &str| rule.split(',').any(|x| x == k);
    let single: DetHashSet<String> = if has("keep") {
        single
            .into_iter()
            .filter(|k| {
                let t = &txs[k];
                let (a, b) = if t.minus { (-t.oex[0].1, -t.oex[0].0) } else { t.oex[0] };
                let n = unsp
                    .iter()
                    .filter(|r| r.0 == t.minus)
                    .filter(|&&(m, o5, o3)| {
                        let (x, y) = if m { (-o3, -o5) } else { (o5, o3) };
                        x <= b && y >= a
                    })
                    .count();
                n >= MONO_MIN_READS || b - a >= MONO_KEEP_MAX_BP
            })
            .collect()
    } else {
        single
    };
    let mut res: Vec<String> = Vec::new(); // the cluster models
    let mut made: [Vec<(i64, i64)>; 2] = [Vec::new(), Vec::new()];
    let mut emitted = 0usize;
    let mut ids_seen: DetHashMap<String, usize> = DetHashMap::default();
    for minus in [false, true] {
        let mut v: Vec<(i64, i64)> = unsp
            .iter()
            .filter(|r| r.0 == minus)
            .map(|&(_, o5, o3)| if minus { (-o3, -o5) } else { (o5, o3) })
            .collect();
        let ends3 = has("ends3");
        let k3 = |m: &(i64, i64)| if minus { m.0 } else { m.1 }; // genomic 3' end
        if ends3 {
            v.sort_unstable_by_key(|m| (k3(m), m.0, m.1));
        } else {
            v.sort_unstable();
        }
        let mut used = vec![false; v.len()];
        let strand = if minus { "-" } else { "+" };
        for i in 0..v.len() {
            if used[i] {
                continue;
            }
            let (a, b) = v[i];
            let mut members: Vec<(i64, i64)> = Vec::new();
            let mut j = i;
            if ends3 {
                while j < v.len() && k3(&v[j]) <= k3(&v[i]) + MONO_W {
                    if !used[j] {
                        used[j] = true;
                        members.push(v[j]);
                    }
                    j += 1;
                }
            } else {
                while j < v.len() && v[j].0 <= a + MONO_W {
                    if !used[j] && (v[j].1 - b).abs() <= MONO_W {
                        used[j] = true;
                        members.push(v[j]);
                    }
                    j += 1;
                }
            }
            if members.len() < MONO_MIN_READS {
                continue;
            }
            let mut st: Vec<i64> = members.iter().map(|m| m.0).collect();
            let mut en: Vec<i64> = members.iter().map(|m| m.1).collect();
            st.sort_unstable();
            en.sort_unstable();
            let (mut ms, mut me) = (st[(st.len() - 1) / 2], en[(en.len() - 1) / 2]);
            if ends3 {
                let r = (members.len() / 10).max(1); // the 5' end that r + 1 reads reach
                if minus {
                    me = en[en.len() - 1 - r];
                } else {
                    ms = st[r];
                }
            }
            let o3 = if minus { -ms } else { me };
            // RUSTLE_MONO_DUMP=FILE (diagnostic, register 1626): every cluster with the verdict of each filter; no effect on output
            if let Ok(path) = std::env::var("RUSTLE_MONO_DUMP") {
                use std::io::Write;
                let over = multi[usize::from(minus)].iter().any(|&(x, y)| x <= me && y >= ms);
                let over_any = multi.iter().flatten().any(|&(x, y)| x <= me && y >= ms);
                let line = format!(
                    "{chrom}\t{ms}\t{me}\t{strand}\t{}\t{}\t{}\t{}\t{}\n",
                    members.len(),
                    u8::from(over),
                    u8::from(over_any),
                    u8::from(ms <= me && tes_primed(seq, minus, o3)),
                    u8::from(ms <= me && tes_pas(seq, minus, o3))
                );
                if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&path) {
                    let _ = f.write_all(line.as_bytes());
                }
            }
            if ms > me || multi[usize::from(minus)].iter().any(|&(x, y)| x <= me && y >= ms) {
                continue;
            }
            let (primed, pas) = (tes_primed(seq, minus, o3), tes_pas(seq, minus, o3));
            let drop = if has("either") { primed && !pas } else if has("pas") { primed } else { primed || !pas };
            if drop {
                continue;
            }
            let base_id = format!("MONO_{chrom}_{strand}_{ms}_{me}");
            let k = ids_seen.entry(base_id.clone()).or_insert(0usize);
            *k += 1;
            let id = if *k == 1 { base_id } else { format!("{base_id}_{k}") };
            let at = format!("gene_id \"{id}\"; transcript_id \"{id}.1\";");
            res.push(format!(
                "{chrom}\trustle\ttranscript\t{ms}\t{me}\t.\t{strand}\t.\t{at} reads \"{}\"; mono_model \"cluster\";",
                members.len()
            ));
            res.push(format!("{chrom}\trustle\texon\t{ms}\t{me}\t.\t{strand}\t.\t{at} exon_number \"1\";"));
            made[usize::from(minus)].push((ms, me));
            emitted += 1;
        }
    }
    //   fallback (Amendment 1) an existing single-exon model < MONO_KEEP_MAX_BP is removed only when a cluster model is
    //          emitted over it on its strand
    let single: DetHashSet<String> = if has("fallback") {
        single
            .into_iter()
            .filter(|k| {
                let t = &txs[k];
                let (a, b) = if t.minus { (-t.oex[0].1, -t.oex[0].0) } else { t.oex[0] };
                b - a >= MONO_KEEP_MAX_BP || made[usize::from(t.minus)].iter().any(|&(x, y)| x <= b && y >= a)
            })
            .collect()
    } else {
        single
    };
    let mut out: Vec<String> = lines
        .iter()
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            !(f.len() > 8 && re_attr(f[8], "transcript_id").is_some_and(|t| single.contains(&t)))
        })
        .cloned()
        .collect();
    out.extend(res);
    (out, (single.len(), emitted))
}

/// One contig's `--polish-tes` statistics (params.tsv, the log line). `end_pas` / `end_primed` are of the emitted 3'
/// ends BEFORE any move.
#[derive(Clone, Debug, Default)]
struct TesStats {
    multi: usize,
    with_cluster: usize,
    with_proven: usize,
    ge2_proven: usize,
    end_pas: usize,
    end_primed: usize,
    moved: usize,
}

/// What `--polish-tes` decided for one contig.
#[derive(Default)]
struct TesOutcome {
    stats: TesStats,
    /// transcript -> its new oriented 3' end (`pas-end` only)
    moved: std::collections::BTreeMap<String, i64>,
    /// transcript -> its `tes_*` attributes (every multi-exon transcript)
    attrs: std::collections::BTreeMap<String, String>,
}

/// Decide `--polish-tes` for one contig: `lines` = its final transcripts (one contig), `recs` = its end evidence, `seq` = its
/// sequence (uppercase), `mode` = tag | pas-end. Pure (nothing is written).
fn tes_decide(
    lines: &[String],
    recs: &[rustle::denovo_assemble::TssRead],
    seq: &[u8],
    mode: &str,
) -> TesOutcome {
    let mut out = TesOutcome::default();
    let txs = tss_parse(lines);
    let mut exact: DetHashMap<(bool, u64), Vec<i64>> = DetHashMap::default();
    for r in recs {
        exact.entry((r.minus, r.chain)).or_default().push(r.o3);
    }
    let yn = |b: bool| if b { "yes" } else { "no" };
    for (tid, t) in txs.iter() {
        if t.ochain.is_empty() {
            continue;
        }
        let (la, lb) = t.oex[t.oex.len() - 1];
        let mut ends: Vec<i64> = exact
            .get(&(t.minus, t.chain))
            .map(|v| v.iter().copied().filter(|&o| o >= la && o <= lb).collect())
            .unwrap_or_default();
        ends.sort_unstable();
        let cl = tes_clusters(&ends, seq, t.minus);
        let n_proven = cl.iter().filter(|c| c.proven).count();
        let (mut pas, mut primed) = (tes_pas(seq, t.minus, lb), tes_primed(seq, t.minus, lb));
        let st = &mut out.stats;
        st.multi += 1;
        st.with_cluster += usize::from(!cl.is_empty());
        st.with_proven += usize::from(n_proven > 0);
        st.ge2_proven += usize::from(n_proven >= 2);
        st.end_pas += usize::from(pas);
        st.end_primed += usize::from(primed);
        let mut moved_from: Option<i64> = None;
        if mode == "pas-end" && primed {
            if let Some(new) = cl.iter().filter(|c| c.proven).map(|c| c.mode).max() {
                moved_from = Some(if t.minus { -lb } else { lb });
                out.moved.insert(tid.clone(), new);
                st.moved += 1;
                pas = tes_pas(seq, t.minus, new);
                primed = tes_primed(seq, t.minus, new);
            }
        }
        let mut a = format!(
            " tes_clusters \"{n_proven}\"; tes_pas \"{}\"; tes_primed \"{}\";",
            yn(pas),
            yn(primed)
        );
        if let Some(g) = moved_from {
            a.push_str(&format!(" tes_end_moved_from \"{g}\";"));
        }
        out.attrs.insert(tid.clone(), a);
    }
    out
}

/// Move one transcript block's 3' end (the oriented last exon's end) to oriented `o3`: the transcript line and the
/// 3'-most exon line (the largest end on `+`, the smallest start on `-`).
fn tes_rewrite_block(block: &[String], minus: bool, o3: i64) -> Vec<String> {
    let mut target: Option<(usize, i64)> = None;
    for (i, l) in block.iter().enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let v: i64 = if minus {
            -f[3].parse::<i64>().unwrap_or(i64::MAX)
        } else {
            f[4].parse().unwrap_or(i64::MIN)
        };
        if target.map_or(true, |(_, b)| v > b) {
            target = Some((i, v));
        }
    }
    let g = if minus { -o3 } else { o3 };
    block
        .iter()
        .enumerate()
        .map(|(i, l)| {
            let mut f: Vec<String> = l.split('\t').map(|x| x.to_string()).collect();
            if f.len() < 9 {
                return l.clone();
            }
            if f[2] == "transcript" || Some(i) == target.map(|t| t.0) {
                if minus {
                    f[3] = g.to_string();
                } else {
                    f[4] = g.to_string();
                }
            }
            f.join("\t")
        })
        .collect()
}

/// Apply a contig's `--polish-tes` outcome: move each `moved` transcript's 3' end.
fn tes_apply(lines: Vec<String>, out: &TesOutcome) -> Vec<String> {
    if out.moved.is_empty() {
        return lines;
    }
    let tid_of = |l: &str| -> Option<String> {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return None;
        }
        re_attr(f[8], "transcript_id")
    };
    let mut res: Vec<String> = Vec::with_capacity(lines.len());
    let mut i = 0usize;
    while i < lines.len() {
        let Some(tid) = tid_of(&lines[i]) else {
            res.push(lines[i].clone());
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < lines.len() && tid_of(&lines[j]).as_deref() == Some(tid.as_str()) {
            j += 1;
        }
        let block = &lines[i..j];
        match out.moved.get(&tid) {
            Some(&o3) => {
                let minus = block.iter().any(|l| l.split('\t').nth(6) == Some("-"));
                res.extend(tes_rewrite_block(block, minus, o3));
            }
            None => res.extend(block.iter().cloned()),
        }
        i = j;
    }
    res
}

/// `--bridge-regroup`'s effective arm. Unset = `f1v2` where it can run (`--assemble-only` without `--families`; the
/// default since 2026-09-29) and off elsewhere. An explicit arm is refused where it cannot run, and any arm, default
/// included, is refused with `--gtf-regroup`, whose split it contains: `--bridge-regroup off --gtf-regroup` is RG3.
fn resolve_bridge_mode(args: &Args) -> Result<Option<rustle::bridge_regroup::Mode>> {
    use rustle::bridge_regroup::Mode;
    let can_run = args.assemble_only && args.families.is_none();
    let (mode, label) = match args.bridge_regroup.as_deref() {
        Some(arm) => (Mode::parse(arm)?, ""),
        None => (
            if can_run { Some(Mode::F1v2) } else { None },
            " (the default)",
        ),
    };
    if let Some(m) = mode {
        anyhow::ensure!(
            can_run,
            "--bridge-regroup {} regroups the --assemble-only GTF: set it with --assemble-only and without --families",
            m.as_str()
        );
        anyhow::ensure!(
            !args.gtf_regroup,
            "--bridge-regroup {}{label} already splits every gene_id as --gtf-regroup does (without a bridge its names \
             are RG3's): pass one of them, or --bridge-regroup off with --gtf-regroup",
            m.as_str()
        );
    }
    Ok(mode)
}

/// `--bridge-units-list`: read now, before any read is touched, and only where the arm that uses it runs.
fn resolve_bridge_units_list(
    args: &Args,
    mode: Option<rustle::bridge_regroup::Mode>,
) -> Result<Option<rustle::bridge_regroup::UnitsList>> {
    use rustle::bridge_regroup::{Mode, UnitsList};
    let Some(path) = args.bridge_units_list.as_deref() else {
        return Ok(None);
    };
    anyhow::ensure!(
        mode == Some(Mode::F1Units),
        "--bridge-units-list names the units of --bridge-regroup f1units: pass --bridge-regroup f1units with it"
    );
    Ok(Some(UnitsList::read(path)?))
}

fn main() -> Result<()> {
    let mut args = Args::parse();
    // Bound rayon's GLOBAL pool to --threads (the locus collapse's POA alignments use `par_iter`; the
    // `--region-threads` path installs its own scoped pool and is unaffected). Output-neutral.
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.max(1))
        .build_global()
        .ok();
    // spec 2026-10-12-population-fixed-psvs (final review R30): the population flag guards, from the arguments alone,
    // before any file or BAM is read
    population_guards(&args)?;
    if args.no_polish_mono_primed {
        args.polish_mono_primed = false;
    }
    // §6p6: --assemble-only IS the assembly product, so it implies --gtf. Setting it here means every
    // existing `if args.gtf` gate fires unchanged rather than each one needing a second condition.
    if args.assemble_only {
        args.gtf = true;
        // §6r8: assembly never reads a read's bases or qualities (only its CIGAR/introns), and O2 — the
        // only consumer — is skipped in this mode. Dropping them at parse time is where the memory is:
        // peak RSS was 8.4-11.8 GB for one chromosome, which capped concurrency at 2 and OOM-killed 4.
        rustle::denovo_assemble::SKIP_READ_SEQUENCE
            .store(true, std::sync::atomic::Ordering::Relaxed);
        eprintln!(
            "[copy_assign] ASSEMBLE-ONLY: family detection, homology refinement and copy assignment are \
             SKIPPED; running loci + isoform assembly only. `<out>.families.tsv`/`.assignments.tsv` will be \
             empty by construction."
        );
        // §6za: the transcript product uses strict canonical junctions by default; the family paths are
        // untouched because this runs only under --assemble-only, and an explicit env value wins.
        match args.assembly_junctions.as_str() {
            "strict" => {
                if std::env::var_os("RUSTLE_JUNCTION_MAJORITY").is_none() {
                    std::env::set_var("RUSTLE_JUNCTION_MAJORITY", "0");
                }
            }
            "majority" => {}
            other => {
                anyhow::bail!("--assembly-junctions must be `strict` or `majority`, got `{other}`")
            }
        }
        eprintln!(
            "[copy_assign] ASSEMBLE-ONLY junctions: {} (RUSTLE_JUNCTION_MAJORITY={})",
            args.assembly_junctions,
            std::env::var("RUSTLE_JUNCTION_MAJORITY").unwrap_or_else(|_| "unset (majority)".into())
        );
    }
    // `--polish-tss` acts inside the assembly polish of the emitted GTF: refuse a run where it could only do nothing
    if args.polish_tss != "off" {
        anyhow::ensure!(
            args.gtf && args.assembly_polish != "none",
            "--polish-tss {} needs the assembled GTF (--gtf or --assemble-only) and --assembly-polish mono|full",
            args.polish_tss
        );
    }
    if args.mono_model != "off" {
        anyhow::ensure!(
            args.polish_tss != "off",
            "--mono-model {} reads the --polish-tss evidence pass: pass --polish-tss tag|rescue|split",
            args.mono_model
        );
    }
    if args.polish_tes_extend != "off" {
        anyhow::ensure!(
            args.polish_tss != "off",
            "--polish-tes-extend {} reads the --polish-tss evidence pass: pass --polish-tss tag|rescue|split",
            args.polish_tes_extend
        );
    }
    if args.polish_tss_end != "off" {
        anyhow::ensure!(
            args.polish_tss != "off",
            "--polish-tss-end {} reads the --polish-tss evidence: pass --polish-tss tag|rescue|split",
            args.polish_tss_end
        );
    }
    if args.polish_tes != "off" {
        anyhow::ensure!(
            args.gtf && args.assembly_polish != "none",
            "--polish-tes {} needs the assembled GTF (--gtf or --assemble-only) and --assembly-polish mono|full",
            args.polish_tes
        );
    }
    anyhow::ensure!(
        args.polish_reasons.is_none() || (args.gtf && args.assembly_polish != "none"),
        "--polish-reasons needs the assembled GTF (--gtf or --assemble-only) and --assembly-polish mono|full"
    );
    if args.polish_junction_ratio != 0.0 {
        anyhow::ensure!(
            args.polish_junction_ratio >= 1.0 && args.gtf && args.assembly_polish != "none",
            "--polish-junction-ratio {} must be >= 1 and needs the assembled GTF (--gtf or --assemble-only) and --assembly-polish mono|full",
            args.polish_junction_ratio
        );
    }
    if args.polish_junction_snap != "off" {
        anyhow::ensure!(
            args.gtf && args.assembly_polish != "none",
            "--polish-junction-snap {} needs the assembled GTF (--gtf or --assemble-only) and --assembly-polish mono|full",
            args.polish_junction_snap
        );
        if args.polish_junction_snap == "reads" {
            anyhow::ensure!(
                std::path::Path::new(&format!("{}.bai", args.bam)).exists(),
                "--polish-junction-snap reads re-reads the near-pair reads through the BAM index: {}.bai is missing",
                args.bam
            );
        }
    }
    // `--gtf-regroup` rewrites gene_id on the emitted GTF: refuse a run where it could only do nothing
    if args.gtf_regroup {
        anyhow::ensure!(
            args.gtf,
            "--gtf-regroup needs the assembled GTF (--gtf or --assemble-only)"
        );
    }
    // `--bridge-regroup` reads its own evidence in the --assemble-only pass-1 reader and rewrites the emitted GTF;
    // unset = f1v2 where it can run (the default since 2026-09-29), off elsewhere
    let bridge_mode = resolve_bridge_mode(&args)?;
    let bridge_list = resolve_bridge_units_list(&args, bridge_mode)?;
    // F1's read evidence is read unless a units list names the cuts
    let bridge_evidence_on = bridge_mode.is_some() && bridge_list.is_none();
    // RUSTLE_READTHROUGH_JUNCTIONS (docs/archive/2026-09/PREREG_readthrough_ends_representatives_2026-09-25.md): parsed before any
    // read is touched, so a mistyped arm fails in the first second instead of running as the base arm.
    let rt_switch = rustle::denovo_assemble::ReadthroughSwitch::from_env()?;
    let rt_rule = rt_switch.as_ref().map(|s| s.rule);
    if let Some(rule) = rt_rule {
        anyhow::ensure!(
            args.assemble_only,
            "RUSTLE_READTHROUGH_JUNCTIONS={} filters the --assemble-only read pool (pass 1); set it only with --assemble-only",
            rule.as_str()
        );
        match rt_switch.as_ref().and_then(|s| s.list.as_ref()) {
            Some(list) => {
                // every listed contig must be a reference sequence of the BAM (a list for another assembly or naming
                // scheme would remove nothing: the base arm under another name)
                let mut reader = noodles_bam::io::reader::Builder::default().build_from_path(&args.bam)?;
                let header = reader.read_header()?;
                let lens: DetHashMap<String, u64> = header
                    .reference_sequences()
                    .iter()
                    .map(|(name, rs)| (String::from_utf8_lossy(name).to_string(), usize::from(rs.length()) as u64))
                    .collect();
                list.check_contigs(|c| lens.get(c).copied())?;
                eprintln!(
                    "[readthrough] RUSTLE_READTHROUGH_JUNCTIONS=list:{}: {} listed junction(s) on {} contig(s); alignments \
                     carrying a listed junction leave the read pool before pass 1 (the NULL arm)",
                    list.path,
                    list.len(),
                    list.junctions.len()
                );
            }
            None => eprintln!(
                "[readthrough] RUSTLE_READTHROUGH_JUNCTIONS={}: alignments carrying a flagged readthrough junction leave the \
                 read pool before pass 1 (R: U >= 20*S{})",
                rule.as_str(),
                match rule {
                    rustle::denovo_assemble::ReadthroughRule::Rq1 => "; Q1: 3*V1 >= 5*S",
                    rustle::denovo_assemble::ReadthroughRule::R2 => {
                        ", unless 2*L >= S and 3*V1 < 5*S (an alternative last exon); or U >= S and V1 >= 4*S (own promoter)"
                    }
                    rustle::denovo_assemble::ReadthroughRule::R3 => {
                        ", unless 2*L >= S and 3*V1 < 5*S (an alternative last exon); or U >= S, V1 >= 4*S and V1 > N_span \
                         (own promoter, not outnumbered by the molecules spanning the intron)"
                    }
                    _ => "",
                }
            ),
        }
    }
    let rt_dump_all = rt_rule.is_some()
        && matches!(std::env::var("RUSTLE_READTHROUGH_JUNCTIONS_ALL"), Ok(v) if v != "0" && !v.is_empty());
    // §6eu: the pipeline reads RUSTLE_PSV_READFILTER; an explicit env value wins, else the flag decides.
    if std::env::var_os("RUSTLE_PSV_READFILTER").is_none() {
        std::env::set_var(
            "RUSTLE_PSV_READFILTER",
            if args.psv_read_filter { "1" } else { "0" },
        );
    }
    if args.igv {
        args.dump_psv = true; // --igv is a bundle: the PSV matrix feeds bench/igv_tracks.py -> tagged BAM + PSV VCF
    }
    // --gff: parsed ONCE before the sweep into the annotation axis intervals (None => every in-genome copy in
    // the --phase copy graph stays AnnotationUnknown, byte-identical to the no-flag path).
    let annotation: Option<Vec<(String, u64, u64)>> = args
        .gff
        .as_deref()
        .map(parse_annotation)
        .transpose()
        .context("parsing --gff")?;
    // Minor (final whole-branch review): `bench/missing_copy_flag_pass.py`'s reference requires `--gff` to reach its
    // `annotated_no_unit` orphan-locus class at all (no gene intervals -> every locus is either
    // `other_family` or `unannotated`) -- without it, `--flag-missing-copies` silently never produces an
    // `annotated_no_unit` row rather than erroring, which is easy to miss on a real run.
    if args.flag_missing_copies && args.gff.is_none() {
        eprintln!("[copy_assign] WARNING: --flag-missing-copies without --gff can never classify an orphan locus as annotated_no_unit (no gene intervals to test against)");
    }

    // Augment-and-linearize is opt-in: the report (`--linearize`) or the gate (`--linearize-gate`, which
    // implies the report) turns it on. When false, the certificate is skipped entirely inside
    // `detect_and_assign` (no minimap2 realign-pool per candidate) and no `<out>.linearize.tsv` is written,
    // so plain `--absent-copies` is byte-identical to the pre-feature `--absent-copies` path.
    let do_linearize = args.linearize || args.linearize_gate;

    // collect the regions, then group by contig so each contig loads ONCE (memory-bounded sweep).
    let regions: Vec<(String, u64, u64)> = match (&args.region, &args.regions, args.genome_wide) {
        (Some(r), None, false) => vec![parse_region(r)?],
        (None, Some(f), false) => std::fs::read_to_string(f)
            .with_context(|| format!("reading {f}"))?
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(parse_region)
            .collect::<Result<_>>()?,
        (None, None, true) => {
            // §6zb: every reference sequence with >= 1 mapped record in the .bai, in header order
            use noodles_csi::binning_index::ReferenceSequence as _;
            let mut reader =
                noodles_bam::io::reader::Builder::default().build_from_path(&args.bam)?;
            let header = reader.read_header()?;
            let index = noodles_bam::bai::read(format!("{}.bai", args.bam))
                .context("--genome-wide needs a .bai")?;
            let mut v = Vec::new();
            for (i, (name, rs)) in header.reference_sequences().iter().enumerate() {
                // an index without the samtools metadata pseudo-bin still lists bins: a contig is kept
                // when it has records by either measure (audit 2026-11-07, fourth pass)
                let mapped = index.reference_sequences().get(i).is_some_and(|r| match r.metadata() {
                    Some(m) => m.mapped_record_count() > 0,
                    None => !r.bins().is_empty(),
                });
                if mapped {
                    v.push((
                        String::from_utf8_lossy(name).to_string(),
                        0,
                        usize::from(rs.length()) as u64,
                    ));
                }
            }
            eprintln!(
                "[copy_assign] --genome-wide: {} contig(s) with mapped reads",
                v.len()
            );
            v
        }
        _ => anyhow::bail!("provide exactly one of --region, --regions or --genome-wide"),
    };
    // audit 2026-11-19: the FASTA must be indexed and must be the genome the BAM was aligned to. Before, a contig missing from
    // the FASTA failed only when its region ran (hours in, after every other region), and a BAM aligned to another build ran
    // to the end on the wrong bases; without a .fai every region thread loaded the whole genome.
    {
        let fai_path = format!("{}.fai", args.fasta);
        let fai = std::fs::read_to_string(&fai_path)
            .with_context(|| format!("{fai_path} missing or unreadable: index the genome first (samtools faidx {})", args.fasta))?;
        let lens: std::collections::HashMap<&str, u64> = fai
            .lines()
            .filter_map(|l| {
                let mut f = l.split('\t');
                Some((f.next()?, f.next()?.parse().ok()?))
            })
            .collect();
        let missing: Vec<&str> = regions.iter().map(|(c, _, _)| c.as_str()).filter(|c| !lens.contains_key(c)).collect();
        if !missing.is_empty() {
            anyhow::bail!(
                "{} contig(s) of the regions are not in {fai_path} (first: {}): the BAM and the FASTA must use the same genome and names",
                missing.len(),
                missing[0]
            );
        }
        // no check of a region's END against the length: the families' regions are padded 5 kb past the copies without a
        // clamp (KB3781 has 3 such rows), and the BAM query tolerates it; a wrong build is caught by name and under --genome-wide
        if args.genome_wide {
            if let Some((c, _, hi)) = regions.iter().find(|(c, _, hi)| *hi != lens[c.as_str()]) {
                anyhow::bail!(
                    "{c} has length {hi} in the BAM header but {} in {fai_path}: the BAM was aligned to another genome build",
                    lens[c.as_str()]
                );
            }
        }
    }
    let mut by_contig: std::collections::BTreeMap<String, Vec<(u64, u64)>> =
        std::collections::BTreeMap::new();
    for (c, lo, hi) in regions {
        by_contig.entry(c).or_default().push((lo, hi));
    }
    // Each top-level (contig, lo, hi) becomes its own independent `RegionWork` — its own BAM query, its own
    // certificate, its own `read_provenance` rows. Two overlapping top-level windows would each independently
    // fetch and report the same physical alignment records in the overlap zone (duplicate provenance rows;
    // `--read-provenance`'s doc comment promises exactly one row per record). Validated at the boundary
    // (`--region`/`--regions` is user input), before any read is touched, rather than silently double-counted.
    validate_no_overlapping_regions(&by_contig)?;
    // `--bridge-regroup`'s V1 counts every primary record once: two regions of one contig would both read a record
    // crossing their boundary
    if let Some(mode) = bridge_mode.filter(|_| bridge_evidence_on) {
        if let Some((c, v)) = by_contig.iter().find(|(_, v)| v.len() > 1) {
            anyhow::bail!(
                "--bridge-regroup {}{} reads each contig's records once: give one region per contig (--genome-wide, \
                 --region, or a --regions file naming each contig once), or pass --bridge-regroup off; {c} has {} regions",
                mode.as_str(),
                if args.bridge_regroup.is_none() { " (the default)" } else { "" },
                v.len()
            );
        }
    }
    eprintln!(
        "[copy_assign] sweeping {} region(s) over {} contig(s)",
        by_contig.values().map(|v| v.len()).sum::<usize>(),
        by_contig.len()
    );

    // ---- O1 -> O2 FILE CONTRACT (`--families`) -------------------------------------------------------
    // The catalog is loaded, validated and BOUND TO REGIONS here, before a single read is touched, so a
    // malformed or unassignable roster fails in the first second rather than after an hour of alignment.
    // `region_families` is keyed by the exact `(contig, lo, hi)` triple the sweep iterates, so each region's
    // worker gets its own families with no re-derivation and no ambiguity about which region owns a family.
    let (region_families, catalog_seqs, region_windows) =
        load_supplied_families(&args, &by_contig)?;
    let catalog_index: Option<CatalogIndex> = region_families.as_ref().map(build_catalog_index);

    // O3: built ONCE, read-only across every parallel region worker (same pattern as genome_cache/
    // bam_cache below) -- only when the flag is set, so the unset path pays nothing.
    let o3_all_units_by_chrom: std::collections::BTreeMap<String, Vec<(u64, u64, String, String)>> =
        if args.flag_missing_copies {
            let mut m: std::collections::BTreeMap<String, Vec<(u64, u64, String, String)>> =
                std::collections::BTreeMap::new();
            if let Some(rf) = &region_families {
                for fams in rf.values() {
                    for f in fams {
                        for c in &f.copies {
                            m.entry(c.chrom.clone()).or_default().push((
                                c.start,
                                c.end,
                                c.family_id.clone(),
                                c.copy_idx.to_string(),
                            ));
                        }
                    }
                }
            }
            m
        } else {
            std::collections::BTreeMap::new()
        };
    // Reuses `annotation` (parsed once above, unconditionally, for the AnnotationUnknown axis) instead of
    // re-reading/re-parsing --gff a second time -- same (chrom, start, end) rows the O3 orphan-locus
    // classifier needs, just bucketed by chrom. `annotation` is borrowed, not consumed, here.
    let o3_genes_by_chrom: std::collections::BTreeMap<String, Vec<(u64, u64)>> =
        if args.flag_missing_copies {
            let mut m: std::collections::BTreeMap<String, Vec<(u64, u64)>> =
                std::collections::BTreeMap::new();
            if let Some(ann) = &annotation {
                for (chrom, s, e) in ann {
                    m.entry(chrom.clone()).or_default().push((*s, *e));
                }
            }
            m
        } else {
            std::collections::BTreeMap::new()
        };
    // Fix 2 (Task 6, carried forward from Task 5's review): gated behind the same flag as its sibling
    // indices `o3_all_units_by_chrom`/`o3_genes_by_chrom` above, for literal consistency with the stated
    // design constraint ("no allocation happens on the unset path") -- a 3-field POD with no side effect,
    // so this changes nothing observable, just tidiness.
    let o3_params = if args.flag_missing_copies {
        rustle::missing_copy::missing_copy_flag_pass::O3Params {
            alpha: args.missing_copy_alpha,
            max_reads: args.missing_copy_max_reads,
            min_reads: 3,
        }
    } else {
        rustle::missing_copy::missing_copy_flag_pass::O3Params::default()
    };

    let lambda = resolve_lambda(
        args.lambda_global,
        args.lambda_file.as_deref().and_then(read_lambda_file),
    );
    // depth_cn divides a family's read count by the per-copy depth, but under the AS-tied gate only the tied reads are
    // counted (the rest leave before assignment), so the ratio would be far too low: NA there (audit 2026-11-07, second pass)
    let lambda = if lambda.is_some() && !args.no_as_tied_only {
        eprintln!("[copy_assign] depth_cn written NA: under the AS-tied gate a family's n_reads counts tied reads only (use --no-as-tied-only for the depth leg)");
        None
    } else {
        lambda
    };
    let mut cfg = DenovoConfig::from_env();
    cfg.detect.len_cap = args.max_poa_len; // poasta memory threshold: above it, the bounded LCS fallback
    cfg.vg_realign = args.vg_realign || args.vg_realign_correct; // VG correction leg (re-thread hard reads)
    cfg.vg_realign_admit = args.vg_realign; // roster-widening admission: only via the full --vg-realign
    cfg.homology_primary = args.homology_primary; // E_r membership; off => the E_c path is untouched
    cfg.refine = !args.no_refine; // mutual-homology family gate (matches gw_family_catalog); on by default
    cfg.filter_readthrough = !args.keep_readthrough; // unspliced pre-mRNA spans are not copies
    cfg.gate.pool_locus_support = !args.no_pool_locus_support;
    cfg.tied_seed = args.tied_seed; // seed from AS-tied secondaries
    cfg.collapse_gate = args.collapse_gate; // experimental; detects paralogy, not collapse (see module header)
    cfg.collapse_enumerate = args.collapse_enumerate || cfg.collapse_enumerate; // CLI OR env (RUSTLE_COLLAPSE_ENUMERATE)
    if cfg.collapse_enumerate {
        eprintln!(
            "[copy_assign] WARNING: --collapse-enumerate / RUSTLE_COLLAPSE_ENUMERATE is a no-op in copy_assign \
             (no consumer in this binary); run gw_family_catalog --collapse-enumerate instead."
        );
    }
    if let Some(e) = args.eps_amb {
        cfg.eps_amb = Some(e);
    }
    // ln((1-e)/(e/3)) is inf at e = 0 (an equal-support read gets margin inf, p 0, posterior NaN); round-11 audit
    anyhow::ensure!(
        args.error_rate > 0.0 && args.error_rate < 0.75,
        "--error-rate must be in (0, 0.75) (got {})",
        args.error_rate
    );
    anyhow::ensure!(args.alpha > 0.0 && args.alpha < 1.0, "--alpha must be in (0, 1) (got {})", args.alpha);
    let params = AssignParams {
        margin: args.margin,
        error_rate: args.error_rate,
        alpha: args.alpha,
        use_margin_gate: args.margin_gate,
        rna_editing_filter: !args.no_editing_filter,
        edit_rate: args.edit_rate,
        iterative_prune: args.iterative_prune,
        junction_conflict_abstain: args.junction_conflict_abstain,
        molecule_pool: molecule_pool_on(&args),
        origin_subst_only: args.origin_substitutions_only,
        origin_drop_indels: args.origin_drop_indels && !args.no_origin_drop_indels,
        indel_psv: args.indel_psv,
        indel_psv_min_len: args.indel_psv_min_len,
        read_star_junctions: args.read_star_junctions,
        read_star_genomic: read_star_genomic_on(&args),
        read_star_catalog_locus: !args.read_star_pad_locus,
        sole_candidate: args.sole_candidate,
        best_by_psv: !args.best_by_alignment,
        best_by_duel: args.best_by_duel && !args.no_best_by_duel,
        dump_star: args.dump_star,
        read_star_hit_in_unit: !args.no_read_star_hit_in_unit,
        read_star_two_form: read_star_two_form_on(&args),
        read_star_readthrough: !args.no_readthrough_certificate,
        origin_consistency_check: args.origin_consistency_check,
        ..AssignParams::default()
    };
    // (the population flag guards ran at the top of `main`, `population_guards`)
    if let Some(path) = args.psv_population.as_deref() {
        let text = std::fs::read_to_string(path).with_context(|| format!("reading --psv-population {path}"))?;
        let pop = rustle::copy_assign::copy_assign_pipeline::parse_psv_population(&text, args.psv_fixed_only)?;
        // R30 table sanity: the FIXED sites must fall on the catalog's copies (chrom + [start, end)). `--families` is
        // required by the guard, so `region_families` holds the catalog (after --only-families / --skip-families).
        let spans: Vec<(String, u64, u64)> = region_families
            .iter()
            .flat_map(|rf| rf.values())
            .flat_map(|fams| fams.iter().flat_map(|f| f.copies.iter().map(|c| (c.chrom.clone(), c.start, c.end))))
            .collect();
        let n_in_span = count_fixed_in_spans(pop.fixed.iter(), &spans);
        for line in population_table_check(path, pop.fixed.len(), n_in_span, args.psv_fixed_only)
            .map_err(|e| anyhow::anyhow!(e))?
        {
            eprintln!("{line}");
        }
        rustle::copy_assign::copy_assign_pipeline::register_psv_population(pop);
    }
    eprintln!(
        "[copy_assign] decisive-margin tau={} error_rate={}",
        args.margin, args.error_rate
    );
    let mut family_rows: Vec<FamilyRow> = Vec::new();
    let mut placement_assigned_total = 0usize; // §6fq: uncontested molecules assigned to their placement
    let mut primary_local_rows = 0usize; // register 734: the enforced per-family denominator
    let mut assign_rows: Vec<AssignRow> = Vec::new();
    // `--dump-star`: copy tid -> family id, to pick each row's own family proof (a molecule can sit in two families)
    let mut tid_family: std::collections::HashMap<String, String> = std::collections::HashMap::new();
    let mut posterior_lines: Vec<String> = Vec::new();
    // EM-abundance prior for the posterior (else uniform).
    let prior_abundance =
        std::env::var("RUSTLE_POSTERIOR_PRIOR").ok().as_deref() == Some("abundance");
    // Cross-family reconciliation mode (see `XfamMode`). Parsed HERE, before any read is touched, so an
    // unrecognized value fails in the first second rather than silently running as `off`.
    let xfam_mode = XfamMode::from_env()?;
    if args.union_certificate && args.no_as_tied_only {
        anyhow::bail!(
            "--union-certificate is defined on AS-tied molecules (their tied placements are the candidates) and \
             needs the AS-tied gate; drop --no-as-tied-only."
        );
    }
    let mut quant_rows: Vec<QuantRow> = Vec::new();
    // O3 Phase 2 (Task 6): accumulated across the WHOLE serial drain (every region, every family) -- the
    // genome-wide Bonferroni flag threshold in `finalize_flags` can only be computed once every region has
    // drained, so nothing downstream of `compute()` can act on these until the loop below finishes.
    let mut o3_all_raw_pairs: Vec<rustle::missing_copy::missing_copy_flag_pass::RawPair> =
        Vec::new();
    let mut o3_all_orphan_loci: Vec<rustle::missing_copy::missing_copy_flag_pass::OrphanLocus> =
        Vec::new();
    // `--discover-copies`: read-seeded candidate copies found while scanning each region, accumulated the
    // same way as the O3 vectors above -- `RegionWork.discovered` is already gated on `args.discover_copies`
    // at the `compute()` call site, so this just drains whatever each region produced.
    let mut all_discovered: Vec<rustle::copy_graph::copy_discovery::DiscoveredCopy> = Vec::new();
    // `--union-certificate`: every region's union rows + counts, drained in region order (side file + summary).
    let mut union_all = rustle::denovo_pipeline::UnionSummary::default();
    // `RUSTLE_READTHROUGH_JUNCTIONS`: every region's flagged junctions + removals, drained in region order.
    let mut readthrough_all = rustle::denovo_assemble::ReadthroughFlags::default();
    // `--polish-tss`: every region's 5'-end evidence, per chromosome (empty unless the option is on).
    let mut tss_all = rustle::denovo_assemble::TssEvidence::default();
    // `--bridge-regroup`: every region's read evidence, per chromosome (empty unless the option is on).
    let mut bridge_all = rustle::bridge_regroup::BridgeEvidence::default();
    // `--families`: one row per ASSIGNED copy, naming the catalog row it came from. The explicit join
    // between `<out>.quant.tsv` and the O1 `copies.tsv`, and the place a copy that failed to survive
    // assignment would be visible as a missing row.
    //
    // O3 (Task 6): carries its own join key (`family_id`/`copy_idx`) alongside the pre-formatted `line`,
    // so the 5 `o3_*` columns can be appended at write time -- the genome-wide flag threshold is only known
    // AFTER every region has drained, long after each row's `line` string was built.
    struct JoinRow {
        line: String,
        family_id: String,
        copy_idx: String,
    }
    let mut join_rows: Vec<JoinRow> = Vec::new();
    let mut mosaic_rows: Vec<MosaicRow> = Vec::new();
    let mut famcn_rows: Vec<FamCnRow> = Vec::new(); // reference-free chi_H + depth_cn (always emitted)
    let mut copyconv_rows: Vec<CopyConvRow> = Vec::new();
    let mut psv_read_lines: Vec<String> = Vec::new(); // --dump-psv: per-read genotype (alleles at every PSV col)
    let mut psv_copy_lines: Vec<String> = Vec::new(); // --dump-psv: per-copy PSV alleles
    let mut psv_col_lines: Vec<String> = Vec::new(); // --dump-psv: PSV column -> genome position
    let mut em_lines: Vec<String> = Vec::new(); // --em: per-read soft posterior + K-frontier label
    let mut em_abundance_lines: Vec<String> = Vec::new(); // --em: per-copy recovered abundance
    let mut phase_block_lines: Vec<String> = Vec::new(); // --phase: one phase set (PS) per family
    let mut phased_hap_lines: Vec<String> = Vec::new(); // --phase: each haplotype's PSV variant string
    let mut phased_read_lines: Vec<String> = Vec::new(); // --phase: read -> haplotype (HP) haplotag
                                                         // --phase: a self-contained variation graph (GFA) of the phasing — PSV columns = BUBBLES
                                                         // (one segment per allele), copies = PATHS through the bubbles. Loadable in Bandage/vg.
    let mut gfa_segs: DetHashSet<String> = DetHashSet::default(); // dedup'd S-lines (shared allele = shared node = bubble anchor)
    let mut gfa_links: DetHashSet<String> = DetHashSet::default(); // dedup'd full "L\t..." strings (copy_graph emits complete lines)
    let mut gfa_paths: Vec<String> = Vec::new();
    // VG read-threading (the Canzar flip, materialized): each read WALKS the PSV-bubble nodes for the alleles
    // it observes, REUSING a copy's node wherever their alleles agree — so multimapping reads become shared
    // threaded evidence through the one family graph. W-lines (GFA 1.1) + a Bandage node/path colour CSV.
    let mut gfa_walks: Vec<String> = Vec::new();
    let mut gfa_colors: Vec<String> = Vec::new(); // "name,colour" for Bandage (copies distinct, reads by assigned copy)
    let mut legend_rows: Vec<String> = Vec::new(); // "status\tcolour" (de-duplicated at write time)
                                                   // --phase v2: one exon presence/absence graph per family (built during the drain, where `fa` is in
                                                   // scope; sequence-free — `to_gfa` fetches reference bases lazily at write time via `genome_for`).
    let mut exon_graphs: Vec<rustle::copy_graph::ExonGraph> = Vec::new();
    let mut fallback_all: Vec<FallbackEdge> = Vec::new(); // family edges confirmed via the LCS fallback
    let mut dna_needs_rows: Vec<DnaNeedsRecord> = Vec::new(); // --absent-copies: candidates needing DNA validation
    let mut prov_rows: Vec<String> = Vec::new(); // --read-provenance: one row per AS-tied alignment record
                                                 // --absent-copies + opt-in --linearize/--linearize-gate: linearize certificates, one per Stage-2-admitted
                                                 // candidate (Task 4), written to `<out>.linearize.tsv` below (Task 5) when `do_linearize`. Empty otherwise
                                                 // (the cert is skipped in `detect_and_assign`). `--linearize-gate` also uses the verdict to gate admission
                                                 // itself, so a demoted candidate shows up here but not in `fams`.
    let mut linearize_certs_all: Vec<(String, LinearizeCertificate, (String, u64, u64))> =
        Vec::new();
    let mut vg_realign_lines: Vec<String> = Vec::new(); // --vg-realign: per-read re-align decisions (report-only)
    let mut gfam = 0usize; // global family counter (unique ids across regions)
    let mut gtf_lines: Vec<String> = Vec::new(); // --gtf: FLAIR-style isoform GTF (transcript + exon rows)
                                                 // --productivity: (attribute string, transcript id, ORF in aa) — the `productive` call needs the family's
                                                 // best ORF, which is only known after every region is drained, so it is a second pass over the GTF below
    let mut prod_rows: Vec<(String, String, String, usize)> = Vec::new(); // family, copy, transcript, ORF aa

    // `--skip-poa-diagnostic` is read by `detect_and_assign` via this env var (it is purely diagnostic and
    // does not change the emitted families/assignments — see the flag's help).
    if args.skip_poa_diagnostic {
        std::env::set_var("RUSTLE_SKIP_POA_DIAGNOSTIC", "1");
    }
    // `--poa-cap` is read by `discover_intron_psvs` (copy_assign_pipeline.rs) via this env var, the same
    // "flag -> env var -> deep read" idiom as `--skip-poa-diagnostic` above: the const it replaces lives many
    // call frames below `main` (through `assign_family`/`assign_family_detailed`/`find_weak_copies`), so a
    // signature thread-through would touch dozens of call sites for an opt-in (`RUSTLE_INTRON_PSV=1`) code
    // path. Always set (not gated on non-default) so the resolved value is unambiguous; the default 20000
    // reproduces the prior hard-coded constant exactly.
    std::env::set_var("RUSTLE_POA_CAP", args.poa_cap.to_string());
    if args.psv_genomic {
        std::env::set_var("RUSTLE_PSV_GENOMIC", "1");
    }
    // `--absent-min-clusters` reaches `absent_copy::AbsentCopyParams::from_env` through the same
    // "flag -> env var -> deep read" idiom (the params are built inside `detect_and_assign`'s
    // candidate loop, many frames below `main`). Set ONLY when the flag is given, so (a) an
    // unset run is byte-identical and (b) a caller who exported RUSTLE_ABSENT_MIN_CLUSTERS
    // directly is not silently clobbered by the flag's default.
    if let Some(n) = args.absent_min_clusters {
        std::env::set_var(rustle::absent_copy::MIN_CLUSTERS_ENV, n.to_string());
        if !args.absent_copies {
            eprintln!(
                "[copy_assign] WARNING: --absent-min-clusters={n} has no effect without --absent-copies"
            );
        }
    }
    // `--read-cap` is a NO-OP in copy_assign (see the flag's help): `o2_materialize::READ_CAP` has no
    // consumer in any `src/*.rs` binary. Warn rather than silently ignore a non-default value.
    if args.read_cap != 6_000 {
        eprintln!(
            "[copy_assign] WARNING: --read-cap={} has no consumer in this binary (o2_materialize's READ_CAP \
             is not on copy_assign's execution path — it backs a Rust byte-parity port of the Python \
             genome-wide-catalog materializer that no shipped binary imports); the value is ignored.",
            args.read_cap
        );
    }
    let timing = std::env::var_os("RUSTLE_TIMING").is_some();
    // Parse the BAM index + header ONCE and reuse across every region (the per-region path re-parses the
    // multi-MB `.bai` otherwise). None => no usable index; fall back to the per-region open (which scans).
    let bam_cache = match BamIndexCache::open(&args.bam) {
        Ok(c) => Some(c),
        Err(e) => {
            // it used to be silent: one full scan of the BAM per window, and a primaries-only pool
            eprintln!("[copy_assign] WARNING: {}.bai not usable ({e:#}): every window is read by a full scan of the BAM", args.bam);
            None
        }
    };
    if args.tied_prefilter {
        anyhow::ensure!(
            !(args.no_as_tied_only || args.recover_copies || args.tied_seed || args.gtf || args.flag_missing_copies
                || args.admit_aligner_disagreement || args.assemble_only)
                && std::env::var_os("RUSTLE_READTHROUGH_JUNCTIONS").is_none(),
            "--tied-prefilter loads full records for AS-tied molecules only, which --no-as-tied-only / --recover-copies / --tied-seed / \
             --gtf / --flag-missing-copies / --admit-aligner-disagreement / --assemble-only / RUSTLE_READTHROUGH_JUNCTIONS need: drop one"
        );
        anyhow::ensure!(bam_cache.is_some(), "--tied-prefilter needs an indexed BAM (.bai)");
    }
    // review 2026-11-03: the sequential scan builds reads with ms 0, on which the ms gate is silent (never a tie)
    anyhow::ensure!(
        args.tie_ms.is_none() || bam_cache.is_some(),
        "--tie-ms needs an indexed BAM (.bai): only the indexed reader carries ms"
    );
    // FLAT region list across ALL contigs, in the deterministic by_contig order (sorted contig, file-order
    // ranges). Out-of-order parallel processing over this flat list lets the globally-heaviest families —
    // which live on DIFFERENT contigs — overlap, while the serial drain below (in this same order) keeps
    // CAFAM ids + every row byte-identical to the serial sweep.
    // Cross-chromosome families (2026-09-15) are bound to a SYNTHETIC key (`~xchrom~<family_id>`, never a
    // real contig from `by_contig`/`--regions`) that exists only in `region_families`'s keys — append them
    // here so the sweep actually visits them. `compute` recognizes such a key purely by its `region_windows`
    // entry tagging every window with the REAL chromosome to fetch from (never the key's own placeholder).
    let flat: Vec<(String, u64, u64)> = by_contig
        .iter()
        .flat_map(|(c, ranges)| ranges.iter().map(move |&(lo, hi)| (c.clone(), lo, hi)))
        .chain(
            region_families
                .iter()
                .flat_map(|rf| rf.keys())
                .filter(|k| k.0.starts_with("~xchrom~"))
                .cloned(),
        )
        .collect();
    // Bounded LRU cache of loaded contig genomes — so a worker on any contig reuses an already-loaded genome
    // instead of reloading, and at most ~capacity contig sequences are resident (the memory bound; Arc keeps
    // a genome alive while an evicting worker still uses it). Capacity tracks the concurrency.
    if args.gtf && flat.iter().any(|k| k.0.starts_with("~xchrom~")) {
        // a warning, not a refusal: the Figure 5 hard-set shards run exactly this
        eprintln!("[copy_assign] WARNING: --gtf with a cross-chromosome family: its ~xchrom~ sweep has no contig to assemble on and re-assembles loci the real regions emit");
    }
    // the .fai is checked at startup (audit 2026-11-19), so every load is one contig
    let genome_cap = NonZeroUsize::new((args.region_threads + 1).max(2)).unwrap();
    let genome_cache: Arc<Mutex<LruCache<String, Arc<GenomeIndex>>>> =
        Arc::new(Mutex::new(LruCache::new(genome_cap)));
    let genome_for = |contig: &str| -> Result<Arc<GenomeIndex>> {
        let key = contig; // shortcut: concurrent first misses still double-load one contig, lock the load if that bites
        if let Some(g) = genome_cache.lock().unwrap().get(key).cloned() {
            return Ok(g);
        }
        // load OUTSIDE the lock (a chromosome load is seconds; never block other workers on it). A rare
        // double-load on a concurrent miss is harmless — the second insert just wins.
        let contigs: DetHashSet<String> = std::iter::once(contig.to_string()).collect();
        let g = Arc::new(
            GenomeIndex::from_fasta_contigs(&args.fasta, &contigs)
                .with_context(|| format!("loading {} for {contig}", args.fasta))?,
        );
        genome_cache
            .lock()
            .unwrap()
            .put(key.to_string(), g.clone());
        Ok(g)
    };
    // A region's genome, generalized to however many chromosomes its windows actually touch. The
    // single-element case (every region before cross-chromosome families existed) delegates to the
    // cached `genome_for` above and is therefore byte-for-byte the same load as before; a cross-chromosome
    // family's multi-element set builds one combined, uncached `GenomeIndex` instead (cross-chromosome
    // families are rare enough that a dedicated per-contig cache slot for them is not worth the complexity).
    let genome_for_multi =
        |contigs: &std::collections::BTreeSet<String>| -> Result<Arc<GenomeIndex>> {
            match contigs.len() {
                1 => genome_for(contigs.iter().next().expect("len == 1")),
                _ => {
                    let wanted: DetHashSet<String> = contigs.iter().cloned().collect();
                    Ok(Arc::new(
                        GenomeIndex::from_fasta_contigs(&args.fasta, &wanted).with_context(
                            || {
                                format!(
                                    "loading {} for cross-chromosome contigs {:?}",
                                    args.fasta, contigs
                                )
                            },
                        )?,
                    ))
                }
            }
        };
    // Ruling R15 (2026-10-02): the read windows of every cross-chromosome family (the windows of its `~xchrom~`
    // key, each tagged with its real chromosome), built once. A sweep bound to no family reads it to tell whether
    // its region holds such a family (the §6gz block in `compute`). Empty for a catalog without cross-chromosome
    // families, which then registers exactly as before 2026-10-02.
    let xchrom_windows: Vec<(String, u64, u64)> = region_windows
        .iter()
        .flat_map(|w| w.iter())
        .filter(|(k, _)| k.0.starts_with("~xchrom~"))
        .flat_map(|(_, ws)| ws.iter().cloned())
        .collect();
    // Round-6 audit (2026-11-07): the copy spans of every cross-chromosome family. A neighbouring region's read window
    // fetches them too; a molecule tied ONLY between such copies is that family's own tie, not one outside the catalog.
    let xchrom_copies: Vec<(String, u64, u64)> = region_families
        .iter()
        .flat_map(|rf| rf.iter())
        .filter(|(k, _)| k.0.starts_with("~xchrom~"))
        .flat_map(|(_, fams)| fams.iter().flat_map(|f| f.copies.iter()))
        .map(|c| (c.chrom.clone(), c.start, c.end))
        .collect();
    // The expensive, INDEPENDENT per-region work: BAM read + detect_and_assign (the dominant poasta alignment
    // lives here). Pure w.r.t. the read-only genome/bam_cache. The heavy read SEQUENCES are dropped here —
    // only the read NAMES + computed `fams` are returned — so collecting every region's result is lightweight.
    static READ_BUDGET: std::sync::OnceLock<rustle::family::Permits> = std::sync::OnceLock::new();
    // r1548: set by the dispatch loop under RUSTLE_DISPATCH_DEFER=1; `compute` then returns Ok(None) instead of blocking
    // when the region's budget cannot be taken now (gw12: chr13 starved on the pool for ~2,000 s, then ran alone).
    thread_local! { static MAY_DEFER: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
    // r1548 head gate: the thread running dispatch position 0 opens it the moment its budget is held; the other
    // dispatch threads wait on it before their first acquire (gw14: they raced position 0 for the pool).
    thread_local! { static IS_HEAD: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
    thread_local! { static RETRY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; } // retries log nothing
    let head_held = (std::sync::Mutex::new(false), std::sync::Condvar::new());
    let open_gate = || {
        *head_held.0.lock().unwrap() = true;
        head_held.1.notify_all();
    };
    let compute = |contig: &String, lo: u64, hi: u64| -> Result<Option<RegionWork>> {
        // §6dh: on the --families path, gather from the supplied copies' own neighbourhoods rather than
        // the whole bound region — a dispersed family's hull can be tens of Mb while its copies occupy a
        // few hundred kb, and a read overlapping no copy can never be assigned to one. Cross-chromosome
        // families (2026-09-15) push windows tagged with a chromosome OTHER than `contig` (their synthetic
        // key's own "chromosome" is a placeholder, not a real one) — already clipped to the one real region
        // each window's own chromosome was found inside (`load_supplied_families`), so no clipping happens
        // here any more.
        let wins: Vec<(String, u64, u64)> = region_windows
            .as_ref()
            .and_then(|w| w.get(&(contig.clone(), lo, hi)))
            .cloned()
            .unwrap_or_else(|| vec![(contig.clone(), lo, hi)]);
        // r1543 read budget: a region holds its estimated record count (from the BAM index, no decoding) out of
        // RUSTLE_REGION_READ_BUDGET (default 2,500,000) from before its fetch until it is done; a region above the budget
        // takes it whole and runs alone. Eight heavy regions fetched at once (4.4M records) were OOM-killed at 250 GB.
        let _budget = match &bam_cache {
            Some(c) if args.region_threads > 1 => {
                let pool = READ_BUDGET.get_or_init(|| {
                    rustle::family::Permits::new(
                        rustle::env_parse("RUSTLE_REGION_READ_BUDGET", 2_500_000),
                    )
                });
                let est = c.estimate_records(&args.bam, &wins)? as usize;
                if timing {
                    eprintln!("[timing] budget estimate {contig}:{lo}-{hi}: {est} records");
                }
                if MAY_DEFER.with(|d| d.get()) {
                    match pool.try_acquire(est) {
                        Some(g) => Some(g),
                        None => {
                            if timing && !RETRY.with(|r| r.get()) {
                                eprintln!("[timing] deferred {contig}:{lo}-{hi}");
                            }
                            return Ok(None);
                        }
                    }
                } else {
                    Some(pool.acquire(est))
                }
            }
            _ => None,
        };
        let mut _budget = _budget;
        if timing && _budget.is_some() {
            eprintln!("[timing] budget held {contig}:{lo}-{hi}");
        }
        if IS_HEAD.with(|h| h.get()) {
            open_gate();
        }
        // The genome this region's assignment needs: every chromosome any window actually reads from —
        // for every region before cross-chromosome families existed this is the single-element set
        // `{contig}`, so `genome_for_multi` delegates to the ORIGINAL cached single-contig `genome_for`
        // and behaviour is unchanged; a cross-chromosome family's windows pull in its other chromosomes.
        let win_contigs: std::collections::BTreeSet<String> =
            wins.iter().map(|(c, _, _)| c.clone()).collect();
        let genome = genome_for_multi(&win_contigs)?;
        let t_read = std::time::Instant::now();
        // §6zb streaming pass-1 (`docs/archive/2026-09/PREREG_streaming_assembly_2026-09-23.md`): under --assemble-only with
        // no read-level extras, reduce every record on arrival and never materialise the reads. Every other
        // configuration takes the historical path below unchanged.
        let streaming = args.assemble_only
            && !args.materialize_reads
            && !rustle::denovo_assemble::footprint_nodes_enabled()
            && !(args.recover_copies || args.tied_seed)
            // GOOD seeding (r1060/r1100) streams too once a genome-wide best-AS table is loaded: the
            // streaming reader applies `AS >= ratio x table best` itself (`stream_pass1_region`); without a
            // table the ratio needs the region's buffered records to know a local best, as before.
            && (rustle::denovo_assemble::gtf_secondary_as_ratio() <= 0.0
                || rustle::denovo_assemble::global_best_as().is_some());
        // audit 2026-12-03: only the streaming reader counts duplicates (`push_dup`); the buffered path drops them while it
        // pools overlapping windows, where a repeat can be one record fetched twice, so it cannot count them. Say so.
        if !streaming && rustle::denovo_assemble::dup_count_enabled() {
            eprintln!("[copy_assign] WARNING: RUSTLE_DUP_COUNT=1 has no effect on this run (buffered reading: --tied-seed, --recover-copies, --materialize-reads, RUSTLE_FOOTPRINT_NODES, or a seeding ratio without a score table); `reads` are de-duplicated counts");
        }
        if !streaming && rustle::denovo_assemble::seed_spliced_support() {
            anyhow::bail!("RUSTLE_SEED_SPLICED=support needs the streaming --assemble-only path (no read-level extras)");
        }
        // audit 2026-11-19: the support-only mode checks chains against the primaries' RAW chains; junction snapping re-keys the
        // groups first (a snapped primary chain was dropped), extension and the direct modes build chains past that check
        if rustle::denovo_assemble::seed_spliced_support()
            && (args.read_junction_snap > 0 || args.extend_transfrags || args.direct_transfrags || args.direct_transfrags_union)
        {
            anyhow::bail!("RUSTLE_SEED_SPLICED=support cannot be combined with --read-junction-snap, --extend-transfrags or the direct transfrag modes");
        }
        if !streaming && (args.check_splice || args.terminal_exon_anchor > 0) {
            anyhow::bail!("--check-splice / --terminal-exon-anchor need the streaming --assemble-only path (no read-level extras)");
        }
        let mut streamed: Option<Vec<rustle::denovo_assemble::Skeleton>> = None;
        let mut n_mapped_streamed = 0usize;
        // RUSTLE_READTHROUGH_JUNCTIONS: the region's flags and removals (default = off, nothing flagged)
        let mut readthrough = rustle::denovo_assemble::ReadthroughFlags::default();
        // `--polish-tss`: the 5'-end evidence (streaming: fed by the pass-1 reader; buffered: one lazy pass below)
        let mut tss_ev: Option<rustle::denovo_assemble::TssEvidence> = None;
        // `--bridge-regroup`: its read evidence (streaming: fed by the pass-1 reader; buffered: one lazy pass below)
        let mut bridge_ev: Option<rustle::bridge_regroup::BridgeEvidence> = None;
        if streaming {
            let mut acc = rustle::denovo_assemble::Pass1Acc::new(1, None);
            acc.readthrough = rt_switch.as_ref().map(|s| s.stats());
            if args.polish_tss != "off" || args.polish_tes != "off" {
                let mut ev = rustle::denovo_assemble::TssEvidence::default();
                ev.collect_unspliced = args.polish_tes_extend != "off" || args.mono_model != "off";
                ev.collect_mono = args.polish_mono_primed; // r1566: only the streaming reader records its windows
                acc.tss = Some(ev);
            }
            if bridge_evidence_on {
                acc.bridge = Some(rustle::bridge_regroup::BridgeEvidence::default());
            }
            if args.check_splice || args.terminal_exon_anchor > 0 {
                acc.read_filter = Some(rustle::denovo_assemble::ReadSupportFilter {
                    check_splice: args.check_splice,
                    terminal_anchor: args.terminal_exon_anchor,
                });
            }
            let mut fetched: Vec<(String, u64, u64)> = Vec::new();
            for (wchrom, wlo, whi) in &wins {
                if let Some(ev) = acc.tss.as_mut() {
                    ev.mono_window_add(wchrom, *wlo, *whi);
                }
                n_mapped_streamed += rustle::denovo_assemble::stream_pass1_region(
                    &args.bam,
                    wchrom,
                    *wlo,
                    *whi,
                    rustle::denovo_assemble::gtf_secondary_enabled(),
                    !args.keep_coordinate_duplicates,
                    if args.keep_coordinate_duplicates {
                        &fetched
                    } else {
                        &[]
                    },
                    &mut acc,
                )
                .with_context(|| format!("streaming {wchrom}:{wlo}-{whi}"))?;
                if let Some(rt) = acc.readthrough.as_mut() {
                    rt.window_done(wchrom, *wlo, *whi);
                }
                fetched.push((wchrom.clone(), *wlo, *whi));
            }
            // flags from the whole region's primaries, then the flagged chains leave BEFORE pass 1 finishes
            if let Some(rt) = acc.readthrough.take() {
                readthrough = rt.flag(&genome, rt_dump_all);
                let (chains, reads) = acc.drop_chains_with(&readthrough);
                readthrough.chains_removed = chains;
                readthrough.alignments_removed = reads;
            }
            if acc.read_filter.is_some() {
                eprintln!(
                    "[read-filter] {contig}:{lo}-{hi}: {} spliced read(s) failed --check-splice / --terminal-exon-anchor",
                    acc.n_read_filtered
                );
            }
            tss_ev = acc.tss.take();
            bridge_ev = acc.bridge.take().map(|mut ev| {
                ev.seal();
                ev
            });
            streamed = Some(acc.finish_with(cfg.pass1_min_reads, args.read_isoform_k, None, rustle::denovo_assemble::AdmitOpts { mode: if args.direct_transfrags_union { rustle::denovo_assemble::ChainAdmission::DirectUnion } else if args.direct_transfrags { rustle::denovo_assemble::ChainAdmission::Direct } else if args.compat_support { rustle::denovo_assemble::ChainAdmission::Compat } else { rustle::denovo_assemble::ChainAdmission::Exact }, credit: match args.transfer_credit.as_str() { "full" => rustle::denovo_assemble::TransferCredit::Full, "best" => rustle::denovo_assemble::TransferCredit::Best, _ => rustle::denovo_assemble::TransferCredit::Split }, snap_w: args.read_junction_snap, spliced_min_reads: args.min_chain_reads, extend: args.extend_transfrags, transfer_ends: args.transfer_ends }));
        } else if args.polish_tss != "off" || args.polish_tes != "off" {
            let mut ev = rustle::denovo_assemble::TssEvidence::default();
            ev.collect_unspliced = args.polish_tes_extend != "off" || args.mono_model != "off";
            for (wchrom, wlo, whi) in &wins {
                rustle::denovo_assemble::tss_evidence_region(
                    &args.bam, wchrom, *wlo, *whi, &mut ev,
                )
                .with_context(|| {
                    format!("--polish-tss/--polish-tes evidence {wchrom}:{wlo}-{whi}")
                })?;
            }
            tss_ev = Some(ev);
        }
        if !streaming && bridge_evidence_on {
            let mut ev = rustle::bridge_regroup::BridgeEvidence::default();
            for (wchrom, wlo, whi) in &wins {
                rustle::bridge_regroup::bridge_evidence_region(
                    &args.bam, wchrom, *wlo, *whi, &mut ev,
                )
                .with_context(|| format!("--bridge-regroup evidence {wchrom}:{wlo}-{whi}"))?;
            }
            ev.seal();
            bridge_ev = Some(ev);
        }
        // the buffered paths' statistics, fed from the materialised records below (never on the streaming path)
        let mut rt_buf = if streaming {
            None
        } else {
            rt_switch.as_ref().map(|s| s.stats())
        };
        // --tied-prefilter: every record's span from the light pass (the per-copy read-presence check needs ALL records)
        let mut light_spans: Option<Vec<(String, u64, u64)>> = None;
        // (molecules, records) of the light pass: what the gate's log line calls "all" (the records below are the tied ones only)
        let mut light_counts: Option<(usize, usize)> = None;
        let (primary, mut bam_reads) = if streaming {
            (Vec::new(), Vec::new())
        } else {
            // Windows already fetched for this region. A read spanning a window boundary is returned by
            // both queries (every reader yields each record overlapping `[lo, hi)`), so a record from
            // window i that overlaps an EARLIER window j was necessarily fetched by j and is skipped here.
            //
            // ⚠ §6z6 (`docs/archive/2026-09/PREREG_primary_dedupe_2026-09-22.md`): this used to key on
            // `(chrom, ref_start, ref_end, intron_chain)` — PrimaryRead has no name — which also collapsed
            // DISTINCT molecules with identical coordinates. On A119b that key dropped 25-32% of primary
            // records per chromosome and pushed ~23% of the 2-read chains below pass-1's floor (chr20:
            // 3,732 of 16,166; traced at ZBTB21, two MAPQ-60 reads with the exact RefSeq chain). With a
            // single window — the whole `--assemble-only` path — nothing is dropped now.
            //
            // ⛔ MEASURED (same prereg, OUTCOME): the raw assembly does gain chains (+81 on human
            // chr20/21/22), but the SHIPPED POLISH was fitted on the de-duplicated counts and, fed the
            // true counts, removes more matching chains than the fix adds (polished −147 human dev,
            // −1,096 gorilla held-out, with gorilla precision +3.2 pts). So the historical key stays the
            // DEFAULT (byte-identical) and the window rule is opt-in via `--keep-coordinate-duplicates`.
            // every window's records, then the pooling rule (`pool_windows`)
            let mut fetched: Vec<(Vec<PrimaryRead>, Vec<BamRead>)> = Vec::with_capacity(wins.len());
            for (wchrom, wlo, whi) in wins.iter() {
                let (wlo, whi) = (*wlo, *whi);
                let (p, b) = match &bam_cache {
                    Some(c) if args.tied_prefilter => c.reads_in_region_mode(
                        &args.bam,
                        wchrom,
                        wlo,
                        whi,
                        rustle::denovo_assemble::ReadMode::Light,
                    ),
                    Some(c) => c.reads_in_region(&args.bam, wchrom, wlo, whi),
                    None => reads_in_region(&args.bam, wchrom, wlo, whi, args.threads),
                }
                .with_context(|| format!("reading {wchrom}:{wlo}-{whi}"))?;
                if let Some(rt) = rt_buf.as_mut() {
                    // every primary spliced record of the window, before the pool's own rules (as streaming)
                    for x in &b {
                        rt.push_bam_read(x);
                    }
                    rt.window_done(wchrom, wlo, whi);
                }
                fetched.push((p, b));
            }
            let (pr, br) = pool_windows(fetched, args.keep_coordinate_duplicates, |i| wins[i].clone());
            // --tied-prefilter: `br` holds LIGHT records; decide the AS-tied molecules as the gate below will, then read the
            // windows again keeping full records of those molecules only (every placement of each, in the same order)
            if args.tied_prefilter {
                let ev = as_evidence_per_read(&br, true);
                let tied: DetHashSet<String> = br
                    .iter()
                    .zip(ev.iter())
                    .filter(|(_, e)| gate_tied(e, args.as_tie_ratio, args.tie_ms, guard_on(args.primary_on_family, args.tie_ms, args.no_primary_on_family)))
                    .map(|(b, _)| b.name.clone())
                    .collect();
                light_spans = Some(br.iter().map(|b| (b.chrom.clone(), b.read.ref_start, read_ref_end(&b.read))).collect());
                light_counts = Some((br.iter().map(|b| b.name.as_str()).collect::<DetHashSet<&str>>().len(), br.len()));
                drop(br);
                let c = bam_cache.as_ref().expect("checked at startup");
                let mut full: Vec<rustle::denovo_assemble::BamRead> = Vec::new();
                for (wchrom, wlo, whi) in wins.iter() {
                    let b = c
                        .reads_in_region_mode(&args.bam, wchrom, *wlo, *whi, rustle::denovo_assemble::ReadMode::Only(&tied))
                        .with_context(|| format!("reading {wchrom}:{wlo}-{whi}"))?
                        .1;
                    full.extend(b);
                }
                let mut fseen = DetHashSet::default();
                full.retain(|x: &rustle::denovo_assemble::BamRead| {
                    fseen.insert((x.name.clone(), x.chrom.clone(), x.read.ref_start))
                });
                (pr, full)
            } else {
                (pr, br)
            }
        };
        // RUSTLE_READTHROUGH_JUNCTIONS on the buffered path: flag from the region's primaries (gathered above, before
        // the AS-tied gate trims `bam_reads`), then drop the pool reads carrying a flagged junction BEFORE pass 1 and
        // `--read-isoform-k`'s junction support. Unset, `primary` passes through untouched.
        let primary = match rt_buf.take() {
            Some(rt) => {
                readthrough = rt.flag(&genome, rt_dump_all);
                readthrough.filter_pool(primary)
            }
            None => primary,
        };
        readthrough.report(contig, lo, hi);
        if timing && wins.len() > 1 {
            eprintln!(
                "[timing] {contig}:{lo}-{hi} gathered from {} copy window(s) ({:.1} Mb across {} \
                 chromosome(s), of {:.1} Mb hull)",
                wins.len(),
                wins.iter().map(|(_, a, b)| (b - a) as f64).sum::<f64>() / 1e6,
                win_contigs.len(),
                (hi - lo) as f64 / 1e6
            );
        }
        if timing {
            eprintln!(
                "[timing] reads_in_region {contig}:{lo}-{hi} ({} reads): {:.1}s",
                bam_reads.len(),
                t_read.elapsed().as_secs_f64()
            );
        }
        if let Some(g) = _budget.as_mut().filter(|_| std::env::var("RUSTLE_BUDGET_SHRINK").as_deref() == Ok("1")) {
            let back = g.shrink_to(bam_reads.len());
            if timing && back > 0 {
                eprintln!("[timing] budget shrink {contig}:{lo}-{hi}: released {back} records");
            }
        }
        let extra = if args.recover_copies || args.tied_seed {
            tied_secondary_reads_in_region(&args.bam, contig, lo, hi, args.as_ratio)
                .with_context(|| format!("tied secondaries {contig}:{lo}-{hi}"))?
        } else {
            Vec::new()
        };
        // `--families`: materialize THIS region's supplied catalog families into the copy set, and enforce
        // the last two contract clauses (a sequence exists for every copy; every copy has reads here).
        // Done inside the worker because it needs this region's genome and this region's BAM slice.
        let supplied: Option<Vec<ColocatedFamily>> = match &region_families {
            None => None,
            Some(rf) => {
                let mine = rf
                    .get(&(contig.clone(), lo, hi))
                    .map(|v| v.as_slice())
                    .unwrap_or(&[]);
                let mut v: Vec<ColocatedFamily> = Vec::with_capacity(mine.len());
                for f in mine {
                    let (cf, _src) = to_colocated(f, catalog_seqs.as_ref(), &genome)?;
                    for c in &cf.copies {
                        // A supplied copy with no read here cannot be assigned anything, and dropping it
                        // silently would understate K and loosen the Bonferroni certificate for the rest.
                        let n = match &light_spans {
                            Some(sp) => sp
                                .iter()
                                .filter(|(ch, a, b)| *ch == c.chrom && *a < c.end && *b > c.start)
                                .count(),
                            None => bam_reads
                                .iter()
                                .filter(|br| {
                                    br.chrom == c.chrom
                                        && br.read.ref_start < c.end
                                        && read_ref_end(&br.read) > c.start
                                })
                                .count(),
                        };
                        // §6ft: a catalog copy the catalog itself marks unexpressed (`n_reads 0`, an annotated model
                        // kept as the unit) or a partner may legitimately have no read here — it stays a target
                        // (and, spec 2026-10-02 §7, an O3 candidate: `CatalogCopy::may_have_no_reads`)
                        let catalog_zero = f
                            .copies
                            .iter()
                            .any(|cc| cc.tid == c.tid && cc.may_have_no_reads());
                        // RUSTLE_SHARED_CATALOG=1 (multi-sample runs, tools/rustle_samples.sh): the catalog was built
                        // from the pooled reads of several samples, so a copy silent in THIS sample is expected and stays
                        // a target with no reads, as a catalog-unexpressed copy does
                        if n == 0 && !catalog_zero && !shared_catalog() {
                            anyhow::bail!(
                                "--families: {} copy {} ({}:{}-{}) has NO reads in {contig}:{lo}-{hi} of \
                                 {}. It cannot be assigned, and silently dropping it would understate the \
                                 family's copy count. Check the BAM is the one the catalog was built from \
                                 (subset BAMs are the recurring trap here).",
                                cf.family_id, c.tid, c.chrom, c.start, c.end, args.bam
                            );
                        }
                    }
                    v.push(cf);
                }
                Some(v)
            }
        };
        // ⭐ THE AS-TIED GATE (default on). AS evidence needs every placement of a molecule, so it is
        // computed on the full record set; then non-tied molecules leave BEFORE the certificate. A unique
        // mapper is not O2's business and is never assigned. `--no-as-tied-only` skips this block.
        let mut uniq_reads: Vec<(String, u64, u64, Vec<(u64, u64)>)> = Vec::new();
        if !args.no_as_tied_only && !streaming {
            let ev = as_evidence_per_read(&bam_reads, !args.no_as_tied_only);
            let mut tied: DetHashSet<&str> = DetHashSet::default();
            let mut all: DetHashSet<&str> = DetHashSet::default();
            for (br, e) in bam_reads.iter().zip(ev.iter()) {
                all.insert(br.name.as_str());
                if gate_tied(e, args.as_tie_ratio, args.tie_ms, guard_on(args.primary_on_family, args.tie_ms, args.no_primary_on_family)) {
                    tied.insert(br.name.as_str());
                }
            }
            let n_tied = tied.len();
            let (n_all, n_rec) = light_counts.unwrap_or((all.len(), bam_reads.len()));
            let mut tied_owned: DetHashSet<String> =
                tied.into_iter().map(|s| s.to_string()).collect();
            // ⭐ §6gz: which tied molecules have a tied placement OUTSIDE every supplied family UNIT?
            // ⚠ The test is against the UNIT SPAN (`start`/`end`, the read-supported exon chain), NOT the
            // padded read-star locus: the locus is exactly what swallowed EIF3C into NPIP copy 16 (its locus
            // 28,982,252–29,053,456 contains EIF3C; its unit starts at 29,016,080), and a first form of this
            // detector that used the locus flagged 541 of the 4,706 leaks — it defined "inside" by the
            // swallowing target. A tied record overlapping no unit is a competitor O2 will never score ⟹ the
            // molecule is registered and can never be `Assigned`. Only meaningful with --families.
            // ⚠ Ruling R15 (2026-10-02): ONE kind of sweep skips this block, a region bound to no family (`supplied`
            // empty) that holds a read window of a cross-chromosome family (`xchrom_windows`). Such a family binds to
            // its `~xchrom~` key (every O3 candidate family does, spec 2026-10-02 §7), so its real regions are swept
            // with no unit to be outside of: registering every tied molecule there (a process-wide registry, read when
            // the `~xchrom~` keys are swept, last) demoted the family's own `Assigned` verdicts to `Tied`. The price:
            // the family's own sweep reads only its copy windows, so a tied placement elsewhere in such a region is
            // now registered by no sweep. Every other family-less sweep (no cross-chromosome window there: e.g. the
            // whole-contig regions around a single-chromosome catalog) registers as before 2026-10-02 (a3564999 had
            // skipped them all: final review C2). The copy-set bit (§6hp) and §6hd below are relative to the same
            // units and skip with it (§6hd admits nothing without a unit anyway).
            let mut n_outside = 0usize;
            let skip_family_less = supplied.as_deref().is_some_and(|s| s.is_empty())
                && xchrom_windows
                    .iter()
                    .any(|(c, a, b)| c == contig && *a < hi && *b > lo);
            if let Some(sup) = supplied.as_deref().filter(|_| !skip_family_less) {
                let targets: Vec<(String, u64, u64)> = sup
                    .iter()
                    .flat_map(|f| f.copies.iter())
                    .map(|c| (c.chrom.clone(), c.start, c.end))
                    .collect();
                // parallel to `targets`: the catalog copy index of each unit (`--gtf-copy-set`)
                let target_idx: Vec<String> = sup
                    .iter()
                    .flat_map(|f| f.copies.iter())
                    .map(|c| {
                        catalog_index
                            .as_ref()
                            .and_then(|ix| ix.get(&c.tid))
                            .map(|(_, i)| i.to_string())
                            .unwrap_or_default()
                    })
                    .collect();
                // per molecule: best (AS, ms) over its records
                let best_as: DetHashMap<&str, (i32, i32)> = bam_reads
                    .iter()
                    .filter(|br| tied_owned.contains(&br.name) && !br.is_supplementary)
                    .fold(DetHashMap::default(), |mut m, br| {
                        let e = m.entry(br.name.as_str()).or_insert((br.as_score, br.ms));
                        *e = (e.0.max(br.as_score), e.1.max(br.ms));
                        m
                    });
                // one of the tied placements: by the gate's own rule (`as_tied` at the ratio, or `--tie-ms`), so a
                // rival the gate admitted the molecule on is tested too. Default (ratio 1, no --tie-ms): AS == best.
                let tied_placement = |br: &rustle::denovo_assemble::BamRead| {
                    is_tied_placement((br.as_score, br.ms), best_as[br.name.as_str()], args.as_tie_ratio, args.tie_ms)
                };
                let on = |spans: &[(String, u64, u64)], br: &rustle::denovo_assemble::BamRead| unit_under(spans, br).is_some();
                // molecules with a tied placement on one of this region's units: a placement of theirs on a
                // cross-chromosome copy stays outside (this family never scores it)
                let touches_units: DetHashSet<&str> = bam_reads
                    .iter()
                    .filter(|br| tied_owned.contains(&br.name) && !br.is_supplementary)
                    .filter(|br| tied_placement(br) && on(&targets, br))
                    .map(|br| br.name.as_str())
                    .collect();
                let mut flagged: DetHashSet<&str> = DetHashSet::default();
                for br in bam_reads
                    .iter()
                    .filter(|br| tied_owned.contains(&br.name) && !br.is_supplementary)
                {
                    if !tied_placement(br) {
                        continue;
                    }
                    let (s0, e0) = (br.read.ref_start, read_ref_end(&br.read));
                    let inside = on(&targets, br)
                        || (!touches_units.contains(br.name.as_str()) && on(&xchrom_copies, br));
                    if !inside {
                        flagged.insert(br.name.as_str());
                        // A6: name the outside placement's own locus, not just the fact it exists.
                        // `s0` is 0-based (`AlignedRead::ref_start`); every other coordinate this binary
                        // emits into a GTF attribute is 1-based (the exon/transcript rows below, `+ 1`), so
                        // the registered start needs the same `+ 1` or the printed `outside:chrom:start-end`
                        // token is off by one relative to the file it sits in.
                        rustle::copy_assign::copy_assign_pipeline::register_tie_outside_locus(
                            &br.name,
                            &br.chrom,
                            s0 + 1,
                            e0,
                        );
                    }
                    if args.gtf_copy_set && !args.no_gtf_copy_set {
                        // the copy SET of an undecided isoform (§6hn): catalog indices at the tied placements
                        let hit = unit_under(&targets, br);
                        let mut reg = TIE_SET.get_or_init(Default::default).lock().unwrap();
                        let e = reg
                            .entry(br.name.clone())
                            .or_insert_with(|| (std::collections::BTreeSet::new(), false));
                        match hit.and_then(|i| target_idx.get(i)) {
                            Some(idx) => {
                                e.0.insert(idx.clone());
                            }
                            None => e.1 = true,
                        }
                    }
                }
                n_outside = flagged.len();
                for n in flagged {
                    rustle::copy_assign::copy_assign_pipeline::register_tie_outside(n);
                }
                // ⭐ §6hd: aligner self-disagreement. Per molecule: the unit index of its PRIMARY record and of
                // its best-AS record(s), both by unit-span overlap (same `targets` as above). Disagree ⟹ admit.
                if args.admit_aligner_disagreement {
                    let unit_of = |br: &rustle::denovo_assemble::BamRead| -> Option<usize> { unit_under(&targets, br) };
                    let mut prim: DetHashMap<&str, Option<usize>> = DetHashMap::default();
                    let mut best: DetHashMap<&str, (i32, Vec<Option<usize>>)> =
                        DetHashMap::default();
                    for br in bam_reads.iter().filter(|br| !br.is_supplementary) {
                        let u = unit_of(br);
                        if !br.is_secondary {
                            prim.insert(br.name.as_str(), u);
                        }
                        let e = best
                            .entry(br.name.as_str())
                            .or_insert((br.as_score, Vec::new()));
                        if br.as_score > e.0 {
                            *e = (br.as_score, vec![u]);
                        } else if br.as_score == e.0 {
                            e.1.push(u);
                        }
                    }
                    let mut n_dis = 0usize;
                    for (name, pu) in &prim {
                        if tied_owned.contains(*name) {
                            continue; // already admitted by the AS tie
                        }
                        let Some(pu) = pu else { continue }; // primary outside every unit: not this family's
                        let Some((_, bus)) = best.get(name) else {
                            continue;
                        };
                        // disagreement = the primary's unit is NOT among the best-AS units, and some best-AS
                        // record IS inside a unit (a best-AS placement outside every unit is the §6gz case)
                        if !bus.contains(&Some(*pu)) && bus.iter().any(|u| u.is_some()) {
                            tied_owned.insert(name.to_string());
                            register_disagreement(name);
                            n_dis += 1;
                        }
                    }
                    GATE_MOL_DISAGREE.fetch_add(n_dis, std::sync::atomic::Ordering::Relaxed);
                }
            }
            GATE_MOL_OUTSIDE.fetch_add(n_outside, std::sync::atomic::Ordering::Relaxed);
            if args.gtf_copy_set && !args.no_gtf_copy_set {
                for br in bam_reads.iter().filter(|br| {
                    !tied_owned.contains(&br.name) && !br.is_secondary && !br.is_supplementary
                }) {
                    let bl = br.read.exon_blocks();
                    let chain: Vec<(u64, u64)> = bl
                        .windows(2)
                        .map(|w| (w[0].1, w[1].0))
                        .filter(|&(a, b)| b > a)
                        .collect();
                    uniq_reads.push((
                        br.chrom.clone(),
                        br.read.ref_start,
                        read_ref_end(&br.read),
                        chain,
                    ));
                }
            }
            bam_reads.retain(|br| tied_owned.contains(&br.name));
            GATE_MOL_ALL.fetch_add(n_all, std::sync::atomic::Ordering::Relaxed);
            GATE_MOL_TIED.fetch_add(n_tied, std::sync::atomic::Ordering::Relaxed);
            GATE_REC_ALL.fetch_add(n_rec, std::sync::atomic::Ordering::Relaxed);
            GATE_REC_TIED.fetch_add(bam_reads.len(), std::sync::atomic::Ordering::Relaxed);
        }
        let t_da = std::time::Instant::now();
        // §6p6 --assemble-only: the assembly path below needs `primary` and nothing detect_and_assign
        // produces, so skip it outright. Empty results keep every downstream writer on its normal path.
        let (mut fams, fallback, dna_needs, linearize_certs) = if args.assemble_only {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        } else {
            detect_and_assign(
                &primary,
                &bam_reads,
                &genome,
                &cfg,
                args.win,
                args.min_copies,
                &params,
                &extra,
                args.absent_copies,
                do_linearize,
                args.linearize_gate,
                &args.fasta,
                supplied.as_deref(),
            )
        };
        if timing && !args.assemble_only {
            eprintln!(
                "[timing] detect_and_assign {contig}:{lo}-{hi}: {:.1}s",
                t_da.elapsed().as_secs_f64()
            );
        }
        // ⭐ --union-certificate: one certificate over the union of each cross-family / outside-tied
        // molecule's candidates, applied to every family's row IN PLACE (`fa.assignments`), so the four
        // status emit sites in the drain agree by construction. It must run HERE: the read sequences the
        // certificate aligns exist only inside this worker (`RegionWork` drops them), which is why
        // `xfam_pass1` -- which runs later, without them -- can only report or demote, never re-score.
        let union = match (
            args.union_certificate && !args.assemble_only,
            supplied.as_deref(),
        ) {
            (true, Some(sup)) => {
                let t_u = std::time::Instant::now();
                let label = |fid: &str, tid: &str, ci: usize| -> String {
                    match catalog_index.as_ref().and_then(|ix| ix.get(tid)) {
                        Some((cf, idx)) => format!("{cf}:{idx}"),
                        None => format!("{fid}:#{ci}"),
                    }
                };
                let s = rustle::denovo_pipeline::union_certificate_pass(
                    &mut fams, sup, &bam_reads, &genome, &params, &label, (args.as_tie_ratio, args.tie_ms),
                );
                eprintln!(
                    "[union] {contig}:{lo}-{hi}: {} molecule(s) in scope, {} scored in {} group(s): assigned to a \
                     family {}, to an outside locus {}, tied {}, ambiguous {}, no result {}; {} left as today (a \
                     tie partner in another region: no primary record loaded here); {} outside pseudo-cop(y/ies) \
                     unbuildable; {} row(s) added ({:.1}s)",
                    s.n_in_scope, s.n_scored(), s.n_groups, s.n_assigned_family, s.n_assigned_outside, s.n_tied,
                    s.n_ambiguous, s.n_no_result, s.n_other_region, s.n_pseudo_unbuildable, s.n_rows_added,
                    t_u.elapsed().as_secs_f64()
                );
                s
            }
            _ => rustle::denovo_pipeline::UnionSummary::default(),
        };
        // ⭐ Part A: route each molecule's GTF assembly contribution through its O2 PSV-resolved origin
        // instead of the aligner's primary flag. Under --assemble-only (or when no family was detected) the
        // historical primary pool is used byte-identically.
        let resolved_primary: Vec<PrimaryRead> = if args.assemble_only || fams.is_empty() {
            primary.clone()
        } else {
            // Helper: reduce a BamRead (primary or routed secondary/supplementary) to the Pass-1 input shape.
            let bam_to_primary = |br: &BamRead| -> PrimaryRead {
                let exons = br.read.exon_blocks();
                let introns: Vec<(u64, u64)> = exons.windows(2).map(|w| (w[0].1, w[1].0)).collect();
                PrimaryRead {
                    chrom: br.chrom.clone(),
                    ref_start: br.read.ref_start,
                    ref_end: exons.last().map(|e| e.1).unwrap_or(br.read.ref_start),
                    introns,
                    reverse: br.reverse,
                }
            };
            // 1. read_name -> best (bam_reads index, Assignment) across all families.
            //    Prefer Assigned > Tied > Ambiguous; break ties by n_decisive then log_lr_margin.
            let mut best_by_name: DetHashMap<String, (usize, &Assignment)> = DetHashMap::default();
            for fa in &fams {
                for &(ri, ref assignment) in &fa.assignments {
                    if let Some(br) = bam_reads.get(ri) {
                        let name = br.name.clone();
                        let keep = match best_by_name.get(&name) {
                            None => true,
                            Some((_, cur)) => {
                                let rank = |s: AssignStatus| match s {
                                    AssignStatus::Assigned => 2,
                                    AssignStatus::Tied => 1,
                                    AssignStatus::Ambiguous => 0,
                                };
                                let (r_new, r_cur) = (rank(assignment.status), rank(cur.status));
                                r_new > r_cur
                                    || (r_new == r_cur
                                        && (assignment.n_decisive > cur.n_decisive
                                            || (assignment.n_decisive == cur.n_decisive
                                                && assignment.log_lr_margin > cur.log_lr_margin)))
                            }
                        };
                        if keep {
                            best_by_name.insert(name, (ri, assignment));
                        }
                    }
                }
            }
            // 2. Look up each input primary record by coordinate key to recover its molecule name, then swap
            //    in the PSV-resolved BamRead (with secondary/supplementary flags cleared) when available.
            let mut key_to_idx: DetHashMap<(String, u64, u64, Vec<(u64, u64)>), usize> =
                DetHashMap::default();
            for (ri, br) in bam_reads.iter().enumerate() {
                if br.is_secondary || br.is_supplementary {
                    continue;
                }
                let exons = br.read.exon_blocks();
                let introns: Vec<(u64, u64)> = exons.windows(2).map(|w| (w[0].1, w[1].0)).collect();
                let ref_end = exons.last().map(|e| e.1).unwrap_or(br.read.ref_start);
                let key = (br.chrom.clone(), br.read.ref_start, ref_end, introns);
                key_to_idx.entry(key).or_insert(ri);
            }
            primary
                .iter()
                .map(|pr| {
                    let key = (
                        pr.chrom.clone(),
                        pr.ref_start,
                        pr.ref_end,
                        pr.introns.clone(),
                    );
                    if let Some(&pri_idx) = key_to_idx.get(&key) {
                        let name = &bam_reads[pri_idx].name;
                        if let Some(&(ri, _assignment)) = best_by_name.get(name) {
                            if let Some(br) = bam_reads.get(ri) {
                                let mut rep = br.clone();
                                rep.is_secondary = false;
                                rep.is_supplementary = false;
                                return bam_to_primary(&rep);
                            }
                        }
                    }
                    pr.clone()
                })
                .collect()
        };
        // FLAIR-style isoform assembly for the optional GTF (intron-chain collapse -> gate -> gene grouping).
        // Recomputed here only under --gtf (cheap: pass1/gate are ~0s); independent of the assignment.
        let transcripts: Vec<TranscriptRec> = if args.gtf {
            // §6m5 / PREREG 6d586b2d: read-isoform widening. `--read-isoform-k 0` (the default) is the
            // explicit no-op, so this line is byte-identical to the previous `pass1_skeletons` call.
            let skeletons = match streamed.take() {
                Some(s) => s,
                None => pass1_skeletons_widened_compat(
                    &resolved_primary,
                    cfg.pass1_min_reads,
                    1,
                    None,
                    args.read_isoform_k,
                    rustle::denovo_assemble::AdmitOpts { mode: if args.direct_transfrags_union { rustle::denovo_assemble::ChainAdmission::DirectUnion } else if args.direct_transfrags { rustle::denovo_assemble::ChainAdmission::Direct } else if args.compat_support { rustle::denovo_assemble::ChainAdmission::Compat } else { rustle::denovo_assemble::ChainAdmission::Exact }, credit: match args.transfer_credit.as_str() { "full" => rustle::denovo_assemble::TransferCredit::Full, "best" => rustle::denovo_assemble::TransferCredit::Best, _ => rustle::denovo_assemble::TransferCredit::Split }, snap_w: args.read_junction_snap, spliced_min_reads: args.min_chain_reads, extend: args.extend_transfrags, transfer_ends: args.transfer_ends },
                ),
            };
            // (The opt-in fuzzy junction merge, RUSTLE_JUNCTION_FUZZ_BP, sat here; measured net-negative on chr20 —
            // register r842 — and removed 2026-09-24, tag `notebook-2026-09-24`.)
            // §6m6 follow-up: localise where pass-1 skeletons die before the GTF. `RUSTLE_GATE_CENSUS=1`
            // only PRINTS — the transcripts are the same objects either way.
            let iso = if matches!(std::env::var("RUSTLE_GATE_CENSUS"), Ok(v) if v != "0" && !v.is_empty())
            {
                let use_rs = matches!(std::env::var("RUSTLE_READ_STRAND"), Ok(v) if v != "0" && !v.is_empty());
                let margin: f64 = rustle::env_opt("RUSTLE_READ_STRAND_MARGIN")
                    .unwrap_or(0.90);
                let (iso, c) = assemble_gate_census(&skeletons, &genome, &cfg.gate, use_rs, margin);
                eprintln!(
                    "[gate-census] {} skeletons -> kept {} | rejected: reads {} span {} seq(motif/coords) {} len {}",
                    c.total(), c.kept, c.rej_reads, c.rej_span, c.rej_seq, c.rej_len
                );
                iso
            } else {
                assemble_gate(&skeletons, &genome, &cfg.gate)
            };
            let groups = collapse_loci_groups(&iso);
            let gene_names = unique_gene_names(&groups, |g| iso[g].tid.as_str());
            iso.iter()
                .enumerate()
                .map(|(i, t)| TranscriptRec {
                    tid: t.tid.clone(),
                    gene_tid: gene_names[&groups[i]].clone(),
                    chrom: t.chrom.clone(),
                    start: t.start,
                    end: t.end,
                    strand: t.strand,
                    introns: t.introns.clone(),
                    n_reads: t.n_reads,
                })
                .collect()
        } else {
            Vec::new()
        };
        let read_names: Vec<String> = bam_reads.iter().map(|r| r.name.clone()).collect();
        let read_chrom: Vec<String> = bam_reads.iter().map(|r| r.chrom.clone()).collect();
        let read_mapqs: Vec<u8> = bam_reads.iter().map(|r| r.mapq).collect();
        let read_spans: Vec<(u64, u64, u8)> = bam_reads
            .iter()
            .map(|r| {
                (
                    r.read.ref_start,
                    read_ref_end(&r.read),
                    (r.is_secondary as u8) | ((r.is_supplementary as u8) << 1),
                )
            })
            .collect();
        let read_blocks: Vec<Vec<(u64, u64)>> =
            bam_reads.iter().map(|r| r.read.exon_blocks()).collect();
        let read_strand: Vec<char> = bam_reads
            .iter()
            .map(|r| match (r.ts, r.reverse) {
                (Some('+'), rev) => {
                    if rev {
                        '-'
                    } else {
                        '+'
                    }
                }
                (Some('-'), rev) => {
                    if rev {
                        '+'
                    } else {
                        '-'
                    }
                }
                (_, rev) => {
                    if rev {
                        '-'
                    } else {
                        '+'
                    }
                }
            })
            .collect();
        let as_ev = as_evidence_per_read(&bam_reads, !args.no_as_tied_only);
        let n_mapped = if streaming {
            n_mapped_streamed
        } else {
            bam_reads.len()
        };
        // O3 (Task 5, Phase 1 of the flag-pass wiring): per-family raw pair statistics + orphan-locus scan.
        // Only runs when the flag is set -- the `if` guards every allocation and every minimap2 realign
        // call, so the unset path is untouched (byte-identical `RegionWork` in every other field).
        let (o3_raw_pairs, o3_orphan_loci): (Vec<_>, Vec<_>) = if args.flag_missing_copies {
            let mut pairs = Vec::new();
            let mut loci = Vec::new();
            // Fix 1 (Task 6, revised per review): `bench/missing_copy_flag_pass.py`'s outer loop (lines 76-82)
            // rebuilds its `A`/`targets` lookup FRESH, per family, from that ONE family's own
            // `A.assignments.tsv` -- each `fam_*` sweep is a separate, single-family `copy_assign`
            // invocation. There is no cross-family lookback anywhere in the Python: a read that actually
            // belongs to a neighboring family is let into the locus cluster and reclassified afterward by
            // the genome-wide `other_family`/`annotated_no_unit`/`unannotated` classifier
            // (`bench/missing_copy_flag_pass.py:148-149`, ported as `classify_orphan_locus` below), not excluded
            // upstream. Pooling every family in `fams` into one map (the previous version of this fix) is
            // therefore not a faithful port, and has its own bug on top: when two co-located families both
            // claim the same read (measured as real on this codebase's own data -- see
            // `copy_assign.rs:771-831`'s `xfam_pass1` docs), a plain `DetHashMap::insert` lets whichever
            // family is iterated last silently overwrite the other's verdict, with no reconciliation (that
            // reconciliation is `xfam_pass1`'s job, and it runs later, in the serial drain, after this
            // `compute()` closure has already finished). So this is scoped to `fa.assignments` ONLY --
            // built fresh inside the `for fa in &fams` loop, per family, exactly like the Python.
            for fa in &fams {
                let fa_verdict: DetHashMap<&str, (bool, usize)> = fa
                    .assignments
                    .iter()
                    .filter_map(|&(ri, ref a)| {
                        bam_reads
                            .get(ri)
                            .map(|br| (br.name.as_str(), (a.origin_rejected, a.n_candidates)))
                    })
                    .collect();
                // Resolve catalog_copy_idx -> (chrom, start, end, locus_extent): fa.copy_spans is indexed by
                // the SWEEP's own internal position (`ci`); catalog_copy_idx is the CATALOG's own separate
                // namespace (see `cat_idx_of`, further down in this same file) -- rebuild the mapping via
                // fa.copy_tids + catalog_index, the same pattern the assignment-row loop already uses.
                // The locus extent (§L2, `register_locus_extent`/`locus_extent_of`, populated from the
                // catalog's `locus_start`/`locus_end` columns by `catalog_input.rs`) is threaded through
                // here so `detect_missing_copy_pairs` can realign against the SAME target window
                // `bench/missing_copy_flag_pass.py`'s `detector()` does -- Task 7's reproduction-gate fix: the bare
                // copy span alone under-/over-sizes the window whenever it differs from the L2 extent.
                //
                // Fix 1 (final whole-branch review, confirmed live on Task 8's real output -- 8 rows/arm):
                // `fa` is a LOCALLY co-located physical family, which can group copies from MORE THAN ONE
                // true catalog family (`cf`). Keying `copy_span_by_catalog_idx`/`rejected_by_idx`/
                // `accepted_by_idx` by BARE `cidx` across the whole `fa` (the pre-fix design) had two bugs:
                // (a) two catalog copies from DIFFERENT `cf`s that happen to share a bare index silently
                // overwrote each other's window/read-pool entry (pool-mixing corruption), and (b) the pair
                // detector was called with `&fa.family_id` (the LOCAL id) as `RawPair.family_id`, a
                // different namespace than `JoinRow.family_id` (always the TRUE `cf`, read at that row's
                // own construction site further down) -- so the later `o3_flags.get(&(r.family_id,
                // r.copy_idx))` lookup silently missed for every such row, indistinguishable from "never
                // tested". Fixed by partitioning `fa`'s own copies by their TRUE `cf` BEFORE building any
                // lookup map: within one `cf`'s own partition a bare `cidx` is safe (catalog copy indices
                // are unique within a single catalog family), and `detect_missing_copy_pairs` is called
                // once per `cf` with that `cf` itself as `family_id`, exactly matching `JoinRow.family_id`.
                let mut copy_span_by_cf: DetHashMap<
                    String,
                    DetHashMap<String, (String, u64, u64, Option<(u64, u64)>)>,
                > = DetHashMap::default();
                for (ci, tid) in fa.copy_tids.iter().enumerate() {
                    if let Some((cf, cidx)) = catalog_index.as_ref().and_then(|ix| ix.get(tid)) {
                        if let Some((chrom, s, e)) = fa.copy_spans.get(ci) {
                            let locus =
                                rustle::copy_assign::copy_assign_pipeline::locus_extent_of(tid);
                            copy_span_by_cf
                                .entry(cf.clone())
                                .or_default()
                                .insert(cidx.to_string(), (chrom.clone(), *s, *e, locus));
                        }
                    }
                }
                // Task 7 fix (reproduction-gate finding): `bench/missing_copy_flag_pass.py`'s `truth` dict gates
                // EVERY read entering the detector on its PRIMARY alignment record physically overlapping
                // at least one of this family's own copy spans (lines 83-96: `for i, r in cp.items(): for a
                // in BAM.fetch(c, s, e): ... if a.flag & 2308: continue ...`). `catalog_copy_idx`
                // (`assignment.best_copy` here) is O2's INFERRED origin call, which for a MAPQ-0
                // multimapper can point to a copy the read's primary never physically touched -- Python
                // only trusts a read as "this copy's own abandoned reads" evidence when the primary
                // actually landed there. Measured without this gate: MCL106 copy 0 tested 25 origin-rejected
                // reads against Python's 9 (all 16 extra had their primary elsewhere), and genome-wide on
                // the 76-family sweep_v13 substrate the omission inflated 173 Python-tested pairs to 272
                // and 50 Python flags to 144, including `structural`-class flags Python's own detector
                // never produces on this substrate.
                //
                // `truth_copy[name] = (cidx, overlap)`: the candidate copy whose span the read's PRIMARY
                // overlaps MOST (ties keep the first-seen candidate, matching Python's strict `>` compare
                // over `cp.items()`'s insertion order). Built once per family from `bam_reads` (already
                // resident for the region) instead of a second BAM fetch. Extracted as `best_overlap_truth_copy`
                // (below) so the tie-break is directly unit-testable.
                let truth_copy = best_overlap_truth_copy(
                    &bam_reads,
                    &fa.copy_spans,
                    &fa.copy_tids,
                    catalog_index.as_ref(),
                );
                // Group this family's bam_reads by best-candidate catalog_copy_idx, split into rejected
                // (origin_rejected==true) and accepted (this family's own certificate-passed reads at that
                // copy), NOW bucketed by (cf, cidx) rather than bare cidx (Fix 1 above -- `cf` here is the
                // TRUE catalog family of `assignment.best_copy`'s own tid, captured instead of discarded).
                // `Assignment` (src/copy_assign.rs:101-146) carries `best_copy: usize`
                // (an index into `copy_tids`/`copy_spans`, the same namespace `ci` uses above -- `.get()`,
                // not direct indexing, since no invariant here guarantees every family's assignments stay
                // in range), `status: AssignStatus` (Assigned/Ambiguous/Tied) and `origin_rejected: bool`.
                let mut rejected_by_cf: DetHashMap<
                    String,
                    DetHashMap<String, Vec<(String, Vec<u8>)>>,
                > = DetHashMap::default();
                let mut accepted_by_cf: DetHashMap<
                    String,
                    DetHashMap<String, Vec<(String, Vec<u8>)>>,
                > = DetHashMap::default();
                for &(read_i, ref assignment) in &fa.assignments {
                    let Some(br) = bam_reads.get(read_i) else {
                        continue;
                    };
                    let Some(tid) = fa.copy_tids.get(assignment.best_copy) else {
                        continue;
                    };
                    let Some((cf, cidx)) = catalog_index.as_ref().and_then(|ix| ix.get(tid)) else {
                        continue;
                    };
                    let cidx = cidx.to_string();
                    // Python's `n in truth` gate: rejected reads need a primary overlapping ANY of this
                    // family's copies (grouped by O2's own best-copy call, which may differ from the
                    // truth-copy); control/accepted reads need the primary's OWN best-overlap copy to BE
                    // the candidate under test (`truth[n][0] == y` in the Python) AND not be rejected --
                    // that is `ctl_names`'s full condition (`bench/missing_copy_flag_pass.py:109`): `truth[n][0] ==
                    // y and A[n]['origin_rejected'] != '1' and A[n]['catalog_copy_idx'] == y`. Note there is
                    // NO status/verdict condition -- Python's own inline comment says so explicitly: "any
                    // MAPQ, any status: NPIP copies have few MAPQ-60 reads". A prior version of this code
                    // additionally required `assignment.status == AssignStatus::Assigned`, which is NOT in
                    // Python and is stricter: on `sweep_v13` it collapsed MCL1_073242 copy 15's true
                    // 31-read control pool to 1 read (forcing `Untestable` instead of Python's real
                    // verdict) and affected 8 (family, copy) groups genome-wide (docs/o1_ledger.md §6ib).
                    // Follow-up fix (final whole-branch review, round 2): compare BOTH `truth_cf` and
                    // `truth_cidx` against this assignment's own `(cf, cidx)` -- bare `cidx` equality alone
                    // (the pre-fix comparison) can succeed for the WRONG reason when two catalog copies from
                    // DIFFERENT families share a bare index inside the same `fa` (see `best_overlap_truth_copy`'s
                    // own doc comment).
                    let Some(((truth_cf, truth_cidx), _)) = truth_copy.get(br.name.as_str()) else {
                        continue;
                    };
                    let entry = (br.name.clone(), br.read.seq.clone());
                    if assignment.origin_rejected {
                        rejected_by_cf
                            .entry(cf.clone())
                            .or_default()
                            .entry(cidx)
                            .or_default()
                            .push(entry);
                    } else if truth_cf == cf && *truth_cidx == cidx {
                        accepted_by_cf
                            .entry(cf.clone())
                            .or_default()
                            .entry(cidx)
                            .or_default()
                            .push(entry);
                    }
                }
                // Fix 1: one `detect_missing_copy_pairs` call PER real catalog family (`cf`) present among
                // this `fa`'s own copies, passing that TRUE `cf` as `family_id` (not `fa.family_id`, the
                // local co-located id) -- makes `RawPair.family_id` always equal `JoinRow.family_id`, closing
                // the namespace mismatch above. `cfs` sorted for run-to-run determinism (this diff's
                // BTreeMap-everywhere discipline elsewhere).
                let mut cfs: Vec<&String> = copy_span_by_cf.keys().collect();
                cfs.sort();
                let empty_rej: DetHashMap<String, Vec<(String, Vec<u8>)>> = DetHashMap::default();
                let empty_acc: DetHashMap<String, Vec<(String, Vec<u8>)>> = DetHashMap::default();
                for cf in cfs {
                    let spans = copy_span_by_cf.get(cf).unwrap();
                    let rej = rejected_by_cf.get(cf).unwrap_or(&empty_rej);
                    let acc = accepted_by_cf.get(cf).unwrap_or(&empty_acc);
                    // Fix 3 (Task 6, carried forward from Task 5's review): iterating a DetHashMap's `.keys()`
                    // is nondeterministic order -- sort by `copy_idx` so `o3_raw_pairs` (and therefore its
                    // `family_join.tsv`/`missing_copy_loci.tsv` row order) is stable run-to-run.
                    let mut inputs: Vec<rustle::missing_copy::missing_copy_flag_pass::PairInput> =
                        spans
                            .keys()
                            .map(|cidx| {
                                rustle::missing_copy::missing_copy_flag_pass::PairInput {
                                    copy_idx: cidx.clone(),
                                    // CatalogCopy::partner is not threaded through FamilyAssignment yet -- default
                                    // false never OVER-claims a partner exclusion (see the design doc's is_partner note).
                                    is_partner: false,
                                    rejected: rej.get(cidx).cloned().unwrap_or_default(),
                                    accepted: acc.get(cidx).cloned().unwrap_or_default(),
                                }
                            })
                            .collect();
                    inputs.sort_by(|a, b| a.copy_idx.cmp(&b.copy_idx));
                    pairs.extend(
                        rustle::missing_copy::missing_copy_flag_pass::detect_missing_copy_pairs(
                            cf, spans, &genome, &inputs, &o3_params,
                        ),
                    );
                }
                // Orphan-locus scan: bam_reads whose primary lands outside every unit of this family,
                // clustered by proximity (<=5kb gap, matching bench/missing_copy_flag_pass.py), classified via the
                // shared genome-wide indices built once above.
                let fam_units: Vec<(String, u64, u64)> = fa.copy_spans.clone();
                let mut outside: Vec<&BamRead> = bam_reads
                    .iter()
                    .filter(|br| !br.is_secondary && !br.is_supplementary)
                    .filter(|br| {
                        // Fix 3 (final whole-branch review): this used to be a genomic-SPAN overlap check
                        // (`ref_start < e && s < ref_end`), the exact bug class Task 7 already fixed at the
                        // pair-detector's truth-overlap gate via `block_overlap()` -- a read whose intron (an
                        // `N` CIGAR op) merely SPANS a unit without any aligned block actually landing inside
                        // it was wrongly counted "inside", undercounting orphans. Now uses the same
                        // aligned-block overlap `block_overlap()` (M/=/X runs only) the truth gate uses.
                        !fam_units
                            .iter()
                            .any(|(c, s, e)| br.chrom == *c && block_overlap(&br.read, *s, *e) > 0)
                    })
                    // Fix 1 (Task 6, revised): restrict to reads that are demonstrably ORPHANED for `fa`
                    // specifically -- present in `fa`'s own assignments (i.e. `fa` actually considered this
                    // read as a candidate) with that assignment rejected or with no candidate copy at all.
                    // A read absent from `fa.assignments` is excluded either way, matching the Python: if
                    // `fa` never considered the read, that says nothing about whether it is an orphan FOR
                    // `fa`'s purposes. See the `fa_verdict` comment above for why this must not be pooled
                    // across `fams`.
                    .filter(|br| {
                        fa_verdict
                            .get(br.name.as_str())
                            .map_or(false, |&(rejected, n_cand)| rejected || n_cand == 0)
                    })
                    .collect();
                outside.sort_by(|a, b| {
                    (a.chrom.as_str(), a.read.ref_start).cmp(&(b.chrom.as_str(), b.read.ref_start))
                });
                // Follow-up fix (final whole-branch review, round 2): `classify_orphan_locus`'s exclusion
                // test also used to take `&fa.family_id` -- the LOCAL co-located group's own (possibly
                // arbitrary) label, not necessarily any real catalog family id. Since `fa` can bundle more
                // than one true catalog family (Fix 1's own finding), the correct "self" set for this
                // exclusion is EVERY true catalog family id present among `fa`'s own copies -- exactly
                // `copy_span_by_cf`'s key set, already built above.
                let own_family_ids: DetHashSet<String> = copy_span_by_cf.keys().cloned().collect();
                // Minor (final whole-branch review, "n_orphans hardcoded 0" parked in Task 6): a TRUE orphan
                // (`n_candidates==0`, nowhere to go at all) is a strict subset of this cluster's members
                // (which also include merely-rejected-but-had-a-candidate reads, per the `fa_verdict` filter
                // above) -- `fa_verdict` already carries `n_candidates` per read name, matching
                // `bench/missing_copy_flag_pass.py`'s own `n_orph = sum(1 for a in reads if
                // A[a.query_name].get('n_candidates','1')=='0')`.
                let mut clusters: Vec<(String, u64, u64, usize, usize)> = Vec::new();
                for br in &outside {
                    let end = read_ref_end(&br.read);
                    let is_true_orphan = fa_verdict
                        .get(br.name.as_str())
                        .map_or(false, |&(_, n_cand)| n_cand == 0);
                    if let Some(last) = clusters.last_mut() {
                        if last.0 == br.chrom && br.read.ref_start.saturating_sub(last.2) <= 5000 {
                            last.2 = last.2.max(end);
                            last.3 += 1;
                            if is_true_orphan {
                                last.4 += 1;
                            }
                            continue;
                        }
                    }
                    clusters.push((
                        br.chrom.clone(),
                        br.read.ref_start,
                        end,
                        1,
                        if is_true_orphan { 1 } else { 0 },
                    ));
                }
                for (chrom, start, end, n_reads, n_orphans) in clusters {
                    if n_reads < 3 {
                        continue;
                    }
                    let (class, n_genes, other_units) =
                        rustle::missing_copy::missing_copy_flag_pass::classify_orphan_locus(
                            &chrom,
                            start,
                            end,
                            &own_family_ids,
                            &o3_all_units_by_chrom,
                            &o3_genes_by_chrom,
                        );
                    loci.push(rustle::missing_copy::missing_copy_flag_pass::OrphanLocus {
                        chrom,
                        start,
                        end,
                        n_reads,
                        n_orphans,
                        class,
                        n_genes_overlapping: n_genes,
                        other_family_units: other_units,
                    });
                }
            }
            (pairs, loci)
        } else {
            (Vec::new(), Vec::new())
        };
        // Read-seeded copy discovery (opt-in, --discover-copies): cluster AS-tied reads' out-of-catalog
        // placements into candidate new copies. Gated the same way as the O3 block above -- empty Vec, no
        // allocation, when the flag is unset.
        let discovered: Vec<rustle::copy_graph::copy_discovery::DiscoveredCopy> =
            if args.discover_copies {
                // The region's AS-tied reads are extracted ONCE; `discover_copies_for_family` then restricts
                // them, per family, to the reads that family actually considered (`fa.assignments`) before
                // clustering. Pooling them across families is the cross-family attribution bug the final
                // whole-branch review caught -- see that function's own doc comment.
                let tied = rustle::copy_graph::copy_discovery::tie_partner_placements(&bam_reads, (args.as_tie_ratio, args.tie_ms));
                fams.iter()
                    .flat_map(|fa| discover_copies_for_family(fa, &bam_reads, &tied))
                    .collect()
            } else {
                Vec::new()
            };
        Ok(Some(RegionWork {
            contig: contig.clone(),
            lo,
            hi,
            read_names,
            read_chrom,
            read_mapqs,
            read_spans,
            read_blocks,
            read_strand,
            as_ev,
            n_mapped,
            fams,
            fallback,
            dna_needs,
            linearize_certs,
            transcripts,
            uniq_reads,
            o3_raw_pairs,
            o3_orphan_loci,
            discovered,
            union,
            readthrough,
            tss: tss_ev,
            bridge: bridge_ev,
        }))
    };
    // Compute all regions (out-of-order across contigs when region_threads > 1), collected in the flat order.
    let batch: usize = flat.len().max(1);
    let mut works: Vec<RegionWork> = Vec::with_capacity(flat.len());
    // raw transcript id -> the region that emitted it, per contig (ids are made unique per region only, below)
    let mut tid_region: DetHashMap<String, DetHashMap<String, (u64, u64)>> = DetHashMap::default();
    for chunk in flat.chunks(batch) {
        // Regions run on plain OS threads (not a rayon pool): `compute` blocks on the read budget / star
        // slots, and a rayon worker blocked while holding permits can be the thief of another region's
        // inner job -> deadlock (gw4 2026-11-05 hung 7.5 h at 334/936). Inner par_iters use the global pool.
        let mut w: Vec<RegionWork> = if args.region_threads > 1 {
            let next = std::sync::atomic::AtomicUsize::new(0);
            let slots: Vec<std::sync::Mutex<Option<Result<RegionWork>>>> =
                chunk.iter().map(|_| std::sync::Mutex::new(None)).collect();
            let defer = std::env::var("RUSTLE_DISPATCH_DEFER").map(|v| v == "1").unwrap_or(false);
            // r1548 (opt-in): widest hull first so the heaviest region takes the empty pool at t = 0; a region whose
            // budget does not fit now is pushed to `deferred` and drained (blocking) once the main list is exhausted.
            let mut order: Vec<usize> = (0..chunk.len()).collect();
            if defer {
                // gw13: hull span put chr3 (200 Mb) ahead of chr13 (105 Mb, 3.3M records) and chr13 starved again; the
                // BAM-index estimate is in-memory (no decoding) and is the quantity the budget is charged in.
                let est_of = |i: usize| -> u64 {
                    let (c, lo, hi) = &chunk[i];
                    let wins: Vec<(String, u64, u64)> = region_windows
                        .as_ref()
                        .and_then(|w| w.get(&(c.clone(), *lo, *hi)))
                        .cloned()
                        .unwrap_or_else(|| vec![(c.clone(), *lo, *hi)]);
                    bam_cache.as_ref().and_then(|b| b.estimate_records(&args.bam, &wins).ok()).unwrap_or(0)
                };
                let est: Vec<u64> = (0..chunk.len()).map(est_of).collect();
                order.sort_by_key(|&i| (std::cmp::Reverse(est[i]), i));
            }
            // gw14: the other threads raced position 0 for the pool and the drain blocked largest-first (gw9 again).
            // Head gate: nobody acquires before position 0 holds; deferred regions cycle a queue with try_acquire only.
            let deferred: std::sync::Mutex<std::collections::VecDeque<usize>> = std::sync::Mutex::new(Default::default());
            let in_flight = std::sync::atomic::AtomicUsize::new(0);
            let nthreads = args.region_threads.min(chunk.len());
            // audit 2026-11-19: one failed region stops the sweep; the others stop taking regions instead of running for hours
            let failed = std::sync::atomic::AtomicBool::new(false);
            std::thread::scope(|sc| {
                for _ in 0..nthreads {
                    sc.spawn(|| {
                        loop {
                            if failed.load(std::sync::atomic::Ordering::Relaxed) {
                                break;
                            }
                            let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(&i) = order.get(k) else { break };
                            let (c, lo, hi) = &chunk[i];
                            if defer && k > 0 {
                                drop(head_held.1.wait_while(head_held.0.lock().unwrap(), |h| !*h).unwrap());
                            }
                            MAY_DEFER.with(|d| d.set(defer && k > 0));
                            IS_HEAD.with(|h| h.set(defer && k == 0));
                            in_flight.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                            let r = compute(c, *lo, *hi);
                            in_flight.fetch_sub(1, std::sync::atomic::Ordering::SeqCst);
                            IS_HEAD.with(|h| h.set(false));
                            if defer && k == 0 {
                                open_gate(); // covers the error path, where compute returned before holding
                            }
                            if r.is_err() {
                                failed.store(true, std::sync::atomic::Ordering::Relaxed);
                            }
                            match r {
                                Ok(None) => deferred.lock().unwrap().push_back(i),
                                r => *slots[i].lock().unwrap() = Some(r.map(|o| o.expect("not deferred"))),
                            }
                        }
                        if defer {
                            open_gate(); // chunk shorter than the pool: position 0 may never have been this thread's
                        }
                        // rolling retry: pop, try; push back on deferral; done when the queue is empty and nothing
                        // is still running or still being dispatched
                        let mut cycled = 0usize;
                        loop {
                            if failed.load(std::sync::atomic::Ordering::Relaxed) {
                                break;
                            }
                            let front = deferred.lock().unwrap().pop_front();
                            let Some(i) = front else {
                                let busy = in_flight.load(std::sync::atomic::Ordering::SeqCst) > 0
                                    || next.load(std::sync::atomic::Ordering::Relaxed) < order.len() + nthreads;
                                if !busy {
                                    break;
                                }
                                std::thread::sleep(std::time::Duration::from_millis(200));
                                continue;
                            };
                            let (c, lo, hi) = &chunk[i];
                            MAY_DEFER.with(|d| d.set(true));
                            RETRY.with(|r| r.set(true));
                            in_flight.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                            let r = compute(c, *lo, *hi);
                            in_flight.fetch_sub(1, std::sync::atomic::Ordering::SeqCst);
                            RETRY.with(|r| r.set(false));
                            match r {
                                Ok(None) => {
                                    let mut q = deferred.lock().unwrap();
                                    q.push_back(i);
                                    cycled += 1;
                                    if cycled >= q.len() {
                                        cycled = 0;
                                        drop(q);
                                        std::thread::sleep(std::time::Duration::from_millis(200));
                                    }
                                }
                                r => {
                                    cycled = 0;
                                    if r.is_err() {
                                        failed.store(true, std::sync::atomic::Ordering::Relaxed);
                                    }
                                    *slots[i].lock().unwrap() = Some(r.map(|o| o.expect("not deferred")));
                                }
                            }
                        }
                    });
                }
            });
            let done: Vec<Option<Result<_>>> = slots.into_iter().map(|m| m.into_inner().unwrap()).collect();
            if failed.load(std::sync::atomic::Ordering::Relaxed) {
                // the first failure in region order; regions skipped after it hold None
                return Err(done.into_iter().flatten().find_map(|r| r.err()).expect("a failed region left its error"));
            }
            done.into_iter().map(|r| r.expect("region computed")).collect::<Result<Vec<_>>>()?
        } else {
            chunk
                .iter()
                .map(|(c, lo, hi)| compute(c, *lo, *hi).map(|o| o.expect("sequential path never defers")))
                .collect::<Result<Vec<_>>>()?
        };
        works.append(&mut w);
    }
    // ⭐ PREREG_o2_tie_outside_gate_2026-10-13: the §6gz gate once more, now that EVERY region has registered its
    // outside ties. Inside a worker the gate reads a registry the other regions are still filling, so a molecule whose
    // outside placement lies in a region swept later stayed `Assigned` (which ones depended on region order and
    // `--region-threads` timing). Applied here, before the cross-family pass and the drain, every emitted status sees
    // the complete registry. Under --union-certificate the molecules the union pass scored (its rows) are left alone:
    // it scores their outside placements itself; the ones it leaves out of scope (a tie partner in another region)
    // still need this gate (round-10 audit 2026-11-07: they kept the order-dependent in-worker verdict).
    {
        let mut n_late = 0usize;
        for w in works.iter_mut() {
            let scored: DetHashSet<&str> = w.union.rows.iter().map(|r| r.read_name.as_str()).collect();
            n_late += rustle::denovo_pipeline::apply_tie_outside_gate(
                &mut w.fams,
                &w.read_names,
                |r| rustle::copy_assign::copy_assign_pipeline::is_tie_outside(r) && !scored.contains(r),
                params.molecule_pool,
                // the read-star soft abundance is what the worker reports there (the VG re-align leg recomputes it too)
                params.molecule_pool,
            );
        }
        if n_late > 0 {
            eprintln!(
                "[copy_assign] tie-outside gate after all regions: {n_late} row(s) demoted to tied (outside placement \
                 registered by a region swept after the molecule's family)"
            );
        }
    }
    // PASS 1 (read-only): cross-family reconciliation. It must run BEFORE the drain, not as a post-pass
    // over `assign_rows`, because a molecule's status is emitted from `fa.assignments` at FOUR sites
    // inside the drain (`.assignments.tsv`, `.posterior.tsv`, `.psv_reads.tsv`, `.phased_reads.tsv`) plus
    // the two `--phase` graph builders' `Assigned` filters. A post-pass would fix only the first and
    // leave the rest disagreeing with it — `status_consistency_across_outputs` is the regression that
    // catches exactly that. Under `off` this does not run at all.
    let (xfam_conflicts, xfam_demote) = if xfam_mode == XfamMode::Off {
        (Vec::new(), std::collections::BTreeSet::new())
    } else {
        xfam_pass1(&works, region_families.is_some())
    };
    // The status a row is EMITTED with. Under `off`/`report` (and for every non-demoted key) this is
    // `a.status` verbatim, so those arms are byte-identical BY CONSTRUCTION. The `Abstain` test comes
    // FIRST so the other two modes never even build the lookup key.
    let eff_astatus = |read_name: &str,
                       g: usize,
                       f: usize,
                       a: &rustle::copy_assign::Assignment|
     -> AssignStatus {
        if xfam_mode == XfamMode::Abstain
            && matches!(a.status, AssignStatus::Assigned)
            && xfam_demote.contains(&(read_name.to_string(), g, f))
        {
            // Ambiguous, NEVER Tied: `Tied` is reserved for the K=0 identifiability wall
            // (`min_p >= alpha/(n-1)`), and the warning below exists precisely so catalog artifacts do
            // not masquerade as that wall. The intra-family record contradiction already demotes to
            // Ambiguous; the cross-family scope fix inherits the same bucket.
            AssignStatus::Ambiguous
        } else {
            a.status
        }
    };
    let eff_status = |read_name: &str,
                      g: usize,
                      f: usize,
                      a: &rustle::copy_assign::Assignment|
     -> &'static str { status_str(eff_astatus(read_name, g, f, a)) };
    // SERIAL drain (PASS 2) in the original region order — every row push + the `gfam` id counter is
    // exactly the serial path, so the output is byte-identical.
    {
        // every region was computed above, so the side table holds them all: take it ONCE (taking it per region
        // gave the whole table to the first region and "-" to every later one)
        let readthroughs = rustle::copy_assign::copy_assign_pipeline::take_readthroughs();
        for (gwork, work) in works.into_iter().enumerate() {
            let RegionWork {
                contig,
                lo,
                hi,
                read_names,
                read_chrom,
                read_mapqs,
                read_spans,
                read_blocks,
                read_strand,
                as_ev,
                n_mapped,
                fams,
                fallback,
                dna_needs,
                linearize_certs,
                transcripts,
                uniq_reads,
                o3_raw_pairs,
                o3_orphan_loci,
                discovered,
                union,
                readthrough,
                tss,
                bridge,
            } = work;
            // O3 Phase 2 (Task 6): fold this region's raw pair stats + orphan loci into the genome-wide
            // vectors. Nothing is written here -- the Bonferroni threshold in `finalize_flags` needs every
            // region's pairs first, so `family_join.tsv`/`missing_copy_loci.tsv` are written once, after
            // this whole drain loop finishes.
            o3_all_raw_pairs.extend(o3_raw_pairs);
            o3_all_orphan_loci.extend(o3_orphan_loci);
            all_discovered.extend(discovered);
            union_all.absorb(union);
            readthrough_all.absorb(readthrough);
            if let Some(ev) = tss {
                tss_all.absorb(ev);
            }
            if let Some(ev) = bridge {
                bridge_all.absorb(ev)?;
            }
            let contig = &contig;
            let bam_reads = &read_names; // output stage indexes read NAMES (sequences were dropped)
            fallback_all.extend(fallback);
            dna_needs_rows.extend(dna_needs);
            linearize_certs_all.extend(linearize_certs);
            // Best mapq over each MOLECULE's records in this region (only its primary record can be >0).
            // See the `mqs` construction below: the tie-break invariance certificate is a molecule property.
            let mol_mapq: DetHashMap<&str, u8> = {
                let mut m: DetHashMap<&str, u8> = DetHashMap::default();
                for (i, (n, &q)) in bam_reads.iter().zip(read_mapqs.iter()).enumerate() {
                    let e = m.entry(n.as_str()).or_insert(0);
                    // a supplementary (flag bit 2 here) is another segment of the read, not a placement of it
                    if read_spans.get(i).map_or(true, |sp| sp.2 & 2 == 0) {
                        *e = (*e).max(q);
                    }
                }
                m
            };
            // ⭐ §6fq (user, 2026-09-06): the certificate machinery is for the CONTESTED molecules — the ones the
            // aligner could not place (primary MAPQ < 60). An uncontested molecule is assigned to its placement
            // (the copy its primary's blocks overlap most), as any assembler would use it; the certificate is
            // still computed for it and reported (`origin_rejected`), never applied. One sensitivity over every
            // read; abstention only among the contested. `--no-placement-assign` = the machinery on every read.
            // ⭐ §6gz: under the AS-tied gate every molecule that reaches this point is tied by ALIGNMENT SCORE,
            // and a MAPQ of 60 is the aligner's chaining-stage opinion, not a guarantee — one human read
            // carried a MAPQ-60 primary at AS 1323 with three secondaries at AS 1384, and placement put it at
            // the primary's copy after the certificate had rejected every candidate. No tied molecule is ever
            // placed by its primary; placement exists only on the escape path.
            let placement_assign = args.molecule_observations
                && !args.no_molecule_observations
                && !args.no_placement_assign
                && args.no_as_tied_only;
            let mut placement_assigned = 0usize;
            let mut fams = fams;
            // the molecule's PRIMARY record (its highest-MAPQ record): the row's `ri` is the read-star
            // representative, which can be a secondary record at another copy
            let mol_primary: DetHashMap<&str, usize> = {
                let mut m: DetHashMap<&str, usize> = DetHashMap::default();
                for (i, n) in bam_reads.iter().enumerate() {
                    let e = m.entry(n.as_str()).or_insert(i);
                    let supp = |k: usize| read_spans.get(k).map_or(false, |sp| sp.2 & 2 != 0);
                    if (supp(*e) && !supp(i)) || (supp(*e) == supp(i) && read_mapqs[i] > read_mapqs[*e]) {
                        *e = i;
                    }
                }
                m
            };
            if placement_assign {
                for fa in fams.iter_mut() {
                    for (ri, a) in fa.assignments.iter_mut() {
                        let mq = mol_mapq
                            .get(bam_reads[*ri].as_str())
                            .copied()
                            .unwrap_or(read_mapqs[*ri]);
                        if mq < 60
                            || rustle::copy_assign::copy_assign_pipeline::is_tie_outside(
                                &bam_reads[*ri],
                            )
                        {
                            continue; // §6gz: a competitor O2 never scored forbids placement too
                        }
                        // certified first: a molecule the machinery already assigned keeps that call (it can
                        // correct a placement: 4 % of MAPQ-60 simulated reads sit at the wrong copy, §6fq);
                        // the placement is the fallback when the machinery abstains or ties
                        if !args.placement_first
                            && a.status == rustle::copy_assign::AssignStatus::Assigned
                        {
                            continue;
                        }
                        let pri = mol_primary
                            .get(bam_reads[*ri].as_str())
                            .copied()
                            .unwrap_or(*ri);
                        let Some(bl) = read_blocks.get(pri) else {
                            continue;
                        };
                        let mut best: Option<(usize, u64)> = None;
                        for (ci, (c, s0, e0)) in fa.copy_spans.iter().enumerate() {
                            if read_chrom.get(pri) != Some(c)
                                || fa.copy_tids.get(ci).map_or(false, |t| {
                                    rustle::copy_assign::copy_assign_pipeline::is_partner(t)
                                })
                            {
                                continue; // §6ft: never place a molecule at a partner
                            }
                            let o: u64 = bl
                                .iter()
                                .map(|&(bs, be)| be.min(*e0).saturating_sub(bs.max(*s0)))
                                .sum();
                            if o > 0 && best.map_or(true, |(_, bo)| o > bo) {
                                best = Some((ci, o));
                            }
                        }
                        let Some((pc, _)) = best else { continue };
                        if std::env::var_os("RUSTLE_STAR_DEBUG").is_some() && placement_assigned < 5
                        {
                            eprintln!("[placement] read {} mapq {mq} blocks {:?} -> copy {pc} span {:?} (was best_copy {} status {:?}); spans {:?}", bam_reads[*ri], &bl[..bl.len().min(3)], fa.copy_spans.get(pc), a.best_copy, a.status, &fa.copy_spans[..fa.copy_spans.len().min(3)]);
                        }
                        a.status = rustle::copy_assign::AssignStatus::Assigned;
                        a.best_copy = pc;
                        a.resolvable = true;
                        let mut one = vec![0.0f64; fa.copy_spans.len()];
                        one[pc] = 1.0;
                        a.posterior = one;
                        placement_assigned += 1;
                    }
                    // the worker's abundance was taken before these rewrites: keep it the sum `n_reads_soft` takes
                    if !fa.copy_abundance.is_empty() {
                        let width = fa.copy_abundance.len();
                        (fa.copy_abundance, fa.copy_abundance_ci) =
                            rustle::copy_assign::copy_assign_pipeline::star_soft_abundance_of(fa.assignments.iter().map(|(_, a)| a), width);
                    }
                }
            }
            placement_assigned_total += placement_assigned;
            let fams = fams;
            // --gtf: gene_tid (a copy's own locus) -> (family id, copy index), filled as fids are assigned below.
            let mut copy_gene: DetHashMap<String, (String, usize)> = DetHashMap::default();
            // each molecule's PRIMARY records in this region, once per region (was rebuilt from every record for
            // every family): `primary_rec` = the last, `primary_local` = any overlapping the family's copies
            let primaries_of: DetHashMap<&str, Vec<usize>> = {
                let mut m: DetHashMap<&str, Vec<usize>> = DetHashMap::default();
                for (i, n) in bam_reads.iter().enumerate() {
                    if read_spans.get(i).map_or(false, |sp| sp.2 == 0) {
                        m.entry(n.as_str()).or_default().push(i);
                    }
                }
                m
            };
            for (fwork, fa) in fams.iter().enumerate() {
                // JOIN KEY. Without `--families` this binary invents its own id (`CAFAM{i}`), which is
                // precisely why the O1 and O2 tables could not be joined. With `--families` the family
                // KEEPS the catalog's own `GWFAM{i}` — no id is minted, so `family_id` means the same
                // thing in both tables. `gfam` still advances so the two modes cannot alias.
                let fid = if region_families.is_some() {
                    fa.family_id.clone()
                } else {
                    format!("CAFAM{gfam}")
                };
                gfam += 1;
                if args.dump_star || args.psv_population.is_some() {
                    for tid in &fa.copy_tids {
                        tid_family.insert(tid.clone(), fid.clone());
                    }
                }
                if args.gtf {
                    for (ci, tid) in fa.copy_tids.iter().enumerate() {
                        copy_gene.insert(tid.clone(), (fid.clone(), ci));
                    }
                }
                // ⭐ register 734: the molecules that BELONG here — those with a PRIMARY (non-secondary,
                // non-supplementary) alignment overlapping a copy of THIS family. `in_copy` is not enough:
                // it fires on any aligned block, so a genome-wide multimapper visiting as a secondary counts
                // as a family read and inflates every per-family rate. On DAZ that inflated the denominator
                // 9.4x (18,192 rows, 1,935 of them local) and turned 34.7% assigned into a reported 3.7%.
                // each molecule's primary record in this region (for `primary_on_assigned`)
                let on_copies = |i: usize| {
                    read_blocks.get(i).map_or(false, |bl| {
                        bl.iter().any(|&(bs, be)| {
                            fa.copy_spans
                                .iter()
                                .any(|(c, s0, e0)| read_chrom.get(i).is_some_and(|rc| rc == c) && be > *s0 && bs < *e0)
                        })
                    })
                };
                let cat_idx_of = |ci: usize| -> String {
                    match (&catalog_index, fa.copy_tids.get(ci)) {
                        (Some(ix), Some(tid)) => ix
                            .get(tid)
                            .map(|(_, i)| i.to_string())
                            .unwrap_or_else(|| "NA".into()),
                        _ => "NA".into(),
                    }
                };
                for (ri, a) in &fa.assignments {
                    let in_copy = read_blocks.get(*ri).map_or(false, |bl| {
                        bl.iter().any(|&(bs, be)| {
                            fa.copy_spans
                                .iter()
                                .any(|(c, s0, e0)| read_chrom.get(*ri).is_some_and(|rc| rc == c) && be > *s0 && bs < *e0)
                        })
                    });
                    assign_rows.push(AssignRow {
                        read_name: bam_reads[*ri].clone(),
                        family_id: fid.clone(),
                        assigned_copy: a.best_copy,
                        status: eff_status(&bam_reads[*ri], gwork, fwork, a),
                        n_decisive: a.n_decisive,
                        margin: a.log_lr_margin,
                        p_value: a.p_value,
                        min_p_value: a.min_p_value,
                        as_ev: as_ev[*ri],
                        junction_conflict: a.junction_conflict,
                        origin_rejected: a.origin_rejected,
                        n_candidates: a.n_candidates,
                        in_copy,
                        primary_local: primaries_of
                            .get(bam_reads[*ri].as_str())
                            .is_some_and(|v| v.iter().any(|&i| on_copies(i))),
                        // the primary's own chromosome: `contig` is a synthetic key for a cross-chromosome family
                        primary_on_assigned: match (
                            primaries_of.get(bam_reads[*ri].as_str()).and_then(|v| v.last()),
                            fa.copy_spans.get(a.best_copy),
                        ) {
                            (Some(&pi), Some((c, s0, e0))) => read_chrom.get(pi).is_some_and(|rc| rc == c)
                                && read_blocks.get(pi).map_or(false, |bl| bl.iter().any(|&(bs, be)| be > *s0 && bs < *e0)),
                            _ => false,
                        },
                        contested: mol_mapq
                            .get(bam_reads[*ri].as_str())
                            .copied()
                            .unwrap_or(read_mapqs[*ri])
                            < 60,
                        readthrough_into: match readthroughs
                            .get(bam_reads[*ri].as_str())
                            .and_then(|v| v.iter().find(|(fam, _)| fa.copy_tids.contains(fam)))
                        {
                            Some((_, None)) => "cut".to_string(),
                            Some((_, Some(tid))) => match &catalog_index {
                                Some(ix) => ix.get(tid).map_or_else(|| "NA".into(), |(_, i)| i.to_string()),
                                None => "NA".into(),
                            },
                            None => "-".to_string(),
                        },
                        catalog_copy_idx: cat_idx_of(a.best_copy),
                        sibling_identity: a.sibling_identity,
                        n_cols_vs_nearest_sibling: a.n_cols_vs_nearest_sibling,
                    });
                }
                // --vg-realign (report-only): the re-align supplement's per-read decisions for this family.
                // Empty unless --vg-realign was passed (cfg.vg_realign gates apply_realign itself).
                for r in &fa.realign_records {
                    vg_realign_lines.push(format!(
                        "{}\t{}\t{}\t{}\t{:.6}\t{}",
                        r.read_name, fid, r.action, r.target_copy, r.id_best, r.linear_copy
                    ));
                }
                // soft per-copy POSTERIOR + consistent ZONE (opt-in): localize even the unassignable reads.
                if args.posterior {
                    const FLOOR: f64 = 0.01; // a copy is in the consistent ZONE if its posterior exceeds this
                    for (ri, a) in &fa.assignments {
                        if a.posterior.len() != fa.copy_tids.len() {
                            continue; // posterior frame must line up with the copy roster (e.g. post-freeze)
                        }
                        // apply the prior (uniform = posterior as-is; else weight by EM abundance), renormalize.
                        let mut post: Vec<f64> = a.posterior.clone();
                        if prior_abundance {
                            for (c, x) in post.iter_mut().enumerate() {
                                *x *= fa.copy_abundance.get(c).copied().unwrap_or(0.0).max(1e-9);
                            }
                            let z: f64 = post.iter().sum();
                            if z > 0.0 {
                                for x in &mut post {
                                    *x /= z;
                                }
                            }
                        }
                        // consistent zone = copies above the floor; its genomic extent + the posterior string.
                        let mut idx: Vec<usize> =
                            (0..post.len()).filter(|&c| post[c] > FLOOR).collect();
                        idx.sort_by(|&a2, &b2| post[b2].partial_cmp(&post[a2]).unwrap());
                        let (chrom, zs, ze) = posterior_zone(&fa.copy_spans, &idx);
                        let pstr = idx
                            .iter()
                            .map(|&c| format!("{}:{:.3}", c, post[c]))
                            .collect::<Vec<_>>()
                            .join(",");
                        posterior_lines.push(format!(
                            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            bam_reads[*ri],
                            fid,
                            eff_status(&bam_reads[*ri], gwork, fwork, a),
                            idx.len(),
                            chrom,
                            zs,
                            ze,
                            pstr
                        ));
                    }
                }
                // soft per-copy abundance (+ the hard read count for comparison) + the tie-break invariance
                // certificate (anchored = unique-mapper support; see anchored_support).
                let bcs: Vec<usize> = fa.assignments.iter().map(|(_, a)| a.best_copy).collect();
                // MOLECULE-level mapq: only a molecule's PRIMARY record carries mapq>0, and after the
                // record->molecule reduction the surviving record need not be the primary. Max over the
                // molecule's records keeps `anchored`/`tie_invariant` counting the same molecules as before.
                let mqs: Vec<u8> = fa
                    .assignments
                    .iter()
                    .map(|(ri, _)| {
                        mol_mapq
                            .get(bam_reads[*ri].as_str())
                            .copied()
                            .unwrap_or(read_mapqs[*ri])
                    })
                    .collect();
                for (ci, tid) in fa.copy_tids.iter().enumerate() {
                    let anchored = anchored_support(&bcs, &mqs, ci);
                    quant_rows.push(QuantRow {
                        family_id: fid.clone(),
                        copy_index: ci,
                        copy_tid: tid.clone(),
                        copy_chrom: fa
                            .copy_spans
                            .get(ci)
                            .map(|s| s.0.clone())
                            .unwrap_or_default(),
                        copy_start: fa.copy_spans.get(ci).map_or(0, |s| s.1),
                        copy_end: fa.copy_spans.get(ci).map_or(0, |s| s.2),
                        abundance: fa.copy_abundance.get(ci).copied().unwrap_or(0.0),
                        ci: fa.copy_abundance_ci.get(ci).copied().unwrap_or(0.0),
                        // an ORPHAN (no candidate, §6fg) is nobody's hard read (it carried copy 0's index by default)
                        n_hard: fa
                            .assignments
                            .iter()
                            .filter(|(_, a)| {
                                a.best_copy == ci && !(a.origin_rejected && a.n_candidates == 0)
                            })
                            .count(),
                        n_soft: fa
                            .assignments
                            .iter()
                            .filter(|(_, a)| !a.origin_rejected)
                            .map(|(_, a)| a.posterior.get(ci).copied().unwrap_or(0.0))
                            .sum(),
                        anchored,
                        tie_invariant: anchored as u32 >= GATE_MIN_READS,
                        junction_invariant: fa.copy_junction_support.get(ci).copied().unwrap_or(0)
                            as u32
                            >= GATE_MIN_READS,
                    });
                    // `--families`: name the catalog row this copy IS. Looked up by the catalog `tid`
                    // (carried through `DenovoTranscript::tid` untouched), never by position, so the join
                    // does not depend on the copy ordering surviving the assignment stage.
                    if let Some(ix) = &catalog_index {
                        let (cf, cidx) = match ix.get(tid) {
                            Some((f, i)) => (f.clone(), i.to_string()),
                            // Unreachable while the roster-changing legs are refused; reported rather than
                            // hidden, because a copy O2 invented is exactly what --families must never do.
                            None => ("NOT_IN_CATALOG".to_string(), "NA".to_string()),
                        };
                        join_rows.push(JoinRow {
                            line: format!(
                                "{fid}\t{ci}\t{tid}\t{cf}\t{cidx}\t{}\t{}\t{}\t{}",
                                fa.copy_spans
                                    .get(ci)
                                    .map(|s| s.0.clone())
                                    .unwrap_or_default(),
                                fa.copy_spans.get(ci).map_or(0, |s| s.1),
                                fa.copy_spans.get(ci).map_or(0, |s| s.2),
                                // the same count as quant.tsv's n_reads_hard: orphans (origin rejected, no candidate) carry
                                // copy 0's index and were counted for copy 0 here only (audit 2026-11-07, second pass)
                                fa.assignments
                                    .iter()
                                    .filter(|(_, a)| a.best_copy == ci && !(a.origin_rejected && a.n_candidates == 0))
                                    .count(),
                            ),
                            family_id: cf.clone(),
                            copy_idx: cidx.clone(),
                        });
                    }
                }
                // gene-conversion: report per-read candidate switches (RT-switch-like) vs recurrence-confirmed
                // events, so the discriminator's anti-artifact gate is visible on real data.
                eprintln!(
                    "[mosaic] {fid}: {} reads showed a candidate copy-switch -> {} recurrence-confirmed conversion event(s)",
                    fa.mosaic_reads,
                    fa.conversions.iter().filter(|e| e.confirmed).count()
                );
                // gene-conversion events (per-molecule PSV-path switches that recur across reads)
                for ev in &fa.conversions {
                    mosaic_rows.push(MosaicRow {
                        family_id: fid.clone(),
                        copy_a: ev.copy_a,
                        copy_b: ev.copy_b,
                        bp_lo: ev.breakpoint_ref.0,
                        bp_hi: ev.breakpoint_ref.1,
                        n_reads: ev.n_supporting_reads,
                        dispersion: ev.breakpoint_dispersion,
                        confirmed: ev.confirmed,
                    });
                }
                // copy-level historical conversions (a copy whose PSV vector is a mosaic of two others)
                for cv in &fa.copy_conversions {
                    copyconv_rows.push(CopyConvRow {
                        family_id: fid.clone(),
                        copy_c: fa
                            .copy_tids
                            .get(cv.copy_c)
                            .cloned()
                            .unwrap_or_else(|| cv.copy_c.to_string()),
                        copy_a: cv.copy_a,
                        copy_b: cv.copy_b,
                        bp_lo: cv.breakpoint.0,
                        bp_hi: cv.breakpoint.1,
                        n_decisive: cv.n_decisive,
                    });
                }
                // raw per-molecule PSV genotype evidence (the assignment-proof matrix)
                if args.dump_psv {
                    let allele_str = |v: &Vec<Option<u8>>| -> String {
                        v.iter()
                            .map(|o| o.map(|b| b as char).unwrap_or('.'))
                            .collect()
                    };
                    for ((ri, a), obs) in fa.assignments.iter().zip(fa.read_psv_obs.iter()) {
                        psv_read_lines.push(format!(
                            "{}\t{}\t{}\t{}\t{:.3}\t{}\t{}",
                            bam_reads[*ri],
                            fid,
                            a.best_copy,
                            eff_status(&bam_reads[*ri], gwork, fwork, a),
                            a.log_lr_margin,
                            a.n_decisive,
                            allele_str(obs)
                        ));
                    }
                    for (ci, tid) in fa.copy_tids.iter().enumerate() {
                        let alleles = fa
                            .copy_psv_alleles
                            .get(ci)
                            .map(allele_str)
                            .unwrap_or_default();
                        let strand = fa.copy_strand.get(ci).copied().unwrap_or('+');
                        psv_copy_lines
                            .push(format!("{}\t{}\t{}\t{}\t{}", fid, ci, tid, alleles, strand));
                    }
                    for (col, pos) in fa.psv_col_pos.iter().enumerate() {
                        psv_col_lines.push(format!(
                            "{}\t{}\t{}",
                            fid,
                            col,
                            pos.map(|x| x as i64).unwrap_or(-1)
                        ));
                    }
                }
                // EM soft-relaxation (opt-in): re-runs the family's PSV evidence through the maximum-
                // likelihood EM engine (Task 1's exact gate likelihood, Task 4's binary wiring) for a soft
                // posterior + recovered abundance, alongside (not instead of) the hard PSV+junction
                // assignment above. Fully gated: with `--em` absent this block never runs, so the hard
                // outputs are untouched.
                if args.em {
                    let em_result = em_assign_family(
                        &fa.read_psv_obs,
                        &fa.copy_psv_alleles,
                        &fa.read_junctions,
                        &fa.copy_junctions,
                        &params,
                        args.em_eps,
                        args.em_max_iter,
                    );
                    for (row_idx, (ri, _)) in fa.assignments.iter().enumerate() {
                        if row_idx >= em_result.posteriors.len() {
                            continue; // posterior frame must line up with the read roster (e.g. post-freeze)
                        }
                        let post = &em_result.posteriors[row_idx];
                        let argmax = post
                            .iter()
                            .enumerate()
                            // ties go to the FIRST copy, as the gate's best_copy does (max_by alone keeps the last)
                            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap().then(b.0.cmp(&a.0)))
                            .map(|(k, _)| k)
                            .unwrap_or(0);
                        let label = match em_result.labels[row_idx] {
                            rustle::copy_assign::em_copy_assign::EmLabel::Certified => "Certified",
                            rustle::copy_assign::em_copy_assign::EmLabel::SoftZone => "SoftZone",
                        };
                        let post_str = post
                            .iter()
                            .enumerate()
                            .map(|(k, p)| format!("{}:{:.4}", k, p))
                            .collect::<Vec<_>>()
                            .join(";");
                        em_lines.push(format!(
                            "{}\t{}\t{}\t{}\t{}\t{}",
                            bam_reads[*ri], fid, argmax, label, post_str, em_result.n_iter
                        ));
                    }
                    for (ci, tid) in fa.copy_tids.iter().enumerate() {
                        let n_reads_soft: f64 = em_result
                            .posteriors
                            .iter()
                            .map(|p| p.get(ci).copied().unwrap_or(0.0))
                            .sum();
                        em_abundance_lines.push(format!(
                            "{}\t{}\t{:.4}\t{:.2}",
                            fid,
                            tid,
                            em_result.abundances.get(ci).copied().unwrap_or(0.0),
                            n_reads_soft
                        ));
                    }
                }
                // FACULTATIVE phasing: phase set = family; haplotypes = its copies; read->haplotype =
                // the PSV assignment. A read is phased iff it clears the decisive-margin gate (Assigned);
                // Ambiguous/Tied reads are emitted with haplotype = -1 (unphaseable = K-frontier).
                if args.phase {
                    // Effective per-row status, built ONCE so the phase-block counters, the per-copy
                    // support counts, the read haplotypes and the two graph builders' `Assigned` filters
                    // all agree row-for-row with `.assignments.tsv`. Element-wise equal to `a.status`
                    // under `off`/`report`.
                    let eff: Vec<AssignStatus> = fa
                        .assignments
                        .iter()
                        .map(|(ri, a)| eff_astatus(&bam_reads[*ri], gwork, fwork, a))
                        .collect();
                    let n_phased = eff
                        .iter()
                        .filter(|s| matches!(s, AssignStatus::Assigned))
                        .count();
                    phase_block_lines.push(format!(
                        "{}\t{}\t{}\t{}\t{}\t{}",
                        fid,
                        fa.chrom,
                        fa.n_copies,
                        fa.psv_cols,
                        n_phased,
                        fa.assignments.len() - n_phased
                    ));
                    for (ci, tid) in fa.copy_tids.iter().enumerate() {
                        let mut vs = String::new();
                        if let Some(alleles) = fa.copy_psv_alleles.get(ci) {
                            for (col, a) in alleles.iter().enumerate() {
                                if let (Some(b), Some(Some(pos))) = (a, fa.psv_col_pos.get(col)) {
                                    if !vs.is_empty() {
                                        vs.push(';');
                                    }
                                    vs.push_str(&format!("{}:{}", pos, *b as char));
                                }
                            }
                        }
                        let n_sup = fa
                            .assignments
                            .iter()
                            .zip(eff.iter())
                            .filter(|((_, a), s)| {
                                a.best_copy == ci && matches!(s, AssignStatus::Assigned)
                            })
                            .count();
                        phased_hap_lines
                            .push(format!("{}\t{}\t{}\t{}\t{}", fid, ci, tid, n_sup, vs));
                    }
                    for ((ri, a), es) in fa.assignments.iter().zip(eff.iter()) {
                        let hap: i64 = if matches!(es, AssignStatus::Assigned) {
                            a.best_copy as i64
                        } else {
                            -1
                        };
                        phased_read_lines.push(format!(
                            "{}\t{}\t{}\t{}\t{:.3}\t{}",
                            bam_reads[*ri],
                            fid,
                            hap,
                            a.n_decisive,
                            a.log_lr_margin,
                            status_str(*es)
                        ));
                    }

                    // Materialize this family's copy-graph (REFERENCE walk + tagged copy paths + read
                    // walks over the shared PSV-bubble nodes) and fold its GFA lines / Bandage colours /
                    // status legend into the region's accumulators. Replaces the inline emitter above.
                    let ref_base = |chrom: &str, pos: u64| {
                        genome_for(chrom)
                            .ok()
                            .and_then(|g| g.fetch_sequence(chrom, pos, pos + 1))
                            .and_then(|v| v.first().copied())
                    };
                    let cg = build_copy_graph(
                        &fid,
                        fa,
                        ref_base,
                        bam_reads,
                        annotation.as_deref(),
                        &eff,
                    );
                    let gl = cg.gfa_lines();
                    for s in gl.segs {
                        gfa_segs.insert(s);
                    }
                    for l in gl.links {
                        gfa_links.insert(l);
                    }
                    gfa_paths.extend(gl.paths);
                    gfa_walks.extend(gl.walks);
                    for row in cg.colours_csv().lines() {
                        gfa_colors.push(row.to_string());
                    }
                    legend_rows.extend(cg.legend_tsv().lines().map(|s| s.to_string()));

                    // v2: this family's exon presence/absence graph (copies = walks over shared exon
                    // classes; a copy-specific exon reads as a visible arm). Only built when the family
                    // carries an intron chain (no `copy_introns` => no exon structure to graph).
                    // Sequence-free at this point; folded into `<out>.exon.gfa` at write time below, where
                    // `genome_for` fetches each exon's bases. Same `--gff` annotation overlay as v1.
                    if !fa.copy_introns.is_empty() {
                        exon_graphs.push(build_exon_graph(&fid, fa, annotation.as_deref(), &eff));
                    }
                }
                // reference-free per-family copy number (Task R1): chi_H (PSV conflict-structure
                // lower bound) always computed; depth_cn only when --lambda-global was given.
                famcn_rows.push(FamCnRow {
                    family_id: fid.clone(),
                    chrom: fa.chrom.clone(),
                    n_copies: fa.n_copies,
                    n_reads: fa.n_reads,
                    chi_h: chi_h_with_junctions(&fa.copy_psv_alleles, &fa.copy_junctions),
                    depth_cn: lambda
                        .map(|lam| depth_cn(fa.n_reads, lam))
                        .unwrap_or(f64::NAN),
                    regime: if fa.collapsed_copies > 0 {
                        "reference_collapsed"
                    } else {
                        "reference_resolved"
                    },
                });
                family_rows.push(FamilyRow {
                    family_id: fid,
                    chrom: fa.chrom.clone(),
                    n_copies: fa.n_copies,
                    n_reads: fa.n_reads,
                    psv_cols: fa.psv_cols,
                    resolvable_psv: fa.resolvable_psv,
                    resolvable_j: fa.resolvable_j,
                    junction_only: fa.junction_only,
                    assigned_j: fa.assigned_j,
                    uniq_agree: fa.uniq_agree,
                    uniq: fa.uniq,
                    collapsed_copies: fa.collapsed_copies,
                    rescued_copies: fa.rescued_copies,
                });
            }
            eprintln!(
                "[copy_assign]   {contig}:{lo}-{hi}: {} mapped reads -> {} families",
                n_mapped,
                fams.len()
            );
            // --gtf: emit every isoform of this region (transcript + exon rows), tagging family-copy genes.
            //
            // ⭐ §6gl. Three fixes over the first form, all here:
            //  (1) the copy tag matched the isoform's `gene_tid` against a map of catalog copy TIDs. Those are
            //      different namespaces — isoforms are `DN_<contig>_<pos>_<n>`, catalog copies
            //      `MCL_<contig>_<pos>` — so the lookup NEVER fired with `--families` and every transcript was
            //      emitted `multicopy "false"` (register 756). It is a positional match now.
            //  (2) the isoform now carries the COPY ITS OWN READS were assigned to, from the certificate, not
            //      merely the copy it sits inside.
            //  (3) `copy_status` distinguishes three cases a blank used to conflate: `assigned` (≥1 read
            //      certificate-assigned), `undecidable` (reads were adjudicated and none carried a
            //      certificate — the identifiability wall) and `unadjudicated` (no matched read reached the
            //      assignment at all, i.e. the isoform lies outside the swept copies). On NPIP those are
            //      108 / 328 / 376 of 817 — reporting them as one blank hid the difference between "we cannot
            //      tell" and "we did not look".
            let read_chain: Vec<Vec<(u64, u64)>> = read_blocks
                .iter()
                .map(|bl| {
                    bl.windows(2)
                        .map(|w| (w[0].1, w[1].0))
                        .filter(|&(a, b)| b > a)
                        .collect()
                })
                .collect();
            // every row of a read (a read can sit in several families); `verdict_in` picks the row of the family asked
            // for under --families, where row and family ids agree, and the last row otherwise (the earlier rule).
            // One row per read let a later family's verdict, and its per-family copy index, vote for an earlier
            // family's transcript (audit 2026-11-07, second pass).
            // Read only by the --gtf outputs (the transcript loop, empty without --gtf, and the record classification);
            // filled only then: it is rebuilt over every row so far for each drained region (round-7 audit 2026-11-07).
            let mut verdict_rows: DetHashMap<&str, Vec<&AssignRow>> = DetHashMap::default();
            if args.gtf {
                for r in &assign_rows {
                    verdict_rows.entry(r.read_name.as_str()).or_default().push(r);
                }
            }
            let by_family = region_families.is_some();
            let verdict_in = |name: &str, fid: Option<&str>| -> Option<&AssignRow> {
                let rows = verdict_rows.get(name)?;
                match fid {
                    Some(f) if by_family => rows.iter().rev().find(|r| r.family_id == f).copied(),
                    _ => rows.last().copied(),
                }
            };
            // ⚠ §6gl: `DenovoTranscript::tid` is `DN_<contig>_<start>_<n_exon>`, which COLLIDES — two distinct
            // isoforms sharing a start and an exon count get the same id. On NPIP 53 ids covered 122 of the
            // 886 transcript rows, and any consumer keyed on `transcript_id` (IGV, gffcompare, bedtools, our
            // own join) silently merges them into one impossible model. Disambiguated HERE, in the GTF only,
            // so no catalog's tids move; the assembler's own id scheme is left for a separate change.
            let mut tid_seen: DetHashMap<&str, usize> = DetHashMap::default();
            // B2/read-provenance (below) needs to look up "which gate-passed transcript did this AS-tied
            // RECORD contribute to", keyed by the record's OWN chain — filled alongside `uniq_tid` so the
            // answer is the disambiguated id, not the raw (colliding) `t.tid`. A spliced chain is matched by
            // exact intron equality (unambiguous); an EMPTY chain is not (every unspliced record on the
            // contig has one) so unspliced transcripts are looked up by span containment instead — the
            // fix for register 757, which the isoform-vote code below (`ch.is_empty() && ...`) already
            // applies but this record-classification path had not, and it had recurred there.
            let mut chain_uniq_tid: DetHashMap<Vec<(u64, u64)>, String> = DetHashMap::default();
            let mut unspliced_gate_passed: Vec<(u64, u64, String)> = Vec::new();
            let mut prod_genome: Option<std::sync::Arc<GenomeIndex>> = None;
            // --gtf-copy-set: held-back family transcripts, placed by evidence after the loop
            struct PendingTx<'a> {
                fw: usize,
                cidx: String,
                tline: String,
                elines: Vec<String>,
                t: &'a TranscriptRec,
                uniq: std::collections::BTreeMap<String, usize>,
                asg: std::collections::BTreeMap<String, usize>,
                abst: Vec<String>,
                uniq_tid: String,
            }
            let mut pending: Vec<PendingTx> = Vec::new();
            // unique mappers by (chrom, intron chain) -> their primary spans (evidence for a copy, §6hn)
            let mut uniq_by_chain: DetHashMap<(&str, &[(u64, u64)]), Vec<(u64, u64)>> =
                DetHashMap::default();
            for (c, s0, e0, ch) in &uniq_reads {
                uniq_by_chain
                    .entry((c.as_str(), ch.as_slice()))
                    .or_default()
                    .push((*s0, *e0));
            }
            let sweep_to_catalog = |fw: usize, ci: usize| -> String {
                match (&catalog_index, fams[fw].copy_tids.get(ci)) {
                    (Some(ix), Some(tid)) => ix
                        .get(tid)
                        .map(|(_, i)| i.to_string())
                        .unwrap_or_else(|| ci.to_string()),
                    _ => ci.to_string(),
                }
            };
            // ⭐ PREREG fd894558: per-locus read depth, keyed on the SAME `gene_tid` `collapse_loci_groups`
            // already assigned (threaded into every `TranscriptRec` unconditionally, not only under
            // --gtf-copy-set). SUM, not max: exact-chain collapse FRAGMENTS one locus's reads across many
            // near-identical chains (measured: one locus's 41 reads split 9 ways, largest chain only 12), so
            // no single chain ever reaches the locus's true depth the way a splice-graph "gene" would — the
            // max badly undercounts it (row 807). The sum is the closer proxy for StringTie's per-locus
            // coverage; it over-counts only where two OVERLAPPING junction-groups both touch this locus,
            // which the two-form/one-region sweep does not produce in practice (measured, not assumed).
            let mut group_total_reads: DetHashMap<&str, u64> = DetHashMap::default();
            for t in &transcripts {
                *group_total_reads.entry(t.gene_tid.as_str()).or_insert(0) += t.n_reads as u64;
            }
            // ⭐ PREREG 35e290a9: the boundary-outlier test, precomputed once per region by transcript INDEX
            // (a `DenovoTranscript::tid` can collide before the `uniq_tid` disambiguation below, so the key
            // must be the position in `transcripts`, not the tid string).
            let mut boundary_far: DetHashMap<usize, (bool, bool, u64, u64)> = DetHashMap::default();
            if args.min_boundary_fraction > 0.0 {
                let mut by_locus: DetHashMap<&str, Vec<usize>> = DetHashMap::default();
                for (i, t) in transcripts.iter().enumerate() {
                    by_locus.entry(t.gene_tid.as_str()).or_default().push(i);
                }
                let bucket = |x: u64| x / 50;
                for idxs in by_locus.values() {
                    if idxs.len() < 2 {
                        continue;
                    }
                    let total: u64 = idxs.iter().map(|&i| transcripts[i].n_reads as u64).sum();
                    // RIGHT (largest `end`): the farthest bucket vs. the next-farthest.
                    let mut by_end: std::collections::BTreeMap<u64, (u64, Vec<usize>)> =
                        std::collections::BTreeMap::new();
                    for &i in idxs {
                        let e = by_end
                            .entry(bucket(transcripts[i].end))
                            .or_insert((0, Vec::new()));
                        e.0 += transcripts[i].n_reads as u64;
                        e.1.push(i);
                    }
                    if by_end.len() >= 2 {
                        let mut v: Vec<(u64, u64, Vec<usize>)> = by_end
                            .into_iter()
                            .map(|(b, (r, idx))| (b * 50, r, idx))
                            .collect();
                        v.sort_unstable_by_key(|&(pos, _, _)| pos);
                        let (far_pos, far_reads, far_idx) = v.pop().unwrap();
                        let second_pos = v.last().unwrap().0;
                        let gap = far_pos.saturating_sub(second_pos);
                        if gap > args.min_boundary_gap
                            && (far_reads as f64 / total.max(1) as f64) < args.min_boundary_fraction
                        {
                            for i in far_idx {
                                let e = boundary_far.entry(i).or_insert((false, false, 0, 0));
                                e.1 = true;
                                e.3 = gap;
                            }
                        }
                    }
                    // LEFT (smallest `start`): the farthest bucket vs. the next-farthest.
                    let mut by_start: std::collections::BTreeMap<u64, (u64, Vec<usize>)> =
                        std::collections::BTreeMap::new();
                    for &i in idxs {
                        let e = by_start
                            .entry(bucket(transcripts[i].start))
                            .or_insert((0, Vec::new()));
                        e.0 += transcripts[i].n_reads as u64;
                        e.1.push(i);
                    }
                    if by_start.len() >= 2 {
                        let v: Vec<(u64, u64, Vec<usize>)> = by_start
                            .into_iter()
                            .map(|(b, (r, idx))| (b * 50, r, idx))
                            .collect();
                        let (far_pos, far_reads, far_idx) = v[0].clone();
                        let second_pos = v[1].0;
                        let gap = second_pos.saturating_sub(far_pos);
                        if gap > args.min_boundary_gap
                            && (far_reads as f64 / total.max(1) as f64) < args.min_boundary_fraction
                        {
                            for i in far_idx {
                                let e = boundary_far.entry(i).or_insert((false, false, 0, 0));
                                e.0 = true;
                                e.2 = gap;
                            }
                        }
                    }
                }
            }
            // two regions of one contig that both assemble a model crossing their boundary would write it twice under one
            // `DN_<contig>_<start>_<n>` id, which every transcript_id-keyed step then merges: refused, not written
            if args.gtf {
                let seen = tid_region.entry(contig.clone()).or_default();
                for t in transcripts.iter() {
                    match seen.get(t.tid.as_str()) {
                        Some(&w) if w != (lo, hi) => anyhow::bail!(
                            "--gtf: transcript {} was assembled by two regions of {contig} ({}-{} and {lo}-{hi}): a locus \
                             crosses the region boundary; give one region per contig, or windows that split no locus",
                            t.tid, w.0, w.1
                        ),
                        Some(_) => {}
                        None => {
                            seen.insert(t.tid.clone(), (lo, hi));
                        }
                    }
                }
            }
            for (ti, t) in transcripts.iter().enumerate() {
                let n = tid_seen.entry(t.tid.as_str()).or_insert(0);
                *n += 1;
                let uniq_tid = if *n == 1 {
                    t.tid.clone()
                } else {
                    format!("{}.{}", t.tid, *n)
                };
                if t.introns.is_empty() {
                    unspliced_gate_passed.push((t.start, t.end, uniq_tid.clone()));
                } else {
                    chain_uniq_tid
                        .entry(t.introns.clone())
                        .or_insert_with(|| uniq_tid.clone());
                }
                let isoform_fraction = t.n_reads as f64
                    / (*group_total_reads.get(t.gene_tid.as_str()).unwrap_or(&1)).max(1) as f64;
                let depth_low =
                    args.min_isoform_fraction > 0.0 && isoform_fraction < args.min_isoform_fraction;
                let (b_left, b_right, gap_left, gap_right) = boundary_far
                    .get(&ti)
                    .copied()
                    .unwrap_or((false, false, 0, 0));
                let boundary_low = b_left || b_right;
                let low_confidence = depth_low || boundary_low;
                // (1) positional: the catalog copy this isoform overlaps most
                let best = fams
                    .iter()
                    .enumerate()
                    .flat_map(|(fw, fa)| {
                        fa.copy_spans
                            .iter()
                            .enumerate()
                            .map(move |(ci, (c, s0, e0))| (fw, ci, c, *s0, *e0))
                    })
                    .filter(|(_, _, c, s0, e0)| *c == &t.chrom && t.end > *s0 && t.start < *e0)
                    .max_by_key(|(_, _, _, s0, e0)| {
                        t.end.min(*e0).saturating_sub(t.start.max(*s0))
                    });
                let (fam_attr, multicopy) = match best {
                    Some((fw, ci, _, _, _)) => {
                        let fid = if region_families.is_some() {
                            fams[fw].family_id.clone()
                        } else {
                            String::new()
                        };
                        // report the CATALOG copy index, the same namespace `assigned_copy` uses below — the
                        // sweep's own index differs (sweep 4 == catalog 24 on NPIP), and printing the two
                        // schemes on one line reads as a disagreement when they in fact agree
                        let idx = match (&catalog_index, fams[fw].copy_tids.get(ci)) {
                            (Some(ix), Some(tid)) => ix
                                .get(tid)
                                .map(|(_, i)| i.to_string())
                                .unwrap_or_else(|| ci.to_string()),
                            _ => ci.to_string(),
                        };
                        (
                            format!(" family_id \"{fid}\"; copy_index \"{idx}\";"),
                            "true",
                        )
                    }
                    None => (String::new(), "false"),
                };
                // (2)+(3) the copy its own reads were assigned to, and how sure that is
                let mut votes: std::collections::BTreeMap<&str, usize> =
                    std::collections::BTreeMap::new();
                let (mut seen, mut matched) = (0usize, 0usize);
                let mut matched_ri: Vec<usize> = Vec::new();
                for (ri, ch) in read_chain.iter().enumerate() {
                    if read_spans.get(ri).map_or(true, |sp| sp.2 != 0) {
                        continue; // primaries only
                    }
                    let same = if t.introns.is_empty() {
                        // an unspliced isoform's chain is EMPTY and would otherwise match every unspliced read
                        // in the region (register 757, which recurred): require containment instead
                        ch.is_empty() && read_spans[ri].0 < t.end && t.start < read_spans[ri].1
                    } else {
                        ch.as_slice() == t.introns.as_slice()
                    };
                    if !same {
                        continue;
                    }
                    matched += 1;
                    if let Some(r) = verdict_in(bam_reads[ri].as_str(), best.map(|b| fams[b.0].family_id.as_str())) {
                        seen += 1;
                        if r.status == "assigned" && !r.origin_rejected {
                            *votes.entry(r.catalog_copy_idx.as_str()).or_insert(0) += 1;
                        }
                    }
                    if args.gtf_copy_set && !args.no_gtf_copy_set {
                        matched_ri.push(ri);
                    }
                }
                let total: usize = votes.values().sum();
                let copy_attr = match votes.iter().max_by_key(|(_, n)| **n) {
                    Some((c, n)) => format!(
                        " assigned_copy \"{c}\"; copy_votes \"{n}/{total}\"; copy_purity \"{:.3}\"; copy_status \"assigned\";",
                        *n as f64 / total.max(1) as f64
                    ),
                    None if seen > 0 => format!(" copy_status \"undecidable\"; adjudicated_reads \"{seen}\";"),
                    None => format!(" copy_status \"unadjudicated\"; matched_reads \"{matched}\";"),
                };
                let fam_attr = format!("{fam_attr}{copy_attr}");
                let fam_attr = if args.min_isoform_fraction > 0.0
                    || args.min_boundary_fraction > 0.0
                {
                    let reason = match (depth_low, boundary_low) {
                        (true, true) => "both",
                        (true, false) => "depth",
                        (false, true) => "boundary",
                        (false, false) => "none",
                    };
                    let mut extra = String::new();
                    if args.min_isoform_fraction > 0.0 {
                        extra.push_str(&format!(" isoform_fraction \"{isoform_fraction:.3}\";"));
                    }
                    if args.min_boundary_fraction > 0.0 {
                        extra.push_str(&format!(" boundary_gap_left \"{gap_left}\"; boundary_gap_right \"{gap_right}\";"));
                    }
                    format!("{fam_attr}{extra} low_confidence \"{low_confidence}\"; low_confidence_reason \"{reason}\";")
                } else {
                    fam_attr
                };
                // §6gp: longest ORF over the strand-oriented exon-sum. Sequence comes from the genome at the
                // transcript's own exons, so this needs no annotation and no CDS.
                let orf_aa = if args.productivity {
                    let gi = match prod_genome.as_ref() {
                        Some(g) => g.clone(),
                        None => {
                            let g = genome_for(&contig)?;
                            prod_genome = Some(g.clone());
                            g
                        }
                    };
                    let mut seq: Vec<u8> = Vec::new();
                    let mut prev = t.start;
                    let mut ex: Vec<(u64, u64)> = Vec::new();
                    for &(d, a) in &t.introns {
                        ex.push((prev, d));
                        prev = a;
                    }
                    ex.push((prev, t.end));
                    for &(es, ee) in &ex {
                        if let Some(part) = gi.fetch_sequence(&t.chrom, es, ee) {
                            seq.extend_from_slice(&part);
                        }
                    }
                    if t.strand == '-' {
                        seq = rustle::seq_utils::revcomp_keep_case(&seq);
                    }
                    Some(longest_orf(&seq) / 3)
                } else {
                    None
                };
                if let Some(aa) = orf_aa {
                    let fid = re_attr(&fam_attr, "family_id").unwrap_or_default();
                    let cp = re_attr(&fam_attr, "assigned_copy")
                        .or_else(|| re_attr(&fam_attr, "copy_index"))
                        .unwrap_or_default();
                    prod_rows.push((fid, cp, uniq_tid.clone(), aa));
                }
                let fam_attr = match orf_aa {
                    Some(aa) => format!("{fam_attr} orf_aa \"{aa}\";"),
                    None => fam_attr,
                };
                let gs = t.start + 1; // GTF is 1-based, end-inclusive (our coords are 0-based half-open)
                let tline = format!(
                    "{}\trustle\ttranscript\t{}\t{}\t.\t{}\t.\tgene_id \"{}\"; transcript_id \"{}\"; reads \"{}\"; multicopy \"{}\";{}",
                    t.chrom, gs, t.end, t.strand, t.gene_tid, uniq_tid, t.n_reads, multicopy, fam_attr
                );
                // exons = the gene span minus the introns (the read's spliced structure)
                let mut prev = t.start;
                let mut exons: Vec<(u64, u64)> = Vec::new();
                for &(d, a) in &t.introns {
                    exons.push((prev, d));
                    prev = a;
                }
                exons.push((prev, t.end));
                let elines: Vec<String> = exons.iter().enumerate().map(|(k, (es, ee))| format!(
                    "{}\trustle\texon\t{}\t{}\t.\t{}\t.\tgene_id \"{}\"; transcript_id \"{}\"; exon_number \"{}\";",
                    t.chrom, es + 1, ee, t.strand, t.gene_tid, uniq_tid, k + 1
                )).collect();
                // --gtf-copy-set: multi-intron family transcripts are held back and placed by evidence below
                if (args.gtf_copy_set && !args.no_gtf_copy_set)
                    && t.introns.len() >= 2
                    && best.is_some()
                    && !low_confidence
                {
                    let (fw, ci, _, _, _) = best.unwrap();
                    let (mut uniq, mut asg, mut abst) = (
                        std::collections::BTreeMap::new(),
                        std::collections::BTreeMap::new(),
                        Vec::new(),
                    );
                    // unique mappers (gate-dropped primaries) with this chain: evidence at the copy their primary lies in
                    for &(s0, e0) in uniq_by_chain
                        .get(&(t.chrom.as_str(), t.introns.as_slice()))
                        .map(|v| v.as_slice())
                        .unwrap_or(&[])
                    {
                        if let Some(pc) = fams[fw]
                            .copy_spans
                            .iter()
                            .position(|(c, a, b)| *c == t.chrom && s0 < *b && e0 > *a)
                        {
                            *uniq.entry(sweep_to_catalog(fw, pc)).or_insert(0usize) += 1;
                        }
                    }
                    for &ri in &matched_ri {
                        match verdict_in(bam_reads[ri].as_str(), Some(fams[fw].family_id.as_str())) {
                            Some(r) if r.status == "assigned" && !r.origin_rejected => {
                                *asg.entry(r.catalog_copy_idx.clone()).or_insert(0usize) += 1;
                            }
                            Some(_) => abst.push(bam_reads[ri].clone()),
                            None => {} // an AS-tied read without a row (no catalog placement): no evidence
                        }
                    }
                    pending.push(PendingTx {
                        fw,
                        cidx: sweep_to_catalog(fw, ci),
                        tline,
                        elines,
                        t,
                        uniq,
                        asg,
                        abst,
                        uniq_tid: uniq_tid.clone(),
                    });
                } else {
                    gtf_lines.push(tline);
                    gtf_lines.extend(elines);
                }
            }
            if (args.gtf_copy_set && !args.no_gtf_copy_set) && !pending.is_empty() {
                // ⭐ §6hn: group the held transcripts across copies by LIFT, then place each group by evidence.
                let tol = args.gtf_lift_tol;
                let gi = match prod_genome.as_ref() {
                    Some(g) => g.clone(),
                    None => {
                        let g = genome_for(&contig)?;
                        prod_genome = Some(g.clone());
                        g
                    }
                };
                let mut lifts_by_fam: DetHashMap<
                    usize,
                    DetHashMap<(usize, usize), Vec<LiftBlocks>>,
                > = DetHashMap::default();
                let fam_ids: std::collections::BTreeSet<usize> =
                    pending.iter().map(|p| p.fw).collect();
                for &fw in &fam_ids {
                    lifts_by_fam.insert(
                        fw,
                        copy_span_lifts(&fams[fw].copy_spans, &gi, &format!("{}.{}", args.out, fw))?,
                    );
                }
                // keyed by (family, copy): `copy_idx` is numbered per family, so the bare index collided across families
                // and the last family's strand won (audit 2026-11-07, second pass)
                let strand_of: DetHashMap<(String, String), char> = region_families
                    .as_ref()
                    .map(|rf| {
                        rf.values()
                            .flatten()
                            .flat_map(|f| f.copies.iter().map(move |c| ((f.family_id.clone(), c.copy_idx.to_string()), c.strand)))
                            .collect()
                    })
                    .unwrap_or_default();
                let sweep_ci = |fw: usize, cidx: &str| -> Option<usize> {
                    (0..fams[fw].copy_spans.len()).find(|&ci| sweep_to_catalog(fw, ci) == cidx)
                };
                let lift_pos = |fw: usize, g: u64, a: usize, b: usize| -> Option<(u64, u64)> {
                    let (_, sa, _) = &fams[fw].copy_spans[a];
                    let (_, sb, _) = &fams[fw].copy_spans[b];
                    let rel = g.checked_sub(*sa)?;
                    lifts_by_fam
                        .get(&fw)?
                        .get(&(a, b))?
                        .iter()
                        .filter_map(|l| l.map(rel))
                        .min_by_key(|&(_, d)| d)
                        .map(|(t, d)| (t + sb, d))
                };
                fn find(p: &mut Vec<usize>, mut x: usize) -> usize {
                    while p[x] != x {
                        p[x] = p[p[x]];
                        x = p[x];
                    }
                    x
                }
                let n = pending.len();
                let mut parent: Vec<usize> = (0..n).collect();
                for i in 0..n {
                    for j in (i + 1)..n {
                        let (p, q) = (&pending[i], &pending[j]);
                        if p.fw != q.fw
                            || p.cidx == q.cidx
                            || p.t.strand != q.t.strand
                            || p.t.introns.len() != q.t.introns.len()
                        {
                            continue;
                        }
                        let (Some(a), Some(b)) = (sweep_ci(p.fw, &p.cidx), sweep_ci(q.fw, &q.cidx))
                        else {
                            continue;
                        };
                        // same isoform: every boundary lifts onto the other's within `tol`. The lift may extrapolate
                        // past an aligned block's end (a last exon beyond the alignment): agreement of the
                        // extrapolated coordinate is what counts here (the measured rule, `bench/gtf_copy_set.py`);
                        // the distance-to-block guard applies to PLACEMENT lifts below, not to grouping.
                        let ok = p.t.introns.iter().zip(q.t.introns.iter()).all(|(&(x0, x1), &(y0, y1))| {
                            matches!((lift_pos(p.fw, x0, a, b), lift_pos(p.fw, x1, a, b)), (Some((l0, _)), Some((l1, _))) if l0.abs_diff(y0) <= tol && l1.abs_diff(y1) <= tol)
                        });
                        if let Some(dbg) = std::env::var_os("RUSTLE_COPYSET_DEBUG_TID") {
                            if p.uniq_tid == dbg.to_string_lossy()
                                || q.uniq_tid == dbg.to_string_lossy()
                            {
                                let detail: Vec<String> =
                                    p.t.introns
                                        .iter()
                                        .zip(q.t.introns.iter())
                                        .map(|(&(x0, x1), &(y0, y1))| {
                                            format!(
                                                "{}-{}=>{:?}/{:?} vs {}-{}",
                                                x0,
                                                x1,
                                                lift_pos(p.fw, x0, a, b),
                                                lift_pos(p.fw, x1, a, b),
                                                y0,
                                                y1
                                            )
                                        })
                                        .collect();
                                eprintln!(
                                    "[copyset] pair {}@{} vs {}@{}: ok={ok} {}",
                                    p.uniq_tid,
                                    p.cidx,
                                    q.uniq_tid,
                                    q.cidx,
                                    detail.join(" | ")
                                );
                            }
                        }
                        if ok {
                            let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                            parent[ri] = rj;
                        }
                    }
                }
                let mut groups: std::collections::BTreeMap<usize, Vec<usize>> =
                    std::collections::BTreeMap::new();
                for i in 0..n {
                    let r = find(&mut parent, i);
                    groups.entry(r).or_default().push(i);
                }
                let (mut n_kept, mut n_drop, mut n_lift, mut n_lift_fail, mut n_und) =
                    (0usize, 0usize, 0usize, 0usize, 0usize);
                // ⭐ B1 (`docs/OPEN_ITEMS_2026-09-09.md`): a lift failure used to be an anonymous count — a
                // certificate-assigned read's evidence at a copy silently had no transcript anywhere, which
                // contradicts "the GTF O2 believes". Named here (source transcript, source copy, target
                // copy) and printed explicitly below, so it is auditable instead of a bare "N lifts failed".
                let mut lift_fail_detail: Vec<(String, String, String)> = Vec::new();
                let fmt_map = |m: &std::collections::BTreeMap<String, usize>| -> String {
                    let mut v: Vec<(&String, &usize)> = m.iter().collect();
                    v.sort_by_key(|(k, _)| k.parse::<i64>().unwrap_or(i64::MAX));
                    v.iter()
                        .map(|(k, c)| format!("{k}:{c}"))
                        .collect::<Vec<_>>()
                        .join(",")
                };
                // `starts_with("outside")` (not `==`) so this sorts correctly whether A6's
                // `--name-outside-tie` is on (`outside:chrom:start-end`) or off (bare `outside`).
                let fmt_set = |s: &std::collections::BTreeSet<String>| -> String {
                    let mut v: Vec<&String> = s.iter().collect();
                    v.sort_by_key(|k| {
                        (
                            k.starts_with("outside"),
                            k.parse::<i64>().unwrap_or(i64::MAX),
                        )
                    });
                    v.iter().map(|k| k.as_str()).collect::<Vec<_>>().join(",")
                };
                let copyset_debug = std::env::var_os("RUSTLE_COPYSET_DEBUG").is_some();
                if copyset_debug {
                    for &fw in &fam_ids {
                        let l = &lifts_by_fam[&fw];
                        eprintln!("[copyset] family {fw}: {} copy spans, {} lift pairs ({} fragments); spans: {}", fams[fw].copy_spans.len(), l.len(), l.values().map(|v| v.len()).sum::<usize>(),
                            fams[fw].copy_spans.iter().enumerate().map(|(ci, (c, s0, e0))| format!("{}={}:{}-{}", sweep_to_catalog(fw, ci), c, s0, e0)).collect::<Vec<_>>().join(" "));
                    }
                }
                for (_, members) in groups {
                    let fw = pending[members[0]].fw;
                    if copyset_debug {
                        eprintln!(
                            "[copyset] group: {}",
                            members
                                .iter()
                                .map(|&i| format!("{}@{}", pending[i].uniq_tid, pending[i].cidx))
                                .collect::<Vec<_>>()
                                .join(" ")
                        );
                    }
                    let (mut uniq, mut asg) = (
                        std::collections::BTreeMap::<String, usize>::new(),
                        std::collections::BTreeMap::<String, usize>::new(),
                    );
                    let mut und: std::collections::BTreeSet<String> =
                        std::collections::BTreeSet::new();
                    let mut n_abst = 0usize;
                    let mut outside_bare = false; // ran out of locus info for >=1 outside tie
                    let mut outside_raw: Vec<(String, u64, u64)> = Vec::new(); // pre-merge, A6
                    for &i in &members {
                        for (k, c) in &pending[i].uniq {
                            *uniq.entry(k.clone()).or_insert(0) += c;
                        }
                        for (k, c) in &pending[i].asg {
                            *asg.entry(k.clone()).or_insert(0) += c;
                        }
                        for name in &pending[i].abst {
                            n_abst += 1;
                            if let Some((set, outside)) = tie_set_of(name) {
                                und.extend(set);
                                if outside {
                                    // A6 (`docs/OPEN_ITEMS_2026-09-09.md`, register row 790): name the outside
                                    // placement's own locus instead of a bare "outside" — default off so the
                                    // existing `copies_undecided` schema stays byte-identical.
                                    let loci = if args.name_outside_tie {
                                        rustle::copy_assign::copy_assign_pipeline::tie_outside_loci(
                                            name,
                                        )
                                    } else {
                                        std::collections::BTreeSet::new()
                                    };
                                    if loci.is_empty() {
                                        outside_bare = true;
                                    } else {
                                        for l in loci {
                                            if let Some((c, rest)) = l.split_once(':') {
                                                if let Some((s, e)) = rest.split_once('-') {
                                                    if let (Ok(s), Ok(e)) =
                                                        (s.parse::<u64>(), e.parse::<u64>())
                                                    {
                                                        outside_raw.push((c.to_string(), s, e));
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if outside_bare {
                        und.insert("outside".to_string());
                    }
                    if !outside_raw.is_empty() {
                        // Merge overlapping/near-adjacent (<=1kb gap) outside loci per chromosome — many
                        // near-identical secondary-alignment coordinates for the SAME outside locus otherwise
                        // produce hundreds of one-bp-apart entries, which defeats the point of naming it.
                        outside_raw.sort_unstable();
                        let mut merged: Vec<(String, u64, u64)> = Vec::new();
                        for (c, s, e) in outside_raw {
                            if let Some(last) = merged.last_mut() {
                                if last.0 == c && s <= last.2 + 1000 {
                                    last.2 = last.2.max(e);
                                    continue;
                                }
                            }
                            merged.push((c, s, e));
                        }
                        for (c, s, e) in merged {
                            und.insert(format!("outside:{c}:{s}-{e}"));
                        }
                    }
                    let evidence: std::collections::BTreeSet<String> =
                        uniq.keys().chain(asg.keys()).cloned().collect();
                    let base_attr = format!(" evidence_unique \"{}\"; evidence_assigned \"{}\"; reads_undecided \"{}\";", fmt_map(&uniq), fmt_map(&asg), n_abst);
                    let rep = *members
                        .iter()
                        .max_by_key(|&&i| {
                            pending[i].uniq.values().sum::<usize>()
                                + pending[i].asg.values().sum::<usize>()
                                + pending[i].abst.len()
                        })
                        .unwrap();
                    if evidence.is_empty() {
                        let p = &pending[rep];
                        gtf_lines.push(format!("{}{} copies \"{}\"; placed_by \"aligner_primary\"; copy_status_final \"undecidable\";", p.tline, base_attr, fmt_set(&und)));
                        gtf_lines.extend(p.elines.iter().cloned());
                        n_und += 1;
                        n_drop += members.len() - 1;
                        continue;
                    }
                    let und_only: std::collections::BTreeSet<String> =
                        und.difference(&evidence).cloned().collect();
                    let mut have: std::collections::BTreeSet<String> =
                        std::collections::BTreeSet::new();
                    for &i in &members {
                        let p = &pending[i];
                        if evidence.contains(&p.cidx) {
                            have.insert(p.cidx.clone());
                            let by = if uniq.contains_key(&p.cidx) {
                                "unique_mapper"
                            } else {
                                "assigned_read"
                            };
                            gtf_lines.push(format!(
                                "{}{} copies \"{}\"; copies_undecided \"{}\"; placed_by \"{by}\";",
                                p.tline,
                                base_attr,
                                fmt_set(&evidence),
                                fmt_set(&und_only)
                            ));
                            gtf_lines.extend(p.elines.iter().cloned());
                            n_kept += 1;
                        } else {
                            n_drop += 1; // a phantom: nothing at this copy tells it from the evidence copies
                        }
                    }
                    let p = &pending[rep];
                    for c in evidence.difference(&have) {
                        let (Some(a), Some(b)) = (sweep_ci(fw, &p.cidx), sweep_ci(fw, c)) else {
                            n_lift_fail += 1;
                            lift_fail_detail.push((p.uniq_tid.clone(), p.cidx.clone(), c.clone()));
                            continue;
                        };
                        let mut prev = p.t.start;
                        let mut exons: Vec<(u64, u64)> = Vec::new();
                        for &(d, aa) in &p.t.introns {
                            exons.push((prev, d));
                            prev = aa;
                        }
                        exons.push((prev, p.t.end));
                        let mut lifted: Vec<(u64, u64)> = Vec::new();
                        let mut ok = true;
                        for &(es, ee) in &exons {
                            match (lift_pos(fw, es, a, b), lift_pos(fw, ee, a, b)) {
                                (Some((l0, d0)), Some((l1, d1))) if d0 <= tol && d1 <= tol => {
                                    lifted.push((l0.min(l1), l0.max(l1)))
                                }
                                _ => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        lifted.sort_unstable();
                        if !ok || lifted.windows(2).any(|w| w[0].1 > w[1].0) {
                            n_lift_fail += 1;
                            lift_fail_detail.push((p.uniq_tid.clone(), p.cidx.clone(), c.clone()));
                            continue;
                        }
                        let strand = strand_of.get(&(fams[fw].family_id.clone(), c.clone())).copied().unwrap_or(p.t.strand);
                        let (chrom, _, _) = &fams[fw].copy_spans[b];
                        let tid = format!("{}_lift{}", p.uniq_tid, c);
                        let gene = format!("{}_copy{}", p.t.gene_tid, c);
                        let attrs = p.tline.splitn(9, '\t').nth(8).unwrap_or("").to_string();
                        let attrs = attrs
                            .replace(
                                &format!("transcript_id \"{}\"", p.uniq_tid),
                                &format!("transcript_id \"{tid}\""),
                            )
                            .replace(
                                &format!("gene_id \"{}\"", p.t.gene_tid),
                                &format!("gene_id \"{gene}\""),
                            );
                        let attrs = match attrs.find("copy_index \"") {
                            Some(i) => match attrs[i + 12..].find('"') {
                                Some(j) => format!(
                                    "{}copy_index \"{c}{}",
                                    &attrs[..i],
                                    &attrs[i + 12 + j..]
                                ),
                                None => attrs,
                            },
                            None => attrs,
                        };
                        gtf_lines.push(format!("{}\trustle\ttranscript\t{}\t{}\t.\t{}\t.\t{}{} copies \"{}\"; copies_undecided \"{}\"; placed_by \"assigned_read\"; lifted_from \"{}\";",
                            chrom, lifted[0].0 + 1, lifted[lifted.len() - 1].1, strand, attrs, base_attr, fmt_set(&evidence), fmt_set(&und_only), p.uniq_tid));
                        let order: Vec<(u64, u64)> = if strand == '+' {
                            lifted.clone()
                        } else {
                            lifted.iter().rev().cloned().collect()
                        };
                        for (k, (es, ee)) in order.iter().enumerate() {
                            gtf_lines.push(format!("{}\trustle\texon\t{}\t{}\t.\t{}\t.\tgene_id \"{gene}\"; transcript_id \"{tid}\"; exon_number \"{}\";", chrom, es + 1, ee, strand, k + 1));
                        }
                        n_lift += 1;
                    }
                }
                eprintln!("[copy_assign]   ⭐ --gtf-copy-set {contig}:{lo}-{hi}: {} family isoforms placed by evidence, {} phantoms/duplicates dropped, {} lifted placements ({} lifts failed), {} undecided isoforms emitted once with a copy set",
                    n_kept, n_drop, n_lift, n_lift_fail, n_und);
                // B1: name every lift failure — which transcript, which source copy, which target copy has
                // evidence but no transcript anywhere. Never quote "N lifts failed" without this list beside it.
                for (tid, from, to) in &lift_fail_detail {
                    eprintln!("[copy_assign]     lift_failed: transcript {tid} (source copy {from}) has evidence at copy {to} but could not be placed there");
                }
            }
            // ⭐ B2 (`docs/OPEN_ITEMS_2026-09-09.md`, 09-10) + read-provenance (09-10, same day, user request):
            // EVIDENCE-BACKED SINGLETON rescue, now paired with a COMPLETE per-record accounting.
            // `assemble_gate` drops any exon chain with < GATE_MIN_READS (3) reads, so a certificate-
            // assigned read whose own chain never reaches that floor has NO transcript in the emitted GTF
            // at all — measured: 220 of 290 contested molecules O2 assigned but the GTF does not carry are
            // singletons (row 798, §6hh), and the flagship case is copy 22's SV-carrying isoform. The
            // certificate is a STRONGER claim than "3 reads agree" (a per-read significance test against
            // every other candidate copy), so a read that clears it deserves a transcript even at support
            // 1 — tagged, not silently equal to a normal gate-passed model.
            //
            // ⚠ CORRECTNESS FIX over the first form of this rescue: that version grouped by a record's own
            // chain and labelled it with the CERTIFICATE'S assigned copy without checking the record's own
            // genomic position actually overlaps that copy's span. In a secondary-alignment-heavy region a
            // molecule's records sit at DIFFERENT loci (primary at A, secondary at B); the fix requires the
            // rescued record to be the one AT the assigned copy's own span (`fams[..].copy_spans`), else it
            // is excluded with an explicit `chain_at_unassigned_locus` reason rather than silently mislabelled.
            //
            // `--read-provenance`: emit ONE row per AS-tied alignment record covering EVERY exclusion, not
            // only the rescued ones — "complete, not necessarily good": every record this region's O2 saw
            // gets exactly one row saying which transcript it became, or exactly why it did not.
            if args.gtf && (args.rescue_singletons || args.read_provenance) {
                // Gate-passed lookup, position-aware for the empty (unspliced) chain — see the comment at
                // `chain_uniq_tid`'s declaration above. Never match an unspliced record by chain alone.
                let gate_passed_tid_for =
                    |chain: &[(u64, u64)], s0: u64, e0: u64| -> Option<&str> {
                        if chain.is_empty() {
                            unspliced_gate_passed
                                .iter()
                                .find(|(ts, te, _)| s0 < *te && *ts < e0)
                                .map(|(_, _, tid)| tid.as_str())
                        } else {
                            chain_uniq_tid.get(chain).map(|s| s.as_str())
                        }
                    };
                let copy_span_of = |fid: &str, ci: usize| -> Option<(String, u64, u64)> {
                    fams.iter()
                        .find(|f| f.family_id == fid)
                        .and_then(|f| f.copy_spans.get(ci))
                        .cloned()
                };
                enum Rec<'a> {
                    ExcludedNoSpan,
                    ExcludedSupplementary,
                    ContributesGatePassed(&'a str),
                    ExcludedNoCertificate,
                    ExcludedNotAssigned(&'a str),
                    ExcludedOffLocus(String),
                    Eligible {
                        chain: Vec<(u64, u64)>,
                        s0: u64,
                        e0: u64,
                        strand: char,
                        catalog_idx: &'a str,
                        family_id: &'a str,
                    },
                }
                struct Resc {
                    starts: Vec<u64>,
                    ends: Vec<u64>,
                    introns: Vec<(u64, u64)>,
                    catalog_idx: String,
                    n: usize,
                    fwd: u32,
                    rev: u32,
                }
                let mut groups: std::collections::BTreeMap<(Vec<(u64, u64)>, String), Resc> =
                    std::collections::BTreeMap::new();
                let mut classified: Vec<(usize, Rec)> = Vec::with_capacity(bam_reads.len());
                for (ri, name) in bam_reads.iter().enumerate() {
                    let is_supplementary =
                        read_spans.get(ri).map_or(false, |&(_, _, f)| f & 2 != 0);
                    let chain = read_chain.get(ri).cloned().unwrap_or_default();
                    let rec = if read_blocks.get(ri).map_or(true, |b| b.is_empty()) {
                        Rec::ExcludedNoSpan
                    } else if is_supplementary {
                        Rec::ExcludedSupplementary
                    } else {
                        let blocks = &read_blocks[ri];
                        let (s0, e0) = (blocks.first().unwrap().0, blocks.last().unwrap().1);
                        if let Some(tid) = gate_passed_tid_for(&chain, s0, e0) {
                            Rec::ContributesGatePassed(tid)
                        } else if let Some(row) = verdict_rows.get(name.as_str()).and_then(|rows| {
                            // the read's Assigned row whose copy holds this record (a read sits in several families:
                            // the last row alone could be another family's tie, round-7 audit), else its last row
                            rows.iter()
                                .rev()
                                .find(|r| {
                                    r.status == "assigned"
                                        && copy_span_of(&r.family_id, r.assigned_copy)
                                            .is_some_and(|(c, s, e)| c == *contig && s0 < e && e0 > s)
                                })
                                .or(rows.last())
                                .copied()
                        }) {
                            if row.status != "assigned" {
                                Rec::ExcludedNotAssigned(row.status)
                            } else {
                                let span = copy_span_of(&row.family_id, row.assigned_copy);
                                let overlaps = span
                                    .as_ref()
                                    .is_some_and(|(c, s, e)| c == contig && s0 < *e && e0 > *s);
                                if !overlaps {
                                    Rec::ExcludedOffLocus(row.catalog_copy_idx.clone())
                                } else {
                                    let strand = read_strand.get(ri).copied().unwrap_or('+');
                                    Rec::Eligible {
                                        chain,
                                        s0,
                                        e0,
                                        strand,
                                        catalog_idx: row.catalog_copy_idx.as_str(),
                                        family_id: row.family_id.as_str(),
                                    }
                                }
                            }
                        } else {
                            Rec::ExcludedNoCertificate
                        }
                    };
                    classified.push((ri, rec));
                }
                if args.rescue_singletons {
                    for (_, rec) in &classified {
                        if let Rec::Eligible {
                            chain,
                            s0,
                            e0,
                            strand,
                            catalog_idx,
                            family_id,
                        } = rec
                        {
                            // `chain` is guaranteed to have found no gate-passed match here (that is exactly
                            // the condition classification checked before ever producing `Rec::Eligible`),
                            // via `gate_passed_tid_for`'s position-aware lookup — not raw chain membership.
                            let e = groups.entry(rescue_key(chain, family_id, catalog_idx)).or_insert_with(|| Resc {
                                starts: Vec::new(),
                                ends: Vec::new(),
                                introns: chain.clone(),
                                catalog_idx: catalog_idx.to_string(),
                                n: 0,
                                fwd: 0,
                                rev: 0,
                            });
                            e.starts.push(*s0);
                            e.ends.push(*e0);
                            e.n += 1;
                            if *strand == '-' {
                                e.rev += 1
                            } else {
                                e.fwd += 1
                            }
                        }
                    }
                }
                let mut n_rescued = 0usize;
                let mut rescue_tid_of: DetHashMap<(Vec<(u64, u64)>, String), String> = DetHashMap::default();
                if args.rescue_singletons {
                    for (i, (chain, g)) in groups.iter().enumerate() {
                        let s0 = *g.starts.iter().min().unwrap();
                        let e0 = *g.ends.iter().max().unwrap();
                        let tid = format!("RESCUE_{contig}_{s0}_{i}");
                        let gene = format!("RESCUE_{contig}_{s0}");
                        // Strand: majority vote of the group's own reads (`read_strand`, `ts` flipped by
                        // alignment orientation, falling back to the read's own FLAG 0x10 when minimap2
                        // emitted no `ts`) — a read-specific call, not a flat placeholder. A tie resolves to
                        // `'+'`, matching `majority_read_strand`'s own convention elsewhere in this codebase.
                        let strand = if g.rev > g.fwd { '-' } else { '+' };
                        gtf_lines.push(format!(
                            "{contig}\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{tid}\"; copies \"{}\"; placed_by \"assigned_read_singleton\"; support \"{}\"; low_confidence \"true\"; low_confidence_reason \"singleton_rescued\";",
                            s0 + 1, e0, g.catalog_idx, g.n
                        ));
                        let mut exons = Vec::new();
                        let mut prev = s0;
                        for &(d, a) in &g.introns {
                            exons.push((prev, d));
                            prev = a;
                        }
                        exons.push((prev, e0));
                        let order: Vec<(u64, u64)> = if strand == '+' {
                            exons.clone()
                        } else {
                            exons.iter().rev().cloned().collect()
                        };
                        for (k, &(es, ee)) in order.iter().enumerate() {
                            gtf_lines.push(format!("{contig}\trustle\texon\t{}\t{}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{tid}\"; exon_number \"{}\";", es + 1, ee, k + 1));
                        }
                        rescue_tid_of.insert(chain.clone(), tid);
                        n_rescued += 1;
                    }
                    if n_rescued > 0 {
                        eprintln!("[copy_assign]   ⭐ --rescue-singletons {contig}:{lo}-{hi}: {n_rescued} certificate-assigned read(s) emitted as low-support transcripts the min-reads gate dropped");
                    }
                }
                if args.read_provenance {
                    for (ri, rec) in &classified {
                        let name = &bam_reads[*ri];
                        let (chain_str, tid, reason) = match rec {
                            Rec::ExcludedNoSpan => (
                                "NA".to_string(),
                                "NA".to_string(),
                                "excluded_no_aligned_span",
                            ),
                            Rec::ExcludedSupplementary => {
                                ("NA".to_string(), "NA".to_string(), "excluded_supplementary")
                            }
                            Rec::ContributesGatePassed(tid) => (
                                fmt_chain(&read_chain[*ri]),
                                tid.to_string(),
                                "contributed_gate_passed",
                            ),
                            Rec::ExcludedNoCertificate => (
                                "NA".to_string(),
                                "NA".to_string(),
                                "excluded_no_certificate_row",
                            ),
                            Rec::ExcludedNotAssigned(st) => (
                                fmt_chain(&read_chain[*ri]),
                                "NA".to_string(),
                                match *st {
                                    "ambiguous" => "excluded_ambiguous",
                                    "tied" => "excluded_tied",
                                    _ => "excluded_unassigned",
                                },
                            ),
                            Rec::ExcludedOffLocus(cidx) => (
                                fmt_chain(&read_chain[*ri]),
                                format!("NA(assigned_copy={cidx})"),
                                "excluded_chain_at_unassigned_locus",
                            ),
                            Rec::Eligible { chain, catalog_idx, family_id, .. } => {
                                if !args.rescue_singletons {
                                    (
                                        fmt_chain(chain),
                                        "NA".to_string(),
                                        "eligible_for_rescue_flag_off",
                                    )
                                } else if let Some(t) = rescue_tid_of.get(&rescue_key(chain, family_id, catalog_idx)) {
                                    (fmt_chain(chain), t.clone(), "contributed_rescued_singleton")
                                } else {
                                    // defensive only: every `Eligible` chain is grouped and emitted above,
                                    // so `rescue_tid_of` always has an entry here in practice.
                                    (
                                        fmt_chain(chain),
                                        "NA".to_string(),
                                        "excluded_unexpected_no_rescue_tid",
                                    )
                                }
                            }
                        };
                        prov_rows.push(format!("{name}\t{contig}\t{chain_str}\t{tid}\t{reason}"));
                    }
                }
            }
        } // for work in works (serial drain, region order)
    } // serial-drain block

    // --polish-subchain: (flagged, missing 5p, missing 3p, missing both, multi-exon transcripts) for params.tsv
    let mut subchain_counts: (usize, usize, usize, usize, usize) = (0, 0, 0, 0, 0);
    // --polish-tss: per-contig statistics, the attributes to append, the proven short forms (the sub-chain drop's
    // guard, only from contigs where rescue / split acted)
    let mut tss_stats: Vec<TssStats> = Vec::new();
    let mut tss_attrs: DetHashMap<String, String> = DetHashMap::default();
    let mut tss_protect: DetHashSet<String> = DetHashSet::default();
    let mut tss_subchain_spared = 0usize;
    // --polish-tes: per-contig statistics and the attributes to append (after the --polish-tss ones)
    let mut tes_stats: Vec<TesStats> = Vec::new();
    // --polish-mono-primed: (single-exon transcripts, dropped) per contig
    let mut mono_primed_stats: Vec<(usize, usize)> = Vec::new();
    let mut tes_attrs: DetHashMap<String, String> = DetHashMap::default();
    // --polish-junction-snap: per-contig statistics (params.tsv, the log line)
    let mut snap_stats: Vec<SnapStats> = Vec::new();
    // --polish-junction-ratio: (introns replaced, transcripts rewritten, collapsed), summed over the contigs
    let ratio_stats: [std::sync::atomic::AtomicUsize; 3] = Default::default();
    // --gtf-regroup: the pass's counts (params.tsv rows only when set)
    let mut regroup_stats: Option<RegroupStats> = None;
    // --bridge-regroup: the pass's counts (params.tsv rows only when set)
    let mut bridge_stats: Option<rustle::bridge_regroup::Stats> = None;
    // --bridge-regroup f1units: what nominated the cuts (`f1` or `list:<file name>`)
    let mut bridge_detector: Option<String> = None;
    if args.gtf {
        // §6gp: the `productive` call is RELATIVE to the family's best ORF, which is only known once every
        // region has been drained — so it is stamped here, in a second pass over the finished GTF lines.
        // An absolute amino-acid cut was tried on the core rule and discarded 26 % of protein-coding units
        // (§6gb, register 746), which is why the bar is the family's own best rather than a constant.
        if args.productivity {
            // ⚠ The bar is half the family's MEDIAN ORF, not half its best. "Half the best" was tried first
            // and failed the same way it failed for the core rule (§6gb, register 746): one 2,578-aa outlier
            // put the bar at 1,289 aa and called 0 of copy 27's 39 isoforms productive, when every one of
            // them carries ~700 aa. A single long transcript must not define the family's standard.
            let mut all: DetHashMap<&str, Vec<usize>> = DetHashMap::default();
            for (fid, _, _, aa) in &prod_rows {
                all.entry(fid.as_str()).or_default().push(*aa);
            }
            let best: DetHashMap<&str, usize> = all
                .into_iter()
                .map(|(f, mut v)| {
                    v.sort_unstable();
                    (f, v[v.len() / 2])
                })
                .collect();
            let by_tid: DetHashMap<&str, (&str, &str, usize)> = prod_rows
                .iter()
                .map(|(f, c, t, aa)| (t.as_str(), (f.as_str(), c.as_str(), *aa)))
                .collect();
            for line in gtf_lines.iter_mut() {
                if !line.contains("\ttranscript\t") {
                    continue;
                }
                let Some(tid) = re_attr(line, "transcript_id") else {
                    continue;
                };
                let Some(&(fid, _, aa)) = by_tid.get(tid.as_str()) else {
                    continue;
                };
                let bar = best.get(fid).copied().unwrap_or(0);
                let prod = bar > 0 && aa * 2 >= bar;
                line.push_str(&format!(
                    " productive \"{prod}\"; family_median_orf_aa \"{bar}\";"
                ));
            }
            let mut ph = std::fs::File::create(format!("{}.productivity.tsv", args.out))?;
            writeln!(ph, "family_id\tcopy\tisoforms\tproductive\tmedian_orf_aa\tmax_orf_aa\tfamily_median_orf_aa")?;
            let mut per: std::collections::BTreeMap<(&str, &str), Vec<usize>> =
                std::collections::BTreeMap::new();
            for (f, c, _, aa) in &prod_rows {
                per.entry((f.as_str(), c.as_str())).or_default().push(*aa);
            }
            for ((f, c), mut v) in per {
                v.sort_unstable();
                let bar = best.get(f).copied().unwrap_or(0);
                let n_prod = v.iter().filter(|&&aa| bar > 0 && aa * 2 >= bar).count();
                let f = if f.is_empty() { "NA" } else { f };
                let c = if c.is_empty() { "NA" } else { c };
                writeln!(
                    ph,
                    "{f}\t{c}\t{}\t{n_prod}\t{}\t{}\t{bar}",
                    v.len(),
                    v[v.len() / 2],
                    v[v.len() - 1]
                )?;
            }
            eprintln!("[copy_assign] wrote {}.productivity.tsv ({} isoform(s) with an ORF, bar = half the family median ORF)",
                args.out, prod_rows.len());
        }
        if args.assembly_polish != "none" {
            // §6zb: the polish runs PER CONTIG. Its mono-exonic floor is a quantile of the run's own
            // multi-exon support, validated per chromosome (§6p8-§6q4) and reproduced by the per-contig
            // sweep; a `--genome-wide` run in one process must not pool that quantile across contigs. For a
            // single-region run this is exactly the former single call (one contig), byte-identical.
            let before = gtf_lines
                .iter()
                .filter(|l| l.contains("\ttranscript\t"))
                .count();
            // one pass: each contig's lines in first-appearance order (a filter over every line per contig was
            // contigs x lines, minutes on a draft assembly with thousands of scaffolds)
            let mut contigs: Vec<String> = Vec::new();
            let mut parts: Vec<Vec<String>> = Vec::new();
            {
                let mut at: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
                for l in gtf_lines.iter().filter(|l| !l.starts_with('#')) {
                    let c = l.split('\t').next().unwrap_or("");
                    let i = *at.entry(c).or_insert_with(|| {
                        contigs.push(c.to_string());
                        parts.push(Vec::new());
                        parts.len() - 1
                    });
                    parts[i].push(l.clone());
                }
            }
            let (mut n_ism, mut n_mono, mut n_frac, mut n_ret) = (0usize, 0usize, 0usize, 0usize);
            let mut floors: Vec<u64> = Vec::new();
            let mut polished: Vec<String> = Vec::with_capacity(gtf_lines.len());
            // Audit round 60: contigs are polished IN PARALLEL and merged in contig order. A contig's polish reads only
            // its own lines and its own end evidence (moved out of `tss_all` here, into a per-contig value of the same
            // type so the body below is the serial loop's text), and what it produced is appended in the order the serial
            // loop appended it: lines, counts, floors, tags, statistics and its log lines (written to a buffer, printed
            // at the merge). A119b: the serial loop was ~85 s of the stage in each of the two assemble runs.
            macro_rules! plog {
                ($l:expr, $($a:tt)*) => {{
                    use std::fmt::Write as _;
                    let _ = writeln!($l, $($a)*);
                }};
            }
            type ContigPolish = (
                Vec<String>, (usize, usize, usize, usize), Vec<u64>, DetHashMap<String, String>, DetHashSet<String>,
                Vec<TssStats>, Vec<TesStats>, Vec<(usize, usize)>, DetHashMap<String, String>, Vec<SnapStats>, String,
                Vec<String>,
            );
            let work: Vec<(&String, Vec<String>, rustle::denovo_assemble::TssEvidence)> = contigs
                .iter()
                .zip(parts)
                .map(|(c, part)| {
                    let mut own = rustle::denovo_assemble::TssEvidence::default();
                    if let Some(v) = tss_all.by_chrom.remove(c.as_str()) {
                        own.by_chrom.insert(c.clone(), v);
                    }
                    if let Some(v) = tss_all.unspliced.remove(c.as_str()) {
                        own.unspliced.insert(c.clone(), v);
                    }
                    if let Some(v) = tss_all.mono.remove(c.as_str()) {
                        own.mono.insert(c.clone(), v);
                    }
                    if let Some(v) = tss_all.mono_window.get(c.as_str()) {
                        own.mono_window.insert(c.clone(), v.clone());
                    }
                    (c, part, own)
                })
                .collect();
            let polish_one = |(c, mut part, mut tss_all): (&String, Vec<String>, rustle::denovo_assemble::TssEvidence)| -> Result<ContigPolish> {
                let (mut n_ism, mut n_mono, mut n_frac, mut n_ret) = (0usize, 0usize, 0usize, 0usize);
                let mut floors: Vec<u64> = Vec::new();
                let mut tss_attrs: DetHashMap<String, String> = DetHashMap::default();
                let mut tss_protect: DetHashSet<String> = DetHashSet::default();
                let mut tss_stats: Vec<TssStats> = Vec::new();
                let mut tes_stats: Vec<TesStats> = Vec::new();
                let mut mono_primed_stats: Vec<(usize, usize)> = Vec::new();
                let mut tes_attrs: DetHashMap<String, String> = DetHashMap::default();
                let mut snap_stats: Vec<SnapStats> = Vec::new();
                let mut log = String::new();
                // --polish-junction-snap: on the polish INPUT, before every polish step (off: never entered)
                if args.polish_junction_snap != "off" {
                    let t0 = std::time::Instant::now();
                    let g = genome_for(c)?;
                    let seq: &[u8] = g
                        .chroms()
                        .find(|(n, _)| *n == c.as_str())
                        .map(|(_, s)| s)
                        .unwrap_or(&[]);
                    let st =
                        junction_snap(&mut part, &args.polish_junction_snap, seq, |partners| {
                            SnapBam::evidence(&args.bam, c, seq, partners)
                        })?;
                    plog!(log, 
                        "[copy_assign] JUNCTION SNAP ({}) {}: {} near junction pairs (same locus and strand, \
                         |d|,|a| <= {} bp) -> {} sequence-equivalent + {} read-contradicted junctions re-placed -> {} \
                         transcripts rewritten, {} collapsed into an identical chain (reads summed); evidence {} reads \
                         of {} BAM records; {:.1} s",
                        args.polish_junction_snap, c, st.near_pairs, SNAP_TOL_BP, st.equivalent, st.read_snapped,
                        st.rewritten, st.collapsed, st.evidence_reads, st.records, t0.elapsed().as_secs_f64()
                    );
                    snap_stats.push(st);
                }
                // --polish-spliced-share: on the polish INPUT, after the snap and before every polish step (0: never entered)
                let want_reasons = args.polish_reasons.is_some();
                let snap0 = if want_reasons { tx_snapshot(&part) } else { DetHashMap::default() };
                let mut rule_of: DetHashMap<String, &'static str> = DetHashMap::default();
                if args.polish_spliced_share > 0.0 {
                    let t0 = std::time::Instant::now();
                    let introns = spliced_share_introns(&part);
                    let counts = SnapBam::spliced_share(&args.bam, c, &introns)?;
                    let gone = spliced_share_drop(&part, &introns, &counts, args.polish_spliced_share);
                    plog!(log,
                        "[copy_assign] SPLICED SHARE ({}) {}: {} introns, {} spliced by a primary read, {} transcripts \
                         dropped (an intron spliced by less than that share of the primary reads across it); {:.1} s",
                        args.polish_spliced_share, c, introns.len(), counts.iter().filter(|x| x.0 > 0).count(),
                        gone.len(), t0.elapsed().as_secs_f64()
                    );
                    if want_reasons {
                        for t in gone.iter() {
                            rule_of.entry(t.clone()).or_insert("spliced_share");
                        }
                    }
                    retain_transcripts(&mut part, &gone);
                }
                // the contig's end evidence (--polish-tss / --polish-tes; empty and never read when both are off)
                let recs = if args.polish_tss != "off" || args.polish_tes != "off" {
                    tss_all.by_chrom.remove(c.as_str()).unwrap_or_default()
                } else {
                    Vec::new()
                };
                let unsp = tss_all.unspliced.remove(c.as_str()).unwrap_or_default();
                // --polish-ism-end-peak (register 1840; 0: empty set, never consulted)
                if args.polish_tss == "off" {
                    let (drop0, sites, (a, b, d, floor, e)) = polish_drop_set_dead(
                        &part,
                        &args.assembly_polish,
                        args.polish_mono_quantile,
                        args.polish_isoform_fraction,
                        args.polish_mono_shadow,
                        args.polish_ism_escape,
                        args.polish_ism_3p,
                        args.polish_ism_ratio,
                        args.polish_fraction_exempt,
                        args.polish_fuzzy_junction,
                        args.polish_fuzzy_ism,
                        args.polish_fraction_min_reads,
                        args.polish_retained_ratio,
                        args.polish_mono_shadow_ratio,
                        args.polish_ism_ratio_3p,
                        args.polish_mono_shadow_spare,
                        args.polish_mono_shadow_dead,
                    );
                    if want_reasons {
                        for (t, st) in sites.iter() {
                            rule_of.entry(t.clone()).or_insert(*st);
                        }
                    }
                    if args.polish_mono_pair {
                        for (tid, v) in mono_pair_attrs(&part, &drop0, &sites) {
                            tss_attrs.entry(tid).or_default().push_str(&v);
                        }
                    }
                    retain_transcripts(&mut part, &drop0);
                    n_ism += a;
                    n_mono += b;
                    n_frac += d;
                    n_ret += e;
                    floors.push(floor);
                } else {
                    // --polish-tss: the unprotected polish decides everything; the proof only takes proven short forms
                    // back out of its ISM / fraction / retained drops (so the output holds every `off` transcript)
                    let (drop0, sites, (a, b, d, floor, e)) = polish_drop_set_dead(
                        &part,
                        &args.assembly_polish,
                        args.polish_mono_quantile,
                        args.polish_isoform_fraction,
                        args.polish_mono_shadow,
                        args.polish_ism_escape,
                        args.polish_ism_3p,
                        args.polish_ism_ratio,
                        args.polish_fraction_exempt,
                        args.polish_fuzzy_junction,
                        args.polish_fuzzy_ism,
                        args.polish_fraction_min_reads,
                        args.polish_retained_ratio,
                        args.polish_mono_shadow_ratio,
                        args.polish_ism_ratio_3p,
                        args.polish_mono_shadow_spare,
                        args.polish_mono_shadow_dead,
                    );
                    n_ism += a;
                    n_mono += b;
                    n_frac += d;
                    n_ret += e;
                    floors.push(floor);
                    if want_reasons {
                        for (t, st) in sites.iter() {
                            rule_of.entry(t.clone()).or_insert(*st);
                        }
                    }
                    let out = tss_decide(c, &part, &drop0, &sites, &recs, &args.polish_tss);
                    if want_reasons {
                        // a rescued form is back in the GTF: if a later step removes it, the reason is that step's, not the first rule's
                        for y in out.rescued.keys() {
                            rule_of.remove(y);
                        }
                    }
                    let pair = if args.polish_mono_pair { mono_pair_attrs(&part, &drop0, &sites) } else { Default::default() };
                    let (on, _off, _twins) = tss_emit(&part, &drop0, &out);
                    part = on;
                    tss_attrs.extend(tss_attr_strings(&out));
                    for (tid, v) in pair {
                        tss_attrs.entry(tid).or_default().push_str(&v);
                    }
                    tss_protect.extend(out.protect.iter().cloned());
                    if args.polish_tss_end != "off" {
                        let mut skip: DetHashSet<String> = out.rescued.keys().cloned().collect();
                        for (tid, pieces) in &out.split {
                            skip.insert(tid.clone());
                            for k in 1..pieces.len() {
                                skip.insert(format!("{tid}_tss{}", k + 1));
                            }
                        }
                        let (moved_lines, moved) = tss_end_median(&part, &recs, &skip);
                        part = moved_lines;
                        plog!(log, 
                            "[copy_assign] TSS END ({}) {}: {} multi-exon transcripts moved their 5' end to the lower median \
                             of their own exact-chain starts (>= 2; {} rescued / split forms left at their proven mode)",
                            args.polish_tss_end, c, moved, skip.len()
                        );
                    }
                    let st = &out.stats;
                    plog!(log, 
                        "[copy_assign] TSS PROOF ({}) {}: {}; cap signal {} (capped {}/{} at the proven first-exon \
                         clusters, {}/{} in internal-exon bodies); case A: {} candidate short forms, {} proven, {} in scope \
                         ({} proven without an own start in the window: not protected) -> rescued ISM {} / fraction {} / \
                         retained {}; case B: {} of {} polished chains with a proven TSS, {} with >= 2 -> split {} (+{} \
                         transcripts){}",
                        args.polish_tss, c,
                        if st.fitted {
                            format!("null h {:.3e} a {:.3} r(-2) {:.1} r(-1) {:.1}", st.h, st.a, st.r[(TSS_TOL - 2) as usize], st.r[(TSS_TOL - 1) as usize])
                        } else {
                            "NO null (no internal-exon evidence): nothing proven".to_string()
                        },
                        if st.cap_signal { "YES" } else { "no" }, st.pk_capped, st.pk_n, st.bg_capped, st.bg_n,
                        st.candidates, st.proven, st.in_scope, st.proven_no_own_start, st.rescued_ism, st.rescued_frac,
                        st.rescued_ret,
                        st.chains_clustered, st.multi, st.chains_ge2, st.split_chains, st.split_added,
                        if st.applied {
                            String::new()
                        } else {
                            format!(
                                "; NO CAP SIGNAL: {} does nothing on this contig (output = tag; withheld: {} rescues, {} splits)",
                                args.polish_tss, st.withheld_rescued, st.withheld_split
                            )
                        }
                    );
                    tss_stats.push(out.stats);
                }
                if args.polish_tes != "off" {
                    // --polish-tes on the contig's final transcripts (after --polish-tss): the genome is the proof
                    let g = genome_for(c)?;
                    let seq: &[u8] = g
                        .chroms()
                        .find(|(n, _)| *n == c.as_str())
                        .map(|(_, s)| s)
                        .unwrap_or(&[]);
                    let out = tes_decide(&part, &recs, seq, &args.polish_tes);
                    part = tes_apply(part, &out);
                    tes_attrs.extend(out.attrs.iter().map(|(k, v)| (k.clone(), v.clone())));
                    let st = &out.stats;
                    plog!(log, 
                        "[copy_assign] TES PROOF ({}) {}: {} multi-exon transcripts, {} with a 3' cluster of >= 2 own \
                         reads, {} with a PAS-proven cluster ({} with >= 2); emitted 3' end: canonical PAS {}, internally \
                         primed {} -> {} moved to the most-3' proven cluster's mode",
                        args.polish_tes, c, st.multi, st.with_cluster, st.with_proven, st.ge2_proven, st.end_pas,
                        st.end_primed, st.moved
                    );
                    tes_stats.push(out.stats);
                }
                if args.polish_tes_extend != "off" {
                    let g = genome_for(c)?;
                    let seq: &[u8] = g
                        .chroms()
                        .find(|(n, _)| *n == c.as_str())
                        .map(|(_, s)| s)
                        .unwrap_or(&[]);
                    let (ext, moved_to) = tes_extend(&part, &unsp, seq);
                    part = ext;
                    let moved = moved_to.len();
                    // `--polish-tes` tags describe the EMITTED 3' end: an extended end is re-described (audit R3)
                    for (tid, &(minus, m)) in &moved_to {
                        if let Some(a) = tes_attrs.get_mut(tid) {
                            let set = |a: &str, k: &str, v: bool| {
                                let old = [format!(" {k} \"yes\";"), format!(" {k} \"no\";")];
                                let new = format!(" {k} \"{}\";", if v { "yes" } else { "no" });
                                old.iter().fold(a.to_string(), |acc, o| acc.replace(o.as_str(), &new))
                            };
                            *a = set(&set(a, "tes_pas", tes_pas(seq, minus, m)), "tes_primed", tes_primed(seq, minus, m));
                        }
                    }
                    plog!(log, 
                        "[copy_assign] TES EXTEND ({}) {}: {} unspliced records; {} multi-exon transcripts moved their 3' end \
                         to a PAS-proven unspliced cluster over >= 2-read coverage (<= {} bp, no other gene's exon)",
                        args.polish_tes_extend, c, unsp.len(), moved, TES_EXT_MAX
                    );
                }
                if args.polish_mono_primed {
                    let g = genome_for(c)?;
                    let seq: &[u8] = g
                        .chroms()
                        .find(|(n, _)| *n == c.as_str())
                        .map(|(_, s)| s)
                        .unwrap_or(&[]);
                    // single-exon transcripts of the contig's final set, as 0-based half-open spans
                    let mut nex: std::collections::BTreeMap<String, (usize, i64, i64)> =
                        std::collections::BTreeMap::new();
                    for l in part.iter() {
                        let f: Vec<&str> = l.split('\t').collect();
                        if f.len() < 9 || f[2] != "exon" {
                            continue;
                        }
                        let (Some(t), Ok(s), Ok(e)) =
                            (re_attr(f[8], "transcript_id"), f[3].parse::<i64>(), f[4].parse::<i64>())
                        else {
                            continue;
                        };
                        let x = nex.entry(t).or_insert((0, s - 1, e));
                        x.0 += 1;
                    }
                    let mut monos: Vec<(i64, i64, String)> = nex
                        .into_iter()
                        .filter(|(_, v)| v.0 == 1)
                        .map(|(t, v)| (v.1, v.2, t))
                        .collect();
                    monos.sort();
                    let spans: Vec<(i64, i64)> = monos.iter().map(|m| (m.0, m.1)).collect();
                    // r1566: from the sweep when this chromosome was fetched in ONE window covering every model (each
                    // record then seen once, as by the BAM pass); otherwise the BAM pass
                    let swept = tss_all.mono.remove(c.as_str());
                    let covered = match (tss_all.mono_window.get(c.as_str()), spans.first(), spans.iter().map(|m| m.1).max()) {
                        (Some(Some((wlo, whi))), Some(&(lo, _)), Some(hi)) => *wlo as i64 <= lo && hi <= *whi as i64,
                        _ => false,
                    };
                    let (ev, src) = match swept {
                        _ if spans.is_empty() => (Vec::new(), "none"), // no model: nothing to count (r1566: chrM)
                        Some(reads) if covered => (mono_primed_count(seq, &spans, reads), "sweep"),
                        _ => (SnapBam::mono_primed(&args.bam, c, seq, &spans)?, "bam"),
                    };
                    let drop: DetHashSet<&str> = monos
                        .iter()
                        .zip(ev.iter())
                        .filter(|(_, x)| x.0 > 0 && x.1 as f64 / x.0 as f64 >= MONO_PRIMED_SHARE)
                        .map(|(m, _)| m.2.as_str())
                        .collect();
                    if want_reasons {
                        for t in drop.iter() {
                            rule_of.entry((*t).to_string()).or_insert("mono_primed");
                        }
                    }
                    let n_drop = drop.len();
                    part.retain(|l| {
                        re_attr(l, "transcript_id").map_or(true, |t| !drop.contains(t.as_str()))
                    });
                    plog!(log, 
                        "[copy_assign] MONO PRIMED {c}: {} single-exon transcripts, {} with reads -> {n_drop} dropped \
                         (>= {MONO_PRIMED_SHARE} of their unspliced reads internally primed; evidence {src})",
                        monos.len(),
                        ev.iter().filter(|x| x.0 > 0).count()
                    );
                    mono_primed_stats.push((monos.len(), n_drop));
                }
                std::mem::drop(recs);
                if args.mono_model != "off" {
                    let g = genome_for(c)?;
                    let seq: &[u8] = g
                        .chroms()
                        .find(|(n, _)| *n == c.as_str())
                        .map(|(_, s)| s)
                        .unwrap_or(&[]);
                    let (m, (removed, emitted)) = mono_models(&part, &unsp, seq, c);
                    part = m;
                    plog!(log, 
                        "[copy_assign] MONO MODEL ({}) {}: {} single-exon transcripts removed, {} emitted from >= {} unspliced reads \
                         with starts and ends within {} bp (PAS, not primed, no multi-exon exon on the strand)",
                        args.mono_model, c, removed, emitted, MONO_MIN_READS, MONO_W
                    );
                }
                // --polish-junction-ratio: on the contig's final lines, after every polish step (0: never entered)
                if args.polish_junction_ratio > 0.0 {
                    let st = junction_ratio_replace(&mut part, args.polish_junction_ratio);
                    plog!(log,
                        "[copy_assign] JUNCTION RATIO ({}) {}: {} introns re-placed onto a neighbour within {} bp with at \
                         least that many times their support -> {} transcripts rewritten, {} collapsed into an identical \
                         chain (reads summed)",
                        args.polish_junction_ratio, c, st.near_pairs, SNAP_TOL_BP, st.rewritten, st.collapsed
                    );
                    for (a, n) in ratio_stats.iter().zip([st.near_pairs, st.rewritten, st.collapsed]) {
                        a.fetch_add(n, std::sync::atomic::Ordering::Relaxed);
                    }
                }
                let mut reasons: Vec<String> = Vec::new();
                if want_reasons {
                    let alive: DetHashSet<String> = part
                        .iter()
                        .filter(|l| l.contains("\ttranscript\t"))
                        .filter_map(|l| l.split('\t').nth(8).and_then(|a| re_attr(a, "transcript_id")))
                        .collect();
                    for (tid, (strand, ex, reads)) in snap0.iter() {
                        if alive.contains(tid) || ex.is_empty() {
                            continue;
                        }
                        let exs: Vec<String> = ex.iter().map(|(a, b)| format!("{a}-{b}")).collect();
                        reasons.push(format!(
                            "{tid}\t{c}\t{strand}\t{}\t{reads}\t{}",
                            exs.join(","),
                            rule_of.get(tid).copied().unwrap_or("collapsed_or_other")
                        ));
                    }
                    reasons.sort_unstable();
                }
                Ok((part, (n_ism, n_mono, n_frac, n_ret), floors, tss_attrs, tss_protect, tss_stats, tes_stats, mono_primed_stats, tes_attrs, snap_stats, log, reasons))
            };
            let done: Vec<Result<ContigPolish>> = {
                work.into_par_iter().map(polish_one).collect()
            };
            let mut reasons_all: Vec<String> = Vec::new();
            for r in done {
                let (part, n, fl, ta, tp, ts, es, mp, ea, ss, log, rs) = r?;
                reasons_all.extend(rs);
                eprint!("{log}");
                n_ism += n.0;
                n_mono += n.1;
                n_frac += n.2;
                n_ret += n.3;
                floors.extend(fl);
                tss_attrs.extend(ta);
                tss_protect.extend(tp);
                tss_stats.extend(ts);
                tes_stats.extend(es);
                mono_primed_stats.extend(mp);
                tes_attrs.extend(ea);
                snap_stats.extend(ss);
                polished.extend(part);
            }
            if let Some(path) = &args.polish_reasons {
                let mut body = String::from("transcript\tcontig\tstrand\texons\treads\trule\n");
                for r in reasons_all.iter() {
                    body.push_str(r);
                    body.push('\n');
                }
                std::fs::write(path, body).with_context(|| format!("writing --polish-reasons {path}"))?;
                eprintln!("[copy_assign] POLISH REASONS: {} removed transcripts with their rule -> {path}", reasons_all.len());
            }
            let comments: Vec<String> = gtf_lines
                .iter()
                .filter(|l| l.starts_with('#'))
                .cloned()
                .collect();
            gtf_lines = comments.into_iter().chain(polished).collect();
            let after = gtf_lines
                .iter()
                .filter(|l| l.contains("\ttranscript\t"))
                .count();
            let floor_s = if floors.len() == 1 {
                floors[0].to_string()
            } else {
                format!("{:?} (per contig)", floors)
            };
            eprintln!(
                "[copy_assign] ⭐ ASSEMBLY POLISH ({}): {before} transcripts -> ISM dropped {n_ism} -> \
                 mono floor {floor_s} reads dropped {n_mono} -> isoform fraction {} dropped {n_frac} -> \
                 retained-intron ratio {} dropped {n_ret} -> {after} kept",
                args.assembly_polish, args.polish_isoform_fraction, args.polish_retained_ratio
            );
        }
        // --polish-subchain: decided on the polished set; `drop` removes before TPM (so TPM stays normalised),
        // `tag` appends after it (so the tag is the line's last attribute and TPM's bytes are untouched).
        // Under --polish-tss / --polish-tes it is decided on the FINAL set (after the rescue, the split and any end
        // move: tss_review F3), so every rescued form and split piece carries its own correct flag; under
        // --polish-tss rescue|split `drop` spares the proven short forms of the contigs where they acted.
        let tss_changes = args.polish_tss == "rescue" || args.polish_tss == "split";
        let mut subchain: std::collections::BTreeMap<String, (String, &'static str)> =
            std::collections::BTreeMap::new();
        if args.polish_subchain != "off" {
            let (flags, multi) = subchain_flags(&gtf_lines);
            subchain = flags;
            let by = |m: &str| subchain.values().filter(|v| v.1 == m).count();
            subchain_counts = (subchain.len(), by("5p"), by("3p"), by("both"), multi);
            if tss_changes {
                tss_subchain_spared =
                    tss_subchain_guard(&mut subchain, &tss_protect, args.polish_subchain == "drop");
            }
            if args.polish_subchain == "drop" {
                subchain_drop(&mut gtf_lines, &subchain);
            }
            eprintln!(
                "[copy_assign] SUB-CHAIN ({}): {} of {} multi-exon transcripts are an end-compatible contiguous \
                 sub-chain of a longer emitted transcript of the same locus with >= 1/2 its reads (ends +-{} bp; \
                 missing 5p {} / 3p {} / both {}) -> {}{}",
                args.polish_subchain, subchain_counts.0, subchain_counts.4, SUBCHAIN_TOL_BP, subchain_counts.1,
                subchain_counts.2, subchain_counts.3,
                if args.polish_subchain == "drop" { "dropped" } else { "tagged subchain_of / subchain_missing" },
                if tss_changes && args.polish_subchain == "drop" {
                    format!(" (--polish-tss spared {tss_subchain_spared} proven short forms)")
                } else {
                    String::new()
                }
            );
        }
        // --gtf-regroup (RG3): on the FINAL transcript set, after every polish step that drops or adds transcripts
        // (per-contig polish, --polish-tss / --polish-tes, the sub-chain drop) and before the attribute passes (TPM,
        // sub-chain tag, TSS / TES tags), which are keyed by transcript_id and never read gene_id. Only the gene_id
        // attribute of the relabelled transcripts' lines changes; off = this block is never entered.
        if args.gtf_regroup {
            let st = regroup_gtf_lines(&mut gtf_lines)?;
            eprintln!(
                "[copy_assign] ⭐ GTF REGROUP (RG3, same-strand exon overlap over the surviving transcripts): {} gene_ids \
                 -> {} split into {} pieces (+{} loci), {} transcripts relabelled ({} lines rewritten)",
                st.gene_ids, st.gene_ids_split, st.gene_ids_split + st.pieces_added, st.pieces_added,
                st.transcripts_relabelled, st.lines_changed
            );
            regroup_stats = Some(st);
        }
        let nascent = if args.polish_nascent == "off" { Default::default() } else { nascent_flags(&gtf_lines) };
        if args.polish_nascent != "off" {
            eprintln!("[copy_assign] NASCENT ({}): {} transcripts follow a better-supported transcript's first introns and run into its next intron", args.polish_nascent, nascent.len());
        }
        if args.polish_nascent == "drop" {
            nascent_apply(&mut gtf_lines, &nascent, true);
        }
        if args.gtf_tpm {
            let n = annotate_tpm(&mut gtf_lines);
            eprintln!("[copy_assign] ⭐ TPM: annotated {n} transcript lines with count-based `TPM` and `cov` (§6r5)");
        }
        if args.polish_subchain == "tag" {
            subchain_tag(&mut gtf_lines, &subchain);
        }
        if args.polish_nascent == "tag" {
            nascent_apply(&mut gtf_lines, &nascent, false);
        }
        // --polish-tss then --polish-tes attributes: the line's last attributes (after TPM and any sub-chain tag)
        tss_tag(&mut gtf_lines, &tss_attrs);
        tss_tag(&mut gtf_lines, &tes_attrs);
        // --bridge-regroup (F1 / F1v2): LAST, on the final lines, as f1_bridge.py post-processed the emitted GTF (the
        // attribute passes above are keyed by transcript_id and never read gene_id). Off = this block is never entered.
        let mut bridge_out: Option<rustle::bridge_regroup::Outcome> = None;
        if let Some(mode) = bridge_mode {
            // F1's UP-proof is --polish-tes's 3' cluster rule, whose constants f1_bridge.py froze
            const _: () = assert!(
                TSS_W == 21
                    && TES_MIN_READS == 2
                    && TES_PAS_FAR == 35
                    && TES_PAS_NEAR == 10
                    && TES_PRIME_BP == 20
            );
            let end_clusters = |ends: &[i64],
                                seq: &[u8],
                                minus: bool|
             -> Vec<rustle::bridge_regroup::EndCluster> {
                tes_clusters(ends, seq, minus)
                    .into_iter()
                    .map(|c| rustle::bridge_regroup::EndCluster {
                        mode: c.mode,
                        n: c.n,
                        proven: c.proven,
                        unprimed: !tes_primed(seq, minus, c.mode),
                    })
                    .collect()
            };
            let (t0, n_records) = (std::time::Instant::now(), bridge_all.len());
            let out = match &bridge_list {
                Some(list) => rustle::bridge_regroup::run_list(&mut gtf_lines, list)?,
                None => rustle::bridge_regroup::run(
                    &mut gtf_lines,
                    mode,
                    &mut bridge_all,
                    &genome_for,
                    &end_clusters,
                )?,
            };
            let st = &out.stats;
            if out.evidence_used {
                eprintln!(
                    "[copy_assign] ⭐ BRIDGE REGROUP ({}): {} structural junctions ({} UP-proven, {} DOWN-proven) -> {} F1 \
                     bridge junctions -> {} kept -> {} bridge transcripts in {} gene_ids; {} gene_ids split -> {} gene_ids \
                     ({} in the families input), {} lines relabelled; evidence {} spliced primaries; {:.1} s",
                    mode.as_str(), st.structural_junctions, st.up_proof, st.down_proof, st.f1_bridge_junctions,
                    st.bridge_junctions, st.bridge_transcripts, st.gene_ids_with_bridge, st.gene_ids_split, st.gene_ids_after,
                    st.families_gene_ids, st.lines_changed, n_records, t0.elapsed().as_secs_f64()
                );
            }
            if let Some(u) = &out.units {
                eprintln!(
                    "[copy_assign] ⭐ BRIDGE UNITS ({}, detector {}): {} bridge transcripts cut at {} introns into {} units \
                     ({} single-exon, {} attached to a junction-bearing transcript) inside {} input gene_ids; {} gene_ids \
                     in the families input, {} lines relabelled in the GTF{}; {:.1} s",
                    mode.as_str(), u.detector, st.unit_transcripts, st.unit_cuts, st.units, st.unit_single_exon,
                    st.unit_attached, st.unit_gene_ids_touched, st.families_gene_ids, st.lines_changed,
                    if bridge_list.is_some() { format!("; {} listed transcripts not in the GTF", st.unit_list_unmatched) } else { String::new() },
                    t0.elapsed().as_secs_f64()
                );
            }
            bridge_out = Some(out);
        }
        // written under .tmp and renamed: a job killed mid-write must not leave a truncated GTF that the next
        // stage's guard (non-empty, not older) accepts as complete (audit 2026-11-07)
        let gtf_path = format!("{}.gtf", args.out);
        let mut gh = std::io::BufWriter::new(std::fs::File::create(format!("{gtf_path}.tmp"))?);
        for line in &gtf_lines {
            writeln!(gh, "{line}")?;
        }
        gh.flush()?;
        drop(gh);
        std::fs::rename(format!("{gtf_path}.tmp"), &gtf_path)?;
        eprintln!("[copy_assign] wrote {}.gtf ({} GTF rows = FLAIR-style isoforms; family copies tagged multicopy)",
            args.out, gtf_lines.len());
        if bridge_out.is_none() {
            for t in ["bridge_junctions", "bridges", "bridge_units"] {
                write_or_remove(&format!("{}.{t}.tsv", args.out), None)?;
            }
        }
        if let Some(out) = bridge_out {
            let fam_path = format!("{}.families.gtf", args.out);
            let mut fh = std::io::BufWriter::new(std::fs::File::create(format!("{fam_path}.tmp"))?);
            match &out.units {
                // f1units: each bridge transcript is replaced, at its line position, by its units
                Some(u) => {
                    for line in &u.families_lines {
                        writeln!(fh, "{line}")?;
                    }
                }
                None => {
                    for line in gtf_lines.iter().filter(|l| out.in_families(l)) {
                        writeln!(fh, "{line}")?;
                    }
                }
            }
            fh.flush()?;
            drop(fh);
            std::fs::rename(format!("{fam_path}.tmp"), &fam_path)?;
            // each side table is this run's or absent (an earlier run's under another arm must not sit next to this GTF)
            write_or_remove(&format!("{}.bridge_junctions.tsv", args.out), out.evidence_used.then_some(out.junctions_tsv.as_str()))?;
            write_or_remove(&format!("{}.bridges.tsv", args.out), out.bridges_tsv.as_deref())?;
            write_or_remove(&format!("{}.bridge_units.tsv", args.out), out.units.as_ref().map(|u| u.table_tsv.as_str()))?;
            if let Some(u) = &out.units {
                eprintln!(
                    "[copy_assign] wrote {0}.families.gtf (the GTF with its {1} bridge transcripts replaced by {2} units: the \
                     families input), {0}.bridge_units.tsv{3}",
                    args.out,
                    out.stats.unit_transcripts,
                    out.stats.units,
                    if out.evidence_used { format!(", {}.bridge_junctions.tsv", args.out) } else { String::new() }
                );
                bridge_detector = Some(u.detector.clone());
            } else {
                eprintln!(
                    "[copy_assign] wrote {0}.families.gtf (the GTF without its {1} bridge transcripts: the families input), \
                     {0}.bridge_junctions.tsv{2}",
                    args.out,
                    out.stats.bridge_transcripts,
                    if out.bridges_tsv.is_some() { format!(", {}.bridges.tsv", args.out) } else { String::new() }
                );
            }
            bridge_stats = Some(out.stats);
        }
    }
    let mut fh = std::fs::File::create(format!("{}.families.tsv", args.out))?;
    writeln!(
        fh,
        "family_id\tchrom\tn_copies\trescued_copies\tcollapsed_copies\tn_reads\tpsv_cols\tresolvable_psv\tresolvable_j\tjunction_only\tassigned_j\tuniq_agree\tuniq"
    )?;
    for r in &family_rows {
        writeln!(
            fh,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.family_id,
            r.chrom,
            r.n_copies,
            r.rescued_copies,
            r.collapsed_copies,
            r.n_reads,
            r.psv_cols,
            r.resolvable_psv,
            r.resolvable_j,
            r.junction_only,
            r.assigned_j,
            r.uniq_agree,
            r.uniq
        )?;
    }
    if args.read_provenance {
        let mut pvh = std::io::BufWriter::new(std::fs::File::create(format!("{}.read_provenance.tsv", args.out))?);
        // Scope note (read before quoting): covers every alignment RECORD of every AS-TIED molecule this
        // region's O2 saw (`--no-as-tied-only` disables the AS-tied gate entirely, and this file with it —
        // an uncontested unique mapper is not O2's business and gets its transcript the ordinary way). This
        // is deliberately the secondary-alignment-heavy population, not literally every FLNC read in the BAM.
        writeln!(pvh, "read_name\tchrom\tchain\ttranscript_id\treason")?;
        for r in &prov_rows {
            writeln!(pvh, "{r}")?;
        }
        pvh.flush()?; // explicit: BufWriter's drop discards a flush error
        eprintln!(
            "[copy_assign] wrote {}.read_provenance.tsv ({} record(s))",
            args.out,
            prov_rows.len()
        );
    }
    let mut ah = std::io::BufWriter::new(std::fs::File::create(format!("{}.assignments.tsv", args.out))?);
    // `tie_outside_catalog` (§6gz) exists only under the gate, so `--no-as-tied-only` stays byte-identical
    // to the pre-2026-09-09 schema.
    let hdr = "read_name\tfamily_id\tassigned_copy\tstatus\tn_decisive\tmargin\tp_value\tmin_p_value\tas_best\tas_second\tas_margin\tas_per_base_best\tas_per_base_2nd\tin_copy\tcatalog_copy_idx\torigin_rejected\tn_candidates\tsole_candidate\tcontested\treadthrough_into\tprimary_local";
    let sibling_hdr = if args.sibling_report {
        "\tsibling_identity\tn_cols_vs_sibling"
    } else {
        ""
    };
    // §6u6: appended LAST so every existing column keeps its position.
    let eichler_hdr = if args.eichler_margin.is_some() {
        "\teichler_call\teichler_same_copy"
    } else {
        ""
    };
    // register 1509: the ms evidence, only under `--tie-ms` so every other run keeps its schema
    let ms_hdr = if args.tie_ms.is_some() { "\tms_best\tms_second\tms_margin" } else { "" };
    if args.no_as_tied_only {
        writeln!(ah, "{hdr}{sibling_hdr}{eichler_hdr}{ms_hdr}")?;
    } else {
        writeln!(
            ah,
            "{hdr}\ttie_outside_catalog\taligner_disagreement{sibling_hdr}{eichler_hdr}{ms_hdr}"
        )?;
    }
    for r in &assign_rows {
        // L3: a CONTESTED molecule assigned with exactly one candidate is a sole candidate (§6fi); an uncontested
        // one is assigned to its placement (§6fq) whatever its candidate count
        let sole = (r.status == "assigned" && r.n_candidates == 1 && r.contested) as u8;
        let status = r.status;
        let outside = if args.no_as_tied_only {
            String::new()
        } else {
            format!(
                "\t{}\t{}",
                rustle::copy_assign::copy_assign_pipeline::is_tie_outside(&r.read_name) as u8,
                is_disagreement(&r.read_name) as u8
            )
        };
        let sibling = if args.sibling_report {
            format!(
                "\t{:.4}\t{}",
                r.sibling_identity, r.n_cols_vs_nearest_sibling
            )
        } else {
            String::new()
        };
        // §6u6: the adapted Eichler filter. A read with NO rival placement (margin None) has nothing within T, so
        // he assigns it; otherwise he needs a margin of at least T. `eichler_same_copy` is decidable
        // only where BOTH rules assign — his pick is the read's best-AS placement, which is exactly
        // what `primary_on_assigned` marks (`primary_local` is ANY copy of the family; audit 2026-11-07, second pass).
        let eichler = match args.eichler_margin {
            None => String::new(),
            Some(t) => {
                let assigns = r.as_ev.margin().is_none_or(|m| m >= t);
                let same = if assigns && r.status == "assigned" {
                    (r.primary_on_assigned as u8).to_string()
                } else {
                    "NA".to_string()
                };
                format!("\t{}\t{}", if assigns { "assign" } else { "discard" }, same)
            }
        };
        let ms_cols = if args.tie_ms.is_some() {
            format!("\t{}\t{}\t{}", r.as_ev.best_ms, opt_i32(r.as_ev.second_ms), opt_i32(r.as_ev.ms_margin()))
        } else {
            String::new()
        };
        writeln!(
            ah,
            "{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3e}\t{:.3e}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}{}{}{}",
            r.read_name, r.family_id, r.assigned_copy, status, r.n_decisive, r.margin, r.p_value, r.min_p_value,
            r.as_ev.best, opt_i32(r.as_ev.second), opt_i32(r.as_ev.margin()),
            r.as_ev.best_per_base, opt_f32(r.as_ev.second_per_base), r.in_copy, r.catalog_copy_idx, r.origin_rejected as u8, r.n_candidates, sole, r.contested as u8, r.readthrough_into, r.primary_local as u8, outside, sibling, eichler, ms_cols
        )?;
    }
    ah.flush()?; // explicit: BufWriter's drop discards a flush error
    drop(ah);
    let indel_stats = rustle::copy_assign::copy_assign_pipeline::take_indel_stats();
    {
        // §6es hygiene: reads with an aligned base inside a copy. ⚠ Kept for continuity only — it counts
        // secondary-only visitors, so it is NOT the denominator to quote (register 734).
        let inc: Vec<&AssignRow> = assign_rows.iter().filter(|r| r.in_copy).collect();
        let cnt = |st: &str| inc.iter().filter(|r| r.status == st).count();
        eprintln!(
            "[copy_assign] reads with an aligned base inside a copy: {} of {} rows — assigned {} / tied {} / ambiguous {}",
            inc.len(),
            assign_rows.len(),
            cnt("assigned"),
            cnt("tied"),
            cnt("ambiguous")
        );
        if !args.no_as_tied_only {
            let (ma, mt, ra, rt) = (
                GATE_MOL_ALL.load(std::sync::atomic::Ordering::Relaxed),
                GATE_MOL_TIED.load(std::sync::atomic::Ordering::Relaxed),
                GATE_REC_ALL.load(std::sync::atomic::Ordering::Relaxed),
                GATE_REC_TIED.load(std::sync::atomic::Ordering::Relaxed),
            );
            eprintln!(
                "[copy_assign] ⭐ AS-TIED GATE (ratio {:.2}): {} of {} molecules (counted per region: a molecule in two \
                 regions counts twice) in the swept regions are AS-tied and entered the certificate ({} of {} records); {} \
                 unique/clear-best molecules were skipped and are NOT assigned (`--no-as-tied-only` restores them)",
                args.as_tie_ratio, mt, ma, rt, ra, ma.saturating_sub(mt)
            );
            if ma > 0 && mt == 0 {
                eprintln!(
                    "[copy_assign] WARNING: no molecule is AS-tied: an AS tie is never 0 vs 0, so a BAM without AS tags \
                     assigns nothing here (minimap2 writes AS)"
                );
            }
            if args.admit_aligner_disagreement {
                eprintln!(
                    "[copy_assign]   ⭐ §6hd ALIGNER-DISAGREEMENT: {} additional molecules admitted whose PRIMARY unit ≠ best-AS unit (no AS tie; `aligner_disagreement` column)",
                    GATE_MOL_DISAGREE.load(std::sync::atomic::Ordering::Relaxed)
                );
            }
            if args.indel_psv {
                eprintln!(
                    "[copy_assign]   ⭐ INDEL-PSV (PREREG 021446fb, floor {} bp): {} molecules gained {} indel columns ({} with an event ≥ 10 bp)",
                    args.indel_psv_min_len, indel_stats.0, indel_stats.1, indel_stats.2
                );
            }
            let mo = GATE_MOL_OUTSIDE.load(std::sync::atomic::Ordering::Relaxed);
            eprintln!(
                "[copy_assign]   ⚠ {} of those tied molecules have a tied placement OUTSIDE every supplied family \
                 target (§6gz) — their competitor was never scored, so they can be `tied` but never `assigned` \
                 (`tie_outside_catalog` column)",
                mo
            );
        }
        // ⭐⭐ O2 SCOPE (user, 2026-09-09): the population copy assignment EXISTS for — AS-tied multimappers,
        // where the aligner's primary/secondary pick was a coin toss. Reported at BOTH tie widths, always,
        // with or without `--as-tied-only`, because the rates above are otherwise read as if every molecule
        // posed a question. One row per MOLECULE (a molecule's records share their AS evidence).
        {
            let mut seen: DetHashSet<&str> = DetHashSet::default();
            let mols: Vec<&AssignRow> = assign_rows
                .iter()
                .filter(|r| seen.insert(r.read_name.as_str()))
                .collect();
            // Under the gate only the gated width is meaningful: molecules outside it never reached the
            // certificate, so a wider decomposition would re-count the same rows. Both widths print only
            // with `--no-as-tied-only`.
            let widths: Vec<f64> = if args.no_as_tied_only {
                vec![1.0, 0.98]
            } else {
                vec![args.as_tie_ratio]
            };
            for ratio in widths {
                let el: Vec<&&AssignRow> = mols
                    .iter()
                    .filter(|r| gate_tied(&r.as_ev, ratio, args.tie_ms, guard_on(args.primary_on_family, args.tie_ms, args.no_primary_on_family)) || is_disagreement(&r.read_name))
                    .collect();
                // ⚠⚠ The AS-tied set is NOT yet O2's subject: it still holds molecules the catalog cannot
                // explain (origin-rejected — O3's material) and molecules with a single candidate locus
                // (nothing to choose). The two arms fail this in OPPOSITE ways — gorilla MCL1 is 95.6 %
                // origin-rejected with 0 single-candidate, human MCL0 is 62.0 % single-candidate (§6gv) —
                // so the decomposition is printed, never a single pooled rate.
                let rej = el.iter().filter(|r| r.origin_rejected).count();
                let one = el
                    .iter()
                    .filter(|r| !r.origin_rejected && r.n_candidates < 2)
                    .count();
                let con: Vec<&&&AssignRow> = el
                    .iter()
                    .filter(|r| !r.origin_rejected && r.n_candidates >= 2)
                    .collect();
                let c = |st: &str| con.iter().filter(|r| r.status == st).count();
                let pc = |n: usize| {
                    if con.is_empty() {
                        0.0
                    } else {
                        100.0 * n as f64 / con.len() as f64
                    }
                };
                eprintln!(
                    "[copy_assign] AS-TIED @ratio {:.2}: {} of {} molecules — origin-rejected {} (O3's) / \
                     single-candidate {} (nothing to choose) / CONTESTED {}",
                    ratio, el.len(), mols.len(), rej, one, con.len()
                );
                eprintln!(
                    "[copy_assign]   ⭐ over the CONTESTED set (O2's actual subject): \
                     assigned {} ({:.1}%) / tied {} ({:.1}%) / ambiguous {} ({:.1}%)",
                    c("assigned"),
                    pc(c("assigned")),
                    c("tied"),
                    pc(c("tied")),
                    c("ambiguous"),
                    pc(c("ambiguous"))
                );
            }
        }
        // ⭐ register 734: THE denominator. Molecules with a PRIMARY alignment inside a copy of their family.
        let loc: Vec<&AssignRow> = assign_rows.iter().filter(|r| r.primary_local).collect();
        let lcnt = |st: &str| loc.iter().filter(|r| r.status == st).count();
        let pct = |n: usize| {
            if loc.is_empty() {
                0.0
            } else {
                100.0 * n as f64 / loc.len() as f64
            }
        };
        eprintln!(
            "[copy_assign] ⭐ RATES ARE OVER THIS SET — molecules with a PRIMARY alignment in a copy: {} of {} rows \
             ({} secondary-only visitors excluded) — assigned {} ({:.1}%) / tied {} ({:.1}%) / ambiguous {} ({:.1}%)",
            loc.len(),
            assign_rows.len(),
            assign_rows.len() - loc.len(),
            lcnt("assigned"), pct(lcnt("assigned")),
            lcnt("tied"), pct(lcnt("tied")),
            lcnt("ambiguous"), pct(lcnt("ambiguous"))
        );
        primary_local_rows = loc.len();
    }

    if args.junction_conflict_abstain {
        let mut cf = std::fs::File::create(format!("{}.conflicts.tsv", args.out))?;
        writeln!(
            cf,
            "read_name\tfamily_id\tpsv_best_copy\tstatus\tn_decisive\tmin_p_value"
        )?;
        let mut n = 0usize;
        for r in assign_rows.iter().filter(|r| r.junction_conflict) {
            writeln!(
                cf,
                "{}\t{}\t{}\t{}\t{}\t{:.3e}",
                r.read_name, r.family_id, r.assigned_copy, r.status, r.n_decisive, r.min_p_value
            )?;
            n += 1;
        }
        eprintln!("[copy_assign] junction-conflict-abstain: {n} read(s) whose splice junctions contradict their PSV-best copy -> ambiguous ({}.conflicts.tsv)", args.out);
    }

    // Reference-free per-family copy number (Task R1, additive; needs no flag): chi_H (PSV
    // conflict-structure lower bound, always computed) + depth_cn (read-depth leg, only when
    // --lambda-global was supplied -- else "NA"). famcn_readonly = the max of the two lower
    // bounds, so it recovers Tier-3 collapsed copies chi_H alone misses.
    let mut cnh = std::fs::File::create(format!("{}.famcn_readonly.tsv", args.out))?;
    writeln!(
        cnh,
        "family_id\tchrom\tn_copies\tn_reads\tchi_H\tdepth_cn\tregime\tfamcn_readonly"
    )?;
    for r in &famcn_rows {
        if r.depth_cn.is_finite() {
            let famcn = (r.chi_h as f64).max(r.depth_cn);
            writeln!(
                cnh,
                "{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{:.3}",
                r.family_id, r.chrom, r.n_copies, r.n_reads, r.chi_h, r.depth_cn, r.regime, famcn
            )?;
        } else {
            writeln!(
                cnh,
                "{}\t{}\t{}\t{}\t{}\tNA\t{}\t{}",
                r.family_id, r.chrom, r.n_copies, r.n_reads, r.chi_h, r.regime, r.chi_h
            )?;
        }
    }
    eprintln!(
        "[copy_assign] wrote {}.famcn_readonly.tsv ({} families; depth_cn={})",
        args.out,
        famcn_rows.len(),
        if lambda.is_some() {
            "on"
        } else {
            "NA (pass --lambda-global or --lambda-file)"
        }
    );

    // per-read posterior + consistent zone (opt-in via --posterior).
    if args.posterior {
        let mut ph = std::io::BufWriter::new(std::fs::File::create(format!("{}.posterior.tsv", args.out))?);
        writeln!(ph, "read_name\tfamily_id\tstatus\tn_consistent\tzone_chrom\tzone_start\tzone_end\tposterior")?;
        for line in &posterior_lines {
            writeln!(ph, "{line}")?;
        }
        ph.flush()?; // explicit: BufWriter's drop discards a flush error
        eprintln!(
            "[copy_assign] wrote {}.posterior.tsv ({} reads, prior={})",
            args.out,
            posterior_lines.len(),
            if prior_abundance {
                "abundance"
            } else {
                "uniform"
            }
        );
    }

    // EM soft-relaxation outputs (opt-in via --em): per-read soft posterior + K-frontier label, and the
    // recovered per-copy abundance. Only written under --em; the hard outputs above are unaffected either way.
    if args.em {
        let mut eh = std::fs::File::create(format!("{}.em.tsv", args.out))?;
        writeln!(
            eh,
            "read_name\tfamily_id\targmax_copy\tlabel\tposterior\tn_iter"
        )?;
        for l in &em_lines {
            writeln!(eh, "{l}")?;
        }
        let mut eah = std::fs::File::create(format!("{}.em_abundance.tsv", args.out))?;
        writeln!(eah, "family_id\tcopy_id\tpi_hat\tn_reads_soft")?;
        for l in &em_abundance_lines {
            writeln!(eah, "{l}")?;
        }
        eprintln!(
            "[copy_assign] wrote {}.em.tsv ({} reads) + {}.em_abundance.tsv",
            args.out,
            em_lines.len(),
            args.out
        );
    }

    // soft per-copy quantification: family/copy, EM abundance ± 95% CI half-width, + the hard read count for
    // comparison. The EM uses partial PSV evidence (the benchmark: beats hard at sparse PSVs; uniform at K=0).
    //
    // SCOPE NOTE (`RUSTLE_XFAM_RECONCILE`): this file is DELIBERATELY unmoved by a cross-family abstention.
    // `n_reads_hard` below counts `fa.assignments` by argmax `best_copy` with NO status filter, and
    // `abundance`/`ci95` come from the read-star posterior sum (`star_soft_abundance`; `soft_quantify_em` only under
    // `--no-molecule-observations`) inside the per-family pipeline, whose `obs_for_em` is
    // populated regardless of status — so a demoted molecule still counts here, in both arms, and
    // `.quant.tsv` is byte-identical between `report` and `abstain` (`quant_is_unmoved_by_demotion` pins
    // it). The row inflation a double-assigned molecule causes here is therefore NOT fixed by that flag;
    // removing a molecule from a family's EM is a two-pass architecture change and a separate decision.
    let mut qh = std::fs::File::create(format!("{}.quant.tsv", args.out))?;
    writeln!(qh, "family_id\tcopy_index\tcopy_tid\tcopy_chrom\tcopy_start\tcopy_end\tabundance\tci95_halfwidth\tn_reads_hard\tanchored_reads\ttie_invariant\tjunction_invariant\tn_reads_soft")?;
    for r in &quant_rows {
        writeln!(
            qh,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{:.2}",
            r.family_id,
            r.copy_index,
            r.copy_tid,
            r.copy_chrom,
            r.copy_start,
            r.copy_end,
            r.abundance,
            r.ci,
            r.n_hard,
            r.anchored,
            r.tie_invariant,
            r.junction_invariant,
            r.n_soft
        )?;
    }
    // A copy is invariant to the arbitrary primary/secondary label if it is pinned by unique mappers OR by a
    // copy-specific junction (splice structure identifies it regardless of the label). Report the OR bottom line.
    let n_inv = quant_rows
        .iter()
        .filter(|r| r.tie_invariant || r.junction_invariant)
        .count();
    let n_inv_junction_only = quant_rows
        .iter()
        .filter(|r| !r.tie_invariant && r.junction_invariant)
        .count();
    eprintln!(
        "[copy_assign] tie-break invariance: {}/{} copies invariant (>= {} unique-mapper OR copy-specific-junction reads; FALSE = existence leans on the arbitrary primary label). \
         ⚠ the unique-mapper half is near-vacuous under the default AS-tied gate (A5, register 786) — {n_inv_junction_only} of those {n_inv} are invariant ONLY via copy-specific junctions",
        n_inv, quant_rows.len(), GATE_MIN_READS
    );

    // `--families`: the explicit O1<->O2 JOIN, plus the closing half of the no-silent-drop contract. The
    // input side was validated before any read was touched; this checks the OUTPUT side — that every
    // supplied catalog copy actually came back out as an assigned copy. It is the only place a copy lost
    // inside the assignment stage could be seen, so it is an ERROR, not a log line.
    if let Some(ix) = &catalog_index {
        // O3 Phase 2 (Task 6): the genome-wide Bonferroni flag pass runs exactly ONCE, here, only after
        // every region has drained into `o3_all_raw_pairs` -- `finalize_flags`'s threshold is
        // `alpha / n_pairs_with_a_p_value` over the WHOLE run, so it cannot be computed per-region or
        // per-family. Keyed by `(family_id, copy_idx)`, the same join key `JoinRow` now carries.
        let o3_flags: DetHashMap<
            (String, String),
            rustle::missing_copy::missing_copy_flag_pass::FlaggedPair,
        > = if args.flag_missing_copies {
            rustle::missing_copy::missing_copy_flag_pass::finalize_flags(
                &o3_all_raw_pairs,
                args.missing_copy_alpha,
            )
            .into_iter()
            .map(|fp| ((fp.pair.family_id.clone(), fp.pair.copy_idx.clone()), fp))
            .collect()
        } else {
            DetHashMap::default()
        };
        let mut jh = std::fs::File::create(format!("{}.family_join.tsv", args.out))?;
        let header = "family_id\tcopy_index\tcopy_tid\tcatalog_family_id\tcatalog_copy_idx\tchrom\tstart\tend\tn_reads_hard";
        if args.flag_missing_copies {
            writeln!(
                jh,
                "{header}\to3_flag\to3_class\to3_rate_per_kb\to3_p\to3_n_rejected"
            )?;
        } else {
            writeln!(jh, "{header}")?;
        }
        for r in &join_rows {
            if args.flag_missing_copies {
                match o3_flags.get(&(r.family_id.clone(), r.copy_idx.clone())) {
                    Some(fp) => {
                        let flag_str = match fp.flag {
                            rustle::missing_copy::missing_copy_flag_pass::Flag::MissingCopy => {
                                "missing_copy"
                            }
                            rustle::missing_copy::missing_copy_flag_pass::Flag::Untestable => {
                                "untestable"
                            }
                            rustle::missing_copy::missing_copy_flag_pass::Flag::NoFlag => "none",
                        };
                        let class_str = match fp.pair.class {
                            rustle::missing_copy::missing_copy_flag_pass::Class::Divergent => {
                                "divergent"
                            }
                            rustle::missing_copy::missing_copy_flag_pass::Class::Structural => {
                                "structural"
                            }
                        };
                        let rate = if fp.pair.covered_kb > 0.0 {
                            fp.pair.n_sites as f64 / fp.pair.covered_kb
                        } else {
                            0.0
                        };
                        let p_str = fp
                            .pair
                            .p_uncorrected
                            .map_or("NA".to_string(), |p| format!("{p:.3e}"));
                        writeln!(
                            jh,
                            "{}\t{flag_str}\t{class_str}\t{rate:.2}\t{p_str}\t{}",
                            r.line, fp.pair.n_rejected
                        )?;
                    }
                    // Fix 2 (final whole-branch review): a genuine `o3_flags` lookup miss (never reached
                    // `detect_missing_copy_pairs` at all -- skipped for <3 rejected reads, or, before Fix 1,
                    // lost to the namespace mismatch) is NOT the same thing as "tested and found clean"
                    // (`none`). Writing the same `none` literal for both conflated them; `not_tested` is a
                    // distinct token so a reader (and `bench/o3_cross_individual_diff.py`) can tell "we have
                    // no information" from "we looked and it was negative".
                    None => writeln!(jh, "{}\tnot_tested\tNA\t0.00\tNA\t0", r.line)?,
                }
            } else {
                writeln!(jh, "{}", r.line)?;
            }
        }
        let emitted: DetHashSet<&str> = join_rows
            .iter()
            .filter_map(|r| r.line.split('\t').nth(2))
            .collect();
        let missing: Vec<&String> = ix
            .keys()
            .filter(|t| !emitted.contains(t.as_str()))
            .collect();
        if !missing.is_empty() {
            anyhow::bail!(
                "--families: {} of {} supplied copies did not come back as assigned copies ({}). A supplied \
                 copy must never be dropped; this is a bug in the assignment path, not a filter.",
                missing.len(),
                ix.len(),
                missing.iter().take(10).map(|s| s.as_str()).collect::<Vec<_>>().join(", ")
            );
        }
        eprintln!(
            "[copy_assign] wrote {}.family_join.tsv ({} copies, all {} supplied catalog copies present)",
            args.out,
            join_rows.len(),
            ix.len()
        );
    }
    // O3 Phase 2 (Task 6): candidate unannotated/reference-absent loci found while scanning for orphan
    // read clusters outside every family's own units. Independent of `--families`/`catalog_index` -- an
    // orphan locus is about reads with nowhere to go, not about the catalog join -- so this sits OUTSIDE
    // the `if let Some(ix) = &catalog_index` block above, gated only on the flag itself.
    if args.flag_missing_copies {
        let mut lh = std::fs::File::create(format!("{}.missing_copy_loci.tsv", args.out))?;
        writeln!(
            lh,
            "chrom\tstart\tend\tn_reads\tn_orphans\tclass\tn_genes_overlapping\tother_family_units"
        )?;
        for l in &o3_all_orphan_loci {
            let class_str = match l.class {
                rustle::missing_copy::missing_copy_flag_pass::LocusClass::OtherFamily => {
                    "other_family"
                }
                rustle::missing_copy::missing_copy_flag_pass::LocusClass::AnnotatedNoUnit => {
                    "annotated_no_unit"
                }
                rustle::missing_copy::missing_copy_flag_pass::LocusClass::Unannotated => {
                    "unannotated"
                }
            };
            writeln!(
                lh,
                "{}\t{}\t{}\t{}\t{}\t{class_str}\t{}\t{}",
                l.chrom,
                l.start,
                l.end,
                l.n_reads,
                l.n_orphans,
                l.n_genes_overlapping,
                if l.other_family_units.is_empty() {
                    "-".to_string()
                } else {
                    l.other_family_units.join(";")
                },
            )?;
        }
        eprintln!(
            "[copy_assign] wrote {}.missing_copy_loci.tsv ({} loci)",
            args.out,
            o3_all_orphan_loci.len()
        );
    }

    // `--discover-copies`: read-seeded candidate copies accumulated across every region above. Report only
    // -- never mutates the input catalog or this run's own assignment output. Independent of `--families`/
    // `catalog_index`, same as the O3 orphan-loci block above.
    if args.discover_copies {
        let mut dh = std::fs::File::create(format!("{}.discovered_copies.tsv", args.out))?;
        writeln!(dh, "family_id\tchrom\tstart\tend\tstrand\tn_supporting_reads\tread_names\tnearest_copy_tid\tnearest_copy_distance")?;
        for d in &all_discovered {
            writeln!(
                dh,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                d.family_id,
                d.chrom,
                d.start,
                d.end,
                d.strand,
                d.n_supporting_reads,
                d.read_names.join(","),
                d.nearest_copy_tid,
                // `NA` when the family has no copy on this chromosome at all (`nearest_copy_tid == "NA"`),
                // the same convention `opt_i32`/`opt_f32` use above -- never a `u64::MAX` sentinel printed
                // verbatim as 18446744073709551615.
                opt_u64(d.nearest_copy_distance)
            )?;
        }
        eprintln!(
            "[copy_assign] --discover-copies: {} candidate cop{} -> {}.discovered_copies.tsv",
            all_discovered.len(),
            if all_discovered.len() == 1 {
                "y"
            } else {
                "ies"
            },
            args.out
        );
    }

    // FACULTATIVE long-read phasing output (dependency-free): phase set (PS) per family, each haplotype's
    // PSV variant string, and read -> haplotype (HP) haplotag. Only written under --phase.
    if args.phase {
        let mut pb = std::fs::File::create(format!("{}.phase_blocks.tsv", args.out))?;
        writeln!(
            pb,
            "block_id\tchrom\tn_haplotypes\tn_psv_sites\tn_reads_phased\tn_unphased"
        )?;
        for l in &phase_block_lines {
            writeln!(pb, "{}", l)?;
        }
        let mut ph = std::fs::File::create(format!("{}.phased_haplotypes.tsv", args.out))?;
        writeln!(
            ph,
            "block_id\thaplotype\tcopy_tid\tn_support_reads\tvariants"
        )?;
        for l in &phased_hap_lines {
            writeln!(ph, "{}", l)?;
        }
        let mut pr = std::fs::File::create(format!("{}.phased_reads.tsv", args.out))?;
        writeln!(
            pr,
            "read_name\tblock_id\thaplotype\tn_psv_spanned\tmargin\tstatus"
        )?;
        for l in &phased_read_lines {
            writeln!(pr, "{}", l)?;
        }
        // self-contained variation graph of the phasing (copies = paths, PSVs = bubbles)
        let mut gf = std::fs::File::create(format!("{}.phase.gfa", args.out))?;
        writeln!(gf, "H\tVN:Z:1.1")?; // GFA 1.1 (W-lines carry the read walks)
        let mut segs: Vec<&String> = gfa_segs.iter().collect();
        segs.sort();
        for s in segs {
            writeln!(gf, "{}", s)?;
        }
        let mut links: Vec<&String> = gfa_links.iter().collect();
        links.sort();
        for l in links {
            writeln!(gf, "{}", l)?;
        }
        for p in &gfa_paths {
            writeln!(gf, "{}", p)?;
        }
        // reads threaded through the family graph (W-lines) — the shared-evidence flip made visible.
        for w in &gfa_walks {
            writeln!(gf, "{}", w)?;
        }
        // Bandage colour CSV: copies distinct, reads coloured by assigned copy (grey = tied/K=0, unresolvable).
        {
            let mut cf = std::fs::File::create(format!("{}.phase.gfa.colours.csv", args.out))?;
            writeln!(cf, "Name,Colour")?;
            for c in &gfa_colors {
                writeln!(cf, "{}", c)?;
            }
        }
        // Legend: status -> colour, de-duplicated across every family's copy-graph (first-seen order, which
        // is deterministic given the serial region/family drain order above).
        {
            let mut lf = std::fs::File::create(format!("{}.phase.gfa.legend.tsv", args.out))?;
            writeln!(lf, "status\tcolour")?;
            let mut seen: DetHashSet<&String> = DetHashSet::default();
            for r in &legend_rows {
                if seen.insert(r) {
                    writeln!(lf, "{}", r)?;
                }
            }
        }
        let n_phased = phased_read_lines
            .iter()
            .filter(|l| !l.contains("\t-1\t"))
            .count();
        eprintln!(
            "[copy_assign] phasing: {} blocks, {} haplotypes, {}/{} reads phased -> {}.phased_*.tsv + {}.phase.gfa ({} bubble-nodes, {} copy-paths, {} read-walks; Bandage colours -> {}.phase.gfa.colours.csv, legend -> {}.phase.gfa.legend.tsv)",
            phase_block_lines.len(), phased_hap_lines.len(), n_phased, phased_read_lines.len(),
            args.out, args.out, gfa_segs.len(), gfa_paths.len(), gfa_walks.len(), args.out, args.out
        );

        // v2: fold every family's exon presence/absence graph (built during the drain above) into
        // <out>.exon.gfa. Each exon's reference bases are fetched HERE, lazily, via genome_for (the
        // builder itself only lays out intervals) — a missing/uncovered stretch falls back to an N-run,
        // counted rather than silently faked (never claim sequence we didn't fetch).
        let n_seq_fallback = std::cell::Cell::new(0usize);
        let exon_seq = |ec: &rustle::copy_graph::ExonClass| -> Vec<u8> {
            genome_for(&ec.chrom)
                .ok()
                .and_then(|g| g.fetch_sequence(&ec.chrom, ec.start, ec.end))
                .unwrap_or_else(|| {
                    n_seq_fallback.set(n_seq_fallback.get() + 1);
                    vec![b'N'; (ec.end - ec.start) as usize]
                })
        };
        let mut eg_file = std::fs::File::create(format!("{}.exon.gfa", args.out))?;
        writeln!(eg_file, "H\tVN:Z:1.1")?; // one header; each family's S/L/P folded below (fids are unique, no dedup needed)
        for fam_eg in &exon_graphs {
            for line in fam_eg.to_gfa(&exon_seq).lines().skip(1) {
                // skip the per-family embedded "H\tVN:Z:1.1" line — the file header above already covers it
                writeln!(eg_file, "{}", line)?;
            }
        }
        {
            let mut cf = std::fs::File::create(format!("{}.exon.gfa.colours.csv", args.out))?;
            writeln!(cf, "Name,Colour")?;
            for fam_eg in &exon_graphs {
                for row in fam_eg.colours_csv().lines() {
                    writeln!(cf, "{}", row)?;
                }
            }
        }
        {
            let mut lf = std::fs::File::create(format!("{}.exon.gfa.legend.tsv", args.out))?;
            writeln!(lf, "status\tcolour")?;
            let mut seen: DetHashSet<String> = DetHashSet::default();
            for fam_eg in &exon_graphs {
                for row in fam_eg.legend_tsv().lines() {
                    if seen.insert(row.to_string()) {
                        writeln!(lf, "{}", row)?;
                    }
                }
            }
        }
        eprintln!(
            "[copy_assign] exon graph: {} families -> {}.exon.gfa ({} exon-node(s) fell back to an N-run, no fetchable reference sequence); Bandage colours -> {}.exon.gfa.colours.csv, legend -> {}.exon.gfa.legend.tsv",
            exon_graphs.len(), args.out, n_seq_fallback.get(), args.out, args.out
        );
    }

    // gene-conversion events: per-molecule PSV-path switches confirmed by RECURRENCE across reads (vs one-off
    // chimeras). Only written when something was found. The enriched per-molecule multimapper signal.
    if !mosaic_rows.is_empty() {
        let mut mh = std::fs::File::create(format!("{}.mosaic.tsv", args.out))?;
        writeln!(mh, "family_id\tcopy_a\tcopy_b\tbreakpoint_lo\tbreakpoint_hi\tn_reads\tdispersion\tconfirmed")?;
        for r in &mosaic_rows {
            writeln!(
                mh,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.family_id,
                r.copy_a,
                r.copy_b,
                r.bp_lo,
                r.bp_hi,
                r.n_reads,
                r.dispersion,
                r.confirmed as u8
            )?;
        }
        let conf = mosaic_rows.iter().filter(|r| r.confirmed).count();
        eprintln!(
            "[copy_assign] {} read-level gene-conversion event(s) ({} confirmed by recurrence) -> {}.mosaic.tsv",
            mosaic_rows.len(), conf, args.out
        );
    }

    // copy-level historical gene conversions (a de-novo copy whose PSV-allele vector is a mosaic of two
    // others) -- the APOBEC3/RFPL signal, baked into the copy sequence. Written only when found.
    if !copyconv_rows.is_empty() {
        let mut ch = std::fs::File::create(format!("{}.copy_conversions.tsv", args.out))?;
        writeln!(
            ch,
            "family_id\tconverted_copy\tdonor_a\tdonor_b\tbreakpoint_lo\tbreakpoint_hi\tn_decisive"
        )?;
        for r in &copyconv_rows {
            writeln!(
                ch,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.family_id, r.copy_c, r.copy_a, r.copy_b, r.bp_lo, r.bp_hi, r.n_decisive
            )?;
        }
        eprintln!(
            "[copy_assign] {} COPY-level historical gene conversion(s) -> {}.copy_conversions.tsv",
            copyconv_rows.len(),
            args.out
        );
    }

    // ⭐ L6 --dump-star: each molecule's read-star proof (its own columns, its bases, every candidate's bases).
    if args.dump_star {
        let proofs = rustle::copy_assign::copy_assign_pipeline::take_star_proofs();
        let mut sh = std::fs::File::create(format!("{}.star_reads.tsv", args.out))?;
        writeln!(sh, "read_name\tfamily_id\tstatus\tassigned_copy\tcatalog_copy_idx\tn_candidates\tcandidates\tn_cols\tcolumns\tpositions")?;
        let mut n = 0usize;
        let mut written: std::collections::HashSet<(String, String)> = std::collections::HashSet::new();
        for r in &assign_rows {
            // this row's OWN family proof (PREREG_yag_o2_2026-10-12), once per (molecule, family)
            let Some(pf) = proofs.get(&r.read_name).and_then(|v| {
                v.iter().find(|pf| pf.cand_tids.first().and_then(|t| tid_family.get(t)) == Some(&r.family_id))
            }) else {
                continue;
            };
            if !written.insert((r.read_name.clone(), r.family_id.clone())) {
                continue;
            }
            let ch = |o: Option<u8>| o.map(|b| b as char).unwrap_or('.');
            let cols: Vec<String> = pf
                .cols
                .iter()
                .enumerate()
                .map(|(j, &pos)| {
                    let cands: String = pf
                        .alleles
                        .iter()
                        .map(|al| ch(al.get(j).copied().flatten()))
                        .collect();
                    format!("{pos}:{}:{cands}", ch(pf.obs.get(j).copied().flatten()))
                })
                .collect();
            // spec 2026-10-12-population-fixed-psvs: per column the candidates' 0-based genome positions in `candidates`
            // order joined by `/` (`.` = none; every candidate `.` when the proof carries no positions, i.e. off the
            // two-form path), columns joined by `,`
            let positions: Vec<String> = (0..pf.cols.len())
                .map(|j| {
                    (0..pf.cand.len())
                        .map(|k| {
                            pf.gpos
                                .get(k)
                                .and_then(|v| v.get(j).copied().flatten())
                                .map_or(".".to_string(), |g| g.to_string())
                        })
                        .collect::<Vec<_>>()
                        .join("/")
                })
                .collect();
            writeln!(
                sh,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.read_name,
                r.family_id,
                r.status,
                r.assigned_copy,
                r.catalog_copy_idx,
                r.n_candidates,
                pf.cand
                    .iter()
                    .map(|c| c.to_string())
                    .collect::<Vec<_>>()
                    .join(","),
                pf.cols.len(),
                cols.join(","),
                positions.join(",")
            )?;
            n += 1;
        }
        eprintln!("[copy_assign] --dump-star: {n} molecule proofs -> {}.star_reads.tsv (columns = read_pos:read_base:candidate_bases in `candidates` order, `.` = uncovered)", args.out);
    }
    // spec 2026-10-12-population-fixed-psvs: `<out>.population_tier.tsv` — per molecule that went through the read-star
    // certificate (one row per (molecule, family)) the emitted call beside the call on population-FIXED PSVs only, and
    // the portability tier. Every row with a tier is listed, contested or not: under `--no-as-tied-only` the uncontested
    // molecules go through the certificate too and get a tier even when the placement fallback made their call (then
    // REFERENCE_ONLY unless the fixed-only certificate picked that copy). `status_all`/`copy_all` are the emitted
    // assignments.tsv row's; `status_fixed`/`copy_fixed`/`n_dec_fixed` the tier's. A contested row with no tier (it never
    // reached the certificate: no candidate) is written NA/NA/0 so the file never silently omits one; an uncontested row
    // with no tier is skipped.
    if args.psv_population.is_some() {
        let tiers = rustle::copy_assign::copy_assign_pipeline::take_population_tiers();
        let mut th = std::fs::File::create(format!("{}.population_tier.tsv", args.out))?;
        writeln!(th, "read_name\tfamily_id\tstatus_all\tcopy_all\tstatus_fixed\tcopy_fixed\tn_dec_fixed\ttier")?;
        let mut seen: std::collections::HashSet<(String, String)> = std::collections::HashSet::new();
        let n_registered: usize = tiers.values().map(|v| v.len()).sum();
        let (mut n_tier, mut n_no_tier, mut n_orphan) = (0usize, 0usize, 0usize);
        for r in &assign_rows {
            let t = tiers.get(&r.read_name).and_then(|v| {
                v.iter().find(|t| t.cand_tids.first().and_then(|x| tid_family.get(x)) == Some(&r.family_id))
            });
            if t.is_none() && !r.contested {
                continue;
            }
            if !seen.insert((r.read_name.clone(), r.family_id.clone())) {
                continue;
            }
            if t.is_some() {
                n_tier += 1;
            } else {
                n_no_tier += 1;
                // §6fg orphan: no candidate at all, so the molecule never reaches the certificate
                if r.origin_rejected && r.n_candidates == 0 {
                    n_orphan += 1;
                }
            }
            writeln!(th, "{}", tier_line(&r.read_name, &r.family_id, r.status, r.assigned_copy, t))?;
        }
        eprintln!(
            "[copy_assign] --psv-population: {n_tier} molecule tiers (+{n_no_tier} contested rows without a tier) -> {}.population_tier.tsv",
            args.out
        );
        let (summary, warn) = tier_join_summary(n_registered, n_tier, n_no_tier, n_orphan);
        eprintln!("[copy_assign] --psv-population tier join: {summary}");
        if warn {
            eprintln!(
                "[copy_assign] WARNING: --psv-population: {n_no_tier} contested rows have no tier but only {n_orphan} are orphans; some registered tiers did not join their assignments rows (tier file is incomplete)"
            );
        }
    }
    // --dump-psv: the raw per-molecule PSV genotype matrix (the assignment-proof evidence). reads × PSV columns
    // (each read's base + its assignment), the per-copy alleles, and the column→genome map — for the figure.
    if args.dump_psv {
        let mut rh = std::io::BufWriter::new(std::fs::File::create(format!("{}.psv_reads.tsv", args.out))?);
        writeln!(
            rh,
            "read_name\tfamily_id\tassigned_copy\tstatus\tmargin\tn_decisive\talleles"
        )?;
        for l in &psv_read_lines {
            writeln!(rh, "{l}")?;
        }
        rh.flush()?; // explicit: BufWriter's drop discards a flush error
        let mut ch = std::fs::File::create(format!("{}.psv_copies.tsv", args.out))?;
        writeln!(ch, "family_id\tcopy_index\tcopy_tid\talleles\tstrand")?;
        for l in &psv_copy_lines {
            writeln!(ch, "{l}")?;
        }
        let mut lh = std::fs::File::create(format!("{}.psv_cols.tsv", args.out))?;
        writeln!(lh, "family_id\tcol_index\tgenome_pos")?;
        for l in &psv_col_lines {
            writeln!(lh, "{l}")?;
        }
        eprintln!(
            "[copy_assign] dumped PSV genotype matrix: {} read rows, {} copy rows -> {}.psv_reads.tsv/.psv_copies.tsv/.psv_cols.tsv",
            psv_read_lines.len(), psv_copy_lines.len(), args.out
        );
        if args.igv {
            eprintln!(
                "[copy_assign] --igv: now run  python bench/igv_tracks.py --assignments {0}.assignments.tsv \
--bam <bam> --regions <regions> --out {0}  -> {0}.tagged.bam + {0}.copies.bed + {0}.psv.vcf (load in IGV)",
                args.out
            );
        }
    }

    // document every family edge confirmed via the large-sequence LCS fallback (poasta memory threshold
    // exceeded), so edges resting on the approximate metric are auditable. Only written when the fallback ran.
    if !fallback_all.is_empty() {
        let mut sh = std::fs::File::create(format!("{}.fallback.tsv", args.out))?;
        writeln!(
            sh,
            "chrom\ttid_a\tstart_a\tend_a\tlen_a\ttid_b\tstart_b\tend_b\tlen_b"
        )?;
        for s in &fallback_all {
            writeln!(
                sh,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.chrom, s.tid_a, s.start_a, s.end_a, s.len_a, s.tid_b, s.start_b, s.end_b, s.len_b
            )?;
        }
        eprintln!(
            "[copy_assign] {} family edge(s) confirmed via the large-seq LCS fallback (transcript > --max-poa-len={}); wrote {}.fallback.tsv",
            fallback_all.len(),
            args.max_poa_len,
            args.out
        );
    }

    // --absent-copies: surface candidates that failed the admission gate and need DNA-level validation.
    // Only written when --absent-copies is set so an OFF run produces exactly the same output files.
    if args.absent_copies {
        let mut dh = std::fs::File::create(format!("{}.dna_needs.tsv", args.out))?;
        writeln!(dh, "chrom\tstart\tend\tn_clusters\tread_count\treason")?;
        for r in &dna_needs_rows {
            writeln!(
                dh,
                "{}\t{}\t{}\t{}\t{}\t{}",
                r.chrom, r.start, r.end, r.n_clusters, r.read_count, r.reason
            )?;
        }
        eprintln!(
            "[copy_assign] {} DNA-needs candidate(s) -> {}.dna_needs.tsv",
            dna_needs_rows.len(),
            args.out
        );

        // Augment-and-linearize certificates (Task 4/5): one row per Stage-2-admitted candidate, report-only
        // (`--linearize`) or gating admission too (`--linearize-gate`, which implies the report). ONLY written
        // when the opt-in is set (`do_linearize`) -- plain `--absent-copies` skips the certificate entirely
        // (no minimap2 per candidate) and emits no `.linearize.tsv`, byte-identical to the pre-feature path.
        if do_linearize {
            let mut lh = std::fs::File::create(format!("{}.linearize.tsv", args.out))?;
            writeln!(
                lh,
                "family_id\tchrom\tstart\tend\tn_pool\tlinearized_frac_real\tmean_frac_decoy\tdelta\tperm_p\tverdict"
            )?;
            for (fam, cert, (chrom, start, end)) in &linearize_certs_all {
                writeln!(
                    lh,
                    "{}",
                    linearize_tsv_row(fam, (chrom, *start, *end), cert)
                )?;
            }
            eprintln!(
                "[copy_assign] {} linearize certificate(s) -> {}.linearize.tsv{}",
                linearize_certs_all.len(),
                args.out,
                if args.linearize_gate {
                    " (--linearize-gate: non-LINEARIZES candidates demoted to .dna_needs.tsv)"
                } else {
                    ""
                }
            );
        }
    }

    // --vg-realign: the re-align supplement's per-family/per-read decisions (report-only — not fed back
    // into the assignment). Only written when --vg-realign is set so an OFF run produces exactly the same
    // output files (cfg.vg_realign OFF also means fa.realign_records is always empty, so this is belt-
    // and-suspenders with the flag check).
    if args.vg_realign || args.vg_realign_correct {
        let mut vh = std::fs::File::create(format!("{}.vg_realign.tsv", args.out))?;
        writeln!(
            vh,
            "read_name\tfamily_id\taction\ttarget_copy\tid_best\tlinear_copy"
        )?;
        for l in &vg_realign_lines {
            writeln!(vh, "{l}")?;
        }
        eprintln!(
            "[copy_assign] {} vg-realign decision(s) -> {}.vg_realign.tsv",
            vg_realign_lines.len(),
            args.out
        );
    }

    let (uniq, agree): (usize, usize) = family_rows
        .iter()
        .fold((0, 0), |(u, g), f| (u + f.uniq, g + f.uniq_agree));
    eprintln!(
        "[copy_assign] {} families, {} read assignments",
        family_rows.len(),
        assign_rows.len()
    );

    // ---- <out>.union_certificate.tsv (--union-certificate only) ------------------------------------
    // The union verdict per touched molecule. A NEW file, like `xfam_conflicts.tsv`: the OFF arm's outputs
    // stay byte-identical, and the ON arm announces itself by this file plus its `params.tsv` row.
    if args.union_certificate {
        let mut uh = std::fs::File::create(format!("{}.union_certificate.tsv", args.out))?;
        writeln!(
            uh,
            "read_name\tn_candidates\tcandidates\twinner\tn_decisive\tmargin\tp_value\tverdict"
        )?;
        for r in &union_all.rows {
            writeln!(
                uh,
                "{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.3e}\t{}",
                r.read_name,
                r.n_candidates,
                r.candidates,
                r.winner,
                r.n_decisive,
                r.margin,
                r.p_value,
                r.verdict
            )?;
        }
        eprintln!(
            "[union] --union-certificate: {} molecule(s) in scope over every region, {} scored in {} group(s) \
             (assigned to a family {}, to an outside locus {}, tied {}, ambiguous {}, no result {}), {} left as \
             today (tie partner in another region), {} pseudo-copies unbuildable, {} row(s) added -> \
             {}.union_certificate.tsv",
            union_all.n_in_scope, union_all.n_scored(), union_all.n_groups, union_all.n_assigned_family,
            union_all.n_assigned_outside, union_all.n_tied, union_all.n_ambiguous, union_all.n_no_result,
            union_all.n_other_region, union_all.n_pseudo_unbuildable, union_all.n_rows_added, args.out
        );
    }

    // ---- <out>.readthrough_junctions.tsv (RUSTLE_READTHROUGH_JUNCTIONS only) ----------------------
    // A NEW file, written only when the knob is set, so the unset / `off` outputs stay byte-identical.
    if let Some(rule) = rt_rule {
        let path = format!("{}.readthrough_junctions.tsv", args.out);
        readthrough_all.write_tsv(&path)?;
        if rt_dump_all {
            readthrough_all
                .write_all_tsv(&format!("{}.readthrough_junctions.all.tsv", args.out))?;
        }
        eprintln!(
            "[readthrough] RUSTLE_READTHROUGH_JUNCTIONS={}: {} junction(s) with S>=2, {} canonical R-pass, {} flagged; \
             {} pool chain(s) / {} pool alignment(s) removed before pass 1 -> {path}{}",
            rule.as_str(), readthrough_all.n_junctions, readthrough_all.n_r_pass, readthrough_all.rows.len(),
            readthrough_all.chains_removed, readthrough_all.alignments_removed, readthrough_all.tier_summary()
        );
    }

    // ---- <out>.xfam_conflicts.tsv (report/abstain only) -------------------------------------------
    // The NEW information goes to a NEW file: adding a column to any existing output would break the OFF
    // arm's byte-identity, which is the gate this change is judged on.
    if xfam_mode != XfamMode::Off {
        let mut xh = std::fs::File::create(format!("{}.xfam_conflicts.tsv", args.out))?;
        writeln!(
            xh,
            "read_name\tstratum\tfamily_a\tcopy_a\tchrom_a\tstart_a\tend_a\tfamily_b\tcopy_b\tchrom_b\tstart_b\tend_b\tsame_record\tsep_bp\tdemoted"
        )?;
        for c in &xfam_conflicts {
            writeln!(
                xh,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                c.read_name,
                c.stratum,
                c.fid_a,
                c.copy_a,
                c.span_a.0,
                c.span_a.1,
                c.span_a.2,
                c.fid_b,
                c.copy_b,
                c.span_b.0,
                c.span_b.1,
                c.span_b.2,
                c.same_record,
                c.sep_bp,
                c.demoted
            )?;
        }
        // Every rate with its denominator (a rate without one is how four headlines died here).
        let n_pairs = xfam_conflicts.len();
        let n_shared = xfam_conflicts
            .iter()
            .filter(|c| c.stratum == "shared_locus")
            .count();
        let n_rt = xfam_conflicts
            .iter()
            .filter(|c| c.stratum == "readthrough_span")
            .count();
        let n_contra = xfam_conflicts
            .iter()
            .filter(|c| c.stratum == "cross_family_contradiction")
            .count();
        let contested_reads: std::collections::BTreeSet<&str> = xfam_conflicts
            .iter()
            .map(|c| c.read_name.as_str())
            .collect();
        let contested_rows: std::collections::BTreeSet<(&str, &str)> = xfam_conflicts
            .iter()
            .flat_map(|c| {
                [
                    (c.read_name.as_str(), c.fid_a.as_str()),
                    (c.read_name.as_str(), c.fid_b.as_str()),
                ]
            })
            .collect();
        // Denominator = the assigned rows the OFF arm would have emitted. A demotion only ever turns
        // "assigned" into "ambiguous", so that is the post-demotion count plus the demotions — quoting the
        // POST-demotion count would shrink the denominator by exactly the numerator.
        let n_assigned = assign_rows
            .iter()
            .filter(|r| r.status == "assigned")
            .count()
            + if xfam_mode == XfamMode::Abstain {
                xfam_demote.len()
            } else {
                0
            };
        let distinct_reads: std::collections::BTreeSet<&str> =
            assign_rows.iter().map(|r| r.read_name.as_str()).collect();
        let demoted_mols: std::collections::BTreeSet<&str> =
            xfam_demote.iter().map(|(n, _, _)| n.as_str()).collect();
        // Distinct molecules with at least one assigned row IN THE OFF ARM — the honest denominator for
        // "how many molecules did this demote": the post-demotion set is smaller by the numerator.
        let distinct_assigned: std::collections::BTreeSet<&str> = assign_rows
            .iter()
            .filter(|r| r.status == "assigned")
            .map(|r| r.read_name.as_str())
            .chain(demoted_mols.iter().copied())
            .collect();
        eprintln!(
            "[xfam] RUSTLE_XFAM_RECONCILE={}: {n_pairs} contested assigned-copy pair(s) over \
             {}/{} distinct molecules — {n_shared} shared_locus, {n_rt} readthrough_span, \
             {n_contra} cross_family_contradiction (the only demoting stratum). \
             Contested (read,family) rows: {}. -> {}.xfam_conflicts.tsv",
            xfam_mode.as_str(),
            contested_reads.len(),
            distinct_reads.len(),
            contested_rows.len(),
            args.out
        );
        if xfam_mode == XfamMode::Abstain {
            let n_dem = xfam_demote.len();
            eprintln!(
                "[xfam] abstain: demoted {n_dem}/{n_assigned} assigned rows ({:.4}), \
                 {}/{} distinct assigned molecules ({:.4}), {n_dem}/{} CONTESTED rows ({:.4}). \
                 The third rate is the one that matters: a rule that only ever fires on \
                 multi-placement molecules is selection-biased by construction, so the run-wide rate \
                 alone hides where all of it lands. Demotion is a STATUS change only: no row is added \
                 or deleted, and .quant.tsv (n_reads_hard, abundance, ci95) is unmoved by design.",
                if n_assigned > 0 { n_dem as f64 / n_assigned as f64 } else { 0.0 },
                demoted_mols.len(), distinct_assigned.len(),
                if !distinct_assigned.is_empty() { demoted_mols.len() as f64 / distinct_assigned.len() as f64 } else { 0.0 },
                contested_rows.len(),
                if !contested_rows.is_empty() { n_dem as f64 / contested_rows.len() as f64 } else { 0.0 }
            );
        }
    }

    // ---- <out>.params.tsv (ALWAYS) ----------------------------------------------------------------
    // The M2 landing spot this binary lacked: it writes 24 output files and no params certificate, so an
    // ON and an OFF arm of ANY env-driven knob were previously indistinguishable from their outputs.
    // A NEW file changes no existing byte, so writing it unconditionally is compatible with the OFF gate.
    //
    // ⚠ DELIBERATE OMISSION, do not "fix": there is NO `discover_copies` row here. This table is written
    // unconditionally, so adding a row for `--discover-copies` would make `params.tsv` differ between the
    // flag-off and flag-on arms -- breaking that flag's own byte-identity contract (and the regression that
    // pins it, `discover_copies_off_by_default_is_byte_identical` in tests/copy_assign_families.rs, which
    // compares `params.tsv` explicitly). The flag announces itself by the PRESENCE of its own additive
    // output file, `<out>.discovered_copies.tsv`, instead.
    {
        let mut ph = std::fs::File::create(format!("{}.params.tsv", args.out))?;
        writeln!(ph, "key\tvalue")?;
        let mut row = |k: &str, v: String| -> Result<()> {
            writeln!(ph, "{k}\t{v}")?;
            Ok(())
        };
        row("xfam_reconcile", xfam_mode.as_str().to_string())?;
        if args.union_certificate {
            row("union_certificate", "true".to_string())?;
        }
        if args.psv_family_best {
            row("psv_family_best", "true".to_string())?;
        }
        // arms that change assignments: rows only when set (the default params.tsv stays byte-identical; round-11 audit)
        for (k, on) in [
            ("best_by_alignment", args.best_by_alignment),
            ("origin_consistency_check", args.origin_consistency_check),
            ("vg_realign", args.vg_realign),
            ("vg_realign_correct", args.vg_realign_correct),
        ] {
            if on {
                row(k, "true".to_string())?;
            }
        }
        // RUSTLE_READTHROUGH_JUNCTIONS: rows only when set (the unset / `off` params.tsv stays byte-identical)
        if let Some(rule) = rt_rule {
            row("readthrough_junctions", rule.as_str().to_string())?;
            row(
                "readthrough_junctions_flagged",
                format!("{}", readthrough_all.rows.len()),
            )?;
            row(
                "readthrough_junctions_chains_removed",
                format!("{}", readthrough_all.chains_removed),
            )?;
            row(
                "readthrough_junctions_alignments_removed",
                format!("{}", readthrough_all.alignments_removed),
            )?;
            // arms r2 / r3 only: the flagged junctions by tier (A + B = flagged) and tier A's exempted junctions; r3
            // adds tier B's guarded junctions (V1 <= N_span, not flagged)
            if rule.is_tiered() {
                row(
                    "readthrough_junctions_tier_a",
                    format!("{}", readthrough_all.n_tier_a),
                )?;
                row(
                    "readthrough_junctions_tier_b_only",
                    format!("{}", readthrough_all.n_tier_b),
                )?;
                row(
                    "readthrough_junctions_tier_a_exempt",
                    format!("{}", readthrough_all.n_ale_exempt),
                )?;
            }
            if rule == rustle::denovo_assemble::ReadthroughRule::R3 {
                row(
                    "readthrough_junctions_tier_b_guarded",
                    format!("{}", readthrough_all.n_tier_b_guarded),
                )?;
            }
            // the list arm only: which list, and how many distinct junctions it holds (flagged = those on the
            // assembled regions)
            if let Some(list) = rt_switch.as_ref().and_then(|s| s.list.as_ref()) {
                row("readthrough_junctions_list", list.path.clone())?;
                row("readthrough_junctions_listed", format!("{}", list.len()))?;
            }
        }
        // --polish-subchain: rows only when not `off` (the default params.tsv stays byte-identical)
        if args.polish_nascent != "off" {
            row("polish_nascent", args.polish_nascent.clone())?;
        }
        if args.polish_subchain != "off" {
            row("polish_subchain", args.polish_subchain.clone())?;
            row("polish_subchain_tol_bp", format!("{SUBCHAIN_TOL_BP}"))?;
            row(
                "polish_subchain_min_container_reads_ratio",
                "0.5".to_string(),
            )?;
            row(
                "polish_subchain_multi_exon",
                format!("{}", subchain_counts.4),
            )?;
            row("polish_subchain_flagged", format!("{}", subchain_counts.0))?;
            row(
                "polish_subchain_missing_5p",
                format!("{}", subchain_counts.1),
            )?;
            row(
                "polish_subchain_missing_3p",
                format!("{}", subchain_counts.2),
            )?;
            row(
                "polish_subchain_missing_both",
                format!("{}", subchain_counts.3),
            )?;
        }
        // --polish-tss: rows only when not `off` (the default params.tsv stays byte-identical); fitted quantities per
        // contig ("contig:value;..."), counts summed over contigs
        if args.polish_tss != "off" {
            let per = |f: &dyn Fn(&TssStats) -> String| -> String {
                tss_stats
                    .iter()
                    .map(|st| format!("{}:{}", st.contig, f(st)))
                    .collect::<Vec<_>>()
                    .join(";")
            };
            let sum = |f: &dyn Fn(&TssStats) -> usize| -> String {
                format!("{}", tss_stats.iter().map(f).sum::<usize>())
            };
            row("polish_tss", args.polish_tss.clone())?;
            row("polish_tss_alpha", format!("{TSS_ALPHA}"))?;
            row("polish_tss_tol_bp", format!("{TSS_TOL}"))?;
            row(
                "polish_tss_h",
                per(&|st| {
                    if st.fitted {
                        format!("{:.6e}", st.h)
                    } else {
                        "NA".into()
                    }
                }),
            )?;
            row(
                "polish_tss_nb_a",
                per(&|st| {
                    if st.fitted {
                        format!("{:.6}", st.a)
                    } else {
                        "NA".into()
                    }
                }),
            )?;
            row(
                "polish_tss_acceptor_r",
                per(&|st| {
                    st.r.iter()
                        .map(|x| format!("{x:.2}"))
                        .collect::<Vec<_>>()
                        .join(",")
                }),
            )?;
            row(
                "polish_tss_cap_signal",
                per(&|st| {
                    format!(
                        "{} (clusters {}/{}, bodies {}/{})",
                        if st.cap_signal { "yes" } else { "no" },
                        st.pk_capped,
                        st.pk_n,
                        st.bg_capped,
                        st.bg_n
                    )
                }),
            )?;
            row("polish_tss_multi_exon", sum(&|st| st.multi))?;
            row("polish_tss_candidates", sum(&|st| st.candidates))?;
            row("polish_tss_proven", sum(&|st| st.proven))?;
            row("polish_tss_proven_in_scope", sum(&|st| st.in_scope))?;
            row("polish_tss_rescued_ism", sum(&|st| st.rescued_ism))?;
            row("polish_tss_rescued_fraction", sum(&|st| st.rescued_frac))?;
            row("polish_tss_rescued_retained", sum(&|st| st.rescued_ret))?;
            row(
                "polish_tss_chains_with_cluster",
                sum(&|st| st.chains_clustered),
            )?;
            row("polish_tss_chains_ge2_clusters", sum(&|st| st.chains_ge2))?;
            row("polish_tss_split_chains", sum(&|st| st.split_chains))?;
            row("polish_tss_split_added", sum(&|st| st.split_added))?;
            row(
                "polish_tss_subchain_spared",
                format!("{tss_subchain_spared}"),
            )?;
            // tss_review F1 / F4
            row(
                "polish_tss_applied",
                per(&|st| {
                    if st.applied {
                        "yes".to_string()
                    } else {
                        "no (no cap signal: output = tag)".to_string()
                    }
                }),
            )?;
            row(
                "polish_tss_withheld_rescued",
                sum(&|st| st.withheld_rescued),
            )?;
            row("polish_tss_withheld_split", sum(&|st| st.withheld_split))?;
            row(
                "polish_tss_proven_no_own_start",
                sum(&|st| st.proven_no_own_start),
            )?;
        }
        // --polish-tes: rows only when not `off` (the default params.tsv stays byte-identical); counts summed
        if args.polish_tes != "off" {
            let sum = |f: &dyn Fn(&TesStats) -> usize| -> String {
                format!("{}", tes_stats.iter().map(f).sum::<usize>())
            };
            row("polish_tes", args.polish_tes.clone())?;
            row("polish_tes_link_bp", format!("{TSS_W}"))?;
            row("polish_tes_min_cluster_reads", format!("{TES_MIN_READS}"))?;
            row("polish_tes_hexamers", "AATAAA,ATTAAA".to_string())?;
            row(
                "polish_tes_pas_window",
                format!("{TES_PAS_NEAR}-{TES_PAS_FAR}"),
            )?;
            row(
                "polish_tes_primed_rule",
                format!(">={TES_PRIME_FRAC} A in {TES_PRIME_BP} bp downstream or A6"),
            )?;
            row("polish_tes_multi_exon", sum(&|st| st.multi))?;
            row("polish_tes_chains_with_cluster", sum(&|st| st.with_cluster))?;
            row("polish_tes_chains_with_proven", sum(&|st| st.with_proven))?;
            row("polish_tes_chains_ge2_proven", sum(&|st| st.ge2_proven))?;
            row("polish_tes_end_pas", sum(&|st| st.end_pas))?;
            row("polish_tes_end_primed", sum(&|st| st.end_primed))?;
            row("polish_tes_ends_moved", sum(&|st| st.moved))?;
        }
        // --polish-mono-primed: rows only when on (--no-polish-mono-primed writes the params.tsv of before the flip)
        if args.polish_mono_primed {
            row("polish_mono_primed", "true".to_string())?;
            row(
                "polish_mono_primed_rule",
                format!(
                    ">={MONO_PRIMED_SHARE} of unspliced reads with >={TES_PRIME_FRAC} A (T) or A6 (T6) in {MONO_PRIMED_BP} bp past the end (before the start)"
                ),
            )?;
            row(
                "polish_mono_primed_single_exon",
                format!("{}", mono_primed_stats.iter().map(|x| x.0).sum::<usize>()),
            )?;
            row(
                "polish_mono_primed_dropped",
                format!("{}", mono_primed_stats.iter().map(|x| x.1).sum::<usize>()),
            )?;
        }
        // --polish-junction-snap: rows only when not `off` (the default params.tsv stays byte-identical); counts
        // summed over contigs
        if args.polish_spliced_share > 0.0 {
            row("polish_spliced_share", format!("{}", args.polish_spliced_share))?;
        }
        if args.polish_mono_shadow_ratio > 0.0 {
            row("polish_mono_shadow_ratio", format!("{}", args.polish_mono_shadow_ratio))?;
        }
        if args.polish_mono_shadow_spare {
            row("polish_mono_shadow_spare", "on".to_string())?;
        }
        if args.polish_mono_shadow_dead {
            row("polish_mono_shadow_dead", "on".to_string())?;
        }
        if args.polish_mono_pair {
            row("polish_mono_pair", "on".to_string())?;
        }
        if args.polish_ism_ratio_3p >= 0.0 {
            row("polish_ism_ratio_3p", format!("{}", args.polish_ism_ratio_3p))?;
        }
        if args.polish_junction_ratio > 0.0 {
            let n = |i: usize| format!("{}", ratio_stats[i].load(std::sync::atomic::Ordering::Relaxed));
            row("polish_junction_ratio", format!("{}", args.polish_junction_ratio))?;
            row("polish_junction_ratio_replaced", n(0))?;
            row("polish_junction_ratio_rewritten", n(1))?;
            row("polish_junction_ratio_collapsed", n(2))?;
        }
        if args.polish_junction_snap != "off" {
            let sum = |f: &dyn Fn(&SnapStats) -> usize| -> String {
                format!("{}", snap_stats.iter().map(f).sum::<usize>())
            };
            row("polish_junction_snap", args.polish_junction_snap.clone())?;
            row("polish_junction_snap_tol_bp", format!("{SNAP_TOL_BP}"))?;
            if args.polish_junction_snap == "reads" {
                row(
                    "polish_junction_snap_min_reads",
                    format!("{}", rustle::denovo_assemble::PASS1_MIN_READS),
                )?;
                row(
                    "polish_junction_snap_read_flank_bp",
                    format!("{SNAP_FLANK}"),
                )?;
                row(
                    "polish_junction_snap_ref_window_bp",
                    format!("{}", SNAP_FLANK + SNAP_PAD),
                )?;
                row("polish_junction_snap_read_cap", format!("{SNAP_CAP}"))?;
            }
            row("polish_junction_snap_near_pairs", sum(&|st| st.near_pairs))?;
            row("polish_junction_snap_equivalent", sum(&|st| st.equivalent))?;
            row(
                "polish_junction_snap_read_snapped",
                sum(&|st| st.read_snapped),
            )?;
            row("polish_junction_snap_rewritten", sum(&|st| st.rewritten))?;
            row("polish_junction_snap_collapsed", sum(&|st| st.collapsed))?;
            row(
                "polish_junction_snap_evidence_reads",
                sum(&|st| st.evidence_reads),
            )?;
        }
        // --gtf-regroup: rows only when set (the default params.tsv stays byte-identical)
        if let Some(st) = regroup_stats {
            row("gtf_regroup", "rg3".to_string())?;
            row(
                "gtf_regroup_gene_ids_split",
                format!("{}", st.gene_ids_split),
            )?;
            row("gtf_regroup_loci_added", format!("{}", st.pieces_added))?;
            row(
                "gtf_regroup_transcripts_relabelled",
                format!("{}", st.transcripts_relabelled),
            )?;
        }
        // --bridge-regroup: rows only when set (the default params.tsv stays byte-identical)
        if let (Some(mode), Some(st)) = (bridge_mode, &bridge_stats) {
            row("bridge_regroup", mode.as_str().to_string())?;
            row("bridge_regroup_transcripts", format!("{}", st.transcripts))?;
            row("bridge_regroup_gene_ids", format!("{}", st.gene_ids))?;
            row(
                "bridge_regroup_structural_junctions",
                format!("{}", st.structural_junctions),
            )?;
            row("bridge_regroup_up_proof", format!("{}", st.up_proof))?;
            row("bridge_regroup_down_proof", format!("{}", st.down_proof))?;
            row(
                "bridge_regroup_f1_bridge_junctions",
                format!("{}", st.f1_bridge_junctions),
            )?;
            row(
                "bridge_regroup_bridge_junctions",
                format!("{}", st.bridge_junctions),
            )?;
            row(
                "bridge_regroup_bridge_transcripts",
                format!("{}", st.bridge_transcripts),
            )?;
            row(
                "bridge_regroup_gene_ids_with_bridge",
                format!("{}", st.gene_ids_with_bridge),
            )?;
            row(
                "bridge_regroup_gene_ids_split",
                format!("{}", st.gene_ids_split),
            )?;
            row(
                "bridge_regroup_gene_ids_after",
                format!("{}", st.gene_ids_after),
            )?;
            row(
                "bridge_regroup_families_gene_ids",
                format!("{}", st.families_gene_ids),
            )?;
            row(
                "bridge_regroup_lines_changed",
                format!("{}", st.lines_changed),
            )?;
            row(
                "bridge_regroup_family_lines_dropped",
                format!("{}", st.family_lines_dropped),
            )?;
            // f1units only: its own rows (the f1 / f1v2 params.tsv keeps exactly the rows above)
            if let Some(d) = &bridge_detector {
                row("bridge_units_detector", d.clone())?;
                if let Some(path) = &args.bridge_units_list {
                    row("bridge_units_list", path.clone())?;
                    row(
                        "bridge_units_list_unmatched",
                        format!("{}", st.unit_list_unmatched),
                    )?;
                }
                row(
                    "bridge_units_transcripts",
                    format!("{}", st.unit_transcripts),
                )?;
                row("bridge_units_cuts", format!("{}", st.unit_cuts))?;
                row("bridge_units_units", format!("{}", st.units))?;
                row(
                    "bridge_units_single_exon",
                    format!("{}", st.unit_single_exon),
                )?;
                row("bridge_units_attached", format!("{}", st.unit_attached))?;
                row(
                    "bridge_units_gene_ids_touched",
                    format!("{}", st.unit_gene_ids_touched),
                )?;
            }
        }
        row(
            "posterior_prior",
            if prior_abundance {
                "abundance".into()
            } else {
                "uniform".to_string()
            },
        )?;
        row("margin", format!("{}", args.margin))?;
        row("error_rate", format!("{}", args.error_rate))?;
        row("alpha", format!("{}", args.alpha))?;
        row("margin_gate", format!("{}", args.margin_gate))?;
        // not applied to pooled molecule observations (the default): the pair test there takes no editing columns
        row("rna_editing_filter", format!("{}", !args.no_editing_filter && !molecule_pool_on(&args)))?;
        row(
            "junction_conflict_abstain",
            format!("{}", args.junction_conflict_abstain),
        )?;
        row("psv_genomic", format!("{}", args.psv_genomic))?;
        row(
            "psv_read_filter",
            std::env::var("RUSTLE_PSV_READFILTER").unwrap_or_else(|_| "unset".into()),
        )?;
        row(
            "molecule_observations",
            format!(
                "{}",
                args.molecule_observations && !args.no_molecule_observations
            ),
        )?;
        row(
            "origin_rejected",
            format!(
                "{}",
                assign_rows.iter().filter(|r| r.origin_rejected).count()
            ),
        )?;
        row(
            "orphans",
            format!(
                "{}",
                assign_rows
                    .iter()
                    .filter(|r| r.origin_rejected && r.n_candidates == 0)
                    .count()
            ),
        )?;
        row(
            "origin_substitutions_only",
            format!("{}", args.origin_substitutions_only),
        )?;
        row(
            "origin_drop_indels",
            format!("{}", args.origin_drop_indels && !args.no_origin_drop_indels),
        )?;
        row(
            "best_by_duel",
            format!("{}", args.best_by_duel && !args.no_best_by_duel),
        )?;
        row(
            "gtf_copy_set",
            format!("{}", (args.gtf_copy_set && !args.no_gtf_copy_set)),
        )?;
        row(
            "min_isoform_fraction",
            format!("{}", args.min_isoform_fraction),
        )?;
        row(
            "min_boundary_fraction",
            format!("{}", args.min_boundary_fraction),
        )?;
        row("min_boundary_gap", format!("{}", args.min_boundary_gap))?;
        row("indel_psv", format!("{}", args.indel_psv))?;
        row("indel_psv_min_len", format!("{}", args.indel_psv_min_len))?;
        row("indel_psv_molecules", format!("{}", indel_stats.0))?;
        row("indel_psv_columns", format!("{}", indel_stats.1))?;
        row("indel_psv_columns_ge10", format!("{}", indel_stats.2))?;
        row(
            "admit_aligner_disagreement",
            format!("{}", args.admit_aligner_disagreement),
        )?;
        row(
            "read_star_junctions",
            format!("{}", args.read_star_junctions),
        )?;
        row(
            "read_star_genomic",
            format!("{}", args.read_star_genomic && !args.read_star_unit),
        )?;
        row(
            "read_star_catalog_locus",
            format!("{}", !args.read_star_pad_locus),
        )?;
        row("sole_candidate", format!("{}", args.sole_candidate))?;
        row(
            "sole_candidates",
            format!(
                "{}",
                assign_rows
                    .iter()
                    .filter(|r| r.status == "assigned" && r.n_candidates == 1 && r.contested)
                    .count()
            ),
        )?;
        row(
            "placement_assign",
            format!(
                "{}",
                args.molecule_observations
                    && !args.no_molecule_observations
                    && !args.no_placement_assign
                    && args.no_as_tied_only // the condition the drain applies (it read `true` on every gated run)
            ),
        )?;
        // the O2 gate, so the arms that differ only here (r1509 / r1514 / r1542) leave different params.tsv files
        row("as_tied_only", format!("{}", !args.no_as_tied_only))?;
        row("as_tie_ratio", format!("{}", args.as_tie_ratio))?;
        row("tie_ms", args.tie_ms.map_or("off".to_string(), |m| m.to_string()))?;
        row(
            "primary_on_family_guard",
            format!("{}", guard_on(args.primary_on_family, args.tie_ms, args.no_primary_on_family)),
        )?;
        row(
            "placement_assigned",
            format!("{}", placement_assigned_total),
        )?;
        row("primary_local_rows", format!("{primary_local_rows}"))?;
        row("placement_first", format!("{}", args.placement_first))?;
        row(
            "readthrough_certificate",
            format!("{}", !args.no_readthrough_certificate),
        )?;
        row(
            "readthrough_explained",
            format!(
                "{}",
                assign_rows
                    .iter()
                    .filter(|r| r.readthrough_into != "-")
                    .count()
            ),
        )?;
        row(
            "contested_rows",
            format!("{}", assign_rows.iter().filter(|r| r.contested).count()),
        )?;
        row("dump_star", format!("{}", args.dump_star))?;
        row(
            "read_star_hit_in_unit",
            format!("{}", !args.no_read_star_hit_in_unit),
        )?;
        row(
            "read_star_two_form",
            format!("{}", !args.read_star_genomic_only),
        )?;
        row(
            "junction_conflicts",
            format!(
                "{}",
                assign_rows.iter().filter(|r| r.junction_conflict).count()
            ),
        )?;
        row("edit_rate", format!("{}", args.edit_rate))?;
        row("iterative_prune", format!("{}", args.iterative_prune))?;
        row(
            "families",
            args.families.clone().unwrap_or_else(|| "NONE".to_string()),
        )?;
        row(
            "copies_fa",
            args.copies_fa.clone().unwrap_or_else(|| "NONE".to_string()),
        )?;
        // written only when given, so a run without them keeps its certificate byte-identical
        for (key, list) in [
            ("only_families", &args.only_families),
            ("skip_families", &args.skip_families),
        ] {
            if let Some(p) = list {
                row(key, p.clone())?;
            }
        }
        row("dump_psv", format!("{}", args.dump_psv))?;
        // the copy-vs-copy PSV alignment engine (RUSTLE_PSV_ENGINE; semiglobal by default since 2026-10-12)
        let (psv_engine, psv_blocks) =
            rustle::copy_assign::copy_assign_pipeline::psv_engine_from(|k| std::env::var(k).ok());
        row("psv_engine", format!("{psv_engine:?}").to_lowercase())?;
        row("psv_population", args.psv_population.clone().unwrap_or_else(|| "NONE".into()))?;
        row("psv_fixed_only", format!("{}", args.psv_fixed_only))?;
        row("psv_blocks", format!("{psv_blocks}"))?;
        row("phase", format!("{}", args.phase))?;
        row("posterior", format!("{}", args.posterior))?;
        row("em", format!("{}", args.em))?;
        if args.em {
            row("em_eps", format!("{}", args.em_eps))?;
            row("em_max_iter", format!("{}", args.em_max_iter))?;
        }
        row("gtf", format!("{}", args.gtf))?;
        eprintln!(
            "[copy_assign] wrote {}.params.tsv (run certificate)",
            args.out
        );
    }

    // Same-locus artifact: two copies of ONE family whose genomic spans OVERLAP are one locus admitted
    // twice, not two copies. Such a family reports min_p == 1 for every read, so it abstains wholesale and
    // its reads masquerade as the K=0 identifiability wall. Warn loudly rather than fail — the catalog is
    // still emitted, but its abstention must not be read as biology. `bench/artifact_audit.py` audits this.
    {
        let catalog: Vec<(String, String, u64, u64)> = quant_rows
            .iter()
            .map(|r| {
                (
                    r.family_id.clone(),
                    r.copy_chrom.clone(),
                    r.copy_start,
                    r.copy_end,
                )
            })
            .collect();
        let flagged = catalog_overlaps(&catalog);
        if !flagged.is_empty() {
            // Two distinct meanings, and they should not be described the same way (verified on RFPL/r4,
            // bench/CONTAINMENT_COVERAGE_FLOOR.md):
            //  - DuplicateLocus (recip ~ 1): one locus admitted twice. Every read scores min_p == 1, so the
            //    family abstains wholesale and its reads masquerade as the K=0 wall.
            //  - Containment (recip << 1): a shorter transcript nested/staggered inside a longer one. On
            //    low-coverage regions this is usually a fragment or a chimeric readthrough, so the COPY COUNT
            //    is inflated — NOT the min_p == 1 masquerade. It cannot be pruned without also deleting
            //    genuine overlapping tandem paralogs (they occupy the same feature cell), so it is reported,
            //    not removed.
            let n_dup = flagged
                .iter()
                .filter(|f| f.3 == OverlapKind::DuplicateLocus)
                .count();
            let n_contain = flagged
                .iter()
                .filter(|f| f.3 == OverlapKind::Containment)
                .count();
            let n_shared = flagged
                .iter()
                .filter(|f| f.3 == OverlapKind::SharedAcrossFamilies)
                .count();
            eprintln!(
                "[copy_assign] WARNING: {} copy pair(s) share genomic sequence \
                 ({n_dup} DuplicateLocus, {n_contain} Containment, {n_shared} SharedAcrossFamilies). \
                 DuplicateLocus = one locus twice, its reads abstain at min_p == 1 (not the K=0 wall). \
                 Containment = a fragment/readthrough nested in a real copy, inflating the copy count on \
                 low-coverage regions — reported, not pruned (it shares its feature cell with real \
                 overlapping paralogs).",
                flagged.len()
            );
            // QUANTIFY the structural warning. A flagged pair is a STRUCTURE ("these two copies share
            // sequence"); what makes it consequential is how many MOLECULES it actually double-claims —
            // the same molecules the cross-family reconciliation's `shared_locus` stratum sees, and the
            // reason that stratum is reported rather than demoted (demoting it would strip these copies
            // of most of their hard support and charge an O1 partition defect to O2's abstention rate).
            // `catalog` is built from `quant_rows` in order, so index i IS quant row i.
            let mut qidx: std::collections::BTreeMap<(&str, usize), usize> =
                std::collections::BTreeMap::new();
            for (i, r) in quant_rows.iter().enumerate() {
                qidx.insert((r.family_id.as_str(), r.copy_index), i);
            }
            let mut claims: std::collections::BTreeMap<&str, Vec<usize>> =
                std::collections::BTreeMap::new();
            for r in assign_rows.iter().filter(|r| r.status == "assigned") {
                if let Some(&i) = qidx.get(&(r.family_id.as_str(), r.assigned_copy)) {
                    claims.entry(r.read_name.as_str()).or_default().push(i);
                }
            }
            let mut double: std::collections::BTreeMap<(usize, usize), usize> =
                std::collections::BTreeMap::new();
            for v in claims.values().filter(|v| v.len() >= 2) {
                for a in 0..v.len() {
                    for b in (a + 1)..v.len() {
                        let (lo2, hi2) = (v[a].min(v[b]), v[a].max(v[b]));
                        *double.entry((lo2, hi2)).or_insert(0) += 1;
                    }
                }
            }
            let n_double: usize = flagged
                .iter()
                .map(|&(i, j, _, _)| double.get(&(i.min(j), i.max(j))).copied().unwrap_or(0))
                .sum();
            eprintln!(
                "[copy_assign]   ... those pairs double-claim {n_double} assigned molecule(s) in total \
                 (one molecule counted once per flagged pair it is assigned to both sides of)."
            );
            for &(i, j, recip, kind) in flagged.iter().take(10) {
                let n = double.get(&(i.min(j), i.max(j))).copied().unwrap_or(0);
                eprintln!(
                    "[copy_assign]   {kind:?} recip={recip:.2}  {}/{}:{}-{}  vs  {}/{}-{}  double_claimed_molecules={n}",
                    catalog[i].0, catalog[i].1, catalog[i].2, catalog[i].3, catalog[j].0, catalog[j].2, catalog[j].3
                );
            }
        }
    }

    if uniq > 0 {
        eprintln!(
            "[copy_assign] genome-wide unique-mapper agreement: {agree}/{uniq} ({:.1}%)",
            100.0 * agree as f64 / uniq as f64
        );
    }
    eprintln!(
        "[copy_assign] wrote {0}.families.tsv + {0}.assignments.tsv + {0}.quant.tsv",
        args.out
    );
    if args.psv_clusters {
        let (Some(fam), Some(cfa)) = (args.families.as_deref(), args.copies_fa.as_deref()) else {
            anyhow::bail!("--psv-clusters requires --families and --copies-fa");
        };
        let mm2 = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".to_string());
        let n = rustle::missing_copy::psv_clusters::run(
            &args.out,
            &args.bam,
            &args.fasta,
            fam,
            cfa,
            &mm2,
            args.threads,
            args.psv_family_best,
        )?;
        eprintln!("[copy_assign] wrote {0}.psv_clusters.tsv + {0}.psv_cluster_reads.tsv ({n} unexplained clusters)", args.out);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_region_on_a_contig_name_with_colons_parses() {
        assert_eq!(super::parse_region("HLA-A*01:01:01:01:0-3503").unwrap(), ("HLA-A*01:01:01:01".to_string(), 0, 3503));
        assert_eq!(super::parse_region("chr1:5-9\tx").unwrap(), ("chr1".to_string(), 5, 9));
        assert!(super::parse_region("chr1").is_err());
    }

    /// Register 1514: `--primary-on-family` keeps a tied molecule out of the gate when none of its records in the
    /// family's windows is a primary (its best placement is elsewhere); the score gate alone would admit it.
    #[test]
    fn two_genes_whose_representatives_share_a_tid_get_distinct_gene_ids() {
        // isoforms 0,1 in gene 0; isoform 2 its own gene, same raw tid as isoform 0; isoform 3 a distinct tid
        let tids = ["DN_c_1000_2", "DN_c_1000_3", "DN_c_1000_2", "DN_c_5000_1"];
        let m = unique_gene_names(&[0, 0, 2, 3], |g| tids[g]);
        assert_eq!(m[&0], "DN_c_1000_2");
        assert_eq!(m[&2], "DN_c_1000_2.2");
        assert_eq!(m[&3], "DN_c_5000_1");
    }

    #[test]
    fn a_tied_placement_follows_the_gate_rule() {
        // default: only the best AS
        assert!(is_tied_placement((3000, 3100), (3000, 3100), 1.0, None));
        assert!(!is_tied_placement((2990, 3100), (3000, 3100), 1.0, None));
        // --tie-ms 10: an ms-tied rival below the best AS is one of the tied placements
        assert!(is_tied_placement((2990, 3100), (3000, 3100), 1.0, Some(10)));
        assert!(!is_tied_placement((2990, 3080), (3000, 3100), 1.0, Some(10)));
        // --as-tie-ratio 0.99
        assert!(is_tied_placement((2990, 0), (3000, 0), 0.99, None));
    }

    #[test]
    fn gate_tied_needs_a_primary_record_under_primary_on_family() {
        use super::as_evidence;
        let mut e = as_evidence(&[(300, 100, 300), (300, 100, 295)]).unwrap();
        assert!(super::gate_tied(&e, 1.0, Some(10), false));
        assert!(super::gate_tied(&e, 1.0, Some(10), true), "a primary among its records: admitted");
        e.has_primary = false;
        assert!(super::gate_tied(&e, 1.0, Some(10), false), "without the flag the score gate decides");
        assert!(!super::gate_tied(&e, 1.0, Some(10), true), "seen through secondaries only: out");
    }

    #[test]
    fn permits_oversized_request_takes_whole_pool_and_releases() {
        static P: std::sync::OnceLock<rustle::family::Permits> = std::sync::OnceLock::new();
        let p = P.get_or_init(|| rustle::family::Permits::new(10));
        let big = p.acquire(1_000); // above cap: takes all 10
        assert_eq!(*p.free.lock().unwrap(), 0);
        drop(big);
        let a = p.acquire(4);
        let b = p.acquire(6);
        assert_eq!(*p.free.lock().unwrap(), 0);
        drop(a);
        drop(b);
        assert_eq!(*p.free.lock().unwrap(), 10);
    }

    /// Register 1542: the guard is on under `--tie-ms` unless `--no-primary-on-family`; the flag alone keeps it on.
    #[test]
    fn guard_on_follows_tie_ms_unless_escaped() {
        assert!(!super::guard_on(false, None, false), "default path: no guard");
        assert!(super::guard_on(true, None, false), "flag alone");
        assert!(super::guard_on(false, Some(10), false), "under --tie-ms: on");
        assert!(!super::guard_on(false, Some(10), true), "--no-primary-on-family: off");
    }

    /// `--bridge-regroup` unset is `f1v2` under `--assemble-only` (the default since 2026-09-29), off elsewhere;
    /// `off` is explicit, and `--gtf-regroup` needs `off`.
    #[test]
    fn bridge_regroup_defaults_to_f1v2_under_assemble_only_only() {
        use clap::Parser;
        use rustle::bridge_regroup::Mode;
        let parse = |extra: &[&str]| {
            super::Args::try_parse_from(
                [
                    "copy_assign",
                    "--bam",
                    "r.bam",
                    "--fasta",
                    "g.fa",
                    "--out",
                    "o",
                ]
                .iter()
                .chain(extra.iter()),
            )
            .expect("parse")
        };
        let a = parse(&["--assemble-only", "--region", "c:1-2"]);
        assert_eq!(
            a.bridge_regroup, None,
            "the flag itself has no default value"
        );
        assert_eq!(super::resolve_bridge_mode(&a).unwrap(), Some(Mode::F1v2));
        assert_eq!(
            super::resolve_bridge_mode(&parse(&["--assemble-only", "--bridge-regroup", "off"]))
                .unwrap(),
            None
        );
        assert_eq!(
            super::resolve_bridge_mode(&parse(&["--assemble-only", "--bridge-regroup", "f1"]))
                .unwrap(),
            Some(Mode::F1)
        );
        assert_eq!(
            super::resolve_bridge_mode(&parse(&["--gtf"])).unwrap(),
            None,
            "not the assemble-only GTF: off"
        );
        assert_eq!(
            super::resolve_bridge_mode(&parse(&["--assemble-only", "--families", "c.tsv"]))
                .unwrap(),
            None
        );
        let err = super::resolve_bridge_mode(&parse(&["--gtf", "--bridge-regroup", "f1v2"]))
            .unwrap_err()
            .to_string();
        assert!(err.contains("--assemble-only"), "{err}");
        let err = super::resolve_bridge_mode(&parse(&["--assemble-only", "--gtf-regroup"]))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("f1v2 (the default)") && err.contains("--bridge-regroup off"),
            "{err}"
        );
        assert_eq!(
            super::resolve_bridge_mode(&parse(&[
                "--assemble-only",
                "--gtf-regroup",
                "--bridge-regroup",
                "off"
            ]))
            .unwrap(),
            None
        );
    }

    /// `--bridge-regroup f1units` (OPT-IN) is never the default, is refused with `--gtf-regroup` and where the other arms are
    /// (outside `--assemble-only`, with `--families`), and `--bridge-units-list` belongs to it alone.
    #[test]
    fn f1units_is_opt_in_and_the_units_list_belongs_to_it() {
        use clap::Parser;
        use rustle::bridge_regroup::Mode;
        let parse = |extra: &[&str]| {
            super::Args::try_parse_from(
                [
                    "copy_assign",
                    "--bam",
                    "r.bam",
                    "--fasta",
                    "g.fa",
                    "--out",
                    "o",
                ]
                .iter()
                .chain(extra.iter()),
            )
            .expect("parse")
        };
        let mode = |extra: &[&str]| super::resolve_bridge_mode(&parse(extra));
        assert_eq!(
            mode(&["--assemble-only", "--bridge-regroup", "f1units"]).unwrap(),
            Some(Mode::F1Units)
        );
        assert_eq!(Mode::F1Units.as_str(), "f1units");
        assert_eq!(
            mode(&["--assemble-only"]).unwrap(),
            Some(Mode::F1v2),
            "f1units is never the default"
        );
        let err = mode(&[
            "--assemble-only",
            "--bridge-regroup",
            "f1units",
            "--gtf-regroup",
        ])
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("--bridge-regroup f1units") && err.contains("pass one of them"),
            "{err}"
        );
        let err = mode(&["--gtf", "--bridge-regroup", "f1units"])
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("--bridge-regroup f1units") && err.contains("--assemble-only"),
            "{err}"
        );
        let err = mode(&[
            "--assemble-only",
            "--families",
            "c.tsv",
            "--bridge-regroup",
            "f1units",
        ])
        .unwrap_err()
        .to_string();
        assert!(err.contains("without --families"), "{err}");
        assert!(super::Args::try_parse_from([
            "copy_assign",
            "--bam",
            "b",
            "--fasta",
            "f",
            "--out",
            "o",
            "--bridge-regroup",
            "f2"
        ])
        .is_err());

        // the list: only with f1units, and read (so a missing file fails) before any read is touched
        let dir = std::env::temp_dir().join(format!("rustle_units_list_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let list = dir.join("l.tsv");
        std::fs::write(&list, "tid\tjunctions\nB\t351-1300\n").unwrap();
        let (list_s, units) = (list.to_str().unwrap(), "f1units");
        let with_list = |arm: &[&str]| {
            let mut argv = vec!["--assemble-only", "--bridge-units-list", list_s];
            argv.extend_from_slice(arm);
            let a = parse(&argv);
            let m = super::resolve_bridge_mode(&a)?;
            super::resolve_bridge_units_list(&a, m)
        };
        let l = with_list(&["--bridge-regroup", units])
            .unwrap()
            .expect("the list");
        assert_eq!((l.rows.len(), l.detector().as_str()), (1, "list:l.tsv"));
        for arm in [
            &["--bridge-regroup", "f1"][..],
            &["--bridge-regroup", "f1v2"],
            &["--bridge-regroup", "off"],
            &[],
        ] {
            let err = with_list(arm).unwrap_err().to_string();
            assert!(
                err.contains("pass --bridge-regroup f1units with it"),
                "{arm:?}: {err}"
            );
        }
        let a = parse(&[
            "--assemble-only",
            "--bridge-regroup",
            units,
            "--bridge-units-list",
            "/nonexistent/l.tsv",
        ]);
        let err = super::resolve_bridge_units_list(&a, super::resolve_bridge_mode(&a).unwrap())
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("/nonexistent/l.tsv: cannot read the list"),
            "{err}"
        );
        let a = parse(&["--assemble-only", "--bridge-regroup", units]);
        assert!(
            super::resolve_bridge_units_list(&a, Some(Mode::F1Units))
                .unwrap()
                .is_none(),
            "no list: F1's evidence decides"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// §6p8: build a tiny GTF and check both polish passes. Layout on chr1/+:
    ///  - LONG   2 introns, 9 reads   (the container)
    ///  - SHORT  1 intron  = LONG's first intron, 2 reads   -> ISM-dropped (2 < 9)
    ///  - STRONG 1 intron  = LONG's first intron, 9 reads   -> kept (support ties the container)
    ///  - MONOHI single exon inside LONG's span, 9 reads    -> kept
    ///  - MONOLO single exon inside LONG's span, 1 read     -> dropped by the ISM pass (host = LONG)
    ///  - FREE   single exon at its own locus, 1 read       -> dropped only by the mono floor
    /// `--polish-reasons` reads each transcript back from its GTF lines: exons sorted, the largest `reads`, the strand.
    #[test]
    fn tx_snapshot_reads_exons_strand_and_reads() {
        let l = |f: &str, a: i64, b: i64, attr: &str| format!("c\tx\t{f}\t{a}\t{b}\t.\t-\t.\t{attr}");
        let lines = vec![
            l("transcript", 101, 600, "gene_id \"G\"; transcript_id \"T\"; reads \"7\";"),
            l("exon", 501, 600, "gene_id \"G\"; transcript_id \"T\";"),
            l("exon", 101, 200, "gene_id \"G\"; transcript_id \"T\";"),
            "# a comment".to_string(),
        ];
        let s = tx_snapshot(&lines);
        assert_eq!(s.len(), 1);
        assert_eq!(s["T"], ("-".to_string(), vec![(101, 200), (501, 600)], 7));
    }

    #[test]
    fn polish_drops_unsupported_fragments_and_bare_mono_loci() {
        fn gtf(tid: &str, reads: u64, exons: &[(i64, i64)]) -> Vec<String> {
            let at = format!("gene_id \"g_{tid}\"; transcript_id \"{tid}\";");
            let mut v = vec![format!(
                "chr1\trustle\ttranscript\t{}\t{}\t.\t+\t.\t{at} reads \"{reads}\";",
                exons[0].0,
                exons[exons.len() - 1].1
            )];
            for (k, (s, e)) in exons.iter().enumerate() {
                v.push(format!(
                    "chr1\trustle\texon\t{s}\t{e}\t.\t+\t.\t{at} exon_number \"{}\";",
                    k + 1
                ));
            }
            v
        }
        let build = || {
            let mut l = Vec::new();
            l.extend(gtf("LONG", 9, &[(100, 200), (300, 400), (500, 600)]));
            l.extend(gtf("SHORT", 2, &[(100, 200), (300, 400)]));
            l.extend(gtf("STRONG", 9, &[(100, 200), (300, 400)]));
            l.extend(gtf("MONOHI", 9, &[(310, 390)]));
            l.extend(gtf("MONOLO", 1, &[(320, 380)]));
            l.extend(gtf("FREE", 1, &[(9000, 9500)]));
            l
        };
        let tids = |l: &[String]| -> Vec<String> {
            l.iter()
                .filter(|x| x.contains("\ttranscript\t"))
                .filter_map(|x| re_attr(x.split('\t').nth(8).unwrap(), "transcript_id"))
                .collect()
        };

        // none is a no-op
        let mut l = build();
        assert_eq!(
            polish_gtf_lines(
                &mut l, "none", 0.75, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0
            ),
            (0, 0, 0, 0, 0)
        );
        assert_eq!(l, build());

        // mono: floor = p75 of {9, 2, 9} = 9, so both 1-read mono transcripts go, MONOHI stays
        let mut l = build();
        let (ism, mono, _, floor, _) = polish_gtf_lines(
            &mut l, "mono", 0.75, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!((ism, floor), (0, 9));
        assert_eq!(mono, 2);
        assert_eq!(tids(&l), vec!["LONG", "SHORT", "STRONG", "MONOHI"]);

        // full: SHORT is an unsupported sub-chain, MONOLO an unsupported mono inside LONG
        let mut l = build();
        let (ism, mono, _, _, _) = polish_gtf_lines(
            &mut l, "full", 0.75, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(ism, 2);
        assert_eq!(mono, 1); // FREE has no host, so only the floor removes it
        assert_eq!(tids(&l), vec!["LONG", "STRONG", "MONOHI"]);

        // quantile 0 disables the floor entirely
        let mut l = build();
        let (_, mono, _, floor, _) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!((mono, floor), (0, 0));
        assert!(tids(&l).contains(&"FREE".to_string()));
    }

    /// §6p9: the locus isoform fraction removes minor flows and never empties a locus. Two transcripts
    /// share `gene_id "g_LOCUS"`: BIG with 100 reads and TINY with 1 (1% of the locus best).
    #[test]
    fn polish_isoform_fraction_drops_minor_flows_but_keeps_the_dominant() {
        fn gtf(tid: &str, gene: &str, reads: u64, exons: &[(i64, i64)]) -> Vec<String> {
            let at = format!("gene_id \"{gene}\"; transcript_id \"{tid}\";");
            let mut v = vec![format!(
                "chr1\trustle\ttranscript\t{}\t{}\t.\t+\t.\t{at} reads \"{reads}\";",
                exons[0].0,
                exons[exons.len() - 1].1
            )];
            for (k, (s, e)) in exons.iter().enumerate() {
                v.push(format!(
                    "chr1\trustle\texon\t{s}\t{e}\t.\t+\t.\t{at} exon_number \"{}\";",
                    k + 1
                ));
            }
            v
        }
        let build = || {
            let mut l = Vec::new();
            l.extend(gtf(
                "BIG",
                "g_LOCUS",
                100,
                &[(100, 200), (300, 400), (500, 600)],
            ));
            l.extend(gtf(
                "TINY",
                "g_LOCUS",
                1,
                &[(100, 200), (350, 400), (500, 600)],
            ));
            l.extend(gtf("SOLO", "g_OTHER", 1, &[(9000, 9100), (9300, 9400)]));
            l
        };
        let tids = |l: &[String]| -> Vec<String> {
            l.iter()
                .filter(|x| x.contains("\ttranscript\t"))
                .filter_map(|x| re_attr(x.split('\t').nth(8).unwrap(), "transcript_id"))
                .collect()
        };
        // TINY is 1% of BIG, so F = 0.02 removes it; SOLO is its own locus's dominant and survives
        let mut l = build();
        let (_, _, frac, _, _) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.02, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(frac, 1);
        assert_eq!(tids(&l), vec!["BIG", "SOLO"]);
        // F below TINY's share keeps everything
        let mut l = build();
        let (_, _, frac, _, _) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.005, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(frac, 0);
        assert_eq!(tids(&l), vec!["BIG", "TINY", "SOLO"]);
        // even a huge F never empties a locus: the dominant of each gene_id survives
        let mut l = build();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.99, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(tids(&l), vec!["BIG", "SOLO"]);
    }

    /// §6q6: fuzzy junction tolerance merges near-duplicate chains into the best-supported member, and
    /// leaves chains that differ by more than the tolerance alone.
    #[test]
    fn polish_fuzzy_junction_merges_near_duplicates() {
        fn gtf(tid: &str, reads: u64, exons: &[(i64, i64)]) -> Vec<String> {
            let at = format!("gene_id \"g_{tid}\"; transcript_id \"{tid}\";");
            let mut v = vec![format!(
                "chr1\trustle\ttranscript\t{}\t{}\t.\t+\t.\t{at} reads \"{reads}\";",
                exons[0].0,
                exons[exons.len() - 1].1
            )];
            for (k, (s, e)) in exons.iter().enumerate() {
                v.push(format!(
                    "chr1\trustle\texon\t{s}\t{e}\t.\t+\t.\t{at} exon_number \"{}\";",
                    k + 1
                ));
            }
            v
        }
        let tids = |l: &[String]| -> Vec<String> {
            l.iter()
                .filter(|x| x.contains("\ttranscript\t"))
                .filter_map(|x| re_attr(x.split('\t').nth(8).unwrap(), "transcript_id"))
                .collect()
        };
        // WOBBLE's acceptor sits 3 bp from BEST's (the NAGNAG distance); FAR's is 9 bp away
        let build = || {
            let mut l = Vec::new();
            l.extend(gtf("BEST", 30, &[(100, 200), (300, 400)]));
            l.extend(gtf("WOBBLE", 5, &[(100, 200), (303, 400)]));
            l.extend(gtf("FAR", 5, &[(100, 200), (309, 400)]));
            l
        };
        // tolerance 0 (the default): nothing merges
        let mut l = build();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(tids(&l).len(), 3);
        // tolerance 5: WOBBLE folds into BEST (the better-supported member survives), FAR does not
        let mut l = build();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 5, false, 0, 0.0,
        );
        assert_eq!(tids(&l), vec!["BEST", "FAR"]);
        // tolerance 10: FAR folds in too
        let mut l = build();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 10, false, 0, 0.0,
        );
        assert_eq!(tids(&l), vec!["BEST"]);
    }

    /// §6q0/§6q1: the shadow rule drops single-exon transcripts in a spliced gene's shadow (exon overlap
    /// on EITHER strand, or same-strand span overlap) but not one whose only overlap is an anti-strand
    /// SPAN; and the ISM escape keeps a well-supported fragment its container would otherwise absorb.
    #[test]
    /// §6za: a chain whose exon contains another transcript's junction carrying >= ratio x its reads is
    /// dropped; the same chain survives when the spanning junction is not dominant enough, and at ratio 0.
    fn polish_retained_intron_drops_the_read_through_and_keeps_the_minor_isoform() {
        let mk = |tid: &str, reads: u32, exons: &[(u32, u32)]| -> Vec<String> {
            let mut v = vec![format!(
                "c\tr\ttranscript\t{}\t{}\t.\t+\t.\tgene_id \"G\"; transcript_id \"{tid}\"; reads \"{reads}\";",
                exons[0].0, exons[exons.len() - 1].1
            )];
            for (a, b) in exons {
                v.push(format!(
                    "c\tr\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"G\"; transcript_id \"{tid}\";"
                ));
            }
            v
        };
        // SPLICED: 100-200, 300-400, 500-600, 700-800 with 50 reads; RETAIN: 100-200, 300-600, 700-800 with 4
        // reads — its middle exon contains SPLICED's 401-499 intron, and its chain is NOT a contiguous
        // sub-chain of SPLICED's (it skips one junction), so the ISM pass leaves it to this rule.
        let base = || {
            let mut l = mk(
                "SPLICED",
                50,
                &[(100, 200), (300, 400), (500, 600), (700, 800)],
            );
            l.extend(mk("RETAIN", 4, &[(100, 200), (300, 600), (700, 800)]));
            l
        };
        let mut l = base();
        let (_, _, _, _, n_ret) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 10.0,
        );
        assert_eq!(n_ret, 1, "50 >= 10 x 4: the read-through chain is dropped");
        assert!(
            !l.iter().any(|x| x.contains("\"RETAIN\""))
                && l.iter().any(|x| x.contains("\"SPLICED\""))
        );
        let mut l = base();
        let (_, _, _, _, n_ret) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 20.0,
        );
        assert_eq!(
            n_ret, 0,
            "50 < 20 x 4: a minor isoform with real share survives"
        );
        let mut l = base();
        let (_, _, _, _, n_ret) = polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(n_ret, 0, "ratio 0 is off");
    }

    /// One transcript as GTF lines (exons 1-based inclusive), for the spliced-share and shadow-ratio tests.
    fn share_gtf(tid: &str, strand: &str, reads: u64, exons: &[(i64, i64)]) -> Vec<String> {
        let at = format!("gene_id \"g_{tid}\"; transcript_id \"{tid}\";");
        let mut v = vec![format!(
            "chr1\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at} reads \"{reads}\";",
            exons[0].0,
            exons[exons.len() - 1].1
        )];
        for (s, e) in exons {
            v.push(format!("chr1\trustle\texon\t{s}\t{e}\t.\t{strand}\t.\t{at}"));
        }
        v
    }

    #[test]
    fn read_blocks_split_at_introns_and_long_deletions() {
        // from 1000: 50M 100N 30M 25D 20M 5D 10M 7S; the 25 bp deletion splits a block, the 5 bp one does not
        let ops = [(b'M', 50), (b'N', 100), (b'M', 30), (b'D', 25), (b'M', 20), (b'D', 5), (b'M', 10), (b'S', 7)];
        let (blocks, juncs) = read_blocks(1000, &ops);
        assert_eq!(juncs, vec![(1050, 1150)]);
        assert_eq!(blocks, vec![(1000, 1050), (1150, 1180), (1205, 1240)]);
    }

    #[test]
    fn spliced_share_counts_spliced_and_through_reads() {
        let introns = vec![(200i64, 300i64), (500, 600)];
        let reads: Vec<(Vec<(i64, i64)>, Vec<(i64, i64)>)> = vec![
            (vec![(100, 200), (300, 400)], vec![(200, 300)]), // splices the first intron
            (vec![(150, 200), (300, 350)], vec![(200, 300)]),
            (vec![(100, 400)], vec![]),                       // straight through the first
            (vec![(190, 310)], vec![]),                       // exactly 10 bp on each side: through
            (vec![(0, 1000)], vec![]),                        // through both
            (vec![(195, 400)], vec![]),                       // 5 bp before the donor: not through
            (vec![(100, 305)], vec![]),                       // 5 bp past the acceptor: not through
            (vec![(100, 250), (270, 400)], vec![]),           // split inside the intron: not through
        ];
        assert_eq!(spliced_share_count(&introns, reads), vec![(2, 3), (0, 1)]);
    }

    #[test]
    fn spliced_share_drops_a_transcript_whose_intron_most_reads_run_through() {
        let mut l = Vec::new();
        l.extend(share_gtf("ART", "+", 3, &[(100, 200), (300, 400)]));
        l.extend(share_gtf("REAL", "+", 40, &[(1100, 1200), (1300, 1400)]));
        l.extend(share_gtf("UNSEEN", "+", 2, &[(2100, 2200), (2300, 2400)]));
        l.extend(share_gtf("MONO", "+", 500, &[(100, 400)]));
        let introns = spliced_share_introns(&l);
        assert_eq!(introns, vec![(200, 299), (1200, 1299), (2200, 2299)]);
        // ART: 3 spliced of 1,503; REAL: 40 of 100; UNSEEN: no primary read carries its junction, so no verdict
        let mut drop: Vec<String> =
            spliced_share_drop(&l, &introns, &[(3, 1500), (40, 60), (0, 500)], 0.05).into_iter().collect();
        drop.sort();
        assert_eq!(drop, vec!["ART".to_string()]);
        // exactly at the threshold is kept
        assert!(spliced_share_drop(&l, &introns, &[(5, 95), (40, 60), (0, 500)], 0.05).is_empty());
    }

    #[test]
    fn mono_shadow_spare_keeps_the_intronic_and_the_opposite_strand_one_and_pair_tags_the_3p_fragment() {
        // a + strand gene with exons 101-200, 1001-1100, 2001-2500 (reads 50); single-exon transcripts:
        //   frag  2301-2490 +  inside the last exon, ends 10 bp before its end  -> dropped either way, a 3' fragment
        //   body  1010-1090 +  inside the middle exon                           -> dropped either way, no fragment
        //   intr   400-700  +  wholly in the first intron                       -> shadowed by default, spared
        //   anti  2100-2400 -  only the opposite-strand gene covers it          -> shadowed by default (its exon), spared
        let tx = |id: &str, strand: &str, reads: u64, ex: &[(i64, i64)]| -> Vec<String> {
            let mut v = vec![format!(
                "chr1\tx\ttranscript\t{}\t{}\t.\t{strand}\t.\tgene_id \"g_{id}\"; transcript_id \"{id}\"; reads \"{reads}\";",
                ex[0].0,
                ex[ex.len() - 1].1
            )];
            for (a, b) in ex {
                v.push(format!("chr1\tx\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id \"g_{id}\"; transcript_id \"{id}\";"));
            }
            v
        };
        let mut l = tx("gene", "+", 50, &[(101, 200), (1001, 1100), (2001, 2500)]);
        l.extend(tx("frag", "+", 7, &[(2301, 2490)]));
        l.extend(tx("body", "+", 3, &[(1010, 1090)]));
        l.extend(tx("intr", "+", 60, &[(400, 700)]));   // more reads than the gene: past the sub-chain step, into the shadow
        l.extend(tx("anti", "-", 5, &[(2100, 2400)]));
        let run = |spare: bool| polish_drop_set_with(&l, "full", 0.0, 0.0, true, false, false, 1.0, false, 0, false, 0, 0.0, 0.0, -1.0, spare);
        let (d0, s0, _) = run(false);
        let mut got: Vec<&str> = d0.iter().map(|s| s.as_str()).collect();
        got.sort();
        assert_eq!(got, ["anti", "body", "frag", "intr"], "the shadow as it is drops all four");
        let (d1, _, _) = run(true);
        let mut got: Vec<&str> = d1.iter().map(|s| s.as_str()).collect();
        got.sort();
        assert_eq!(got, ["body", "frag"], "with the pairing only the pieces of the gene are dropped");
        let attrs = mono_pair_attrs(&l, &d0, &s0);
        assert_eq!(attrs.len(), 1, "{attrs:?}");
        assert_eq!(attrs["gene"], " frag3_models \"1\"; frag3_reads \"7\";");
        // on the minus strand the last exon is the leftmost one and the 3' end its start
        let mut m = tx("mg", "-", 20, &[(101, 600), (1001, 1100)]);
        m.extend(tx("mf", "-", 2, &[(120, 400)]));
        m.extend(tx("far", "-", 2, &[(300, 590)]));
        let (dm, sm, _) = polish_drop_set_with(&m, "full", 0.0, 0.0, true, false, false, 1.0, false, 0, false, 0, 0.0, 0.0, -1.0, false);
        let am = mono_pair_attrs(&m, &dm, &sm);
        assert_eq!(am["mg"], " frag3_models \"1\"; frag3_reads \"2\";", "only the one that ends at the gene's 3' end");
    }

    #[test]
    fn mono_shadow_dead_keeps_a_single_exon_transcript_whose_shadow_was_dropped_later() {
        // gene g: MAIN (100 reads) and WEAK (2 reads, one more exon at 901-1000): the isoform-fraction step drops WEAK.
        // LATE 880-1020 lies only on WEAK's last exon; LIVE 120-180 lies on an exon of MAIN.
        let tx = |g: &str, id: &str, reads: u64, ex: &[(i64, i64)]| -> Vec<String> {
            let mut v = vec![format!(
                "chr1\tx\ttranscript\t{}\t{}\t.\t+\t.\tgene_id \"{g}\"; transcript_id \"{id}\"; reads \"{reads}\";",
                ex[0].0,
                ex[ex.len() - 1].1
            )];
            for (a, b) in ex {
                v.push(format!("chr1\tx\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"{g}\"; transcript_id \"{id}\";"));
            }
            v
        };
        let mut l = tx("g", "MAIN", 100, &[(101, 200), (301, 400)]);
        l.extend(tx("g", "WEAK", 2, &[(101, 200), (301, 400), (901, 1000)]));
        l.extend(tx("m1", "LATE", 50, &[(880, 1020)]));
        l.extend(tx("m2", "LIVE", 50, &[(120, 180)]));
        let run = |dead: bool| {
            let (d, s, n) = polish_drop_set_dead(&l, "full", 0.0, 0.5, true, false, false, 1.0, false, 0, false, 0, 0.0, 0.0, -1.0, false, dead);
            let mut v: Vec<String> = d.into_iter().collect();
            v.sort();
            (v, s, n.1)
        };
        let (off, s_off, n_off) = run(false);
        assert_eq!(off, ["LATE", "LIVE", "WEAK"], "as it was: both single-exon transcripts go");
        assert_eq!((s_off["LATE"], s_off["WEAK"]), ("shadow", "frac"));
        let (on, s_on, n_on) = run(true);
        assert_eq!(on, ["LIVE", "WEAK"], "the one under a dropped transcript comes back, the one under a kept exon does not");
        assert!(!s_on.contains_key("LATE"));
        assert_eq!(n_off - n_on, 1);
        // the wrapper is the polish without the step
        let w = polish_drop_set_with(&l, "full", 0.0, 0.5, true, false, false, 1.0, false, 0, false, 0, 0.0, 0.0, -1.0, false).0;
        assert_eq!(w.len(), 3);
    }

    #[test]
    fn mono_shadow_ratio_spares_a_single_exon_transcript_with_more_reads_than_its_shadow() {
        let args = |l: &[String], ratio: f64| {
            polish_drop_set_with(l, "full", 0.0, 0.0, true, false, false, 1.0, false, 0, false, 0, 0.0, ratio, -1.0, false)
        };
        let mut l = Vec::new();
        l.extend(share_gtf("SPL", "+", 3, &[(1, 2521), (2562, 3996)])); // a 3-read spliced artefact
        l.extend(share_gtf("BIG", "+", 500, &[(1, 3996)])); // the unspliced transcript under it
        l.extend(share_gtf("ANTIBIG", "-", 500, &[(100, 900)])); // other strand, on SPL's exon
        l.extend(share_gtf("WEAK", "-", 2, &[(3000, 3500)])); // other strand, fewer reads than SPL
        let dropped = |ratio: f64| {
            let mut d: Vec<String> = args(&l, ratio).0.into_iter().collect();
            d.sort();
            d
        };
        // ratio 0 = the rule as it was: every single-exon transcript in the shadow goes
        assert_eq!(dropped(0.0), vec!["ANTIBIG", "BIG", "WEAK"]);
        assert_eq!(args(&l, 0.0).1["BIG"], "shadow");
        // ratio 1: spared when its reads reach those of the best-supported spliced transcript shadowing it
        assert_eq!(dropped(1.0), vec!["WEAK"]);
        // ratio 200: 500 < 200 x 3, so nothing is spared
        assert_eq!(dropped(200.0), vec!["ANTIBIG", "BIG", "WEAK"]);
    }

    #[test]
    fn polish_shadow_and_ism_escape() {
        fn gtf(tid: &str, strand: &str, reads: u64, exons: &[(i64, i64)]) -> Vec<String> {
            let at = format!("gene_id \"g_{tid}\"; transcript_id \"{tid}\";");
            let mut v = vec![format!(
                "chr1\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at} reads \"{reads}\";",
                exons[0].0,
                exons[exons.len() - 1].1
            )];
            for (k, (s, e)) in exons.iter().enumerate() {
                v.push(format!(
                    "chr1\trustle\texon\t{s}\t{e}\t.\t{strand}\t.\t{at} exon_number \"{}\";",
                    k + 1
                ));
            }
            v
        }
        let tids = |l: &[String]| -> Vec<String> {
            l.iter()
                .filter(|x| x.contains("\ttranscript\t"))
                .filter_map(|x| re_attr(x.split('\t').nth(8).unwrap(), "transcript_id"))
                .collect()
        };
        // PLUS spans 100..600 on '+' with exons 100-200/300-400/500-600 (introns 201-299, 401-499)
        let shadow = || {
            let mut l = Vec::new();
            l.extend(gtf("PLUS", "+", 20, &[(100, 200), (300, 400), (500, 600)]));
            l.extend(gtf("SAMEEX", "+", 20, &[(150, 190)])); // same-strand exon  -> drop
            l.extend(gtf("ANTIEX", "-", 20, &[(150, 190)])); // anti-strand exon  -> drop
            l.extend(gtf("SAMEIN", "+", 20, &[(220, 280)])); // same-strand intron (span) -> drop
            l.extend(gtf("ANTIIN", "-", 20, &[(220, 280)])); // anti-strand SPAN only -> KEEP
            l.extend(gtf("FAR", "+", 20, &[(9000, 9500)])); // no overlap -> KEEP
            l
        };
        let mut l = shadow();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, true, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(tids(&l), vec!["PLUS", "ANTIIN", "FAR"]);
        // shadow off leaves them all
        let mut l = shadow();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(tids(&l).len(), 6);

        // ISM escape: FRAG's chain is a sub-chain of DEEP's; 10 reads is below DEEP's 100 but reaches the
        // support level of the multi-exon set {100, 10, 10}, so at quantile 0 it escapes
        let ism = || {
            let mut l = Vec::new();
            l.extend(gtf("DEEP", "+", 100, &[(100, 200), (300, 400), (500, 600)]));
            l.extend(gtf("FRAG", "+", 10, &[(100, 200), (300, 400)]));
            l.extend(gtf("OTHER", "-", 10, &[(9000, 9100), (9300, 9400)]));
            l
        };
        let mut l = ism();
        polish_gtf_lines(
            &mut l, "full", 0.0, 0.0, false, false, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(
            tids(&l),
            vec!["DEEP", "OTHER"],
            "without the escape the fragment is absorbed"
        );
        let mut l = ism();
        polish_gtf_lines(
            &mut l, "full", 0.10, 0.0, false, true, false, 1.0, false, 0, false, 0, 0.0,
        );
        assert_eq!(
            tids(&l),
            vec!["DEEP", "FRAG", "OTHER"],
            "with the escape a well-supported fragment survives"
        );
    }

    /// `--polish-subchain` fixtures: one transcript as GTF lines (1-based inclusive exons, `c`/`G` defaults).
    fn sc_gtf(
        tid: &str,
        gene: &str,
        strand: &str,
        reads: u64,
        exons: &[(i64, i64)],
    ) -> Vec<String> {
        let at = format!("gene_id \"{gene}\"; transcript_id \"{tid}\";");
        let mut v = vec![format!(
            "c\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at} reads \"{reads}\"; matched_reads \"0\";",
            exons[0].0,
            exons[exons.len() - 1].1
        )];
        for (k, (s, e)) in exons.iter().enumerate() {
            v.push(format!(
                "c\trustle\texon\t{s}\t{e}\t.\t{strand}\t.\t{at} exon_number \"{}\";",
                k + 1
            ));
        }
        v
    }
    /// X: 4 exons 101-200 / 301-400 / 501-600 / 701-800 (introns 201-300, 401-500, 601-700), 10 reads.
    const SC_X: [(i64, i64); 4] = [(101, 200), (301, 400), (501, 600), (701, 800)];
    fn sc_flags(l: &[String]) -> Vec<(String, String, String)> {
        subchain_flags(l)
            .0
            .into_iter()
            .map(|(y, (x, m))| (y, x, m.to_string()))
            .collect()
    }
    fn sc_one(y: &str, x: &str, m: &str) -> Vec<(String, String, String)> {
        vec![(y.to_string(), x.to_string(), m.to_string())]
    }

    #[test]
    fn subchain_needs_a_contiguous_block_of_exact_junctions() {
        // X's last two junctions, ends inside X's exons 2 and 4: a contiguous block lacking X's first junction
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf(
            "Y",
            "G",
            "+",
            4,
            &[(350, 400), (501, 600), (701, 750)],
        ));
        assert_eq!(sc_flags(&l), sc_one("Y", "X", "5p"));
        assert_eq!(subchain_flags(&l).1, 2, "two multi-exon transcripts");
        // junctions 1 and 3 of X with junction 2 skipped over (a retained intron): not a contiguous block
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf(
            "Y",
            "G",
            "+",
            4,
            &[(150, 200), (301, 600), (701, 750)],
        ));
        assert!(sc_flags(&l).is_empty());
        // one junction 1 bp off X's (donor 401 instead of 400): no exact match, not flagged
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf("Y", "G", "+", 4, &[(350, 401), (501, 600)]));
        assert!(sc_flags(&l).is_empty());
    }

    #[test]
    fn subchain_end_tolerance_is_10_bp_at_both_ends() {
        // Y = X's intron 2 alone; X's exon 2 starts at 301 and exon 3 ends at 600
        for (start, end, hit) in [
            (291, 600, true),
            (290, 600, false),
            (301, 610, true),
            (301, 611, false),
            (291, 610, true),
        ] {
            let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
            l.extend(sc_gtf("Y", "G", "+", 4, &[(start, 400), (501, end)]));
            assert_eq!(!sc_flags(&l).is_empty(), hit, "Y {start}-{end}");
        }
    }

    #[test]
    fn subchain_needs_the_container_to_carry_half_the_reads() {
        for (rx, ry, hit) in [
            (5, 10, true),
            (5, 11, false),
            (0, 0, true),
            (0, 1, false),
            (6, 11, true),
        ] {
            let mut l = sc_gtf("X", "G", "+", rx, &SC_X);
            l.extend(sc_gtf("Y", "G", "+", ry, &[(301, 400), (501, 600)]));
            assert_eq!(
                !sc_flags(&l).is_empty(),
                hit,
                "reads(x) {rx}, reads(y) {ry}"
            );
        }
    }

    #[test]
    fn subchain_missing_ends_are_named_in_transcript_orientation() {
        // genomic prefix of X (lacks X's right end) and suffix (lacks its left end), and an internal block
        let cases = [
            (vec![(101, 200), (301, 400), (501, 600)], "3p", "5p"),
            (vec![(301, 400), (501, 600), (701, 800)], "5p", "3p"),
            (vec![(301, 400), (501, 600)], "both", "both"),
        ];
        for (y, plus, minus) in cases {
            for (strand, want) in [("+", plus), ("-", minus)] {
                let mut l = sc_gtf("X", "G", strand, 10, &SC_X);
                l.extend(sc_gtf("Y", "G", strand, 4, &y));
                assert_eq!(sc_flags(&l), sc_one("Y", "X", want), "{strand} {y:?}");
            }
        }
    }

    #[test]
    fn subchain_names_the_best_supported_container_ties_to_the_first_id() {
        // three containers of Y (X's intron 2); B has the most reads
        let base = |ra: u64, rb: u64, rc: u64| {
            let mut l = sc_gtf("C", "G", "+", rc, &SC_X);
            l.extend(sc_gtf(
                "A",
                "G",
                "+",
                ra,
                &[(101, 200), (301, 400), (501, 600)],
            ));
            l.extend(sc_gtf(
                "B",
                "G",
                "+",
                rb,
                &[(301, 400), (501, 600), (701, 800)],
            ));
            l.extend(sc_gtf("Y", "G", "+", 4, &[(301, 400), (501, 600)]));
            l
        };
        let y_of = |l: &[String]| {
            sc_flags(l)
                .into_iter()
                .find(|f| f.0 == "Y")
                .map(|f| (f.1, f.2))
        };
        // B (Y lacks its right junction) beats C (both ends) and A (its left junction) on reads
        assert_eq!(
            y_of(&base(5, 9, 7)),
            Some(("B".to_string(), "3p".to_string()))
        );
        // equal reads: the first transcript_id in byte order (A before B before C), whatever the line order
        assert_eq!(
            y_of(&base(9, 9, 9)),
            Some(("A".to_string(), "5p".to_string()))
        );
        assert_eq!(
            y_of(&base(8, 9, 9)),
            Some(("B".to_string(), "3p".to_string()))
        );
        // a container below half of Y's reads is not a candidate, however long
        assert_eq!(
            y_of(&base(1, 1, 2)),
            Some(("C".to_string(), "both".to_string()))
        );
        // A and B are themselves sub-chains of C, and still name containers of Y: every flag is decided on the
        // input set
        let f = sc_flags(&base(9, 9, 9));
        assert_eq!(
            f.iter().map(|x| x.0.as_str()).collect::<Vec<_>>(),
            vec!["A", "B", "Y"]
        );
    }

    #[test]
    fn subchain_never_flags_mono_exon_maximal_or_other_locus_transcripts() {
        // a single exon inside X's exon, and a chain equal to X's (not strictly shorter): neither is flagged, and
        // X, the maximal element, never is
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf("MONO", "G", "+", 1, &[(310, 390)]));
        l.extend(sc_gtf("TWIN", "G", "+", 1, &SC_X));
        assert!(sc_flags(&l).is_empty());
        // the same sub-chain under another gene_id, on the other strand, or on another contig
        let y = [(301, 400), (501, 600)];
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf("OTHERGENE", "H", "+", 4, &y));
        l.extend(sc_gtf("OTHERSTRAND", "G", "-", 4, &y));
        l.extend(
            sc_gtf("OTHERCONTIG", "G", "+", 4, &y)
                .into_iter()
                .map(|s| s.replacen("c\t", "d\t", 1)),
        );
        assert!(sc_flags(&l).is_empty());
    }

    #[test]
    fn subchain_reads_attribute_is_matched_at_an_attribute_boundary() {
        assert_eq!(
            gtf_attr_digits("gene_id \"g\"; matched_reads \"7\"; reads \"3\";", "reads"),
            Some(3)
        );
        assert_eq!(gtf_attr_digits("reads \"12\"; x \"1\";", "reads"), Some(12));
        assert_eq!(
            gtf_attr_digits("gene_id \"g\"; matched_reads \"7\";", "reads"),
            None
        );
        assert_eq!(
            gtf_attr_digits("gene_id \"g\"; reads \"1.5\"; reads \"2\";", "reads"),
            Some(2)
        );
    }

    /// Register 1635: StringTie's `mark_if_nascent` (rlink.cpp, -N). A transcript is a nascent of a better-supported one
    /// with more exons on its strand when its introns are that one's first introns from the 5' end, it starts no later
    /// than the end of that one's first exon, and it runs past the next exon's end into the following intron.
    #[test]
    fn nascent_follows_the_first_introns_then_runs_into_the_next_intron() {
        let mut l = sc_gtf("X", "G", "+", 10, &SC_X);
        l.extend(sc_gtf("P1", "G", "+", 2, &[(101, 200), (301, 450)])); // into intron 2: nascent
        l.extend(sc_gtf("P0", "G", "+", 2, &[(120, 250)])); // single exon into intron 1: nascent
        l.extend(sc_gtf("FRAG", "G", "+", 2, &[(101, 200), (301, 390)])); // ends inside the exon: a fragment, not nascent
        l.extend(sc_gtf("HI", "G", "+", 99, &[(101, 200), (301, 460)])); // better supported than X: not its nascent
        l.extend(sc_gtf("M", "H", "-", 10, &SC_X));
        l.extend(sc_gtf("Q", "H", "-", 2, &[(450, 600), (701, 800)])); // '-': 5' is the right end; into intron 2: nascent
        l.extend(sc_gtf("NOTQ", "H", "-", 2, &[(101, 200), (301, 450)])); // the 3' side of a '-' transcript: not nascent
        let flags = nascent_flags(&l);
        let got: Vec<(&str, &str)> = flags.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
        assert_eq!(got, [("P0", "HI"), ("P1", "X"), ("Q", "M")]); // P0: the best-supported parent
        let mut t = l.clone();
        nascent_apply(&mut t, &flags, false);
        assert_eq!(t.len(), l.len());
        assert!(t.iter().any(|x| x.contains("transcript_id \"P1\"") && x.ends_with(" nascent_of \"X\";")));
        let mut d = l.clone();
        nascent_apply(&mut d, &flags, true);
        assert!(!d.iter().any(|x| x.contains("\"P0\"") || x.contains("\"P1\"") || x.contains("\"Q\"")));
        assert_eq!(d.len(), l.len() - 2 - 3 - 3);
    }

    #[test]
    fn subchain_tag_appends_and_drop_removes_only_the_flagged() {
        let base = || {
            let mut l = sc_gtf("X", "G", "-", 10, &SC_X);
            l.extend(sc_gtf("Y", "G", "-", 4, &[(101, 200), (301, 400)]));
            l.extend(sc_gtf("Z", "H", "+", 1, &[(9001, 9100), (9201, 9300)]));
            l
        };
        let l0 = base();
        let (flags, _) = subchain_flags(&l0);
        let mut t = l0.clone();
        subchain_tag(&mut t, &flags);
        for (a, b) in l0.iter().zip(t.iter()) {
            if a.contains("\ttranscript\t") && a.contains("transcript_id \"Y\"") {
                assert_eq!(
                    *b,
                    format!("{a} subchain_of \"X\"; subchain_missing \"5p\";")
                );
            } else {
                assert_eq!(a, b);
            }
        }
        let mut d = l0.clone();
        subchain_drop(&mut d, &flags);
        let kept: Vec<String> = l0
            .iter()
            .filter(|x| !x.contains("transcript_id \"Y\""))
            .cloned()
            .collect();
        assert_eq!(d, kept);
        assert_eq!(d.len(), l0.len() - 3);
    }

    // ------------------------------------------------------------------------------------------ --polish-tss
    use rustle::denovo_assemble::TssEvidence;

    /// A fixed null (tests: hand-computable): hazard `h`, Poisson (a = 0), r(-2) = `r_m2` (1 elsewhere), and the
    /// internal-exon-body cap background `bg` = (capped, all).
    fn tss_null(h: f64, r_m2: f64, bg: (u64, u64)) -> TssNull {
        let mut r = vec![1.0; TSS_W];
        r[(TSS_TOL - 2) as usize] = r_m2;
        TssNull {
            h,
            a: 0.0,
            r,
            bg_capped: bg.0,
            bg_n: bg.1,
        }
    }
    /// `k` primary reads on contig `c` (distinct 3' ends, so none deduplicates): 5' end `five` and 3' end `three`
    /// (1-based genomic; on `-` the 5' end is the right end), introns 1-based inclusive intronic bases.
    fn tss_push(
        ev: &mut TssEvidence,
        minus: bool,
        five: i64,
        three: i64,
        introns_1b: &[(i64, i64)],
        k: usize,
        capped: bool,
    ) {
        let introns: Vec<(u64, u64)> = introns_1b
            .iter()
            .map(|&(a, b)| ((a - 1) as u64, b as u64))
            .collect();
        for i in 0..k as i64 {
            if minus {
                ev.push(
                    "c",
                    true,
                    (three - 1 - i) as u64,
                    five as u64,
                    &introns,
                    capped,
                );
            } else {
                ev.push(
                    "c",
                    false,
                    (five - 1) as u64,
                    (three + i) as u64,
                    &introns,
                    capped,
                );
            }
        }
    }
    fn tss_recs(ev: &TssEvidence) -> Vec<rustle::denovo_assemble::TssRead> {
        ev.by_chrom.get("c").cloned().unwrap_or_default()
    }
    /// The driver's polish (full, fraction 0.02, shadow, quantile 0.82, ISM 0.7, retained 10) on `l`.
    fn tss_polish(l: &[String]) -> (DetHashSet<String>, DetHashMap<String, &'static str>) {
        let (d, s, _) = polish_drop_set(
            l, "full", 0.82, 0.02, true, false, false, 0.7, false, 0, false, 0, 10.0,
        );
        (d, s)
    }
    /// Case-A fixture, `+`: X = 101-200 / 1001-1100 / 1201-1300 (10 reads), Y = 501-1100 / 1201-1300 (2 reads, dropped
    /// by the ISM against X); X's 10 reads start at 101 (capped as given).
    const TSS_X: [(i64, i64); 3] = [(101, 200), (1001, 1100), (1201, 1300)];
    const TSS_Y: [(i64, i64); 2] = [(501, 1100), (1201, 1300)];
    fn tss_fixture_a(x_capped: bool) -> (Vec<String>, TssEvidence) {
        let mut l = sc_gtf("X", "G", "+", 10, &TSS_X);
        l.extend(sc_gtf("Y", "G", "+", 2, &TSS_Y));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            1300,
            &[(201, 1000), (1101, 1200)],
            10,
            x_capped,
        );
        (l, ev)
    }
    /// `--polish-ism-end-peak` (register 1840): a 5'-internal contained chain is confirmed by >= N own starts in one 21 bp
    /// window holding half of its reads, a 3'-internal one by a PAS-proven cluster of its own ends; the sub-chain collapse
    /// then keeps it, and without the set the output is the plain polish.
    #[test]
    fn ism_ratio_3p_spares_only_the_chain_that_ends_early() {
        let tx = |id: &str, strand: &str, reads: u64, ex: &[(i64, i64)]| -> Vec<String> {
            let a = format!("gene_id \"g\"; transcript_id \"{id}\"; reads \"{reads}\";");
            let mut v = vec![format!("c\tr\ttranscript\t{}\t{}\t.\t{strand}\t.\t{a}", ex[0].0, ex[ex.len() - 1].1)];
            v.extend(ex.iter().map(|e| format!("c\tr\texon\t{}\t{}\t.\t{strand}\t.\t{a}", e.0, e.1)));
            v
        };
        let e = [(100, 200), (300, 400), (500, 600), (700, 800)];
        for (strand, early, cut5) in [("+", &e[0..3], &e[1..4]), ("-", &e[1..4], &e[0..3])] {
            let mut l = tx("long", strand, 100, &e);
            l.extend(tx("early", strand, 2, early)); // shares the 5' side, ends early
            l.extend(tx("cut5", strand, 2, cut5)); // 5'-cut
            l.extend(tx("mid", strand, 2, &e[1..3])); // a piece from the middle
            let run = |r3: f64| {
                polish_drop_set_with(&l, "full", 0.0, 0.0, false, false, false, 0.3, false, 0, false, 0, 0.0, 0.0, r3, false).0
            };
            let off = run(-1.0);
            assert!(off.contains("early") && off.contains("cut5") && off.contains("mid"), "{strand}: off drops all three");
            let on = run(0.0);
            assert!(!on.contains("early"), "{strand}: the early-ending chain is spared");
            assert!(on.contains("cut5") && on.contains("mid"), "{strand}: 5'-cut and middle pieces are still dropped");
            assert!(run(0.1).contains("early"), "{strand}: 2 reads < 0.1 x 100");
        }
    }

    /// The proof WITHOUT the no-cap gate (the mechanics tests run on uncapped fixtures; the gate has its own test).
    fn tss_run(l: &[String], ev: &TssEvidence, mode: &str, null: TssNull) -> TssOutcome {
        let (d, s) = tss_polish(l);
        tss_prove_with("c", l, &d, &s, &tss_recs(ev), mode, Some(null))
    }

    #[test]
    fn tss_nb_tail_is_the_poisson_tail_at_zero_dispersion_and_matches_the_pmf_sum() {
        // P(X >= 3 | mu = 1) = 1 - 2.5/e
        let want = 1.0 - 2.5 / std::f64::consts::E;
        assert!(
            (tss_nb_sf(3, 1.0, 0.0) - want).abs() < 1e-12,
            "{}",
            tss_nb_sf(3, 1.0, 0.0)
        );
        assert!(
            (tss_nb_sf(3, 1.0, 1e-9) - want).abs() < 1e-7,
            "a -> 0 is the Poisson limit"
        );
        assert_eq!(tss_nb_sf(0, 1.0, 1.0), 1.0);
        // NB(mu = 0.5, a = 1.15): 1 - sum_{k<4} pmf(k)
        let (mu, a) = (0.5f64, 1.15f64);
        let r = 1.0 / a;
        let q = mu / (r + mu);
        let pmf = |k: u64| {
            (tss_ln_gamma(k as f64 + r) - tss_ln_gamma(r) - tss_ln_gamma(k as f64 + 1.0)
                + r * (r / (r + mu)).ln()
                + k as f64 * q.ln())
            .exp()
        };
        let want = 1.0 - (0..4).map(pmf).sum::<f64>();
        assert!(
            (tss_nb_sf(4, mu, a) - want).abs() < 1e-12 * want.max(1e-300) + 1e-15,
            "{} vs {want}",
            tss_nb_sf(4, mu, a)
        );
        // deep tail, relative accuracy
        let tail: f64 = (30..200).map(pmf).sum();
        assert!(((tss_nb_sf(30, mu, a) - tail) / tail).abs() < 1e-9);
        // binomial halves: P(Bin(10,1/2) >= 8) = P(Bin(10,1/2) <= 2) = 56/1024
        assert!((tss_binom_half_sf(8, 10) - 56.0 / 1024.0).abs() < 1e-13);
        assert!((tss_binom_half_cdf(2, 10) - 56.0 / 1024.0).abs() < 1e-13);
        assert_eq!(tss_binom_half_sf(0, 0), 1.0);
        assert_eq!(tss_binom_half_cdf(0, 0), 1.0);
    }

    /// `--polish-tss-end median` (register 1487): the first exon's start of each block, (transcript line start, exon start).
    fn tss_end_starts(l: &[String], tid: &str, minus: bool) -> (i64, i64) {
        let mut tx = 0i64;
        let mut ex: Vec<i64> = Vec::new();
        for line in l {
            let f: Vec<&str> = line.split('\t').collect();
            if !f[8].contains(&format!("transcript_id \"{tid}\";")) {
                continue;
            }
            let v: i64 = if minus { f[4].parse().unwrap() } else { f[3].parse().unwrap() };
            if f[2] == "transcript" {
                tx = v;
            } else {
                ex.push(v);
            }
        }
        (tx, if minus { *ex.iter().max().unwrap() } else { *ex.iter().min().unwrap() })
    }
    #[test]
    fn tss_end_median_moves_the_start_to_the_lower_median_of_exact_chain_starts_plus() {
        let l = sc_gtf("X", "G", "+", 5, &TSS_X);
        let mut ev = TssEvidence::default();
        let introns = [(201, 1000), (1101, 1200)];
        tss_push(&mut ev, false, 101, 1300, &introns, 1, false);
        tss_push(&mut ev, false, 150, 1290, &introns, 2, false);
        tss_push(&mut ev, false, 170, 1280, &introns, 2, false);
        // a read with another chain starting at 120 must not count
        tss_push(&mut ev, false, 120, 1300, &[(201, 1000)], 3, false);
        let (out, moved) = tss_end_median(&l, &tss_recs(&ev), &DetHashSet::default());
        assert_eq!(moved, 1);
        assert_eq!(tss_end_starts(&out, "X", false), (150, 150));
        // nothing but the 5' end changes
        assert_eq!(out.len(), l.len());
        assert_eq!(out[2], l[2]);
        assert_eq!(out[3], l[3]);
    }
    #[test]
    fn an_as_tie_is_never_zero_vs_zero() {
        let ev = |best, second| super::AsEvidence { best, second: Some(second), best_per_base: 0.0, second_per_base: None, best_ms: 0, second_ms: None, has_primary: true };
        assert!(super::as_tied(&ev(500, 500), 1.0));
        assert!(!super::as_tied(&ev(0, 0), 1.0), "no AS tags (both 0) is not a tie");
        assert!(super::as_tied(&ev(-39, -39), 1.0), "a negative AS ties at ratio 1");
        assert!(super::as_tied(&ev(-39, -39), 0.98) && super::as_tied(&ev(-100, -102), 0.98), "a wider window keeps them");
        assert!(!super::as_tied(&ev(-100, -103), 0.98) && !super::as_tied(&ev(500, 489), 0.98));
    }
    #[test]
    fn write_or_remove_replaces_or_deletes_a_side_table() {
        let d = std::env::temp_dir().join(format!("wor_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("x.bridges.tsv").to_string_lossy().into_owned();
        super::write_or_remove(&p, Some("new\n")).unwrap();
        assert_eq!(std::fs::read_to_string(&p).unwrap(), "new\n");
        super::write_or_remove(&p, None).unwrap();
        assert!(!std::path::Path::new(&p).exists());
        super::write_or_remove(&p, None).unwrap(); // absent already: fine
        std::fs::remove_dir_all(&d).unwrap();
    }
    #[test]
    fn tss_end_median_orients_minus_strand_starts() {
        let l = sc_gtf("X", "G", "-", 5, &TSS_X);
        let mut ev = TssEvidence::default();
        let introns = [(201, 1000), (1101, 1200)];
        // 5' end on `-` is the right end: starts 1300 (1), 1250 (2), 1230 (2) -> lower median in oriented terms = 1250
        tss_push(&mut ev, true, 1300, 101, &introns, 1, false);
        tss_push(&mut ev, true, 1250, 110, &introns, 2, false);
        tss_push(&mut ev, true, 1230, 120, &introns, 2, false);
        let (out, moved) = tss_end_median(&l, &tss_recs(&ev), &DetHashSet::default());
        assert_eq!(moved, 1);
        assert_eq!(tss_end_starts(&out, "X", true), (1250, 1250));
    }
    #[test]
    fn tss_end_median_needs_two_own_starts_and_spares_skipped_transcripts() {
        let l = sc_gtf("X", "G", "+", 5, &TSS_X);
        let introns = [(201, 1000), (1101, 1200)];
        let mut one = TssEvidence::default();
        tss_push(&mut one, false, 150, 1300, &introns, 1, false);
        let (out, moved) = tss_end_median(&l, &tss_recs(&one), &DetHashSet::default());
        assert_eq!((moved, out.clone()), (0, l.clone()));
        let mut ev = TssEvidence::default();
        tss_push(&mut ev, false, 150, 1300, &introns, 3, false);
        let skip: DetHashSet<String> = ["X".to_string()].into_iter().collect();
        let (out, moved) = tss_end_median(&l, &tss_recs(&ev), &skip);
        assert_eq!((moved, out), (0, l.clone()));
        // a start outside the first exon (downstream of the first donor) is not an own start
        let mut far = TssEvidence::default();
        tss_push(&mut far, false, 1050, 1300, &[(1101, 1200)], 3, false);
        let (out, moved) = tss_end_median(&l, &tss_recs(&far), &DetHashSet::default());
        assert_eq!((moved, out.clone()), (0, l.clone()));
        // exact-chain starts upstream of the first exon are not inside it either (the end never leaves its exon)
        let mut up = TssEvidence::default();
        tss_push(&mut up, false, 50, 1300, &introns, 1, false);
        tss_push(&mut up, false, 60, 1300, &introns, 2, false);
        let (out, moved) = tss_end_median(&l, &tss_recs(&up), &DetHashSet::default());
        assert_eq!((moved, out), (0, l));
    }
    #[test]
    fn tss_evidence_deduplicates_orients_and_reads_the_cap_clip() {
        use noodles_sam::alignment::record::cigar::{op::Kind as K, Op};
        use noodles_sam::alignment::record::Flags;
        let mut ev = TssEvidence::default();
        ev.push("c", false, 99, 1300, &[(200, 1000)], true);
        ev.push("c", false, 99, 1300, &[(200, 1000)], false); // same key: counted once, the first record's cap wins
        ev.push("c", true, 99, 1300, &[(200, 1000)], false); // the other strand is another key
        let r = &ev.by_chrom["c"];
        assert_eq!(r.len(), 2);
        assert_eq!(
            (r[0].o5, r[0].capped, r[0].oin.clone()),
            (100, true, vec![(201, 1000)])
        );
        assert_eq!(
            (r[1].o5, r[1].oin.clone()),
            (-1300, vec![(-1000, -201)]),
            "- : o5 = -end, introns mirrored"
        );
        assert_eq!(
            (r[0].o3, r[1].o3),
            (1300, -100),
            "o3 = end on +, -(start + 1) on - (1-based, oriented)"
        );
        let mut other = TssEvidence::default();
        other.push("c", false, 99, 1300, &[(200, 1000)], false);
        other.push("c", false, 50, 1300, &[(200, 1000)], false);
        ev.absorb(other);
        assert_eq!(ev.len(), 3, "absorb skips a key already held");
        // admission: primary spliced only
        let exons = [(99u64, 200u64), (1000, 1300)];
        let ops = [
            Op::new(K::SoftClip, 1),
            Op::new(K::Match, 101),
            Op::new(K::Skip, 800),
            Op::new(K::Match, 300),
        ];
        let seq = |_: usize| Some(b'G');
        let mut ev = TssEvidence::default();
        ev.push_alignment("c", Flags::SECONDARY, 99, &exons, &ops, 402, seq);
        ev.push_alignment("c", Flags::SUPPLEMENTARY, 99, &exons, &ops, 402, seq);
        ev.push_alignment("c", Flags::QC_FAIL, 99, &exons, &ops, 402, seq);
        ev.push_alignment("c", Flags::empty(), 99, &exons[..1], &ops, 402, seq);
        assert!(
            ev.is_empty(),
            "secondary / supplementary / QC-fail / unspliced never enter"
        );
        ev.push_alignment("c", Flags::empty(), 99, &exons, &ops, 402, seq);
        assert_eq!(ev.len(), 1);
        assert!(ev.by_chrom["c"][0].capped);
        // the cap clip: 1-3 soft-clipped G at the read's 5' end (reverse: trailing C in SEQ)
        let g = |_: usize| Some(b'G');
        let c = |_: usize| Some(b'C');
        let s3 = [Op::new(K::SoftClip, 3), Op::new(K::Match, 10)];
        let s4 = [Op::new(K::SoftClip, 4), Op::new(K::Match, 10)];
        let h2 = [Op::new(K::HardClip, 2), Op::new(K::Match, 10)];
        let m = [Op::new(K::Match, 10), Op::new(K::SoftClip, 2)];
        assert!(tss_cap_clip_t(&s3, false, 13, g));
        assert!(
            !tss_cap_clip_t(&s4, false, 14, g),
            "4 bp is not the signature"
        );
        assert!(
            !tss_cap_clip_t(&h2, false, 10, g),
            "a hard clip has no bases"
        );
        assert!(
            !tss_cap_clip_t(&s3, false, 13, |i| Some(if i == 1 { b'A' } else { b'G' })),
            "G only"
        );
        assert!(
            !tss_cap_clip_t(&m, false, 12, g),
            "a forward read's 5' end is its first op"
        );
        assert!(
            tss_cap_clip_t(&m, true, 12, c),
            "reverse: the trailing clip, C in SEQ = G in the read"
        );
        assert!(!tss_cap_clip_t(&m, true, 12, g));
    }
    fn tss_cap_clip_t(
        ops: &[noodles_sam::alignment::record::cigar::Op],
        rev: bool,
        n: usize,
        b: impl Fn(usize) -> Option<u8>,
    ) -> bool {
        rustle::denovo_assemble::tss_cap_clip(ops, rev, n, b)
    }

    #[test]
    fn tss_profile_and_null_fit() {
        // N(t) = starts <= t (also those before lo) + link acceptors <= t
        let p = tss_profile(&[(5, false), (12, true), (12, false)], &[11, 30], 10, 14);
        assert_eq!(p.n, vec![0, 0, 2, 0, 0]);
        assert_eq!(p.cap, vec![0, 0, 1, 0, 0]);
        assert_eq!(p.at, vec![1, 2, 4, 4, 4]);
        // uniform starts over two internal exons -> a floored at 0; clumped starts -> a > 0
        let fit = |clump: bool| -> TssNull {
            let mut l = sc_gtf(
                "T",
                "G",
                "+",
                10,
                &[(101, 200), (301, 700), (801, 1200), (1301, 1400)],
            );
            l.extend(sc_gtf("U", "G", "+", 10, &[(2101, 2200), (2301, 2400)]));
            let mut ev = TssEvidence::default();
            for (a, b, js) in [
                (301i64, 700i64, vec![(701i64, 800i64), (1201, 1300)]),
                (801, 1200, vec![(1201, 1300)]),
            ] {
                // 1000 molecules cross both exons, so the at-risk count is nearly flat and uniform starts ARE a
                // constant hazard
                tss_push(
                    &mut ev,
                    false,
                    101,
                    1400,
                    &[(201, 300), (701, 800), (1201, 1300)],
                    1000,
                    false,
                );
                let mut t = a;
                while t <= b {
                    let k = if clump && (t - a) % 84 == 0 {
                        8
                    } else if clump {
                        0
                    } else {
                        1
                    };
                    tss_push(&mut ev, false, t, 1400, &js, k, false);
                    t += if clump { 1 } else { 4 };
                }
            }
            let txs = tss_parse(&l);
            let base: Vec<&TssTx> = txs.values().filter(|t| !t.ochain.is_empty()).collect();
            tss_fit_null(&base, &tss_index(&tss_recs(&ev))).expect("fitted")
        };
        let u = fit(false);
        assert!(u.h > 0.0 && u.a == 0.0, "uniform: h {} a {}", u.h, u.a);
        let c = fit(true);
        assert!(c.a > 0.0, "clumped: a {}", c.a);
        assert!(u.r.iter().all(|&x| x >= 1.0));
        // the stratum: rho = the largest r(t - c) over acceptors within TOL, else 1
        let n = tss_null(0.5, 100.0, (0, 0));
        let ce = tss_cum_expect(&n, 0, &[1, 1, 1, 1], &[3, 40]);
        assert_eq!(
            ce,
            vec![0.0, 0.5, 50.5, 51.0, 51.5],
            "t = 1 is d = -2 from the acceptor at 3"
        );
    }

    #[test]
    fn tss_case_a_proof_boundary_mode_scope_and_strand_mirror() {
        // h = 0.01, |C| = 1: a spike of 2 starts at 700 (in X's intron) proves Y, 1 start does not
        for (k, proven) in [(1usize, false), (2, true)] {
            let (l, mut ev) = tss_fixture_a(false);
            tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], k, false);
            let o = tss_run(&l, &ev, "rescue", tss_null(0.01, 1.0, (0, 100)));
            assert_eq!(o.stats.candidates, 1);
            assert_eq!(o.rescued.contains_key("Y"), proven, "k = {k}");
            assert_eq!(o.protect.contains("Y"), proven);
            if proven {
                assert_eq!(
                    o.rescued["Y"],
                    ("ism", 700),
                    "rescued at the ISM, 5' end = the window's mode"
                );
            }
        }
        // a larger candidate family turns the pass into a fail: p*29 = 5.723e-3, x8 < 0.05, x9 > 0.05
        for (extra, proven) in [(7usize, true), (8, false)] {
            let (mut l, mut ev) = tss_fixture_a(false);
            tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 2, false);
            for i in 0..extra {
                let g = format!("G{i}");
                l.extend(sc_gtf(
                    &format!("X{i}"),
                    &g,
                    "+",
                    10,
                    &[(5101, 5200), (5301, 5400), (5501, 5600)],
                ));
                l.extend(sc_gtf(
                    &format!("Y{i}"),
                    &g,
                    "+",
                    1,
                    &[(5351, 5400), (5501, 5600)],
                ));
            }
            let o = tss_run(&l, &ev, "rescue", tss_null(0.01, 1.0, (0, 100)));
            assert_eq!(o.stats.candidates, 1 + extra);
            assert_eq!(o.rescued.contains_key("Y"), proven, "|C| = {}", 1 + extra);
        }
        // the emitted 5' end is the mode of the proven window, not the outermost single read (at 501)
        let (l, mut ev) = tss_fixture_a(false);
        tss_push(&mut ev, false, 501, 1300, &[(1101, 1200)], 1, false);
        tss_push(&mut ev, false, 690, 1250, &[(1101, 1200)], 1, false);
        tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 3, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(o.rescued["Y"], ("ism", 700));
        let (d, _) = tss_polish(&l);
        let (on, off, twins) = tss_emit(&l, &d, &o);
        assert!(twins.is_empty());
        assert!(on
            .iter()
            .any(|x| x.starts_with("c\trustle\ttranscript\t700\t1300\t") && x.contains("\"Y\"")));
        assert!(on
            .iter()
            .any(|x| x.starts_with("c\trustle\texon\t700\t1100\t") && x.contains("\"Y\"")));
        assert!(!off.iter().any(|x| x.contains("\"Y\"")), "off drops Y");
        // F4: the 5' end is a mode among Y's OWN reads. A pile of another chain's reads (first junction J1, then a
        // junction Y lacks) at 690 outnumbers Y's own 2 starts at 695 in the proven window [675, 695]: the end is 695
        let (l, mut ev) = tss_fixture_a(false);
        tss_push(
            &mut ev,
            false,
            690,
            1500,
            &[(1101, 1200), (1301, 1400)],
            4,
            false,
        );
        tss_push(&mut ev, false, 695, 1300, &[(1101, 1200)], 2, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(
            o.rescued["Y"],
            ("ism", 695),
            "own reads, not the window's overall mode (690)"
        );
        assert_eq!(o.stats.proven_no_own_start, 0);
        // no own start in the proven window: the window proves another chain's TSS, not Y's -> Y stays dropped
        let (l, mut ev) = tss_fixture_a(false);
        tss_push(
            &mut ev,
            false,
            690,
            1500,
            &[(1101, 1200), (1301, 1400)],
            4,
            false,
        );
        tss_push(&mut ev, false, 900, 1300, &[(1101, 1200)], 1, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert!(!o.rescued.contains_key("Y") && !o.protect.contains("Y"));
        assert_eq!(o.stats.proven_no_own_start, 1);
        // no own read at all: not protected, not rescued
        let (l, mut ev) = tss_fixture_a(false);
        tss_push(
            &mut ev,
            false,
            690,
            1500,
            &[(1101, 1200), (1301, 1400)],
            4,
            false,
        );
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert!(!o.rescued.contains_key("Y") && !o.protect.contains("Y"));
        assert_eq!(o.stats.proven_no_own_start, 1);
        // scope: a proven window inside X's upstream exon (Y's first exon spans X's intron) is out of scope
        let mut l = sc_gtf("X", "G", "+", 10, &TSS_X);
        l.extend(sc_gtf("Y", "G", "+", 2, &[(151, 1100), (1201, 1300)]));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            1300,
            &[(201, 1000), (1101, 1200)],
            10,
            false,
        );
        tss_push(&mut ev, false, 160, 1300, &[(1101, 1200)], 3, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!((o.stats.proven, o.stats.in_scope), (1, 0));
        assert!(o.rescued.is_empty() && o.protect.is_empty());
        // the `-` strand mirror (p -> 3001 - p) takes the same decision and moves the genomic END
        let mut l = sc_gtf(
            "X",
            "G",
            "-",
            10,
            &[(1701, 1800), (1901, 2000), (2801, 2900)],
        );
        l.extend(sc_gtf("Y", "G", "-", 2, &[(1701, 1800), (1901, 2500)]));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            true,
            2900,
            1701,
            &[(1801, 1900), (2001, 2800)],
            10,
            false,
        );
        tss_push(&mut ev, true, 2301, 1701, &[(1801, 1900)], 2, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.01, 1.0, (0, 100)));
        assert_eq!(o.rescued.get("Y"), Some(&("ism", -2301)));
        let (d, _) = tss_polish(&l);
        let (on, _, _) = tss_emit(&l, &d, &o);
        assert!(on
            .iter()
            .any(|x| x.starts_with("c\trustle\ttranscript\t1701\t2301\t") && x.contains("\"Y\"")));
        assert!(on
            .iter()
            .any(|x| x.starts_with("c\trustle\texon\t1901\t2301\t") && x.contains("\"Y\"")));
        // truncation at a constant hazard (1000 molecules enter X's exon k, one start every 5 bp) proves nothing
        let mut l = sc_gtf("X", "G", "+", 10, &TSS_X);
        l.extend(sc_gtf("Y", "G", "+", 2, &[(1011, 1100), (1201, 1300)]));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            1300,
            &[(201, 1000), (1101, 1200)],
            1000,
            false,
        );
        for t in (1001..=1100).step_by(5) {
            tss_push(&mut ev, false, t, 1300, &[(1101, 1200)], 1, false);
        }
        let o = tss_run(&l, &ev, "rescue", tss_null(2e-4, 1.0, (0, 100)));
        assert_eq!(
            (o.stats.candidates, o.stats.proven),
            (1, 0),
            "starts at the null's own hazard"
        );
    }

    #[test]
    fn tss_acceptor_stratum_and_cap_requirement() {
        // a pile at x's acceptor - 2 (truncated molecules with the upstream exon soft-clipped): proven under a flat
        // null, not once the stratum r(-2) = 100 applies
        for (r_m2, proven) in [(1.0, true), (100.0, false)] {
            let (l, mut ev) = tss_fixture_a(false);
            tss_push(&mut ev, false, 999, 1300, &[(1101, 1200)], 3, false);
            let o = tss_run(&l, &ev, "rescue", tss_null(0.001, r_m2, (0, 100)));
            assert_eq!(o.rescued.contains_key("Y"), proven, "r(-2) = {r_m2}");
        }
        // cap signal (X's TSS cluster capped, bodies uncapped): an uncapped pile no longer proves, a capped one does;
        // without the signal (X uncapped) the uncapped pile proves (the NB fallback)
        for (x_capped, y_capped, signal, proven) in [
            (true, false, true, false),
            (true, true, true, true),
            (false, false, false, true),
        ] {
            let (l, mut ev) = tss_fixture_a(x_capped);
            tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 3, y_capped);
            let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (5, 100)));
            assert_eq!(o.stats.cap_signal, signal);
            assert_eq!(
                o.rescued.contains_key("Y"),
                proven,
                "x capped {x_capped}, y capped {y_capped}"
            );
        }
        // a background that is itself mostly capped is no cap signal
        let (l, mut ev) = tss_fixture_a(true);
        tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 3, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (90, 100)));
        assert!(!o.stats.cap_signal);
    }

    #[test]
    fn tss_rescue_undoes_only_ism_fraction_and_retained_drops_and_is_monotone() {
        // ISM (Y 2 reads vs X 10), fraction (Y 8 survives the ISM, the locus max is 1000), retained (Z's junction
        // 701-800 lies inside Y's first exon with 100 >= 10 x 8 reads)
        let spike =
            |ev: &mut TssEvidence| tss_push(ev, false, 700, 1300, &[(1101, 1200)], 3, false);
        let (l, mut ev) = tss_fixture_a(false);
        spike(&mut ev);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(o.rescued.get("Y").map(|v| v.0), Some("ism"));
        let mut l = sc_gtf("X", "G", "+", 10, &TSS_X);
        l.extend(sc_gtf("Y", "G", "+", 8, &TSS_Y));
        l.extend(sc_gtf("W", "G", "+", 1000, &[(2001, 2100), (2201, 2300)]));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            1300,
            &[(201, 1000), (1101, 1200)],
            10,
            false,
        );
        spike(&mut ev);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(o.rescued.get("Y").map(|v| v.0), Some("frac"));
        assert!(
            !o.rescued.contains_key("X"),
            "X is not a proven short form: it stays dropped"
        );
        let mut l = sc_gtf("X", "G", "+", 10, &TSS_X);
        l.extend(sc_gtf("Y", "G", "+", 8, &TSS_Y));
        l.extend(sc_gtf("Z", "G", "+", 100, &[(601, 700), (801, 900)]));
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            1300,
            &[(201, 1000), (1101, 1200)],
            10,
            false,
        );
        spike(&mut ev);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(o.rescued.get("Y").map(|v| v.0), Some("ret"));
        // monotone: every `off` line is in the `rescue` output, in order; `tag` and unproven forms change nothing
        let (mut l, mut ev) = tss_fixture_a(false);
        spike(&mut ev);
        l.extend(sc_gtf("M", "H", "+", 1, &[(9001, 9100)])); // a mono-exonic transcript the floor drops
        l.extend(sc_gtf("V", "G", "+", 1, &[(1051, 1100), (1201, 1300)])); // unproven short form: stays dropped
                                                                           // (tag and rescue only: split rewrites the chains it splits, see the split test)
        for mode in ["tag", "rescue"] {
            let (d, _) = tss_polish(&l);
            let o = tss_run(&l, &ev, mode, tss_null(0.001, 1.0, (0, 100)));
            let (on, off, _) = tss_emit(&l, &d, &o);
            let mut it = on.iter();
            assert!(
                off.iter().all(|x| it.any(|y| y == x)),
                "{mode}: off is a subsequence of on"
            );
            assert!(!on
                .iter()
                .any(|x| x.contains("\"V\"") || x.contains("\"M\"")));
            assert_eq!(on.iter().any(|x| x.contains("\"Y\"")), mode != "tag");
        }
        // off is the plain polish, byte for byte
        let (d, _) = tss_polish(&l);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        let (_, off, _) = tss_emit(&l, &d, &o);
        let mut plain = l.clone();
        polish_gtf_lines(
            &mut plain, "full", 0.82, 0.02, true, false, false, 0.7, false, 0, false, 0, 10.0,
        );
        assert_eq!(off, plain);
    }

    #[test]
    fn tss_split_needs_two_clusters_across_a_valley_and_keeps_the_read_sum() {
        let t = [(101i64, 300i64), (401, 500)];
        let run = |second: i64, cap2: bool, signal: bool| -> (TssOutcome, Vec<String>) {
            let mut l = sc_gtf("T", "G", "+", 20, &t);
            let mut ev = TssEvidence::default();
            tss_push(&mut ev, false, 101, 500, &[(301, 400)], 10, signal);
            tss_push(&mut ev, false, second, 480, &[(301, 400)], 10, cap2);
            if signal {
                // another chain whose capped TSS makes capped reads the majority at the run's clusters
                l.extend(sc_gtf("U", "H", "+", 30, &[(5101, 5200), (5301, 5400)]));
                tss_push(&mut ev, false, 5101, 5400, &[(5201, 5300)], 30, true);
            }
            let (d, s) = tss_polish(&l);
            let o = tss_prove_with(
                "c",
                &l,
                &d,
                &s,
                &tss_recs(&ev),
                "split",
                Some(tss_null(0.001, 1.0, (5, 100))),
            );
            let (on, _, _) = tss_emit(&l, &d, &o);
            (o, on)
        };
        let (o, on) = run(201, false, false);
        assert_eq!(
            o.split.get("T"),
            Some(&vec![(101, 10), (201, 10)]),
            "two clusters with a valley"
        );
        assert_eq!(
            o.clusters.get("T").map(|s| s.as_str()),
            Some("101:0/10,201:0/10")
        );
        let t2: Vec<&String> = on
            .iter()
            .filter(|x| x.contains("transcript_id \"T_tss2\";"))
            .collect();
        assert_eq!(t2.len(), 3, "the twin: transcript + 2 exons");
        assert!(
            t2[0].starts_with("c\trustle\ttranscript\t201\t500\t")
                && t2[0].contains("gene_id \"G\"")
                && t2[0].contains("reads \"10\"")
        );
        assert!(t2[1].starts_with("c\trustle\texon\t201\t300\t"));
        let tl = on
            .iter()
            .find(|x| x.contains("transcript_id \"T\";") && x.contains("\ttranscript\t"))
            .unwrap();
        assert!(
            tl.starts_with("c\trustle\ttranscript\t101\t500\t") && tl.contains("reads \"10\""),
            "{tl}"
        );
        // the twin is neither an ISM fragment nor a sub-chain of T (equal chains)
        let (d, _) = tss_polish(&on);
        assert!(!d.contains("T_tss2") && !d.contains("T"));
        assert!(subchain_flags(&on).0.is_empty());
        let a = tss_attr_strings(&o);
        assert_eq!(
            a["T"],
            " tss_clusters \"101:0/10,201:0/10\"; tss_split \"1/2\";"
        );
        assert_eq!(
            a["T_tss2"],
            " tss_clusters \"101:0/10,201:0/10\"; tss_split \"2/2\";"
        );
        // 49 bp apart: no W-window fits between the clusters, so no valley: one cluster, no split
        let (o, _) = run(150, false, false);
        assert!(o.split.is_empty());
        assert_eq!(o.clusters.get("T").map(|s| s.as_str()), Some("101:0/20"));
        // with a cap signal the downstream cluster must be cap-supported
        let (o, _) = run(201, false, true);
        assert!(o.stats.cap_signal && o.split.is_empty());
        let (o, _) = run(201, true, true);
        assert_eq!(o.split.get("T"), Some(&vec![(101, 10), (201, 10)]));
        // split is NOT monotone (tss_review F2): the split chain itself moves its 5' end to its first cluster's mode
        // and its `reads` to the rest; every other off transcript is unchanged and in order
        let (o, _) = run(201, true, true);
        let mut l = sc_gtf("T", "G", "+", 20, &t);
        l.extend(sc_gtf("U", "H", "+", 30, &[(5101, 5200), (5301, 5400)]));
        l.extend(sc_gtf("S", "K", "+", 7, &[(8101, 8200), (8301, 8400)]));
        let (d, _) = tss_polish(&l);
        let mut o2 = TssOutcome::default();
        o2.split.insert("T".to_string(), vec![(111, 10), (201, 10)]);
        let (on, off, twins) = tss_emit(&l, &d, &o2);
        assert_eq!(twins, vec![("T_tss2".to_string(), "T".to_string())]);
        let t_off: Vec<&String> = off
            .iter()
            .filter(|x| x.contains("transcript_id \"T\";"))
            .collect();
        let t_on: Vec<&String> = on
            .iter()
            .filter(|x| x.contains("transcript_id \"T\";"))
            .collect();
        assert_ne!(t_off, t_on, "the split chain is rewritten");
        assert!(
            t_on[0].starts_with("c\trustle\ttranscript\t111\t500\t")
                && t_on[0].contains("reads \"10\"")
        );
        let rest_off: Vec<&String> = off
            .iter()
            .filter(|x| !x.contains("transcript_id \"T\";"))
            .collect();
        let rest_on: Vec<&String> = on
            .iter()
            .filter(|x| {
                !x.contains("transcript_id \"T\";") && !x.contains("transcript_id \"T_tss2\";")
            })
            .collect();
        assert_eq!(
            rest_off, rest_on,
            "every other off transcript unchanged, in order"
        );
        assert!(o.split.contains_key("T"));
        // rescue mode never splits
        let l = sc_gtf("T", "G", "+", 20, &t);
        let mut ev = TssEvidence::default();
        tss_push(&mut ev, false, 101, 500, &[(301, 400)], 10, false);
        tss_push(&mut ev, false, 201, 480, &[(301, 400)], 10, false);
        let (d, s) = tss_polish(&l);
        let o = tss_prove_with(
            "c",
            &l,
            &d,
            &s,
            &tss_recs(&ev),
            "rescue",
            Some(tss_null(0.001, 1.0, (0, 100))),
        );
        assert!(o.split.is_empty() && o.clusters.contains_key("T"));
    }

    #[test]
    fn tss_no_cap_signal_gate_makes_rescue_and_split_exactly_tag() {
        // tss_review F1 (tss_critique A2 / B1): the proof would rescue Y (uncapped spike, NB fallback) and split T,
        // but the library has no cap signal, so rescue and split do nothing: the outcome is tag's
        let (mut l, mut ev) = tss_fixture_a(false);
        tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 3, false);
        l.extend(sc_gtf("T", "H", "+", 20, &[(3101, 3300), (3401, 3500)]));
        tss_push(&mut ev, false, 3101, 3500, &[(3301, 3400)], 10, false);
        tss_push(&mut ev, false, 3201, 3480, &[(3301, 3400)], 10, false);
        let (d, s) = tss_polish(&l);
        let null = || Some(tss_null(0.001, 1.0, (0, 100)));
        let ungated = tss_prove_with("c", &l, &d, &s, &tss_recs(&ev), "split", null());
        assert!(
            !ungated.stats.cap_signal
                && ungated.rescued.contains_key("Y")
                && ungated.split.contains_key("T")
        );
        let tag = tss_decide_with("c", &l, &d, &s, &tss_recs(&ev), "tag", null());
        for mode in ["rescue", "split"] {
            let o = tss_decide_with("c", &l, &d, &s, &tss_recs(&ev), mode, null());
            assert!(!o.stats.applied, "{mode}");
            assert!(
                o.rescued.is_empty() && o.split.is_empty() && o.protect.is_empty(),
                "{mode}"
            );
            assert_eq!(
                o.clusters, tag.clusters,
                "{mode}: the tag attributes are still written"
            );
            assert_eq!(
                tss_emit(&l, &d, &o).0,
                tss_emit(&l, &d, &tag).0,
                "{mode}: lines = tag's"
            );
            assert_eq!(o.stats.withheld_rescued, 1);
            assert_eq!(o.stats.withheld_split, usize::from(mode == "split"));
            assert_eq!((o.stats.rescued_ism, o.stats.split_chains), (0, 0));
        }
        assert!(tag.stats.applied);
        // with a cap signal (every read capped, a background of 0/100) the same pile acts
        let (mut l, mut ev) = tss_fixture_a(true);
        tss_push(&mut ev, false, 700, 1300, &[(1101, 1200)], 3, true);
        l.extend(sc_gtf("T", "H", "+", 20, &[(3101, 3300), (3401, 3500)]));
        tss_push(&mut ev, false, 3101, 3500, &[(3301, 3400)], 10, true);
        tss_push(&mut ev, false, 3201, 3480, &[(3301, 3400)], 10, true);
        let (d, s) = tss_polish(&l);
        let o = tss_decide_with("c", &l, &d, &s, &tss_recs(&ev), "split", null());
        assert!(o.stats.cap_signal && o.stats.applied);
        assert!(o.rescued.contains_key("Y") && o.split.contains_key("T"));
        assert_eq!((o.stats.withheld_rescued, o.stats.withheld_split), (0, 0));
    }

    #[test]
    fn tss_subchain_is_decided_on_the_final_ends() {
        // tss_review F3: a rescued form whose 5' end moves into X's exon k (own reads at 1005) is an end-compatible
        // sub-chain of X on the FINAL lines (its raw end, 501, lies in X's intron: not compatible)
        let (l, mut ev) = tss_fixture_a(false);
        tss_push(&mut ev, false, 1005, 1300, &[(1101, 1200)], 3, false);
        let o = tss_run(&l, &ev, "rescue", tss_null(0.001, 1.0, (0, 100)));
        assert_eq!(o.rescued["Y"], ("ism", 1005));
        let (d, _) = tss_polish(&l);
        let (on, _, _) = tss_emit(&l, &d, &o);
        assert_eq!(sc_flags(&on), sc_one("Y", "X", "5p"));
        let raw_y: Vec<String> = sc_gtf("X", "G", "+", 10, &TSS_X)
            .into_iter()
            .chain(sc_gtf("Y", "G", "+", 2, &TSS_Y))
            .collect();
        assert!(
            sc_flags(&raw_y).is_empty(),
            "at its raw 5' end Y is not end-compatible"
        );
        // drop spares it (the proven in-scope guard), tag keeps the flag
        let mut f = subchain_flags(&on).0;
        let protect: DetHashSet<String> = o.protect.iter().cloned().collect();
        assert_eq!(tss_subchain_guard(&mut f.clone(), &protect, false), 0);
        assert_eq!(tss_subchain_guard(&mut f, &protect, true), 1);
        assert!(f.is_empty());
    }

    #[test]
    fn tss_subchain_guard_spares_proven_forms_only_under_drop() {
        let mut f: std::collections::BTreeMap<String, (String, &'static str)> =
            std::collections::BTreeMap::new();
        f.insert("Y1".into(), ("X".into(), "5p"));
        f.insert("Y2".into(), ("X".into(), "5p"));
        f.insert("T".into(), ("X".into(), "3p"));
        let protect: DetHashSet<String> = ["Y1".to_string()].into_iter().collect();
        let mut d = f.clone();
        assert_eq!(tss_subchain_guard(&mut d, &protect, true), 1);
        assert_eq!(d.keys().cloned().collect::<Vec<_>>(), vec!["T", "Y2"]);
        let mut t = f.clone();
        assert_eq!(
            tss_subchain_guard(&mut t, &protect, false),
            0,
            "tag is structural"
        );
        assert_eq!(t, f);
    }

    #[test]
    fn tss_off_collects_nothing() {
        let acc = rustle::denovo_assemble::Pass1Acc::new(1, None);
        assert!(acc.tss.is_none(), "Pass1Acc::new leaves the evidence off");
    }

    #[test]
    fn tss_acceptor_stratum_recovers_a_pile_two_bases_upstream_of_the_acceptor() {
        // tss_review F6: r(d) is an estimator, not only a floor. Internal exon 301-700 of T; 1000 molecules enter it at
        // its acceptor 301 (links); truncated ones pile at 299 (d = -2) far above the exon-body hazard
        let l = sc_gtf("T", "G", "+", 10, &[(101, 200), (301, 700), (801, 900)]);
        let mut ev = TssEvidence::default();
        tss_push(
            &mut ev,
            false,
            101,
            900,
            &[(201, 300), (701, 800)],
            1000,
            false,
        );
        tss_push(&mut ev, false, 299, 900, &[(701, 800)], 50, false);
        let mut t = 320;
        while t <= 700 {
            tss_push(&mut ev, false, t, 900, &[(701, 800)], 1, false);
            t += 20;
        }
        let txs = tss_parse(&l);
        let base: Vec<&TssTx> = txs.values().collect();
        let null = tss_fit_null(&base, &tss_index(&tss_recs(&ev))).expect("fitted");
        let r_m2 = null.r[(TSS_TOL - 2) as usize];
        assert!(r_m2 > 20.0, "r(-2) {r_m2}");
        assert!(null
            .r
            .iter()
            .enumerate()
            .all(|(i, &x)| i == (TSS_TOL - 2) as usize || x < r_m2));
    }

    // ------------------------------------------------------------------------------------------ --polish-tes
    /// A contig of `len` C's with `edits` (1-based position, bases) written in.
    fn tes_seq(len: usize, edits: &[(usize, &str)]) -> Vec<u8> {
        let mut s = vec![b'C'; len];
        for &(p, b) in edits {
            s[p - 1..p - 1 + b.len()].copy_from_slice(b.as_bytes());
        }
        s
    }
    /// `k` primary reads with 3' end `three` (1-based genomic; on `-` the 3' end is the LEFT end) and distinct 5' ends.
    fn tes_push(
        ev: &mut TssEvidence,
        minus: bool,
        five: i64,
        three: i64,
        introns_1b: &[(i64, i64)],
        k: usize,
    ) {
        let introns: Vec<(u64, u64)> = introns_1b
            .iter()
            .map(|&(a, b)| ((a - 1) as u64, b as u64))
            .collect();
        for i in 0..k as i64 {
            if minus {
                ev.push(
                    "c",
                    true,
                    (three - 1) as u64,
                    (five - i) as u64,
                    &introns,
                    false,
                );
            } else {
                ev.push(
                    "c",
                    false,
                    (five - 1 + i) as u64,
                    three as u64,
                    &introns,
                    false,
                );
            }
        }
    }

    /// `--polish-tes-extend` (register 1488) fixtures: `k` unspliced reads on `+` over [a, b] (1-based) as oriented (minus, o5, o3).
    fn ext_reads(minus: bool, a: i64, b: i64, k: usize) -> Vec<(bool, i64, i64)> {
        let (o5, o3) = if minus { (-b, -a) } else { (a, b) };
        (0..k).map(|_| (minus, o5, o3)).collect()
    }
    fn ext_last_end(l: &[String], tid: &str, minus: bool) -> (i64, i64) {
        let mut tx = 0i64;
        let mut ex: Vec<i64> = Vec::new();
        for line in l {
            let f: Vec<&str> = line.split('\t').collect();
            if !f[8].contains(&format!("transcript_id \"{tid}\";")) {
                continue;
            }
            let v: i64 = if minus { f[3].parse().unwrap() } else { f[4].parse().unwrap() };
            if f[2] == "transcript" { tx = v } else { ex.push(v) }
        }
        (tx, if minus { *ex.iter().min().unwrap() } else { *ex.iter().max().unwrap() })
    }
    const EXT_T: [(i64, i64); 2] = [(101, 200), (1001, 1100)];
    #[test]
    fn tes_extend_moves_the_3prime_end_to_a_pas_proven_unspliced_cluster_over_continuous_coverage() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        // PAS AATAAA at 1975 (inside [2000-35, 2000-10]), no A run after 2000
        let seq = tes_seq(3000, &[(1975, "AATAAA")]);
        let mut u = ext_reads(false, 1050, 1500, 2);
        u.extend(ext_reads(false, 1400, 2000, 2));
        let (out, moved) = tes_extend(&l, &u, &seq);
        assert_eq!(moved.len(), 1);
        assert_eq!(ext_last_end(&out, "T", false), (2000, 2000));
        assert_eq!(out[1], l[1]); // the first exon is untouched
    }
    #[test]
    fn tes_extend_needs_two_read_coverage_without_a_gap() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        let seq = tes_seq(3000, &[(1975, "AATAAA")]);
        let mut u = ext_reads(false, 1050, 1300, 2);
        u.extend(ext_reads(false, 1400, 2000, 2)); // 1301-1399 uncovered
        { let (o, m) = tes_extend(&l, &u, &seq); assert_eq!((o, m.len()), (l.clone(), 0)); }
        // one read only over 1501-2000: coverage 1 there
        let mut u = ext_reads(false, 1050, 1500, 2);
        u.extend(ext_reads(false, 1400, 2000, 1));
        u.extend(ext_reads(false, 1990, 2000, 1));
        { let (o, m) = tes_extend(&l, &u, &seq); assert_eq!((o, m.len()), (l, 0)); }
    }
    #[test]
    fn tes_extend_refuses_an_unproven_end_and_another_genes_exon() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        let mut u = ext_reads(false, 1050, 1500, 2);
        u.extend(ext_reads(false, 1400, 2000, 2));
        // no PAS: unchanged
        { let (o, m) = tes_extend(&l, &u, &tes_seq(3000, &[])); assert_eq!((o, m.len()), (l.clone(), 0)); }
        // internally primed end: unchanged
        let primed = tes_seq(3000, &[(1975, "AATAAA"), (2001, "AAAAAAAAAAAA")]);
        { let (o, m) = tes_extend(&l, &u, &primed); assert_eq!((o, m.len()), (l.clone(), 0)); }
        // another gene's exon on the strand inside (1100, 2000]: unchanged
        let mut l2 = l.clone();
        l2.extend(sc_gtf("U", "G2", "+", 5, &[(1600, 1700), (2500, 2600)]));
        let (out, moved) = tes_extend(&l2, &u, &tes_seq(3000, &[(1975, "AATAAA")]));
        assert_eq!((moved.len(), out), (0, l2));
    }
    #[test]
    fn tes_extend_orients_minus_strand() {
        // T on `-`: exons 1901-2000 (5') and 1001-1100 (3'); the 3' end is 1001, extension runs left to a PAS-proven end at 500
        let l = sc_gtf("T", "G", "-", 5, &[(1001, 1100), (1901, 2000)]);
        // on `-` the hexamer reads TTTATT on the + strand at [500+10, 500+35]
        let seq = tes_seq(3000, &[(520, "TTTATT")]);
        let mut u = ext_reads(true, 900, 1050, 2);
        u.extend(ext_reads(true, 500, 950, 2));
        let (out, moved) = tes_extend(&l, &u, &seq);
        assert_eq!(moved.len(), 1);
        assert_eq!(ext_last_end(&out, "T", true), (500, 500));
    }
    #[test]
    fn mono_evidence_from_sweep_counts_every_record_and_guards_windows() {
        use noodles_sam::alignment::record::cigar::{op::Kind as K, Op};
        use noodles_sam::alignment::record::Flags;
        let seq = |_: usize| Some(b'A');
        let un = [Op::new(K::SoftClip, 5), Op::new(K::Match, 300), Op::new(K::Deletion, 2), Op::new(K::Match, 98)];
        let sp = [Op::new(K::Match, 100), Op::new(K::Skip, 800), Op::new(K::Match, 300)];
        let mut ev = TssEvidence::default();
        ev.collect_mono = true;
        // the BAM pass's admission: primary, not QC-fail, no N; coordinate duplicates both count
        ev.push_alignment("c", Flags::empty(), 99, &[(99, 499)], &un, 405, seq);
        ev.push_alignment("c", Flags::REVERSE_COMPLEMENTED, 99, &[(99, 499)], &un, 405, seq);
        ev.push_alignment("c", Flags::SECONDARY, 99, &[(99, 499)], &un, 405, seq);
        ev.push_alignment("c", Flags::QC_FAIL, 99, &[(99, 499)], &un, 405, seq);
        ev.push_alignment("c", Flags::empty(), 99, &[(99, 199), (999, 1299)], &sp, 400, seq);
        assert_eq!(ev.mono["c"], vec![(99, 499), (99, 499)], "span = M + D, every record, nothing else");
        // the same counts as the BAM pass's per-record loop: both reads cover [100, 400) by >= half
        let g = vec![b'C'; 2000];
        assert_eq!(mono_primed_count(&g, &[(100, 400), (480, 1000)], ev.mono["c"].clone()), vec![(2, 0), (0, 0)]);
        // windows: one per chromosome is usable; a second (window or region) marks it unusable, absorb included
        ev.mono_window_add("c", 0, 5000);
        assert_eq!(ev.mono_window["c"], Some((0, 5000)));
        let mut other = TssEvidence::default();
        other.mono_window_add("d", 0, 10);
        other.mono_window_add("c", 5000, 9000);
        ev.absorb(other);
        assert_eq!((ev.mono_window["c"], ev.mono_window["d"]), (None, Some((0, 10))));
    }
    #[test]
    fn tss_evidence_keeps_deduplicated_oriented_unspliced_records() {
        let mut ev = TssEvidence::default();
        ev.push_unspliced("c", false, 99, 500);
        ev.push_unspliced("c", false, 99, 500); // coordinate duplicate
        ev.push_unspliced("c", true, 99, 500);
        let u = ev.unspliced.get("c").cloned().unwrap_or_default();
        // + : (o5 = start + 1, o3 = end); - : (o5 = -end, o3 = -(start + 1))
        assert_eq!(u, vec![(false, 100, 500), (true, -500, -100)]);
        // absorb keeps the dedup across regions
        let mut other = TssEvidence::default();
        other.push_unspliced("c", false, 99, 500);
        other.push_unspliced("c", false, 199, 600);
        ev.absorb(other);
        assert_eq!(ev.unspliced["c"].len(), 3);
    }
    /// `--mono-model cluster` (register 1489): (transcript_id, start, end, strand) of every transcript line.
    fn mono_txs(l: &[String]) -> Vec<(String, i64, i64, String)> {
        l.iter()
            .filter_map(|line| {
                let f: Vec<&str> = line.split('\t').collect();
                (f.len() > 8 && f[2] == "transcript").then(|| {
                    (re_attr(f[8], "transcript_id").unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap(), f[6].to_string())
                })
            })
            .collect()
    }
    fn mono_unsp(minus: bool, spans: &[(i64, i64)]) -> Vec<(bool, i64, i64)> {
        spans.iter().map(|&(a, b)| if minus { (true, -b, -a) } else { (false, a, b) }).collect()
    }
    #[test]
    fn mono_model_replaces_single_exon_models_by_end_clusters_with_a_pas() {
        let mut l = sc_gtf("T", "G", "+", 5, &EXT_T);
        l.extend(sc_gtf("M", "G9", "+", 9, &[(3000, 6000)]));
        let seq = tes_seq(7000, &[(2470, "AATAAA")]);
        let u = mono_unsp(false, &[(2001, 2500), (2010, 2490), (2040, 2520)]);
        let (out, st) = mono_models(&l, &u, &seq, "c");
        assert_eq!(st, (1, 1));
        let txs = mono_txs(&out);
        assert_eq!(txs.len(), 2);
        assert_eq!(txs[0].0, "T");
        assert_eq!((txs[1].1, txs[1].2, txs[1].3.as_str()), (2010, 2500, "+"));
        assert!(out.iter().any(|x| x.contains("\ttranscript\t2010\t2500\t") && x.contains("reads \"3\";")));
        assert!(out.iter().any(|x| x.contains("\texon\t2010\t2500\t")));
    }
    #[test]
    fn mono_model_drops_small_clusters_overlaps_primed_and_pas_less_ends() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        let seq = tes_seq(7000, &[(2470, "AATAAA")]);
        // two reads only
        let (out, st) = mono_models(&l, &mono_unsp(false, &[(2001, 2500), (2010, 2490)]), &seq, "c");
        assert_eq!((st, out), ((0, 0), l.clone()));
        // ends too far apart to cluster (> 50 bp)
        let (_, st) = mono_models(&l, &mono_unsp(false, &[(2001, 2500), (2010, 2600), (2040, 2700)]), &seq, "c");
        assert_eq!(st, (0, 0));
        // overlapping T's exon 1001-1100 on the same strand
        let s2 = tes_seq(7000, &[(1170, "AATAAA")]);
        let (_, st) = mono_models(&l, &mono_unsp(false, &[(1050, 1200), (1060, 1200), (1070, 1200)]), &s2, "c");
        assert_eq!(st, (0, 0));
        // no PAS / internally primed
        let u = mono_unsp(false, &[(2001, 2500), (2010, 2490), (2040, 2520)]);
        assert_eq!(mono_models(&l, &u, &tes_seq(7000, &[]), "c").1, (0, 0));
        let primed = tes_seq(7000, &[(2470, "AATAAA"), (2501, "AAAAAAAAAAAA")]);
        assert_eq!(mono_models(&l, &u, &primed, "c").1, (0, 0));
    }
    #[test]
    fn mono_model_gives_clusters_with_one_start_distinct_ids() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        // two clusters, same median start 2010, ends 2500 and 2800 (> 50 bp apart), each with a PAS
        let seq = tes_seq(7000, &[(2470, "AATAAA"), (2770, "AATAAA")]);
        let u = mono_unsp(false, &[(2010, 2500), (2010, 2500), (2010, 2500), (2010, 2800), (2010, 2800), (2010, 2800)]);
        let (out, st) = mono_models(&l, &u, &seq, "c");
        assert_eq!(st, (0, 2));
        let ids: DetHashSet<String> = mono_txs(&out).into_iter().map(|t| t.0).collect();
        assert_eq!(ids.len(), 3);
    }
    /// RUSTLE_MONO_RULE arms (register 1626).
    #[test]
    fn mono_rule_arms_keep_pas_either_ends3() {
        let l0 = sc_gtf("T", "G", "+", 5, &EXT_T);
        let u = mono_unsp(false, &[(2001, 2500), (2010, 2490), (2040, 2520)]);
        let no_pas = tes_seq(7000, &[]);
        let primed_pas = tes_seq(7000, &[(2470, "AATAAA"), (2501, "AAAAAAAAAAAA")]);
        let primed_only = tes_seq(7000, &[(2501, "AAAAAAAAAAAA")]);
        assert_eq!(mono_models_rule(&l0, &u, &no_pas, "c", "pas").1, (0, 1));
        assert_eq!(mono_models_rule(&l0, &u, &primed_pas, "c", "pas").1, (0, 0));
        assert_eq!(mono_models_rule(&l0, &u, &primed_pas, "c", "either").1, (0, 1));
        assert_eq!(mono_models_rule(&l0, &u, &primed_only, "c", "either").1, (0, 0));
        // keep: M (3000-6000, no unspliced primary on it) stays; a model with 3 records on it is replaced
        let mut l = l0.clone();
        l.extend(sc_gtf("M", "G9", "+", 9, &[(3000, 6000)]));
        l.extend(sc_gtf("N", "G8", "+", 9, &[(1900, 2600)]));
        let pas = tes_seq(7000, &[(2470, "AATAAA")]);
        let (out, st) = mono_models_rule(&l, &u, &pas, "c", "keep");
        let ids: Vec<String> = mono_txs(&out).into_iter().map(|t| t.0).collect();
        assert_eq!(st, (1, 1));
        assert!(ids.contains(&"M".to_string()) && !ids.contains(&"N".to_string()));
        // fallback: N (3 records on it) stays when its cluster is dropped (no PAS), goes when the cluster is emitted
        let ids = |seq: &[u8]| -> Vec<String> { mono_txs(&mono_models_rule(&l, &u, seq, "c", "fallback").0).into_iter().map(|t| t.0).collect() };
        assert!(ids(&no_pas).contains(&"N".to_string()) && ids(&no_pas).contains(&"M".to_string()));
        assert!(!ids(&pas).contains(&"N".to_string()) && ids(&pas).contains(&"M".to_string()));
        // ends3: ragged 5' ends, one 3' end -> one model from the start two reads reach to the median end
        let rag = mono_unsp(false, &[(2001, 2500), (2150, 2495), (2300, 2505), (2400, 2500)]);
        let (out, st) = mono_models_rule(&l0, &rag, &pas, "c", "ends3");
        assert_eq!(st, (0, 1));
        let m = mono_txs(&out);
        assert_eq!((m[1].1, m[1].2), (2150, 2500));
        assert_eq!(mono_models_rule(&l0, &rag, &pas, "c", "").1, (0, 0)); // the r1489 rule needs agreeing starts
    }
    #[test]
    fn mono_model_orients_minus_strand_ends() {
        let l = sc_gtf("T", "G", "+", 5, &EXT_T);
        // on `-` the 3' end is the genomic start (2010): TTTATT on + at [2020, 2045]
        let seq = tes_seq(7000, &[(2025, "TTTATT")]);
        let u = mono_unsp(true, &[(2001, 2500), (2010, 2490), (2040, 2520)]);
        let (out, st) = mono_models(&l, &u, &seq, "c");
        assert_eq!(st, (0, 1));
        let txs = mono_txs(&out);
        assert_eq!((txs[1].1, txs[1].2, txs[1].3.as_str()), (2010, 2500, "-"));
    }
    #[test]
    fn mono_primed_read_checks_a_past_the_end_or_t_before_the_start() {
        let c = |n: usize| vec![b'C'; n];
        // 12 A of the 20 bp past the end (60%) -> primed; 11 A without an A6 run -> not
        let mut s = c(100);
        s[50..62].copy_from_slice(&[b'A'; 12]);
        assert!(mono_primed_read(&s, 10, 50));
        let mut s = c(100);
        for i in [50, 51, 52, 53, 54, 56, 57, 58, 59, 60, 62] {
            s[i] = b'A';
        }
        assert!(!mono_primed_read(&s, 10, 50));
        // an A6 run anywhere in the window, soft-masked, is enough
        let mut s = c(100);
        s[60..66].copy_from_slice(b"aaaaaa");
        assert!(mono_primed_read(&s, 10, 50));
        // minus strand: T-rich 20 bp before the start
        let mut s = c(100);
        s[20..30].copy_from_slice(&[b'T'; 10]);
        assert!(mono_primed_read(&s, 30, 60));
        // A before the start / T past the end do not count; contig edges clip to empty windows
        let mut s = c(100);
        s[20..30].copy_from_slice(&[b'A'; 10]);
        s[60..70].copy_from_slice(&[b'T'; 10]);
        assert!(!mono_primed_read(&s, 30, 60));
        assert!(!mono_primed_read(&c(50), 0, 50));
    }

    #[test]
    fn tes_pas_window_edges_and_priming() {
        let c = 1000i64;
        // the hexamer must lie wholly inside [c-35, c-10]
        for (at, want) in [(965usize, true), (964, false), (985, true), (986, false)] {
            let s = tes_seq(2000, &[(at, "AATAAA")]);
            assert_eq!(tes_pas(&s, false, c), want, "AATAAA at {at}");
        }
        assert!(
            tes_pas(&tes_seq(2000, &[(970, "ATTAAA")]), false, c),
            "ATTAAA is canonical"
        );
        assert!(
            !tes_pas(&tes_seq(2000, &[(970, "AGTAAA")]), false, c),
            "a variant hexamer is not"
        );
        // `-`: transcript orientation is the reverse complement (genomic TTTATT at c+10..c+35 reads AATAAA)
        assert!(tes_pas(&tes_seq(2000, &[(1020, "TTTATT")]), true, -c));
        assert!(!tes_pas(&tes_seq(2000, &[(1020, "AATAAA")]), true, -c));
        // priming: >= 12 of the 20 downstream bases A (no A6), or an A6 run
        let a12 = "AAACAAACACACACACACAC"; // 12 A, longest run 3
        assert_eq!(a12.bytes().filter(|&b| b == b'A').count(), 12);
        assert!(tes_primed(&tes_seq(2000, &[(1001, a12)]), false, c));
        assert!(
            !tes_primed(&tes_seq(2000, &[(1001, "ACACACACACACACACACAC")]), false, c),
            "10 A"
        );
        assert!(
            !tes_primed(&tes_seq(2000, &[(1001, "AACACACACACACACACACA")]), false, c),
            "11 A"
        );
        assert!(
            tes_primed(&tes_seq(2000, &[(1010, "AAAAAA")]), false, c),
            "A6 run"
        );
        assert!(!tes_primed(&tes_seq(2000, &[(1010, "AAAAA")]), false, c));
        assert!(
            !tes_primed(&tes_seq(2000, &[(1021, "AAAAAAAA")]), false, c),
            "beyond the 20 bp"
        );
        assert!(
            tes_primed(&tes_seq(2000, &[(985, "TTTTTT")]), true, -c),
            "- : genomic T upstream = A downstream"
        );
        assert!(
            !tes_primed(&tes_seq(2000, &[(1005, "TTTTTT")]), true, -c),
            "- : genomic T downstream is upstream"
        );
        assert!(
            !tes_primed(&tes_seq(1000, &[]), false, c),
            "no downstream sequence: not primed"
        );
    }

    #[test]
    fn tes_clusters_need_two_reads_link_within_w_and_the_mode_ties_3prime() {
        let s = tes_seq(2000, &[(520, "AATAAA")]); // a PAS for a mode at 535..555 (window [c-35, c-10])
        assert!(
            tes_clusters(&[550], &s, false).is_empty(),
            "one read never makes a cluster"
        );
        assert!(
            tes_clusters(&[500, 550], &s, false).is_empty(),
            "50 bp apart: two single-read clusters"
        );
        let cl = tes_clusters(&[530, 550, 550, 551, 551], &s, false);
        assert_eq!(
            cl,
            vec![TesCluster {
                mode: 551,
                n: 5,
                proven: true
            }],
            "gap <= 21 links; tie 550/551 -> 3'"
        );
        let cl = tes_clusters(&[550, 550, 572, 572, 572], &s, false);
        assert_eq!(cl.len(), 2, "a 22 bp gap splits");
        assert!(
            cl[0].proven && !cl[1].proven,
            "572: the PAS at 520-525 lies > 35 bp upstream"
        );
        let primed = tes_seq(2000, &[(520, "AATAAA"), (555, "AAAAAA")]);
        assert!(
            !tes_clusters(&[550, 550], &primed, false)[0].proven,
            "an internally primed mode is not proven"
        );
    }

    #[test]
    fn tes_tag_and_pas_end_move_a_primed_end_to_the_most_3prime_proven_cluster() {
        // T (+): 101-300 / 401-600, emitted 3' end 600 (one read; A-rich downstream = internally primed); own reads
        // end at 550 (3, PAS at 520) and 500 (2, PAS at 470); 3 reads end at 650, beyond the emitted end
        let s = tes_seq(3000, &[(470, "AATAAA"), (520, "AATAAA"), (605, "AAAAAAAA")]);
        let l = sc_gtf("T", "G", "+", 6, &[(101, 300), (401, 600)]);
        let mut ev = TssEvidence::default();
        tes_push(&mut ev, false, 101, 550, &[(301, 400)], 3);
        tes_push(&mut ev, false, 110, 500, &[(301, 400)], 2);
        tes_push(&mut ev, false, 120, 600, &[(301, 400)], 1);
        tes_push(&mut ev, false, 130, 650, &[(301, 400)], 3);
        tes_push(&mut ev, true, 300, 150, &[(301, 400)], 5); // the other strand: never T's
        let recs = tss_recs(&ev);
        let o = tes_decide(&l, &recs, &s, "tag");
        assert!(o.moved.is_empty());
        assert_eq!(
            o.attrs["T"],
            " tes_clusters \"2\"; tes_pas \"no\"; tes_primed \"yes\";"
        );
        assert_eq!(tes_apply(l.clone(), &o), l, "tag is output-only");
        let o = tes_decide(&l, &recs, &s, "pas-end");
        assert_eq!(
            o.moved.get("T"),
            Some(&550),
            "the most-3' proven cluster, never the reads beyond the end (650)"
        );
        assert_eq!(
            o.attrs["T"],
            " tes_clusters \"2\"; tes_pas \"yes\"; tes_primed \"no\"; tes_end_moved_from \"600\";"
        );
        assert_eq!(
            (
                o.stats.multi,
                o.stats.with_proven,
                o.stats.end_primed,
                o.stats.moved
            ),
            (1, 1, 1, 1)
        );
        let on = tes_apply(l.clone(), &o);
        assert!(
            on[0].starts_with("c\trustle\ttranscript\t101\t550\t"),
            "{}",
            on[0]
        );
        assert!(on[1].starts_with("c\trustle\texon\t101\t300\t"));
        assert!(on[2].starts_with("c\trustle\texon\t401\t550\t"));
        // an end that is not primed, or no proven cluster: nothing moves
        let s2 = tes_seq(3000, &[(470, "AATAAA"), (520, "AATAAA")]);
        assert!(
            tes_decide(&l, &recs, &s2, "pas-end").moved.is_empty(),
            "the emitted end is not primed"
        );
        let s3 = tes_seq(3000, &[(605, "AAAAAAAA")]);
        let o = tes_decide(&l, &recs, &s3, "pas-end");
        assert!(o.moved.is_empty());
        assert_eq!(
            o.attrs["T"],
            " tes_clusters \"0\"; tes_pas \"no\"; tes_primed \"yes\";"
        );
        // mono-exonic transcripts carry nothing
        let m = sc_gtf("M", "H", "+", 5, &[(1001, 1500)]);
        assert!(tes_decide(&m, &recs, &s, "pas-end").attrs.is_empty());
    }

    #[test]
    fn tes_pas_end_mirrors_on_the_minus_strand() {
        // T (-): 2401-2600 / 2701-2900; 3' end = the genomic LEFT end 2401, primed (genomic T at 2381-2400 = A
        // downstream in transcript orientation); 3 own reads end at 2451 with genomic TTTATT at 2470 (= AATAAA 16-21 bp
        // upstream in transcript orientation)
        let s = tes_seq(4000, &[(2470, "TTTATT"), (2385, "TTTTTTTT")]);
        let l = sc_gtf("T", "G", "-", 4, &[(2401, 2600), (2701, 2900)]);
        let mut ev = TssEvidence::default();
        tes_push(&mut ev, true, 2900, 2451, &[(2601, 2700)], 3);
        tes_push(&mut ev, true, 2890, 2401, &[(2601, 2700)], 1);
        let o = tes_decide(&l, &tss_recs(&ev), &s, "pas-end");
        assert_eq!(o.moved.get("T"), Some(&-2451));
        assert_eq!(
            o.attrs["T"],
            " tes_clusters \"1\"; tes_pas \"yes\"; tes_primed \"no\"; tes_end_moved_from \"2401\";"
        );
        let on = tes_apply(l.clone(), &o);
        assert!(
            on[0].starts_with("c\trustle\ttranscript\t2451\t2900\t"),
            "{}",
            on[0]
        );
        assert!(on[1].starts_with("c\trustle\texon\t2451\t2600\t"));
        assert!(on[2].starts_with("c\trustle\texon\t2701\t2900\t"));
    }

    #[test]
    fn lift_blocks_map_both_strands_and_inverse() {
        // '+': query 0..10 aligned to target 100..110 with a 2-bp query insertion after 4 and a 3-bp deletion after 7
        let f = LiftBlocks::from_cigar(0, 12, 100, false, "4=2I3=3D3=");
        assert_eq!(f.map(2), Some((102, 0)));
        assert_eq!(
            f.map(6),
            Some((104, 0)),
            "after the insertion the query is 2 ahead"
        );
        assert_eq!(
            f.map(9),
            Some((110, 0)),
            "after the deletion the target is 3 ahead"
        );
        assert_eq!(
            f.map(4),
            Some((104, 1)),
            "inside the insertion: nearest edge (q=3 -> t=103) plus the offset, distance 1"
        );
        let inv = f.inverse();
        assert_eq!(inv.map(102), Some((2, 0)));
        assert_eq!(inv.map(110), Some((9, 0)));
        // '-': query span [0,10) reverse-complemented onto target 200..210: query 9 <-> target 200, query 0 <-> target 209
        let r = LiftBlocks::from_cigar(0, 10, 200, true, "10=");
        assert_eq!(r.map(9), Some((200, 0)));
        assert_eq!(r.map(0), Some((209, 0)));
        let rinv = r.inverse();
        assert_eq!(rinv.map(200), Some((9, 0)));
        assert_eq!(rinv.map(209), Some((0, 0)));
        assert_eq!(rinv.map(205), Some((4, 0)));
        // round trip on the '+' case
        for q in [0u64, 3, 7, 9, 11] {
            if let Some((t, 0)) = f.map(q) {
                assert_eq!(inv.map(t), Some((q, 0)), "round trip at {q}");
            }
        }
    }

    use super::*;

    /// Audit round 66: `--read-star-junctions` on the genomic read-star (the default form) builds no junction list,
    /// so the flag decided nothing while `params.tsv` recorded it as on. Refused unless `--read-star-unit` is given.
    #[test]
    fn read_star_junctions_is_refused_where_it_does_nothing() {
        use clap::Parser;
        let parse = |extra: &[&str]| {
            super::Args::try_parse_from(["copy_assign", "--bam", "r.bam", "--fasta", "g.fa", "--out", "o"].iter().chain(extra.iter()))
                .unwrap()
        };
        assert!(super::population_guards(&parse(&[])).is_ok());
        assert!(super::population_guards(&parse(&["--read-star-junctions", "--read-star-unit"])).is_ok());
        let e = super::population_guards(&parse(&["--read-star-junctions"])).unwrap_err().to_string();
        assert!(e.contains("--read-star-unit"), "{e}");
    }

    /// Audit round 69: flags that read the assignment did nothing under `--assemble-only` and were recorded as on.
    #[test]
    fn assignment_flags_are_refused_under_assemble_only() {
        use clap::Parser;
        let parse = |extra: &[&str]| {
            super::Args::try_parse_from(["copy_assign", "--bam", "r.bam", "--fasta", "g.fa", "--out", "o"].iter().chain(extra.iter()))
                .unwrap()
        };
        assert!(super::population_guards(&parse(&["--assemble-only"])).is_ok());
        assert!(super::population_guards(&parse(&["--posterior"])).is_ok());
        for f in ["--posterior", "--phase", "--em", "--union-certificate"] {
            let e = super::population_guards(&parse(&["--assemble-only", f])).unwrap_err().to_string();
            assert!(e.contains(f), "{e}");
        }
    }

    #[test]
    fn unspliced_rescues_group_by_copy_and_spliced_ones_by_chain() {
        assert_ne!(super::rescue_key(&[], "F", "0"), super::rescue_key(&[], "F", "3"));
        assert_eq!(super::rescue_key(&[], "F", "3"), super::rescue_key(&[], "F", "3"));
        assert_ne!(super::rescue_key(&[], "F", "0"), super::rescue_key(&[], "G", "0")); // copy 0 of two families
        assert_eq!(super::rescue_key(&[(10, 20)], "F", "0"), super::rescue_key(&[(10, 20)], "G", "3"));
    }

    /// Audit round 69: `--posterior`'s zone ended at the largest copy START, was empty for copy ids not named
    /// `DN_...`, and mixed contigs. It is the span of the zone's copies on the top copy's contig.
    #[test]
    fn posterior_zone_is_the_span_of_its_copies_on_one_contig() {
        let spans = vec![("chr1".to_string(), 100, 200), ("chr2".to_string(), 5, 9), ("chr1".to_string(), 500, 900)];
        assert_eq!(super::posterior_zone(&spans, &[2, 1, 0]), ("chr1".to_string(), 100, 900));
        assert_eq!(super::posterior_zone(&spans, &[1]), ("chr2".to_string(), 5, 9));
        assert_eq!(super::posterior_zone(&spans, &[]), (String::new(), 0, 0));
    }

    /// Audit round 66: the tie-outside gate asked whether a tied placement's SPAN meets a unit, so a placement whose
    /// intron merely crosses a unit counted as inside it. The unit a placement lies on is the first one its aligned
    /// blocks touch.
    #[test]
    fn a_placement_lies_on_a_unit_only_where_its_blocks_do() {
        let br = BamRead {
            chrom: "c".to_string(),
            read: rustle::copy_split::AlignedRead { ref_start: 1000, cigar: vec![('M', 1000), ('N', 88_000), ('M', 1000)], seq: vec![], qual: vec![] },
            mapq: 0,
            name: "r".to_string(),
            as_score: 0,
            ms: 0,
            de: 0.0,
            is_supplementary: false,
            is_secondary: false,
            reverse: false,
            ts: None,
        };
        let u = |c: &str, a: u64, b: u64| vec![(c.to_string(), a, b)];
        assert_eq!(unit_under(&u("c", 40_000, 50_000), &br), None, "the intron crosses the unit, no block does");
        assert_eq!(unit_under(&u("c", 1500, 1600), &br), Some(0));
        assert_eq!(unit_under(&u("c", 90_500, 95_000), &br), Some(0));
        assert_eq!(unit_under(&u("d", 1500, 1600), &br), None, "another contig");
        let two = vec![("c".to_string(), 40_000, 50_000), ("c".to_string(), 90_000, 91_000)];
        assert_eq!(unit_under(&two, &br), Some(1));
    }

    #[test]
    fn block_overlap_ignores_an_intron_that_merely_spans_the_window() {
        // ref_start=0, "10M5000N10M": aligned blocks are [0,10) and [5010,5020); the intron covers
        // [10,5010) with no M/=/X inside it. A window fully inside the intron (e.g. [100,200)) must
        // score 0 overlap, even though it lies strictly between the read's ref_start and ref_end --
        // this is the exact bug `read_ref_end`-based span checks were vulnerable to.
        let read = rustle::copy_split::AlignedRead {
            ref_start: 0,
            cigar: vec![('M', 10), ('N', 5000), ('M', 10)],
            seq: vec![],
            qual: vec![],
        };
        assert_eq!(
            block_overlap(&read, 100, 200),
            0,
            "window sits entirely inside the spliced-out intron"
        );
        // sanity: a window over the trailing M block still scores correctly.
        assert_eq!(
            block_overlap(&read, 5010, 5020),
            10,
            "window exactly covers the second aligned block"
        );
    }

    #[test]
    fn block_overlap_counts_the_real_match_run_inside_the_window() {
        // ref_start=100, "50M": a simple hand-computable case -- window [110,130) is fully inside the
        // aligned block [100,150), so overlap is the window's own width, 20.
        let read = rustle::copy_split::AlignedRead {
            ref_start: 100,
            cigar: vec![('M', 50)],
            seq: vec![],
            qual: vec![],
        };
        assert_eq!(block_overlap(&read, 110, 130), 20);
        // partial overlap at the trailing edge: window [140,160) vs aligned block ending at 150 -> 10.
        assert_eq!(block_overlap(&read, 140, 160), 10);
        // window entirely outside the block -> 0.
        assert_eq!(block_overlap(&read, 200, 210), 0);
    }

    #[test]
    fn best_overlap_truth_copy_picks_the_copy_with_more_overlap() {
        // A read whose primary alignment ("M",100 from ref_start 0) overlaps copy A's span [0,80) by 80bp
        // and copy B's span [60,100) by only 40bp -- the truth copy must be A ("best overlap wins").
        let read = rustle::copy_split::AlignedRead {
            ref_start: 0,
            cigar: vec![('M', 100)],
            seq: vec![],
            qual: vec![],
        };
        let br = BamRead {
            chrom: "chr1".to_string(),
            read,
            mapq: 0,
            name: "r1".to_string(),
            as_score: 0,
            ms: 0,
            de: 0.0,
            is_supplementary: false,
            is_secondary: false,
            reverse: false,
            ts: None,
        };
        let copy_spans = vec![
            ("chr1".to_string(), 0u64, 80u64),
            ("chr1".to_string(), 60u64, 100u64),
        ];
        let copy_tids = vec!["tidA".to_string(), "tidB".to_string()];
        let mut catalog_index: CatalogIndex = DetHashMap::default();
        catalog_index.insert("tidA".to_string(), ("famA".to_string(), 0usize));
        catalog_index.insert("tidB".to_string(), ("famB".to_string(), 1usize));
        let truth = best_overlap_truth_copy(
            std::slice::from_ref(&br),
            &copy_spans,
            &copy_tids,
            Some(&catalog_index),
        );
        assert_eq!(
            truth.get("r1"),
            Some(&(("famA".to_string(), "0".to_string()), 80)),
            "copy A (80bp overlap) beats copy B (40bp); return value now carries (cf, cidx), not bare cidx"
        );
    }

    #[test]
    fn best_overlap_truth_copy_ties_keep_the_first_seen_candidate() {
        // Two candidate copies with EQUAL overlap (50bp each): the first one in `copy_spans`' iteration
        // order wins, matching Python's strict `>` compare over `cp.items()`'s insertion order -- a later
        // equal-overlap candidate never displaces it.
        let read = rustle::copy_split::AlignedRead {
            ref_start: 0,
            cigar: vec![('M', 100)],
            seq: vec![],
            qual: vec![],
        };
        let br = BamRead {
            chrom: "chr1".to_string(),
            read,
            mapq: 0,
            name: "r1".to_string(),
            as_score: 0,
            ms: 0,
            de: 0.0,
            is_supplementary: false,
            is_secondary: false,
            reverse: false,
            ts: None,
        };
        let copy_spans = vec![
            ("chr1".to_string(), 0u64, 50u64),
            ("chr1".to_string(), 50u64, 100u64),
        ];
        let copy_tids = vec!["tidA".to_string(), "tidB".to_string()];
        let mut catalog_index: CatalogIndex = DetHashMap::default();
        catalog_index.insert("tidA".to_string(), ("famA".to_string(), 0usize));
        catalog_index.insert("tidB".to_string(), ("famB".to_string(), 1usize));
        let truth = best_overlap_truth_copy(
            std::slice::from_ref(&br),
            &copy_spans,
            &copy_tids,
            Some(&catalog_index),
        );
        assert_eq!(
            truth.get("r1"),
            Some(&(("famA".to_string(), "0".to_string()), 50)),
            "copy A (seen first) wins the tie over copy B; return value now carries (cf, cidx), not bare cidx"
        );
    }

    #[test]
    fn discover_copies_is_attributed_only_to_the_family_that_considered_the_read() {
        // ⚠ THE CROSS-FAMILY POOLING BUG (final whole-branch review, Critical). Two families, A and B,
        // in the SAME region. One AS-tied read (`tied`) is in family A's `assignments` and NOT in B's.
        // Its two max-AS placements are 1000-1100 (inside A's own catalog copy) and 5000-5100 (out of
        // catalog) -- so A should report the 5000-5100 site and B should report NOTHING AT ALL, because
        // that read was never B's to reason about. Pre-fix, the whole region's tied list was handed to
        // every family, so the identical site with the identical read list came out under both ids.
        use rustle::copy_assign::Assignment;
        use rustle::copy_graph::copy_discovery::tie_partner_placements;
        let mk = |name: &str, start: u64, as_score: i32| BamRead {
            chrom: "chr1".to_string(),
            read: rustle::copy_split::AlignedRead {
                ref_start: start,
                cigar: vec![('M', 100)],
                seq: vec![],
                qual: vec![],
            },
            mapq: 0,
            name: name.to_string(),
            as_score,
            ms: 0,
            de: 0.0,
            is_supplementary: false,
            is_secondary: start != 1000,
            reverse: false,
            ts: None,
        };
        // Two reads, each AS-tied across two placements; only `tied_a` belongs to family A.
        let bam_reads = vec![
            mk("tied_a", 1000, 200),
            mk("tied_a", 5000, 200),
            mk("tied_b", 2000, 300),
            mk("tied_b", 7000, 300),
        ];
        let assign = || Assignment {
            best_copy: 0,
            log_lr_margin: 0.0,
            n_decisive: 0,
            resolvable: false,
            status: AssignStatus::Tied,
            p_value: 1.0,
            min_p_value: 1.0,
            discovery_coupled: false,
            junction_conflict: false,
            origin_rejected: false,
            n_candidates: 0,
            posterior: vec![1.0],
            sibling_identity: 1.0,
            n_cols_vs_nearest_sibling: 0,
        };
        let mut fam_a = FamilyAssignment::empty();
        fam_a.family_id = "FAM_A".to_string();
        fam_a.copy_tids = vec!["tidA".to_string()];
        fam_a.copy_spans = vec![("chr1".to_string(), 900, 1200)]; // contains the 1000-1100 placement
        fam_a.assignments = vec![(0, assign()), (1, assign())]; // indices of tied_a's two records
        let mut fam_b = FamilyAssignment::empty();
        fam_b.family_id = "FAM_B".to_string();
        fam_b.copy_tids = vec!["tidB".to_string()];
        fam_b.copy_spans = vec![("chr1".to_string(), 1900, 2200)]; // contains the 2000-2100 placement
        fam_b.assignments = vec![(2, assign()), (3, assign())]; // indices of tied_b's two records

        let tied = tie_partner_placements(&bam_reads, (1.0, None));
        assert_eq!(
            tied.len(),
            2,
            "both reads are AS-tied across two placements each"
        );

        // min_support is 2, so a single read cannot clear it -- give each family's own read a second,
        // co-located supporter that the OTHER family still never considered.
        let bam_reads = {
            let mut v = bam_reads;
            v.push(mk("tied_a2", 1000, 200));
            v.push(mk("tied_a2", 5050, 200));
            v.push(mk("tied_b2", 2000, 300));
            v.push(mk("tied_b2", 7050, 300));
            v
        };
        fam_a.assignments.extend([(4, assign()), (5, assign())]);
        fam_b.assignments.extend([(6, assign()), (7, assign())]);
        let tied = tie_partner_placements(&bam_reads, (1.0, None));

        let a = discover_copies_for_family(&fam_a, &bam_reads, &tied);
        let b = discover_copies_for_family(&fam_b, &bam_reads, &tied);

        assert_eq!(
            a.len(),
            1,
            "family A must report exactly its own out-of-catalog site: {a:#?}"
        );
        assert_eq!(a[0].family_id, "FAM_A");
        assert_eq!(
            (a[0].chrom.as_str(), a[0].start, a[0].end),
            ("chr1", 5000, 5150)
        );
        assert_eq!(
            a[0].read_names,
            vec!["tied_a".to_string(), "tied_a2".to_string()]
        );
        assert_eq!(a[0].nearest_copy_tid, "tidA");
        // and the 7000 site, which only family B's reads support, must NOT appear under A:
        assert!(
            !a.iter().any(|d| d.start >= 7000),
            "family A must not inherit family B's reads: {a:#?}"
        );

        assert_eq!(
            b.len(),
            1,
            "family B likewise reports only its own site: {b:#?}"
        );
        assert_eq!(b[0].family_id, "FAM_B");
        assert_eq!(
            (b[0].chrom.as_str(), b[0].start, b[0].end),
            ("chr1", 7000, 7150)
        );
        assert!(
            !b.iter().any(|d| d.start == 5000),
            "family B must not inherit family A's reads: {b:#?}"
        );

        // The second half of the same fix: `existing_copies` comes from `fa.copy_spans`/`copy_tids`, so a
        // family with NO catalog copy at the tie's own position still excludes its own copies -- here,
        // stripping A's copy set makes the 1000-1100 placement surface as a candidate too (proof the
        // exclusion list is really being read from the family, not silently empty).
        let mut fam_a_no_copies = fam_a.clone();
        fam_a_no_copies.copy_spans.clear();
        fam_a_no_copies.copy_tids.clear();
        let a2 = discover_copies_for_family(&fam_a_no_copies, &bam_reads, &tied);
        assert_eq!(
            a2.len(),
            2,
            "with no catalog copies both of A's tied sites are out-of-catalog: {a2:#?}"
        );
        assert_eq!(a2[0].nearest_copy_tid, "NA");
        assert_eq!(
            opt_u64(a2[0].nearest_copy_distance),
            "NA",
            "no copy at all -> NA distance, not a sentinel"
        );
    }

    #[test]
    fn overlapping_regions_on_the_same_contig_are_rejected() {
        let mut by_contig = std::collections::BTreeMap::new();
        by_contig.insert("chr1".to_string(), vec![(100, 200), (150, 250)]);
        let err = validate_no_overlapping_regions(&by_contig).unwrap_err();
        assert!(err.to_string().contains("chr1:100-200"), "{err}");
        assert!(err.to_string().contains("chr1:150-250"), "{err}");
    }

    #[test]
    fn touching_regions_are_not_an_overlap() {
        let mut by_contig = std::collections::BTreeMap::new();
        by_contig.insert("chr1".to_string(), vec![(100, 200), (200, 300)]);
        assert!(validate_no_overlapping_regions(&by_contig).is_ok());
    }

    #[test]
    fn disjoint_regions_on_different_contigs_are_fine_even_if_the_coordinates_overlap() {
        let mut by_contig = std::collections::BTreeMap::new();
        by_contig.insert("chr1".to_string(), vec![(100, 200)]);
        by_contig.insert("chr2".to_string(), vec![(100, 200)]);
        assert!(validate_no_overlapping_regions(&by_contig).is_ok());
    }

    #[test]
    fn linearize_tsv_row_formats() {
        use rustle::linearize::{LinearizeCertificate, Verdict};
        let c = LinearizeCertificate {
            n_pool: 40,
            linearized_frac_real: 0.82,
            mean_frac_decoy: 0.01,
            delta: 0.81,
            perm_p: 0.05,
            verdict: Verdict::Linearizes,
        };
        let row = linearize_tsv_row("GWFAM1", ("chr9", 100, 200), &c);
        assert_eq!(
            row,
            "GWFAM1\tchr9\t100\t200\t40\t0.820\t0.010\t0.810\t0.0500\tLINEARIZES"
        );
    }

    #[test]
    fn read_lambda_file_parses_the_scalar() {
        let dir = std::env::temp_dir();
        let p = dir.join(format!("rustle_lam_test_{}.tsv", std::process::id()));
        std::fs::write(&p, "lambda_global\tn_single_copy_loci\n25.5\t1234\n").unwrap();
        assert_eq!(read_lambda_file(p.to_str().unwrap()), Some(25.5));
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn read_lambda_file_none_on_na_or_missing() {
        let dir = std::env::temp_dir();
        let p = dir.join(format!("rustle_lam_na_{}.tsv", std::process::id()));
        std::fs::write(&p, "lambda_global\tn_single_copy_loci\nNA\t0\n").unwrap();
        assert_eq!(read_lambda_file(p.to_str().unwrap()), None);
        assert_eq!(read_lambda_file("/nonexistent/path.tsv"), None);
        std::fs::remove_file(&p).ok();
    }

    #[test]
    fn resolve_lambda_precedence_explicit_over_file() {
        assert_eq!(resolve_lambda(Some(30.0), Some(25.0)), Some(30.0));
        assert_eq!(resolve_lambda(None, Some(25.0)), Some(25.0));
        assert_eq!(resolve_lambda(None, None), None);
    }

    #[test]
    fn anchored_support_counts_only_unique_mappers_of_the_copy() {
        // reads: (best_copy, mapq) = (0,60) (0,0) (1,60) (0,60). Copy 0's unique-mapper support is the two
        // mapq>0 reads (the mapq=0 read is a tie-break-arbitrary primary and does not count).
        let bcs = [0usize, 0, 1, 0];
        let mqs = [60u8, 0, 60, 60];
        assert_eq!(
            anchored_support(&bcs, &mqs, 0),
            2,
            "copy 0: two mapq>0 reads, the mapq=0 excluded"
        );
        assert_eq!(
            anchored_support(&bcs, &mqs, 1),
            1,
            "copy 1: one mapq>0 read"
        );
        assert_eq!(anchored_support(&bcs, &mqs, 2), 0, "copy 2: no reads");
    }

    #[test]
    fn anchored_support_is_zero_when_every_primary_is_tied() {
        // The TSPY case: every assigned read is mapq=0 -> no copy has any anchored support -> none invariant.
        let bcs = [0usize, 1, 2, 0, 1];
        let mqs = [0u8, 0, 0, 0, 0];
        for ci in 0..3 {
            assert_eq!(anchored_support(&bcs, &mqs, ci), 0);
        }
    }

    #[test]
    fn tie_invariant_threshold_is_the_locus_gate() {
        use rustle::denovo_assemble::GATE_MIN_READS;
        // The certificate boolean is anchored >= GATE_MIN_READS (=3): 2 -> false, 3 -> true.
        assert!(!(2u32 >= GATE_MIN_READS));
        assert!(3u32 >= GATE_MIN_READS);
    }

    #[test]
    fn build_copy_graph_maps_family_to_graph() {
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.n_copies = 2;
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.psv_col_pos = vec![Some(100), Some(200)];
        fa.copy_psv_alleles = vec![vec![Some(b'A'), Some(b'A')], vec![Some(b'A'), Some(b'G')]];
        fa.read_psv_obs = vec![];
        fa.assignments = vec![];
        // injected reference: A at both positions
        let ref_base = |_c: &str, _p: u64| Some(b'A');
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_copy_graph("CAFAM0", &fa, ref_base, &[], None, &eff);
        assert_eq!(g.columns.len(), 2);
        assert_eq!(g.copies.len(), 2);
        assert_eq!(g.columns[0].ref_allele, Some(b'A'));
        // graph renders the reference walk + a divergent copy
        let gfa = g.to_gfa();
        assert!(gfa.contains("P\tCAFAM0_REFERENCE"));
        assert!(gfa.contains("CAFAM0_c1_G+"));
    }

    // A discovery_coupled Assignment for read `ri` pinned to copy `best_copy` (status Assigned) — the ONLY
    // signal that makes a copy absent. Mirrors the default Assignment (copy_assign.rs) with the flag flipped.
    fn coupled_assignment(ri: usize, best_copy: usize) -> (usize, rustle::copy_assign::Assignment) {
        (
            ri,
            rustle::copy_assign::Assignment {
                best_copy,
                log_lr_margin: 10.0,
                n_decisive: 1,
                resolvable: true,
                status: AssignStatus::Assigned,
                p_value: 0.0,
                min_p_value: 0.0,
                discovery_coupled: true,
                junction_conflict: false,
                origin_rejected: false,
                n_candidates: 0,
                posterior: vec![],
                sibling_identity: 1.0,
                n_cols_vs_nearest_sibling: 0,
            },
        )
    }

    #[test]
    fn build_copy_graph_coupled_copy_colocated_is_absent_collapsed() {
        // Absence is driven by a discovery_coupled read, NOT the collapsed/rescued counts. copy1 has a
        // coupled read AND its span overlaps copy0's span => AbsentCollapsed (hidden co-located haplotype).
        // copy0 (no coupled read) stays AnnotationUnknown (no _ABSENT).
        use rustle::copy_graph::CopyStatus;
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.n_copies = 2;
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.psv_col_pos = vec![Some(100)];
        // copy0 = reference allele A; copy1 = divergent G (the absent, co-located copy).
        fa.copy_psv_alleles = vec![vec![Some(b'A')], vec![Some(b'G')]];
        // overlapping spans on the same chrom => co-located.
        fa.copy_spans = vec![("chr1".into(), 1000, 2000), ("chr1".into(), 1500, 2500)];
        fa.read_psv_obs = vec![vec![Some(b'G')]];
        fa.assignments = vec![coupled_assignment(0, 1)]; // one read, coupled to copy1
        let ref_base = |_c: &str, _p: u64| Some(b'A');
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_copy_graph("CAFAM0", &fa, ref_base, &["read0".to_string()], None, &eff);
        assert_eq!(g.copies.len(), 2);
        assert_eq!(g.copies[1].status, CopyStatus::AbsentCollapsed);
        assert!(g.copies[1].status.is_absent());
        let gfa = g.to_gfa();
        assert!(
            gfa.contains("_copy1_ABSENT"),
            "coupled co-located copy must render _ABSENT:\n{}",
            gfa
        );
        assert!(
            gfa.contains("ST:Z:absent-collapsed"),
            "expected ST:Z:absent-collapsed in:\n{}",
            gfa
        );
        // copy 0 is NOT absent (no coupled read) => AnnotationUnknown, no _ABSENT.
        assert_eq!(g.copies[0].status, CopyStatus::AnnotationUnknown);
        assert!(!g.copies[0].status.is_absent());
        assert!(
            !gfa.contains("_copy0_ABSENT"),
            "non-coupled copy must NOT be _ABSENT:\n{}",
            gfa
        );
    }

    #[test]
    fn build_copy_graph_coupled_copy_dispersed_is_absent_divergent() {
        // copy1 has a coupled read but its span is DISJOINT from copy0's (different chrom) => AbsentDivergent
        // (dispersed, no overlapping in-genome copy).
        use rustle::copy_graph::CopyStatus;
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.n_copies = 2;
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.psv_col_pos = vec![Some(100)];
        fa.copy_psv_alleles = vec![vec![Some(b'A')], vec![Some(b'G')]];
        // disjoint spans (different chrom) => dispersed.
        fa.copy_spans = vec![("chr1".into(), 1000, 2000), ("chr9".into(), 1000, 2000)];
        fa.read_psv_obs = vec![vec![Some(b'G')]];
        fa.assignments = vec![coupled_assignment(0, 1)];
        let ref_base = |_c: &str, _p: u64| Some(b'A');
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_copy_graph("CAFAM0", &fa, ref_base, &["read0".to_string()], None, &eff);
        assert_eq!(g.copies[1].status, CopyStatus::AbsentDivergent);
        let gfa = g.to_gfa();
        assert!(
            gfa.contains("_copy1_ABSENT"),
            "dispersed coupled copy must render _ABSENT:\n{}",
            gfa
        );
        assert!(
            gfa.contains("ST:Z:absent-divergent"),
            "expected ST:Z:absent-divergent in:\n{}",
            gfa
        );
        assert_eq!(g.copies[0].status, CopyStatus::AnnotationUnknown);
    }

    #[test]
    fn build_copy_graph_gstm_regression_no_coupled_reads_no_absent() {
        // REGRESSION for the GSTM bug: collapsed_copies (9) >> n_copies (3) with NO discovery_coupled reads.
        // The old code let absent_tail_start underflow to 0 and mislabeled ALL 3 in-genome copies _ABSENT.
        // Correct behavior: no coupled read => NO copy is absent; all are AnnotationUnknown, no _ABSENT.
        use rustle::copy_graph::CopyStatus;
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.n_copies = 3;
        fa.copy_tids = vec!["c0".into(), "c1".into(), "c2".into()];
        fa.psv_col_pos = vec![Some(100)];
        fa.copy_psv_alleles = vec![vec![Some(b'A')], vec![Some(b'C')], vec![Some(b'G')]];
        fa.read_psv_obs = vec![];
        fa.assignments = vec![]; // NO discovery_coupled reads (no --absent-copies)
        fa.collapsed_copies = 9; // diagnostic count, far exceeds n_copies — must NOT force absence.
        fa.rescued_copies = 0;
        let ref_base = |_c: &str, _p: u64| Some(b'A');
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_copy_graph("CAFAM0", &fa, ref_base, &[], None, &eff);
        assert_eq!(g.copies.len(), 3);
        for ci in 0..3 {
            assert_eq!(
                g.copies[ci].status,
                CopyStatus::AnnotationUnknown,
                "copy {} must be in-genome",
                ci
            );
            assert!(
                !g.copies[ci].status.is_absent(),
                "copy {} must NOT be absent",
                ci
            );
        }
        let gfa = g.to_gfa();
        assert!(
            !gfa.contains("_ABSENT"),
            "no copy may render _ABSENT when no read is discovery_coupled:\n{}",
            gfa
        );
        assert!(
            !gfa.contains("absent-collapsed"),
            "no absent-collapsed tag expected:\n{}",
            gfa
        );
    }

    #[test]
    fn build_copy_graph_fills_mi_from_copy_map_identity() {
        use rustle::copy_graph::CopyStatus;
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.psv_col_pos = vec![Some(100)];
        fa.copy_psv_alleles = vec![vec![Some(b'A')], vec![Some(b'G')]];
        // copy1 has a remap identity but NO discovery_coupled read: copy_map_identity feeds the MI tag
        // ONLY and must NOT flip absent status — so copy1 stays IN-GENOME (AnnotationUnknown, no --gff).
        fa.copy_map_identity = vec![None, Some(0.952)];
        fa.assignments = vec![]; // no discovery_coupled reads => no absence
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_copy_graph("CAFAM0", &fa, |_c, _p| Some(b'A'), &[], None, &eff);
        // copy1 is in-genome, NOT absent (the LOCK on the copy_map_identity-drives-absence bug).
        assert_eq!(
            g.copies[1].status,
            CopyStatus::AnnotationUnknown,
            "copy_map_identity alone must NOT make a copy absent"
        );
        assert!(!g.copies[1].status.is_absent());
        let gfa = g.to_gfa();
        // P-line name is EXACTLY CAFAM0_copy1 (the trailing tab excludes CAFAM0_copy1_ABSENT).
        let c1 = gfa
            .lines()
            .find(|l| l.starts_with("P\tCAFAM0_copy1\t"))
            .expect("copy1 must be P\\tCAFAM0_copy1 (NOT _ABSENT)");
        assert!(
            !gfa.contains("CAFAM0_copy1_ABSENT"),
            "copy_map_identity must not render _ABSENT:\n{}",
            gfa
        );
        assert!(c1.contains("MI:f:0.952"), "copy1 MI missing: {}", c1);
        assert!(
            c1.contains("ST:Z:annotation-unknown"),
            "copy1 must carry a non-absent ST:Z: status: {}",
            c1
        );
        let c0 = gfa
            .lines()
            .find(|l| l.starts_with("P\tCAFAM0_copy0\t"))
            .unwrap();
        assert!(!c0.contains("MI:f:"), "copy0 must omit MI: {}", c0);
    }

    #[test]
    fn build_exon_graph_makes_copy_specific_arm() {
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.copy_spans = vec![("chr1".into(), 0, 400), ("chr1".into(), 0, 400)];
        // copy0 introns skip 100-300 (exons 0-100, 300-400); copy1 has an extra exon (exons 0-100,150-250,300-400)
        fa.copy_introns = vec![vec![(100, 300)], vec![(100, 150), (250, 300)]];
        fa.copy_map_identity = vec![None, Some(0.95)];
        // copy1 is reference-ABSENT via a discovery_coupled read (the v1 absence mechanism — NOT
        // copy_map_identity, which feeds only the MI tag); its span overlaps copy0 => AbsentCollapsed.
        fa.assignments = vec![coupled_assignment(0, 1)];
        let eff: Vec<AssignStatus> = fa.assignments.iter().map(|(_, a)| a.status).collect();
        let g = build_exon_graph("CAFAM0", &fa, None, &eff);
        // copy1 walks one more class than copy0
        assert!(g.copies[1].exon_nodes.len() > g.copies[0].exon_nodes.len());
        let gfa = g.to_gfa(|ec| vec![b'A'; (ec.end - ec.start) as usize]);
        assert!(gfa.contains("P\tCAFAM0_REFERENCE"));
        assert!(gfa.lines().any(|l| l.starts_with("P\tCAFAM0_copy1_ABSENT")));
    }

    #[test]
    fn annotation_axis_from_intervals() {
        use rustle::copy_graph::CopyStatus;
        use rustle::denovo_pipeline::FamilyAssignment;
        let mut fa = FamilyAssignment::empty();
        fa.chrom = "chr1".into();
        fa.copy_tids = vec!["c0".into(), "c1".into()];
        fa.copy_spans = vec![("chr1".into(), 1000, 2000), ("chr1".into(), 5000, 6000)];
        fa.psv_col_pos = vec![Some(1500)];
        fa.copy_psv_alleles = vec![vec![Some(b'A')], vec![Some(b'A')]];
        // annotation covers only copy0's span
        let ann = vec![("chr1".to_string(), 900u64, 2100u64)];
        let s0 = annotation_status(&fa, 0, Some(&ann));
        let s1 = annotation_status(&fa, 1, Some(&ann));
        assert_eq!(s0, CopyStatus::InGenomeAnnotated);
        assert_eq!(s1, CopyStatus::InGenomeUnannotated);
        assert_eq!(
            annotation_status(&fa, 1, None),
            CopyStatus::AnnotationUnknown
        );
    }

    #[test]
    fn parse_annotation_bed_with_numeric_name() {
        // Regression: a BED6 line whose NAME column (col 3) is numeric must NOT be misread as GFF (which would
        // yield (4,5) from cols 3/4). Extension-first dispatch (`.bed` => BED cols 0/1/2) keeps it correct.
        let dir = std::env::temp_dir();
        let bed = dir.join(format!("rustle_task8_ann_{}.bed", std::process::id()));
        std::fs::write(&bed, "chr1\t1000\t2000\t5\t0\t+\n").unwrap();
        let got = parse_annotation(bed.to_str().unwrap()).unwrap();
        std::fs::remove_file(&bed).ok();
        assert_eq!(
            got,
            vec![("chr1".to_string(), 1000u64, 2000u64)],
            "BED numeric-name line must NOT parse as (4,5)"
        );

        // A GFF/GTF file still parses cols 3/4 with the 1-based -> 0-based start conversion.
        let gff = dir.join(format!("rustle_task8_ann_{}.gff3", std::process::id()));
        std::fs::write(
            &gff,
            "##gff-version 3\nchr1\tsrc\tgene\t1000\t2000\t.\t+\t.\tID=g1\n",
        )
        .unwrap();
        let got = parse_annotation(gff.to_str().unwrap()).unwrap();
        std::fs::remove_file(&gff).ok();
        assert_eq!(
            got,
            vec![("chr1".to_string(), 999u64, 2000u64)],
            "GFF cols 3/4, 1-based start -> 0-based"
        );
    }

    // ------------------------------------------------------------------------------------ --polish-junction-snap

    /// A deterministic ACGT contig (LCG), so no two windows repeat by accident.
    fn snap_seq(n: usize) -> Vec<u8> {
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    }

    fn snap_tx(
        tid: &str,
        gene: &str,
        strand: &str,
        reads: u64,
        exons: &[(i64, i64)],
    ) -> Vec<String> {
        let at = format!("gene_id \"{gene}\"; transcript_id \"{tid}\";");
        let mut v = vec![format!(
            "chr1\trustle\ttranscript\t{}\t{}\t.\t{strand}\t.\t{at} reads \"{reads}\"; matched_reads \"0\";",
            exons[0].0,
            exons[exons.len() - 1].1
        )];
        for (k, (s, e)) in exons.iter().enumerate() {
            v.push(format!(
                "chr1\trustle\texon\t{s}\t{e}\t.\t{strand}\t.\t{at} exon_number \"{}\";",
                k + 1
            ));
        }
        v
    }

    fn snap_ev(pairs: &[((i64, i64), (i64, i64), [u32; 4])]) -> SnapEvidence {
        pairs.iter().map(|&(x, y, e)| ((x, y), e)).collect()
    }

    /// The fixture of the read-equivalent snap: MAJ carries J = (200, 300) with 10 reads, MIN carries K = (200, 303)
    /// (a 3-bp NAGNAG-like acceptor shift) with 2, MIN2 carries K plus a second intron with 1.
    fn snap_fixture() -> Vec<String> {
        let mut l = Vec::new();
        l.extend(snap_tx("MAJ", "G", "+", 10, &[(101, 200), (301, 400)]));
        l.extend(snap_tx("MIN", "G", "+", 2, &[(101, 200), (304, 400)]));
        l.extend(snap_tx(
            "MIN2",
            "G",
            "+",
            1,
            &[(101, 200), (304, 400), (501, 600)],
        ));
        l
    }
    const SNAP_J: (i64, i64) = (200, 300);
    const SNAP_K: (i64, i64) = (200, 303);

    /// `--polish-junction-ratio`: off and a ratio the pair does not reach leave the lines alone; at a ratio it reaches
    /// (MAJ 10 reads on J against 3 on K) K is re-placed, MIN collapses into MAJ with summed reads and MIN2 is rewritten.
    #[test]
    fn junction_ratio_replaces_by_support_and_collapses() {
        for r in [0.0, 4.0] {
            let mut l = snap_fixture();
            let st = junction_ratio_replace(&mut l, r);
            assert_eq!(l, snap_fixture(), "ratio {r}");
            assert_eq!((st.near_pairs, st.rewritten, st.collapsed), (0, 0, 0));
        }
        let mut l = snap_fixture();
        let st = junction_ratio_replace(&mut l, 3.0);
        assert_eq!((st.near_pairs, st.rewritten, st.collapsed), (1, 2, 1));
        let txs = snap_parse(&l);
        let ids: Vec<&str> = txs.iter().map(|t| t.tid.as_str()).collect();
        assert_eq!(ids, ["MAJ", "MIN2"]);
        assert_eq!(txs[0].reads, 12);
        assert_eq!(txs[1].chain()[0], SNAP_J);
        assert!(l.iter().any(|x| x.contains("replaced_from \"MIN\"")));
        assert!(l.iter().any(|x| x.contains("transcript_id \"MIN2\"") && x.contains("junction_replaced \"1\"")));
        // strands are separate: the same pair on the other strand is not touched by this one
        let mut l = snap_fixture();
        l.extend(snap_tx("REV", "H", "-", 1, &[(101, 200), (304, 400)]));
        junction_ratio_replace(&mut l, 3.0);
        let rev = snap_parse(&l).into_iter().find(|t| t.tid == "REV").unwrap();
        assert_eq!(rev.chain()[0], SNAP_K);
    }

    /// audit 2026-12-03: two models that share a chain before the move (the pieces of `--polish-tss split`) stay two,
    /// and two introns with equal support do not replace each other at ratio 1.
    #[test]
    fn junction_ratio_keeps_split_twins_and_equal_introns() {
        let mut l = snap_fixture();
        l.extend(snap_tx("MIN2_tss2", "G", "+", 1, &[(151, 200), (304, 400), (501, 600)]));
        let st = junction_ratio_replace(&mut l, 2.0);
        assert_eq!((st.rewritten, st.collapsed), (3, 1));
        let txs = snap_parse(&l);
        let ids: Vec<&str> = txs.iter().map(|t| t.tid.as_str()).collect();
        assert_eq!(ids, ["MAJ", "MIN2", "MIN2_tss2"]);
        assert!(txs[1..].iter().all(|t| t.chain()[0] == SNAP_J && t.reads == 1));
        let mut eq = Vec::new();
        eq.extend(snap_tx("A", "G", "+", 5, &[(101, 200), (301, 400)]));
        eq.extend(snap_tx("B", "G", "+", 5, &[(101, 200), (304, 400)]));
        let before = eq.clone();
        let st = junction_ratio_replace(&mut eq, 1.0);
        assert_eq!(eq, before);
        assert_eq!((st.near_pairs, st.rewritten, st.collapsed), (0, 0, 0));
    }

    /// `off` never touches the lines and never asks for evidence; `reads` with K proven by its own reads leaves the
    /// lines byte-identical too.
    #[test]
    fn junction_snap_off_is_byte_identical() {
        let seq = snap_seq(1000);
        let mut l = snap_fixture();
        let st = junction_snap(&mut l, "off", &seq, |_| {
            panic!("off must not read evidence")
        })
        .unwrap();
        assert_eq!(l, snap_fixture());
        assert_eq!((st.near_pairs, st.rewritten, st.collapsed), (0, 0, 0));
        // the design's WOBBLE case: K's own reads carry the 3 nt, so K is proven and nothing moves
        let proven = snap_ev(&[
            (SNAP_K, SNAP_J, [3, 3, 0, 0]),
            (SNAP_J, SNAP_K, [10, 10, 0, 0]),
        ]);
        let mut l = snap_fixture();
        let st = junction_snap(&mut l, "reads", &seq, |_| Ok((proven.clone(), 13, 20))).unwrap();
        assert_eq!(l, snap_fixture());
        assert_eq!(
            (st.near_pairs, st.read_snapped, st.rewritten, st.collapsed),
            (1, 0, 0, 0)
        );
    }

    /// Sequence equivalence = the same shift on both sides AND a direct repeat of the moved bases. A NAGNAG
    /// acceptor-only shift, a donor-only shift, unequal shifts and a same-shift move without the repeat are not.
    #[test]
    fn sequence_equivalent_shift_detected() {
        let mut seq = snap_seq(1000);
        // s = +2: g[100..102] == g[200..202]; s = -3: g[97..100] == g[197..200]
        seq[200] = seq[100];
        seq[201] = seq[101];
        for k in 0..3 {
            seq[197 + k] = seq[97 + k];
        }
        assert!(snap_equivalent(&seq, (100, 200), (102, 202)));
        assert!(snap_equivalent(&seq, (100, 200), (97, 197)));
        assert!(
            !snap_equivalent(&seq, (100, 200), (100, 203)),
            "acceptor-only (NAGNAG) shift"
        );
        assert!(
            !snap_equivalent(&seq, (100, 200), (104, 200)),
            "donor-only shift"
        );
        assert!(
            !snap_equivalent(&seq, (100, 200), (102, 203)),
            "unequal shifts"
        );
        let mut other = seq.clone();
        other[201] = if seq[101] == b'A' { b'C' } else { b'A' };
        assert!(
            !snap_equivalent(&other, (100, 200), (102, 202)),
            "no direct repeat"
        );
        assert!(
            !snap_equivalent(&seq, (100, 200), (100, 200)),
            "a junction is not a shift of itself"
        );
    }

    /// `equiv`: the representative is the canonical class first, then pooled support, then leftmost; the rep keeps
    /// its junction and the other moves onto it whatever the supports.
    #[test]
    fn equiv_prefers_canonical_then_support_then_left() {
        use std::collections::BTreeMap;
        let base = snap_seq(1000);
        // J1 = (100, 200) and J2 = (101, 201) are equivalent (g[100] == g[200])
        let mut seq = base.clone();
        seq[200] = seq[100];
        let (j1, j2) = ((100, 200), (101, 201));
        assert!(snap_equivalent(&seq, j1, j2));
        let groups: BTreeMap<(String, String), BTreeMap<(i64, i64), Vec<(i64, i64)>>> = [(
            ("+".to_string(), "G".to_string()),
            [(j1, vec![j2]), (j2, vec![j1])].into_iter().collect(),
        )]
        .into_iter()
        .collect();
        let sup = |a: u64, b: u64| -> DetHashMap<(String, (i64, i64)), u64> {
            [(("+".to_string(), j1), a), (("+".to_string(), j2), b)]
                .into_iter()
                .collect()
        };
        let rep_of = |seq: &[u8], s: &DetHashMap<(String, (i64, i64)), u64>| {
            let (m, n_eq, n_reads) = snap_remap("equiv", seq, &groups, s, &SnapEvidence::default());
            assert_eq!((m.len(), n_eq, n_reads), (1, 1, 0));
            *m.values().next().unwrap()
        };
        // both non-canonical (no GT..AG here): more support wins, then leftmost
        assert!(snap_motif_rank(&seq, j1, "+") == 3 && snap_motif_rank(&seq, j2, "+") == 3);
        assert_eq!(rep_of(&seq, &sup(1, 9)), j2);
        assert_eq!(rep_of(&seq, &sup(9, 1)), j1);
        assert_eq!(rep_of(&seq, &sup(5, 5)), j1, "tie: leftmost");
        // make J1 GT-AG (donor g[100..102] = GT, acceptor g[198..200] = AG, and g[200] = g[100] keeps the repeat)
        let mut canon = base.clone();
        canon[100] = b'G';
        canon[101] = b'T';
        canon[198] = b'A';
        canon[199] = b'G';
        canon[200] = b'G';
        assert_eq!(snap_motif_rank(&canon, j1, "+"), 0);
        assert!(snap_equivalent(&canon, j1, j2) && snap_motif_rank(&canon, j2, "+") > 0);
        assert_eq!(rep_of(&canon, &sup(1, 9)), j1, "canonical beats support");
        // on '-' the same intron reads CT..AC, which is GT-AG in transcript orientation
        let mut minus = base;
        minus[100] = b'C';
        minus[101] = b'T';
        minus[198] = b'A';
        minus[199] = b'C';
        assert_eq!(snap_motif_rank(&minus, j1, "-"), 0);
    }

    /// K (2 reads, neither proves K; J's reads prove J) moves onto J: MIN collapses into MAJ with the reads summed and
    /// `snapped_from`, MIN2 keeps its id with the moved exon and `snapped "1"`, and TPM normalises over the sum.
    #[test]
    fn read_contradicted_minor_is_snapped_and_collapsed() {
        let seq = snap_seq(1000);
        let ev = snap_ev(&[
            (SNAP_K, SNAP_J, [3, 1, 1, 1]),
            (SNAP_J, SNAP_K, [10, 9, 1, 0]),
        ]);
        let mut l = snap_fixture();
        let mut asked = 0;
        let st = junction_snap(&mut l, "reads", &seq, |p| {
            asked += 1;
            assert_eq!(p.keys().copied().collect::<Vec<_>>(), vec![SNAP_J, SNAP_K]);
            Ok((ev.clone(), 13, 40))
        })
        .unwrap();
        assert_eq!(asked, 1);
        assert_eq!(
            (
                st.near_pairs,
                st.equivalent,
                st.read_snapped,
                st.rewritten,
                st.collapsed
            ),
            (1, 0, 1, 2, 1)
        );
        assert_eq!((st.evidence_reads, st.records), (13, 40));
        let tx: Vec<&String> = l.iter().filter(|x| x.contains("\ttranscript\t")).collect();
        assert_eq!(tx.len(), 2);
        assert!(
            tx[0].contains(
                "transcript_id \"MAJ\"; reads \"12\"; matched_reads \"0\"; snapped_from \"MIN\";"
            ),
            "{}",
            tx[0]
        );
        assert!(
            tx[1].contains("transcript_id \"MIN2\"; reads \"1\";")
                && tx[1].ends_with(" snapped \"1\";"),
            "{}",
            tx[1]
        );
        assert!(
            !l.iter().any(|x| x.contains("transcript_id \"MIN\";")),
            "the collapsed member's lines are gone"
        );
        let min2: Vec<(i64, i64)> = l
            .iter()
            .filter(|x| x.contains("\texon\t") && x.contains("\"MIN2\""))
            .map(|x| {
                let f: Vec<&str> = x.split('\t').collect();
                (f[3].parse().unwrap(), f[4].parse().unwrap())
            })
            .collect();
        assert_eq!(min2, vec![(101, 200), (301, 400), (501, 600)]);
        annotate_tpm(&mut l);
        let maj = l
            .iter()
            .find(|x| x.contains("\ttranscript\t") && x.contains("\"MAJ\""))
            .unwrap();
        assert!(
            maj.contains(&format!("TPM \"{:.6}\"", 12.0 / 13.0 * 1e6)),
            "{maj}"
        );
    }

    /// A junction whose own reads prove it stays, even when a better-supported partner's reads prove the partner.
    #[test]
    fn read_proven_nagnag_is_kept() {
        let seq = snap_seq(1000);
        // exactly the floor (2) of K's reads prove K
        let ev = snap_ev(&[
            (SNAP_K, SNAP_J, [2, 2, 0, 0]),
            (SNAP_J, SNAP_K, [10, 10, 0, 0]),
        ]);
        let mut l = snap_fixture();
        junction_snap(&mut l, "reads", &seq, |_| Ok((ev.clone(), 12, 12))).unwrap();
        assert_eq!(l, snap_fixture());
        // K with no read of its own is left alone too (absence of evidence is not a contradiction)
        let ev = snap_ev(&[(SNAP_J, SNAP_K, [10, 10, 0, 0])]);
        let mut l = snap_fixture();
        junction_snap(&mut l, "reads", &seq, |_| Ok((ev.clone(), 10, 10))).unwrap();
        assert_eq!(l, snap_fixture());
        // and J must be proven: J's reads that do not beat K leave K where it is
        let ev = snap_ev(&[
            (SNAP_K, SNAP_J, [3, 0, 3, 0]),
            (SNAP_J, SNAP_K, [10, 1, 9, 0]),
        ]);
        let mut l = snap_fixture();
        junction_snap(&mut l, "reads", &seq, |_| Ok((ev.clone(), 13, 13))).unwrap();
        assert_eq!(l, snap_fixture());
    }

    /// A move that would empty an exon is skipped (the transcript keeps K), while another transcript carrying K moves.
    #[test]
    fn snap_never_empties_an_exon() {
        let seq = snap_seq(1000);
        let (j, k) = ((200, 310), (200, 303));
        let mut l = Vec::new();
        l.extend(snap_tx("MAJ", "G", "+", 10, &[(101, 200), (311, 400)]));
        // SHORT's second exon is 304..306: moving its acceptor to 311 would empty it
        l.extend(snap_tx(
            "SHORT",
            "G",
            "+",
            2,
            &[(101, 200), (304, 306), (401, 500)],
        ));
        l.extend(snap_tx(
            "LONG",
            "G",
            "+",
            1,
            &[(101, 200), (304, 350), (401, 500)],
        ));
        let before = l.clone();
        let ev = snap_ev(&[(k, j, [3, 0, 0, 3]), (j, k, [10, 10, 0, 0])]);
        let st = junction_snap(&mut l, "reads", &seq, |_| Ok((ev.clone(), 13, 13))).unwrap();
        assert_eq!((st.read_snapped, st.rewritten, st.collapsed), (1, 1, 0));
        let short = |v: &[String]| -> Vec<String> {
            v.iter()
                .filter(|x| x.contains("\"SHORT\""))
                .cloned()
                .collect()
        };
        assert_eq!(short(&l), short(&before));
        assert!(l
            .iter()
            .any(|x| x.contains("\texon\t311\t350\t") && x.contains("\"LONG\"")));
    }

    /// A junction that was snapped never absorbs a third one, and one that absorbed is never snapped itself.
    #[test]
    fn absorbed_junction_never_absorbs() {
        use std::collections::BTreeMap;
        let seq = snap_seq(1000);
        // J = (200, 300) 10 reads; K = (200, 308) 5 reads, within 10 bp of J and of L; L = (200, 316) 1 read, 16 bp from J
        let (j, k, lj) = ((200, 300), (200, 308), (200, 316));
        let groups: BTreeMap<(String, String), BTreeMap<(i64, i64), Vec<(i64, i64)>>> = [(
            ("+".to_string(), "G".to_string()),
            [(j, vec![k]), (k, vec![j, lj]), (lj, vec![k])]
                .into_iter()
                .collect(),
        )]
        .into_iter()
        .collect();
        let sup: DetHashMap<(String, (i64, i64)), u64> = [
            (("+".to_string(), j), 10),
            (("+".to_string(), k), 5),
            (("+".to_string(), lj), 1),
        ]
        .into_iter()
        .collect();
        // every contradicted/proven relation holds: K is not proven against J or L, L not against K
        let ev = snap_ev(&[
            (k, j, [5, 0, 5, 0]),
            (j, k, [10, 10, 0, 0]),
            (lj, k, [1, 0, 1, 0]),
            (k, lj, [5, 5, 0, 0]),
        ]);
        let (m, _, n) = snap_remap("reads", &seq, &groups, &sup, &ev);
        assert_eq!(n, 1);
        assert_eq!(
            m.into_iter().collect::<Vec<_>>(),
            vec![(("+".to_string(), "G".to_string(), k), j)]
        );
        // a junction that absorbed one is never snapped: A = (200, 300) and B = (200, 308) tie at 5 reads (A first,
        // leftmost; both acceptors TT so the canonical rank ties too), C = (200, 292) 1 read is 8 bp from A and 16 from
        // B. A absorbs C; B's reads prove B over A and A's do not prove A over B, which would snap A onto B, but A is
        // now a representative, so C -> A stays one hop.
        let mut seq2 = seq.clone();
        for p in [290usize, 298, 306] {
            seq2[p] = b'T';
            seq2[p + 1] = b'T';
        }
        let (a, b, c) = ((200, 300), (200, 308), (200, 292));
        let groups2: BTreeMap<(String, String), BTreeMap<(i64, i64), Vec<(i64, i64)>>> = [(
            ("+".to_string(), "G".to_string()),
            [(a, vec![b, c]), (b, vec![a]), (c, vec![a])]
                .into_iter()
                .collect(),
        )]
        .into_iter()
        .collect();
        let sup2: DetHashMap<(String, (i64, i64)), u64> = [
            (("+".to_string(), a), 5),
            (("+".to_string(), b), 5),
            (("+".to_string(), c), 1),
        ]
        .into_iter()
        .collect();
        let ev2 = snap_ev(&[
            (c, a, [1, 0, 1, 0]),
            (a, c, [5, 5, 0, 0]),
            (a, b, [5, 0, 5, 0]),
            (b, a, [5, 5, 0, 0]),
        ]);
        let (m2, _, _) = snap_remap("reads", &seq2, &groups2, &sup2, &ev2);
        let got: Vec<((i64, i64), (i64, i64))> =
            m2.into_iter().map(|((_, _, x), y)| (x, y)).collect();
        assert_eq!(got, vec![(c, a)]);
    }

    /// Pairs exist only inside one locus and strand: the same coordinates in another `gene_id` or on the other strand
    /// are not a pair, so nothing is asked of the BAM and nothing moves.
    #[test]
    fn snap_scoped_to_locus_and_strand() {
        let seq = snap_seq(1000);
        for (gene, strand) in [("G2", "+"), ("G", "-")] {
            let mut l = Vec::new();
            l.extend(snap_tx("MAJ", "G", "+", 10, &[(101, 200), (301, 400)]));
            l.extend(snap_tx("MIN", gene, strand, 2, &[(101, 200), (304, 400)]));
            let before = l.clone();
            let st = junction_snap(&mut l, "reads", &seq, |_| {
                panic!("no near pair, no evidence")
            })
            .unwrap();
            assert_eq!(st.near_pairs, 0);
            assert_eq!(l, before);
        }
    }

    /// The snap runs on the polish INPUT, so the §6q6 fuzzy pass 0 sees the snapped, read-summed set: OTHER (11
    /// reads, 5 bp from J, proven) would absorb MAJ (10) under `--polish-fuzzy-junction 5` alone, but after the snap
    /// MAJ carries 12 and absorbs OTHER instead. The collapsed MIN is gone before the polish, so it has no drop site.
    #[test]
    fn snap_runs_before_fuzzy_and_ism() {
        let seq = snap_seq(1000);
        let other = (200, 305);
        let build = || {
            let mut l = snap_fixture();
            l.extend(snap_tx("OTHER", "G", "+", 11, &[(101, 200), (306, 400)]));
            l
        };
        let fuzzy_sites = |l: &[String]| {
            let (drop, sites, _) = polish_drop_set(
                l, "full", 0.0, 0.0, false, false, false, 1.0, false, 5, false, 0, 0.0,
            );
            let mut d: Vec<(String, &str)> = drop
                .into_iter()
                .map(|t| {
                    let s = sites[&t];
                    (t, s)
                })
                .collect();
            d.sort();
            d
        };
        // fuzzy alone: OTHER (11) is the bucket's best and absorbs MAJ and MIN
        let alone = fuzzy_sites(&build());
        assert!(
            alone.contains(&("MAJ".to_string(), "fuzzy"))
                && alone.contains(&("MIN".to_string(), "fuzzy")),
            "{alone:?}"
        );
        // snap first (OTHER, J and K are each proven against each other except K against J)
        let ev = snap_ev(&[
            (SNAP_K, SNAP_J, [2, 0, 2, 0]),
            (SNAP_J, SNAP_K, [10, 10, 0, 0]),
            (other, SNAP_J, [11, 11, 0, 0]),
            (SNAP_J, other, [10, 10, 0, 0]),
            (other, SNAP_K, [11, 11, 0, 0]),
            (SNAP_K, other, [2, 2, 0, 0]),
        ]);
        let mut l = build();
        junction_snap(&mut l, "reads", &seq, |_| Ok((ev.clone(), 23, 23))).unwrap();
        let after = fuzzy_sites(&l);
        assert!(after.contains(&("OTHER".to_string(), "fuzzy")), "{after:?}");
        assert!(
            !after.iter().any(|(t, _)| t == "MAJ" || t == "MIN"),
            "{after:?}"
        );
    }

    /// One read's evidence: its own bases around the junction point (soft clip counted in the query offset) align
    /// exactly at X and worse at a 3-bp acceptor shift; a read past the per-junction cap is not examined.
    #[test]
    fn snap_tally_read_counts_own_placement() {
        use std::collections::BTreeMap;
        let seq = snap_seq(1000);
        let (x, y) = ((200, 300), (200, 303));
        let partners: BTreeMap<(i64, i64), Vec<(i64, i64)>> =
            [(x, vec![y]), (y, vec![x])].into_iter().collect();
        let wins: DetHashMap<(i64, i64), Vec<u8>> =
            [x, y].iter().map(|&j| (j, snap_window(&seq, j))).collect();
        let want: DetHashSet<(i64, i64)> = [x, y].into_iter().collect();
        // 5 soft-clipped bases, then seq[100..200] + seq[300..400]: 100M 100N 100M from 100
        let read: Vec<u8> = [&b"NNNNN"[..], &seq[100..200], &seq[300..400]].concat();
        let ops = [(b'S', 5), (b'M', 100), (b'N', 100), (b'M', 100)];
        let (mut nreads, mut ev) = (DetHashMap::default(), SnapEvidence::default());
        assert!(snap_tally_read(
            100,
            &ops,
            &read,
            &want,
            &wins,
            &partners,
            &mut nreads,
            &mut ev
        ));
        assert_eq!(ev[&(x, y)], [1, 1, 0, 0]);
        assert!(!ev.contains_key(&(y, x)), "the read does not carry Y");
        // a read without X exactly (acceptor at 301) contributes nothing
        let ops2 = [(b'M', 100), (b'N', 101), (b'M', 99)];
        assert!(!snap_tally_read(
            100,
            &ops2,
            &read[5..],
            &want,
            &wins,
            &partners,
            &mut nreads,
            &mut ev
        ));
        // the cap
        nreads.insert(x, SNAP_CAP);
        assert!(!snap_tally_read(
            100,
            &ops,
            &read,
            &want,
            &wins,
            &partners,
            &mut nreads,
            &mut ev
        ));
        assert_eq!(ev[&(x, y)], [1, 1, 0, 0]);
    }

    // ---- --gtf-regroup (RG3): the fixtures of the frozen `test_rg3.py` 03e10572, in the same order ----

    /// One transcript's GTF lines the way the assembler emits them (transcript line, then exons).
    fn rg_tx(
        chrom: &str,
        gene: &str,
        tid: &str,
        reads: u64,
        exons: &[(i64, i64)],
        strand: &str,
    ) -> Vec<String> {
        let (s, e) = (exons[0].0, exons[exons.len() - 1].1);
        let mut v = vec![format!(
            "{chrom}\trustle\ttranscript\t{s}\t{e}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{tid}\"; reads \"{reads}\";"
        )];
        for (k, (a, b)) in exons.iter().enumerate() {
            v.push(format!(
                "{chrom}\trustle\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{tid}\"; exon_number \"{}\";",
                k + 1
            ));
        }
        v
    }

    /// Regroup `lines` and return ({transcript_id: output gene_id}, the stats, the output lines).
    fn rg_run(lines: Vec<String>) -> (Vec<(String, String)>, RegroupStats, Vec<String>) {
        let mut l = lines;
        let st = regroup_gtf_lines(&mut l).expect("regroup");
        let got: Vec<(String, String)> = l
            .iter()
            .filter(|x| x.contains("\ttranscript\t"))
            .map(|x| {
                let a = x.split('\t').nth(8).unwrap();
                (
                    re_attr(a, "transcript_id").unwrap(),
                    re_attr(a, "gene_id").unwrap_or_default(),
                )
            })
            .collect();
        (got, st, l)
    }

    fn rg_pairs(v: &[(&str, &str)]) -> Vec<(String, String)> {
        v.iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect()
    }

    /// A line with its `gene_id "..."` attribute removed (rg3.py's assert 1: nothing else may change).
    fn rg_strip_gene(line: &str) -> String {
        match line.find("gene_id \"") {
            Some(i) => {
                let j = line[i + 9..].find('"').unwrap() + i + 9;
                format!("{}{}", &line[..i], &line[j + 1..])
            }
            None => line.to_string(),
        }
    }

    /// A ghost (the polish dropped the bridge between a and c: exon-disjoint) splits; more reads keeps the name; the
    /// other piece is `.rg2`; nothing but gene_id changes and every line of the relabelled transcript is rewritten.
    #[test]
    fn regroup_ghost_splits_and_keeps_the_deeper_piece() {
        let mut src = rg_tx("c1", "G", "a", 10, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "c", 3, &[(100, 110), (200, 210)], "+"));
        let (got, st, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("c", "G.rg2")]));
        assert_eq!(
            st,
            RegroupStats {
                gene_ids: 1,
                gene_ids_split: 1,
                pieces_added: 1,
                transcripts_relabelled: 1,
                lines_changed: 3
            }
        );
        assert_eq!(out.len(), src.len());
        for (a, b) in src.iter().zip(out.iter()) {
            assert_eq!(rg_strip_gene(a), rg_strip_gene(b));
        }
        assert_eq!(out[3], "c1\trustle\ttranscript\t100\t210\t.\t+\t.\tgene_id \"G.rg2\"; transcript_id \"c\"; reads \"3\";");
        // idempotent: a second pass finds nothing to split
        let (got2, st2, out2) = rg_run(out.clone());
        assert_eq!(got2, got);
        assert_eq!(st2.gene_ids_split, 0);
        assert_eq!(out2, out);
    }

    /// A tid collision (two exon-disjoint pre-polish components with one base tid) splits; the deeper piece keeps
    /// the name even when it comes second.
    #[test]
    fn regroup_collision_splits_deeper_second_piece_keeps_name() {
        let mut src = rg_tx("c1", "G", "a", 2, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "b", 9, &[(500, 510), (540, 550)], "+"));
        let (got, st, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G.rg2"), ("b", "G")]));
        assert_eq!(st.transcripts_relabelled, 1);
    }

    /// An unsplit gene keeps its name, including one whose pre-polish representative was dropped (`x.2` survives,
    /// the base tid `DN_c1_0_2` does not): the run is byte-identical, which is also the "nothing to split" contract.
    #[test]
    fn regroup_unsplit_gene_keeps_name_byte_identical() {
        let mut src = rg_tx("c1", "DN_c1_0_2", "x.2", 1, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "DN_c1_0_2", "y", 1, &[(1, 10), (20, 40)], "+"));
        let (got, st, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("x.2", "DN_c1_0_2"), ("y", "DN_c1_0_2")]));
        assert_eq!(
            st,
            RegroupStats {
                gene_ids: 1,
                ..Default::default()
            }
        );
        assert_eq!(out, src);
        // split-only: two gene_ids that overlap stay two gene_ids
        let mut src = rg_tx("c1", "G", "a", 3, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "H", "b", 3, &[(1, 10), (20, 30)], "+"));
        let (got, st, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "H")]));
        assert_eq!(
            st,
            RegroupStats {
                gene_ids: 2,
                ..Default::default()
            }
        );
        assert_eq!(out, src);
        // comment lines and a transcript without a gene_id pass through untouched
        let mut src = vec!["# header".to_string()];
        src.push(
            "c1\trustle\ttranscript\t1\t30\t.\t+\t.\ttranscript_id \"nogene\"; reads \"5\";"
                .to_string(),
        );
        src.push(
            "c1\trustle\texon\t1\t30\t.\t+\t.\ttranscript_id \"nogene\"; exon_number \"1\";"
                .to_string(),
        );
        src.extend(rg_tx("c1", "G", "a", 3, &[(1, 10), (20, 30)], "+"));
        let (_, st, out) = rg_run(src.clone());
        assert_eq!(
            st,
            RegroupStats {
                gene_ids: 1,
                ..Default::default()
            }
        );
        assert_eq!(out, src);
    }

    /// Shifted junctions never split a gene. The assembler's exact-junction rule (and rg.py, the superseded arm)
    /// would split both shapes; RG3 joins them on their shared exonic bases.
    #[test]
    fn regroup_junction_shift_does_not_split() {
        // PRM2 shape: three donors on one acceptor -> no shared junction key, but shared exonic bases
        let mut src = rg_tx("c1", "G", "a", 9, &[(100, 150), (300, 400)], "+");
        src.extend(rg_tx("c1", "G", "b", 3, &[(100, 175), (300, 400)], "+"));
        src.extend(rg_tx("c1", "G", "c", 2, &[(100, 201), (300, 400)], "+"));
        let (got, st, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G"), ("c", "G")]));
        assert_eq!(st.gene_ids_split, 0);
        assert_eq!(out, src);
        // MIR193BHG shape: donors 4 bp apart AND acceptors apart -> still one gene
        let mut src = rg_tx("c1", "G", "a", 5, &[(100, 150), (300, 400)], "+");
        src.extend(rg_tx("c1", "G", "b", 5, &[(100, 154), (310, 400)], "+"));
        let (got, _, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G")]));
        assert_eq!(out, src);
    }

    /// Mono-exonic transcripts: one joins the spliced transcript it overlaps (rg.py kept it alone), one inside an
    /// intron stays alone. Overlap is >= 1 base, 1-based closed; an exon inside another transcript's intron is not
    /// overlap; a-b, b-c overlap with a-c disjoint is one piece (the sweep's running max end).
    #[test]
    fn regroup_mono_exon_overlap_boundary_intron_and_chaining() {
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "m", 1, &[(25, 60)], "+"));
        let (got, _, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("m", "G")]));
        assert_eq!(out, src);
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "m", 1, &[(12, 18)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("m", "G.rg2")]));
        // [1,10] and [10,20] share base 10; [1,10] and [11,20] do not
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(10, 20)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G")]));
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(11, 20)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G.rg2")]));
        // an exon inside another transcript's INTRON is not overlap
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10), (100, 110)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(40, 50), (60, 70)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G.rg2")]));
        // chaining through the running max end (both orders)
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 100)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(5, 10), (90, 150)], "+"));
        src.extend(rg_tx("c1", "G", "c", 1, &[(140, 200)], "+"));
        let (got, _, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G"), ("c", "G")]));
        assert_eq!(out, src);
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 300)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(5, 10)], "+"));
        src.extend(rg_tx("c1", "G", "c", 1, &[(200, 250)], "+"));
        let (got, _, out) = rg_run(src.clone());
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G"), ("c", "G")]));
        assert_eq!(out, src);
    }

    /// Three pieces: the best keeps the name; the others are `.rg2`, `.rg3` in representative-index order.
    #[test]
    fn regroup_three_piece_naming_order() {
        let mut src = rg_tx("c1", "G", "p", 1, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "q", 7, &[(100, 110), (120, 130)], "+"));
        src.extend(rg_tx("c1", "G", "r", 1, &[(300, 310), (320, 330)], "+"));
        let (got, st, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("p", "G.rg2"), ("q", "G"), ("r", "G.rg3")]));
        assert_eq!(
            st,
            RegroupStats {
                gene_ids: 1,
                gene_ids_split: 1,
                pieces_added: 2,
                transcripts_relabelled: 2,
                lines_changed: 6
            }
        );
    }

    /// The adjacency key holds the contig and the strand: the same coordinates on another contig, or antisense,
    /// never join.
    #[test]
    fn regroup_key_includes_contig_and_strand() {
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c2", "G", "b", 1, &[(1, 10), (20, 30)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G.rg2")]));
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "b", 1, &[(1, 10), (20, 30)], "-"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G.rg2")]));
    }

    /// Representative tie-breaks: equal reads -> the longer span keeps the name; equal reads and span -> the
    /// earliest transcript line.
    #[test]
    fn regroup_rep_tie_breaks() {
        let mut src = rg_tx("c1", "G", "a", 3, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "b", 3, &[(100, 110), (120, 140)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G.rg2"), ("b", "G")]));
        let mut src = rg_tx("c1", "G", "a", 3, &[(1, 10), (20, 30)], "+");
        src.extend(rg_tx("c1", "G", "b", 3, &[(100, 110), (120, 129)], "+"));
        let (got, _, _) = rg_run(src);
        assert_eq!(got, rg_pairs(&[("a", "G"), ("b", "G.rg2")]));
    }

    /// A new name equal to an existing transcript_id (rg3.py's assert 3) is an error, never a silent collision.
    #[test]
    fn regroup_name_clash_is_an_error() {
        let mut src = rg_tx("c1", "G", "a", 5, &[(1, 10)], "+");
        src.extend(rg_tx("c1", "G", "G.rg2", 1, &[(50, 60)], "+"));
        assert!(regroup_gtf_lines(&mut src).is_err());
    }
}

#[cfg(test)]
mod popfix_flag_tests {
    use super::{
        check_fixed_only_escapes, check_fixed_only_placement, check_population_flags, check_population_scope,
        count_fixed_in_spans, population_table_check, tier_join_summary, tier_line, tier_name,
    };
    use super::AssignStatus as S;
    use rustle::copy_assign::copy_assign_pipeline::PopulationTier;

    #[test]
    fn fixed_only_requires_the_table_and_the_default_read_star_path() {
        // (population, fixed_only, two_form_genomic, molecule_pool)
        assert!(check_population_flags(false, false, true, true).is_ok());
        assert!(check_population_flags(true, true, true, true).is_ok());
        assert!(check_population_flags(false, true, true, true).unwrap_err().contains("--psv-population"));
        assert!(check_population_flags(true, false, false, true).unwrap_err().contains("read-star"));
        // R20: the non-pooled path never computes positions or tiers; the error names the offending flag
        assert!(check_population_flags(true, false, true, false).unwrap_err().contains("--no-molecule-observations"));
        // without the population table the other escape flags are none of this guard's business
        assert!(check_population_flags(false, false, false, false).is_ok());
    }

    #[test]
    fn tier_names_follow_the_spec() {
        assert_eq!(tier_name(S::Assigned, 3, S::Assigned, 3), "PORTABLE");
        assert_eq!(tier_name(S::Assigned, 3, S::Ambiguous, 3), "REFERENCE_ONLY");
        assert_eq!(tier_name(S::Assigned, 3, S::Assigned, 4), "REFERENCE_ONLY");
        assert_eq!(tier_name(S::Tied, 3, S::Assigned, 4), "UNASSIGNED");
        // a contested molecule with no tier is a fixed-only Tied with no evidence (R25 no-tier rule)
        assert_eq!(tier_name(S::Assigned, 3, S::Tied, 0), "REFERENCE_ONLY");
        assert_eq!(tier_name(S::Ambiguous, 3, S::Tied, 0), "UNASSIGNED");
    }

    #[test]
    fn fixed_only_refuses_the_post_closure_escapes_and_names_the_flag() {
        // (fixed_only, vg_realign, vg_realign_correct, union_certificate)
        assert!(check_fixed_only_escapes(false, true, true, true).is_ok(), "no --psv-fixed-only, nothing to refuse");
        assert!(check_fixed_only_escapes(true, false, false, false).is_ok());
        assert!(check_fixed_only_escapes(true, true, false, false).unwrap_err().contains("--vg-realign:"));
        assert!(check_fixed_only_escapes(true, false, true, false).unwrap_err().contains("--vg-realign-correct"));
        assert!(check_fixed_only_escapes(true, false, false, true).unwrap_err().contains("--union-certificate"));
        assert!(check_fixed_only_escapes(true, false, false, true).unwrap_err().contains("--psv-fixed-only"));
    }

    #[test]
    fn population_needs_families_and_refuses_the_multi_pass_and_rewrite_levers() {
        // (population, families, absent_copies, iterative_prune, indel_psv, union_certificate)
        assert!(check_population_scope(false, false, true, true, true, true).is_ok(), "no table, nothing to refuse");
        assert!(check_population_scope(true, true, false, false, false, false).is_ok());
        let e = check_population_scope(true, false, false, false, false, false).unwrap_err();
        assert!(e.contains("--psv-population") && e.contains("--families"), "{e}");
        // with --families present, each lever is refused and named
        for (flags, flag) in [
            ((true, false, false, false), "--absent-copies"),
            ((false, true, false, false), "--iterative-prune"),
            ((false, false, true, false), "--indel-psv"),
            ((false, false, false, true), "--union-certificate"),
        ] {
            let (a, i, x, u) = flags;
            let e = check_population_scope(true, true, a, i, x, u).unwrap_err();
            assert!(e.contains("--psv-population") && e.contains(flag), "{flag}: {e}");
        }
        // --families is named first: it is the precondition of the rest
        let e = check_population_scope(true, false, true, false, false, false).unwrap_err();
        assert!(e.contains("--families"), "{e}");
    }

    #[test]
    fn fixed_only_refuses_the_placement_fallback_of_no_as_tied_only() {
        // R31 (fixed_only, no_as_tied_only, no_placement_assign)
        assert!(check_fixed_only_placement(false, true, false).is_ok(), "non-strict --psv-population is unchanged");
        assert!(check_fixed_only_placement(true, false, false).is_ok(), "default AS-tied gate: no placement path");
        assert!(check_fixed_only_placement(true, true, true).is_ok(), "placement switched off: allowed");
        let e = check_fixed_only_placement(true, true, false).unwrap_err();
        assert!(
            e.contains("--psv-fixed-only") && e.contains("--no-as-tied-only") && e.contains("--no-placement-assign"),
            "{e}"
        );
        assert!(e.contains("--placement-first"), "the refusal covers --placement-first too: {e}");
    }

    #[test]
    fn count_fixed_in_spans_counts_sites_inside_any_copy_span_half_open_on_its_own_chrom() {
        let s = |c: &str, a: u64, b: u64| (c.to_string(), a, b);
        let f = |c: &str, p: u64| (c.to_string(), p);
        // two overlapping spans on c1 (merged, never double-counted), one on c2, an empty span ignored
        let spans = vec![s("c1", 100, 200), s("c1", 150, 300), s("c2", 0, 10), s("c3", 50, 50)];
        let fixed = vec![
            f("c1", 99),  // before
            f("c1", 100), // start: inside
            f("c1", 180), // in both spans: once
            f("c1", 299), // last base: inside
            f("c1", 300), // end: exclusive
            f("c2", 9),   // inside
            f("c2", 100), // after
            f("c3", 50),  // empty span
            f("chr1", 150), // another chrom name
        ];
        assert_eq!(count_fixed_in_spans(fixed.iter(), &spans), 4);
        assert_eq!(count_fixed_in_spans(fixed.iter(), &[]), 0);
        // disjoint spans: a site between them is outside
        let spans = vec![s("c1", 0, 10), s("c1", 20, 30)];
        assert_eq!(count_fixed_in_spans([f("c1", 15), f("c1", 25), f("c1", 5)].iter(), &spans), 2);
    }

    #[test]
    fn population_table_check_refuses_an_empty_table_and_off_catalog_sites_under_strict() {
        // (path, n_fixed, n_in_span, strict)
        let e = population_table_check("t.tsv", 0, 0, false).unwrap_err();
        assert!(e.contains("no FIXED sites in t.tsv"), "{e}");
        assert!(population_table_check("t.tsv", 0, 0, true).unwrap_err().contains("no FIXED sites in t.tsv"));
        // none on a catalog copy: a warning naming the likely causes (non-strict), an error (strict)
        let lines = population_table_check("t.tsv", 7, 0, false).unwrap();
        assert!(lines.iter().any(|l| l.contains("7 FIXED sites, 0 inside a catalog copy's span")), "{lines:?}");
        let w = lines.iter().find(|l| l.contains("WARNING")).expect("a warning line");
        assert!(w.contains("chrom naming") && w.contains("reference build") && w.contains("catalog"), "{w}");
        let e = population_table_check("t.tsv", 7, 0, true).unwrap_err();
        assert!(e.contains("0 of 7") && e.contains("catalog copy's span") && e.contains("--psv-fixed-only"), "{e}");
        // the normal case: the count line only
        let lines = population_table_check("t.tsv", 7, 5, true).unwrap();
        assert_eq!(lines.len(), 1, "{lines:?}");
        assert!(lines[0].contains("7 FIXED sites, 5 inside a catalog copy's span"), "{lines:?}");
    }

    #[test]
    fn tier_join_summary_warns_only_when_na_rows_exceed_orphans() {
        // (n_registered, n_tier_rows, n_na_rows, n_orphans)
        let (line, warn) = tier_join_summary(9670, 9670, 2361, 2361);
        assert!(!warn);
        assert!(line.contains("9670") && line.contains("2361"), "{line}");
        let (_, warn) = tier_join_summary(9670, 9670, 2300, 2361);
        assert!(!warn, "fewer NA rows than orphans is fine (orphans may be uncontested)");
        let (_, warn) = tier_join_summary(9000, 8000, 2362, 2361);
        assert!(warn, "one NA row more than there are orphans = some tier did not join");
        let (_, warn) = tier_join_summary(0, 0, 0, 0);
        assert!(!warn);
    }

    fn tier(status_fixed: S, copy_fixed: usize, n_dec: usize) -> PopulationTier {
        PopulationTier {
            // the library's own `status_all`/`copy_all` are NOT what the file reports (R25): poison them
            status_all: S::Tied,
            copy_all: 99,
            status_fixed,
            copy_fixed,
            n_dec_fixed: n_dec,
            cand_tids: vec!["t0".into(), "t1".into()],
        }
    }

    #[test]
    fn tier_line_takes_the_all_call_from_the_emitted_row() {
        // agrees with the emitted row -> PORTABLE
        let t = tier(S::Assigned, 1, 4);
        assert_eq!(tier_line("r1", "F1", "assigned", 1, Some(&t)), "r1\tF1\tassigned\t1\tassigned\t1\t4\tPORTABLE");
        // fixed-only picks another copy -> REFERENCE_ONLY
        let t = tier(S::Assigned, 0, 2);
        assert_eq!(tier_line("r1", "F1", "assigned", 1, Some(&t)), "r1\tF1\tassigned\t1\tassigned\t0\t2\tREFERENCE_ONLY");
        // the run does not assign -> UNASSIGNED whatever the fixed-only certificate says
        let t = tier(S::Assigned, 1, 2);
        assert_eq!(tier_line("r1", "F1", "tied", 1, Some(&t)), "r1\tF1\ttied\t1\tassigned\t1\t2\tUNASSIGNED");
        // no tier (orphan early return): NA / NA / 0 and the no-evidence tier
        assert_eq!(tier_line("r2", "F1", "assigned", 0, None), "r2\tF1\tassigned\t0\tNA\tNA\t0\tREFERENCE_ONLY");
        assert_eq!(tier_line("r2", "F1", "ambiguous", 0, None), "r2\tF1\tambiguous\t0\tNA\tNA\t0\tUNASSIGNED");
    }
}

#[cfg(test)]
mod psv_family_best_tests {
    use super::check_family_best;

    #[test]
    fn family_best_needs_the_psv_cluster_pass() {
        // (psv_family_best, psv_clusters)
        assert!(check_family_best(false, false).is_ok());
        assert!(check_family_best(false, true).is_ok());
        assert!(check_family_best(true, true).is_ok());
        let e = check_family_best(true, false).unwrap_err();
        assert!(e.contains("--psv-family-best") && e.contains("--psv-clusters"), "{e}");
    }
}
