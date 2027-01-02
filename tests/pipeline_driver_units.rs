//! `tools/rustle_pipeline.sh` with `RUSTLE_BRIDGE_REGROUP=f1units`, `RUSTLE_BRIDGE_UNITS_LIST` and
//! `RUSTLE_FAMILY_RELATIONS=1` (`docs/archive/2026-09/PREREG_container_units_v2_dev_2026-09-30.md` Part C).
//!
//! The driver's `families` stage runs against a STUB `mcl_families` (a shell script that records its command line and
//! writes the products the driver summarises), so nothing here needs minimap2 or a genome: what is tested is what the
//! driver decides. `f1units` reads `PREFIX.families.gtf` like `f1` / `f1v2`, so the guard that refuses a missing or
//! older `families.gtf` is the one the other arms have; unset, the command is the one the driver has always run.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use crate::common;
use common::driver;

fn scratch(name: &str) -> PathBuf {
    let d = common::scratch()
        .join("pipeline_driver_units")
        .join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.join("bin")).expect("create scratch dir");
    common::stub_rustle(&d.join("bin"));
    let stub = d.join("bin/mcl_families");
    std::fs::write(
        &stub,
        "#!/bin/bash\n\
         if [ \"$1\" = --help ]; then echo '--emit-units <out>.copies.tsv --min-cov-shorter --emit-container --emit-relations --min-exon-share --sd-down-weight-bed'; exit 0; fi\n\
         ARGS=\"$*\"; echo \"$ARGS\" > \"$(dirname \"$0\")/args.txt\"\n\
         while [ $# -gt 0 ]; do case \"$1\" in --out) OUT=$2; shift 2;; *) shift;; esac; done\n\
         printf 'cluster_id\\tsize\\nMCL0\\t2\\n' > $OUT.clusters.tsv\n\
         printf 'family_id\\ttid\\nMCL0\\tt\\n' > $OUT.copies.tsv\n\
         case \" $ARGS \" in *\" --emit-relations \"*)\n\
           printf 'relation_id\\tx\\nREL1\\tF\\n' > $OUT.relations.tsv\n\
           printf 'family\\tlocus\\nMCL0\\tl\\n' > $OUT.members_by_locus.tsv;; esac\n",
    )
    .unwrap();
    Command::new("chmod")
        .args(["+x", stub.to_str().unwrap()])
        .status()
        .unwrap();
    d
}

/// `families` on `<dir>/run.*` with the stub, under `env` (the driver's own variables are cleared first).
fn families(dir: &Path, env: &[(&str, &str)]) -> Output {
    let mut c = Command::new("bash");
    c.arg(driver())
        .args(["families", "--bam", "x.bam", "--fasta", "g.fa", "--threads", "4", "--out"])
        .arg(dir.join("run"))
        .arg("--bin")
        .arg(dir.join("bin"))
        .env_remove("RUSTLE_BRIDGE_REGROUP")
        .env_remove("RUSTLE_BRIDGE_UNITS_LIST")
        .env_remove("RUSTLE_FAMILY_RELATIONS")
        .env_remove("RUSTLE_GTF_REGROUP")
        .env_remove("RUSTLE_FAMILY_EDGE_RULE")
        .env_remove("RUSTLE_MIN_SHARED_EXON_FRAC")
        .env_remove("RUSTLE_MIN_EXON_SHARE")
        .env_remove("RUSTLE_INFLATION")
        .env_remove("RUSTLE_SEDEF_BED")
        .env("TMPDIR", dir);
    for (k, v) in env {
        c.env(k, v);
    }
    c.output().expect("bash failed to spawn")
}

fn err(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).to_string()
}

fn recorded(dir: &Path) -> String {
    std::fs::read_to_string(dir.join("bin/args.txt"))
        .unwrap_or_default()
        .trim()
        .to_string()
}

/// Write `run.gtf` and then `run.families.gtf` (newer), or the other way round.
fn gtfs(dir: &Path, families_newer: bool) {
    let (first, second) = if families_newer {
        ("run.gtf", "run.families.gtf")
    } else {
        ("run.families.gtf", "run.gtf")
    };
    std::fs::write(
        dir.join(first),
        "c1\trustle\ttranscript\t1\t2\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
    )
    .unwrap();
    std::fs::write(
        dir.join(second),
        "c1\trustle\ttranscript\t1\t2\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
    )
    .unwrap();
    // back-date the first file: a 50 ms sleep left equal mtimes on filesystems with coarse timestamps (audit round 3)
    assert!(Command::new("touch").args(["-d", "2000-01-01"]).arg(dir.join(first)).status().unwrap().success());
}

#[test]
fn f1units_needs_a_families_gtf_no_older_than_the_gtf() {
    let dir = scratch("guard");
    std::fs::write(dir.join("run.gtf"), "x\n").unwrap();
    let o = families(&dir, &[("RUSTLE_BRIDGE_REGROUP", "f1units")]);
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    assert!(
        err(&o).contains("RUSTLE_BRIDGE_REGROUP=f1units (unset = f1v2) but")
            && err(&o).contains("families.gtf is missing or older"),
        "{}",
        err(&o)
    );
    assert_eq!(recorded(&dir), "", "the stage did not start");
    // a families.gtf older than the GTF is stale too
    gtfs(&dir, false);
    let o = families(&dir, &[("RUSTLE_BRIDGE_REGROUP", "f1units")]);
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    // newer: it reads PREFIX.families.gtf and the stage runs
    gtfs(&dir, true);
    let o = families(&dir, &[("RUSTLE_BRIDGE_REGROUP", "f1units")]);
    assert!(o.status.success(), "{}", err(&o));
    assert!(
        recorded(&dir).contains(&format!("--from-gtf {}/run.families.gtf", dir.display())),
        "{}",
        recorded(&dir)
    );
    // off with a families.gtf newer than the GTF means the GTF was assembled with a bridge mode: refused, as for f1 / f1v2
    let o = families(&dir, &[("RUSTLE_BRIDGE_REGROUP", "off")]);
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    assert!(
        err(&o).contains("was assembled with a bridge mode"),
        "{}",
        err(&o)
    );
}

#[test]
fn unset_the_families_command_is_the_one_the_driver_always_ran_and_relations_add_one_flag() {
    let dir = scratch("command");
    gtfs(&dir, true);
    let base = format!(
        "--from-gtf {0}/run.families.gtf --fasta g.fa --threads 4 --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0 --emit-units --out {0}/run.fam",
        dir.display()
    );
    let o = families(&dir, &[]);
    assert!(o.status.success(), "{}", err(&o));
    assert_eq!(recorded(&dir), base, "the default (f1v2) families command");
    assert!(
        !dir.join("run.fam.relations.tsv").exists(),
        "no relations unless asked"
    );
    let o = families(&dir, &[("RUSTLE_FAMILY_RELATIONS", "0")]);
    assert!(o.status.success() && recorded(&dir) == base, "0 is off");
    // RUSTLE_FAMILY_RELATIONS=1: exactly one more flag, and the driver reports the tables
    let o = families(
        &dir,
        &[
            ("RUSTLE_FAMILY_RELATIONS", "1"),
            ("RUSTLE_BRIDGE_REGROUP", "f1units"),
        ],
    );
    assert!(o.status.success(), "{}", err(&o));
    assert_eq!(
        recorded(&dir),
        base.replace("--emit-units", "--emit-units --emit-relations")
    );
    assert!(
        err(&o).contains("families: relations 1 split transcripts, 0 cover, 1 members by locus"),
        "{}",
        err(&o)
    );
    let o = families(&dir, &[("RUSTLE_FAMILY_RELATIONS", "yes")]);
    assert_eq!(o.status.code(), Some(2));
    assert!(
        err(&o).contains("RUSTLE_FAMILY_RELATIONS must be 0 or 1"),
        "{}",
        err(&o)
    );
}

/// audit 2026-12-12 (rows 2381 / 2382): the default-on post-steps and the cluster rule refuse a value they would misread.
#[test]
fn the_post_step_switches_and_the_cluster_rule_refuse_other_values() {
    let dir = scratch("post_step_values");
    gtfs(&dir, true);
    for (k, v, msg) in [
        ("RUSTLE_ONEREAD", "yes", "RUSTLE_ONEREAD must be 0 or 1"),
        ("RUSTLE_FRAC_RESCUE", "true", "RUSTLE_FRAC_RESCUE must be 0 or 1"),
        ("RUSTLE_MISALIGNED", "yes", "RUSTLE_MISALIGNED must be 0 or 1"),
        ("RUSTLE_SEPARATE_LOCI", "yes", "RUSTLE_SEPARATE_LOCI must be 0 or 1"),
        ("RUSTLE_PRIMED_PIECES", "yes", "RUSTLE_PRIMED_PIECES must be 0 or 1"),
        ("RUSTLE_UNALIGNED_ENDS", "yes", "RUSTLE_UNALIGNED_ENDS must be 0 or 1"),
        ("RUSTLE_UNSPANNED", "yes", "RUSTLE_UNSPANNED must be 0 or 1"),
        ("RUSTLE_CONTAINED", "yes", "RUSTLE_CONTAINED must be 0 or 1"),
        ("RUSTLE_NONCANON", "yes", "RUSTLE_NONCANON must be u12, track, dominant or unset"),
        ("RUSTLE_END_RESCUE", "on", "RUSTLE_END_RESCUE must be 0 or 1"),
        ("RUSTLE_ONEREAD_MIN_SCORE", "0,25", "RUSTLE_ONEREAD_MIN_SCORE must be a number"),
        ("RUSTLE_MONO_RULE", "fallback, either", "RUSTLE_MONO_RULE is a comma list"),
        ("RUSTLE_MONO_RULE", "fallbak", "unknown word 'fallbak'"),
        ("RUSTLE_MONO_MIN_READS", "three", "RUSTLE_MONO_MIN_READS must be a whole number"),
        ("RUSTLE_FAMILY_MEMBERS", "DNA", "RUSTLE_FAMILY_MEMBERS must be 0, 1 or dna"),
        ("RUSTLE_RELATIVE_RESCUE", "1", "RUSTLE_RELATIVE_RESCUE=1 needs RUSTLE_FAMILY_MEMBERS=dna"),
        ("RUSTLE_RELATIVE_RESCUE", "yes", "RUSTLE_RELATIVE_RESCUE must be 0 or 1"),
        ("RUSTLE_FAMILY_PRIMED_DROP", "1", "RUSTLE_FAMILY_PRIMED_DROP=1 needs RUSTLE_FAMILY_MEMBERS=dna"),
        ("RUSTLE_FAMILY_PRIMED_DROP", "yes", "RUSTLE_FAMILY_PRIMED_DROP must be 0 or 1"),
        ("RUSTLE_FAMILY_MIN_EXONS", "0", "RUSTLE_FAMILY_MIN_EXONS must be a whole number from 1 to 99"),
        ("RUSTLE_GTF_SHARE_TIES", "yes", "RUSTLE_GTF_SHARE_TIES must be 0 or 1"),
        ("RUSTLE_FAMILY_FRAGMENTS", "yes", "RUSTLE_FAMILY_FRAGMENTS must be 0 or 1"),
        ("RUSTLE_HAP_HOM", "yes", "RUSTLE_HAP_HOM must be 0 or 1"),
    ] {
        let o = families(&dir, &[(k, v)]);
        assert_eq!(o.status.code(), Some(2), "{k}={v}: {}", err(&o));
        assert!(err(&o).contains(msg), "{k}={v}: {}", err(&o));
    }
    let o = families(&dir, &[("RUSTLE_MONO_RULE", "fallback,either"), ("RUSTLE_ONEREAD", "0"), ("RUSTLE_MONO_MIN_READS", "5")]);
    assert!(o.status.success(), "{}", err(&o));
    // a name nobody reads is said, and only that one
    let o = families(&dir, &[("RUSTLE_MISALIGND", "0"), ("RUSTLE_MISALIGNED", "0")]);
    assert!(o.status.success() && err(&o).contains("RUSTLE_MISALIGND is set but is no switch") && err(&o).matches("is no switch").count() == 1, "{}", err(&o));
}

#[test]
fn the_units_list_belongs_to_f1units_and_to_a_file() {
    let dir = scratch("list");
    gtfs(&dir, true);
    let list = dir.join("bridges.tsv");
    std::fs::write(&list, "tid\tjunctions\nt\t1-2\n").unwrap();
    let l = list.to_str().unwrap();
    for arm in ["f1", "f1v2", "off"] {
        let o = families(
            &dir,
            &[
                ("RUSTLE_BRIDGE_REGROUP", arm),
                ("RUSTLE_BRIDGE_UNITS_LIST", l),
            ],
        );
        assert_eq!(o.status.code(), Some(2), "{arm}: {}", err(&o));
        assert!(
            err(&o).contains(
                "RUSTLE_BRIDGE_UNITS_LIST names the units of RUSTLE_BRIDGE_REGROUP=f1units"
            ),
            "{arm}: {}",
            err(&o)
        );
    }
    // unset means f1v2: the list is refused there too
    let o = families(&dir, &[("RUSTLE_BRIDGE_UNITS_LIST", l)]);
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    let o = families(
        &dir,
        &[
            ("RUSTLE_BRIDGE_REGROUP", "f1units"),
            ("RUSTLE_BRIDGE_UNITS_LIST", "/nonexistent/l.tsv"),
        ],
    );
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("is missing or empty"), "{}", err(&o));
    let o = families(
        &dir,
        &[
            ("RUSTLE_BRIDGE_REGROUP", "f1units"),
            ("RUSTLE_BRIDGE_UNITS_LIST", "a b.tsv"),
        ],
    );
    assert_eq!(o.status.code(), Some(2));
    assert!(
        err(&o).contains("must not contain whitespace"),
        "{}",
        err(&o)
    );
    let o = families(
        &dir,
        &[
            ("RUSTLE_BRIDGE_REGROUP", "f1units"),
            ("RUSTLE_BRIDGE_UNITS_LIST", l),
        ],
    );
    assert!(o.status.success(), "{}", err(&o));
    let o = families(&dir, &[("RUSTLE_BRIDGE_REGROUP", "f2")]);
    assert_eq!(o.status.code(), Some(2));
    assert!(
        err(&o).contains("must be off, f1, f1v2 or f1units"),
        "{}",
        err(&o)
    );
    // f1units is refused with RUSTLE_GTF_REGROUP, as f1 / f1v2 are
    let o = families(
        &dir,
        &[
            ("RUSTLE_BRIDGE_REGROUP", "f1units"),
            ("RUSTLE_GTF_REGROUP", "1"),
        ],
    );
    assert_eq!(o.status.code(), Some(2));
    assert!(
        err(&o).contains("already splits every gene_id"),
        "{}",
        err(&o)
    );
}

#[test]
fn a_sedef_sidecar_turns_on_sd_down_weighting_unless_the_variable_is_set() {
    let dir = scratch("sedef_sidecar");
    gtfs(&dir, true);
    let run_in = |env: &[(&str, &str)]| {
        let mut c = Command::new("bash");
        c.current_dir(&dir)
            .arg(driver())
            .args(["families", "--bam", "x.bam", "--fasta", "g.fa", "--threads", "4", "--out"])
            .arg(dir.join("run"))
            .arg("--bin")
            .arg(dir.join("bin"))
            .env_remove("RUSTLE_BRIDGE_REGROUP")
            .env_remove("RUSTLE_SEDEF_BED")
            .env_remove("RUSTLE_SD_DOWN_WEIGHT")
            .env("TMPDIR", &dir);
        for (k, v) in env {
            c.env(k, v);
        }
        c.output().expect("bash failed to spawn")
    };
    let o = run_in(&[]);
    assert!(o.status.success() && !recorded(&dir).contains("--sd-down-weight-bed"), "no sidecar, no down-weighting: {}", err(&o));
    std::fs::write(dir.join("g.fa.sedef.bed"), "c1\t0\t10\tc1\t20\t30\n").unwrap();
    let o = run_in(&[]);
    assert!(o.status.success(), "{}", err(&o));
    assert!(recorded(&dir).contains("--sd-down-weight-bed g.fa.sedef.bed --sd-down-weight 0.25"), "{}", recorded(&dir));
    let o = run_in(&[("RUSTLE_SEDEF_BED", "")]);
    assert!(o.status.success() && !recorded(&dir).contains("--sd-down-weight-bed"), "an empty variable turns it off");
    let o = run_in(&[("RUSTLE_SD_DAMP", "0.25")]);
    assert!(o.status.code() == Some(2) && err(&o).contains("renamed RUSTLE_SD_DOWN_WEIGHT"), "the old name stops: {}", err(&o));
}

/// `--low-mem` caps families' all-vs-all at 16 threads: minimap2's memory scales with threads (gorilla 38 GB at 72,
/// 18 GB at 16, the PAF identical; audit round 43). Without `--low-mem` the threads asked for are used.
#[test]
fn low_mem_caps_family_threads_at_16() {
    let dir = scratch("lowmem");
    gtfs(&dir, true);
    let run = |extra: &[&str]| {
        let o = Command::new("bash")
            .arg(driver())
            .args(["families", "--bam", "x.bam", "--fasta", "g.fa", "--threads", "72", "--out"])
            .arg(dir.join("run"))
            .arg("--bin")
            .arg(dir.join("bin"))
            .args(extra)
            .env_remove("RUSTLE_BRIDGE_REGROUP")
            .env_remove("RUSTLE_SEDEF_BED")
            // speed 2026-12-18: with a gate10 minimap2 on PATH famreps runs after the first run with all threads; pinned
            // to the side-by-side order so the split below does not depend on the installed minimap2
            .env("RUSTLE_FAMREPS_MEMO", "0")
            .env("TMPDIR", &dir)
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", err(&o));
        recorded(&dir)
    };
    assert!(run(&["--low-mem"]).contains("--threads 16 "), "{}", recorded(&dir));
    // 2026-12-06: the two families runs (the first and the extra representatives') go side by side at half the threads each
    let both = run(&[]);
    assert!(both.contains("--threads 36 "), "{both}");   // the stub records its last call
}

/// Row 1662 (2026-11-13): `families` adds extra locus representatives by default. The first run's table stays as
/// `PREFIX.fam.base.copies.*`; `RUSTLE_FAMREPS=0` writes the one table only. The stub here writes a whole copy table
/// (the default stub writes no FASTA, which is the old-binary case: famreps is skipped).
#[test]
fn families_keeps_the_first_table_as_base_unless_famreps_is_off() {
    let row = "MCL0\t{i}\tt{i}\tc1\t{s}\t{e}\t1\t+\t5\t{s}-{e}\t1.0\tlocus_rep\tg{i}\tNA\tNA\tNA\tNA\tungated\t{s}\t{e}\n";
    let rows: String = [(0, 100, 200), (1, 1000, 1100)]
        .iter()
        .map(|(i, s, e)| row.replace("{i}", &i.to_string()).replace("{s}", &s.to_string()).replace("{e}", &e.to_string()))
        .collect();
    // the real `annot_utils` is in the bin folder: the driver's calls of locus-reps, piece-merge, piece-attach, reps-table and
    // copy-table-check are run (until 2026-12-14 a script arm gave the same table; the scripts are gone)
    for (name, off) in [("famreps_on", false), ("famreps_off", true)] {
        let d = scratch(name);
        gtfs(&d, true);
        std::os::unix::fs::symlink(env!("CARGO_BIN_EXE_rustle"), d.join("bin/annot_utils")).unwrap();
        let stub = d.join("bin/mcl_families");
        let mut sh = std::fs::read_to_string(&stub).unwrap();
        sh.push_str(&format!(
            "printf 'family_id\\tcopy_idx\\ttid\\tchrom\\tstart\\tend\\tn_exon\\tstrand\\tn_reads\\texons\\tmax_family_identity\\tsource\\tgene_id\\tcore_hull\\tsd_depth\\tcore_bp\\trep_frac\\tmember_status\\tlocus_start\\tlocus_end\\n{}' > $OUT.copies.tsv\n\
             printf '>MCL0|0|c1:100-200|+|nexon=1\\nACGT\\n>MCL0|1|c1:1000-1100|+|nexon=1\\nACGT\\n' > $OUT.copies.fa\n\
             printf 'MCL0\\tc1:0-6100\\n' > $OUT.copies.regions\n: > $OUT.loci.gated.paf\n",
            rows.replace('\t', "\\t").replace('\n', "\\n")
        ));
        std::fs::write(&stub, sh).unwrap();
        let o = families(&d, if off { &[("RUSTLE_FAMREPS", "0")] } else { &[] });
        assert!(o.status.success(), "{name}: {}", err(&o));
        assert!(d.join("run.fam.copies.fa").exists(), "{name}");
        assert_eq!(d.join("run.fam.base.copies.tsv").exists(), !off, "{name}: {}", err(&o));
        if !off {
            let (a, b) = (d.join("run.fam.base.copies.tsv"), d.join("run.fam.copies.tsv"));
            // nothing to add in a two-locus stub: the installed table has the same copies
            assert_eq!(std::fs::read_to_string(a).unwrap().lines().count(), std::fs::read_to_string(b).unwrap().lines().count());
        }
        if !off {
            let log = std::fs::read_to_string(d.join("run.famreps.log")).unwrap_or_default();
            assert!(log.contains("[reps_table]") && !log.to_lowercase().contains("error"), "the Rust table steps did not run cleanly: {log}");
        }
    }
}

/// The floor-1 assembly is shared between the stages `oneread` and `multicopy` (register 1937, default). `f1_shared` is
/// the one place that decides whether the other stage's file can stand for this one: same recorded settings, newer than
/// the assembly, and not switched off. A wrong "yes" here would hand a stage an assembly made with other settings.
#[test]
fn a_floor_one_assembly_is_shared_only_with_equal_settings_and_a_newer_file() {
    let d = scratch("f1_shared");
    let script = format!(
        r#"set -u; eval "$(sed -n '/^f1_shared() {{/,/^}}/p' '{DRIVER}')"; cd '{}'
OUT=run; mkdir -p o; echo x > run.gtf; touch -d '10 seconds ago' run.gtf; echo y > o/f1.gtf; echo 'gate=1 pool=good' > o/f1.settings
echo "same:[$(f1_shared o 'gate=1 pool=good')]"
echo "other:[$(f1_shared o 'gate=0 pool=good')]"
echo "off:[$(RUSTLE_F1_SHARE=0 f1_shared o 'gate=1 pool=good')]"
echo x2 > run.gtf; touch -d 'now + 10 seconds' run.gtf
echo "stale:[$(f1_shared o 'gate=1 pool=good')]"
rm o/f1.settings; touch o/f1.gtf
echo "unstamped:[$(f1_shared o 'gate=1 pool=good')]""#,
        d.display(),
        DRIVER = driver()
    );
    let o = Command::new("bash").args(["-c", &script]).output().unwrap();
    let out = String::from_utf8_lossy(&o.stdout);
    assert_eq!(out.trim(), "same:[o/f1.gtf]\nother:[]\noff:[]\nstale:[]\nunstamped:[]", "{out}\n{}", err(&o));
}
