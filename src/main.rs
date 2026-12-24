//! `rustle COMMAND ARGS`: every program of the pipeline behind one name (audit 2026-12-23; before: sixteen binaries, which
//! could be of different builds in one run). `rustle run STAGE ...` is the driver, tools/rustle_pipeline.sh.
//! `_` and `-` are the same in COMMAND. A link to this file named after one of the former binaries (`copy_assign`,
//! `utilities`, ...) runs that program, so older job scripts keep working.
use anyhow::{bail, Context, Result};
use clap::CommandFactory;

mod annot_utils;
mod as_table;
mod bam_tables;
mod candidate_copies;
mod copy_assign;
mod family_score;
mod graph;
mod gw_family_catalog;
mod mcl_families;
mod minilift;
mod missing_copy_flag;
mod phase;
mod soto;
mod usage;
mod utilities;

type Main = fn(Vec<String>) -> Result<()>;

const PROGRAMS: [(&str, &str, Main); 12] = [
    ("copy-assign", "reads -> loci -> isoforms (--assemble-only), and reads -> copies", copy_assign::main),
    ("mcl-families", "gene families from an assembly", mcl_families::main),
    ("as-table", "alignment score table of a BAM", as_table::main),
    ("missing-copy-flag", "copies the reference does not contain", missing_copy_flag::main),
    ("candidate-copies", "reference-absent copies from each family's reads", |a| { candidate_copies::main(a); Ok(()) }),
    ("gw-family-catalog", "the legacy copy catalog", gw_family_catalog::main),
    ("family-score", "score families against a truth table", family_score::main),
    ("copy-phasing", "phase one gene group's reads into copies", |a| { phase::main(a); Ok(()) }),
    ("graph", "variation graphs of gene families: build, compare, join every stage's result, trees, haplotype panels", graph::main),
    ("minilift", "lift an annotation to another assembly", minilift::main),
    ("usage", "differential isoform and junction usage between conditions", usage::main),
    ("soto", "Soto 2025's SD98 gene families", soto::main),
];
/// The groups of smaller commands; each of their commands is also a command of `rustle` itself.
const GROUPS: [(&str, fn() -> clap::Command, Main); 3] = [
    ("utilities", utilities::Cli::command, utilities::main),
    ("annot-utils", annot_utils::Cli::command, annot_utils::main),
    ("bam-tables", bam_tables::Cli::command, bam_tables::main),
];

/// Former programs that are now commands of `graph`.
const FORMER: [(&str, Main); 3] = [("graph-compare", graph::main), ("graph-aggregate", graph::main), ("graph-tree", |mut a| { a.insert(1, "tree".into()); graph::main(a) })];

/// The function behind `name`, and whether `name` itself is an argument of it (a command of a group).
fn find(name: &str) -> Option<(Main, bool)> {
    let programs = PROGRAMS.iter().map(|p| (p.0, p.2)).chain(GROUPS.iter().map(|g| (g.0, g.2))).chain(FORMER);
    if let Some((_, f)) = programs.into_iter().find(|p| p.0 == name) {
        return Some((f, false));
    }
    GROUPS.iter().find(|g| g.1().find_subcommand(name).is_some()).map(|g| (g.2, true))
}

fn usage() -> String {
    let mut s = String::from("rustle COMMAND ARGS   (rustle COMMAND --help)\n\n  run STAGE ...          the pipeline: tools/rustle_pipeline.sh (all, assemble, families, copies, ...)\n");
    for (n, about, _) in PROGRAMS {
        s += &format!("  {n:<22} {about}\n");
    }
    for (_, cli, _) in GROUPS {
        s += &format!("\n{}\n", cli().get_about().map(|a| a.to_string()).unwrap_or_default());
        for c in cli().get_subcommands() {
            let about = c.get_about().map(|a| a.to_string()).unwrap_or_default();
            s += &format!("  {:<22} {}\n", c.get_name(), about.lines().next().unwrap_or("").chars().take(120).collect::<String>());
        }
    }
    s
}

/// `rustle run`: the driver of the checkout this program was built in, or $RUSTLE_DRIVER, with this program as its binary.
fn driver(args: &[String]) -> Result<()> {
    use std::os::unix::process::CommandExt;
    let sh = std::env::var("RUSTLE_DRIVER").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/tools/rustle_pipeline.sh").into());
    if !std::path::Path::new(&sh).is_file() {
        bail!("rustle run: no driver at {sh}; name tools/rustle_pipeline.sh in RUSTLE_DRIVER");
    }
    let mut c = std::process::Command::new("bash");
    c.arg(&sh).args(args);
    if std::env::var_os("RUSTLE_BIN").is_none() {
        c.env("RUSTLE_BIN", std::env::current_exe()?.parent().context("the program has no folder")?);
    }
    Err(c.exec()).with_context(|| format!("run {sh}"))
}

fn main() -> Result<()> {
    let mut argv: Vec<String> = std::env::args().collect();
    let me = std::path::Path::new(&argv[0]).file_name().map(|x| x.to_string_lossy().replace('_', "-")).unwrap_or_default();
    if let Some((f, false)) = find(&me) {
        return f(argv);
    }
    let name = argv.get(1).map(|a| a.replace('_', "-")).unwrap_or_default();
    match name.as_str() {
        "" | "-h" | "--help" | "help" => {
            print!("{}", usage());
            Ok(())
        }
        "-V" | "--version" => {
            println!("rustle {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        "run" => driver(&argv[2..]),
        _ => match find(&name) {
            Some((f, true)) => {
                argv[1] = name;
                f(argv)
            }
            Some((f, false)) => {
                argv.remove(0);
                f(argv)
            }
            None => {
                eprintln!("rustle: no command `{name}` (`rustle --help` lists them)");
                std::process::exit(2);
            }
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A command of two groups would run the first one's silently.
    #[test]
    fn every_command_name_is_unique() {
        let mut names: Vec<String> = PROGRAMS.iter().map(|p| p.0.to_string()).chain(GROUPS.iter().map(|g| g.0.to_string())).collect();
        for (_, cli, _) in GROUPS {
            names.extend(cli().get_subcommands().map(|c| c.get_name().to_string()));
        }
        names.push("run".into());
        let n = names.len();
        names.sort();
        names.dedup();
        assert_eq!(n, names.len());
        assert!(names.iter().all(|x| !x.contains('_')));
    }
}
