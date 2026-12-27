# Notes for AI agents (and human collaborators)

Read this first. It says what is safe to change, what is not recoverable, and where the project context lives.

## 1. Git is the safety net
- Remote `git@github.com:juanfraitu1/Rustle.git`; the only branch is `main`.
- `git status` before any non-trivial edit. Never `git reset --hard`, `git clean -fd` or `git checkout .` without
  first seeing what would be discarded. Never force-push. Several sessions may share one checkout: commit your own paths only.
- Commit or push only when the user explicitly asks.
- Removed files stay recoverable through tags: `python-2026-12-23` (every Python script of the analyses and the former pipeline
  scripts), `python-2026-12-14`, `notebook-YYYY-MM-DD*` (documents). `git show TAG:PATH`.

## 2. What is not recoverable
Input BAMs / FASTAs and run outputs are outside the repository and have no backup in it. Do not delete them without the user's
confirmation.

## 3. Start here
1. `README.md`: what the tool does and how to run it.
2. `rustle --help`: the one program and its commands. `src/main.rs` dispatches; the stages' own modules lie in `src/`, the small
   commands in three hubs, `src/utilities.rs` (reads, assemblies), `src/annot_utils.rs` (annotations, families, copy tables),
   `src/bam_tables.rs` (BAM passes), one file per command in the folder of that name. Shared helpers: `src/lib.rs`, `src/bam.rs`,
   `src/bam_file.rs` (sort, index, cut, merge: no step calls samtools), `src/em.rs`, `src/genome.rs`. Look there before writing one.
3. `tools/rustle_pipeline.sh` (= `rustle run`): the whole pipeline, one command per stage; its header lists every stage and switch.
   `all` = assemble, families, copies, flag with side products. Caches are written in debug mode only (`--debug`, `RUSTLE_DEBUG=1`
   or an untracked file `.rustle_debug` in the repository root).
4. `docs/PIPELINE.md`: products, haplotypes, multimappers, performance, data, and (chapter 6) every reported number with its command.
5. `docs/FAMILIES.md`: the thesis subject. `docs/WALKTHROUGH.md`: step-by-step use.
6. `docs/NEGATIVE_RESULTS_REGISTER.md`: every study and refuted idea; check it before proposing anything.
7. The `//! **STATUS:**` line at the top of each module of `src/family.rs`: shipped, opt-in or legacy; a test requires it.

Python is used only where it is the convenient tool: one plot of a locus (`tools/locus_view.py`) and the builders of the
published pages (`pages/`). Everything the pipeline runs is Rust or shell.

## 4. Build / verify
```bash
pixi run -e full build     # cargo build --release into target/release (the driver's default --bin), about 2 minutes
pixi run -e full test      # cargo test --release
```
(A session sharing the clone sets its own CARGO_TARGET_DIR and passes `--bin $CARGO_TARGET_DIR/release` to the driver.)
- Always `--release`; send cargo output to a file (a pipe hides the exit code). `cargo check --profile quick` is the fastest type check.
- One test file: `cargo test --release pipeline_seed_pool::` (all of `tests/` is one program, `tests/main.rs`).
- Behaviour-preserving changes are proven by `cmp` of the products against a build of the previous commit on the same inputs, on the
  bundled example and on one real sample; `tools/identity_check.sh golden|check` does the example.
- A new command: a file in the hub's folder, a `Cmd` variant whose doc comment is the help text, a unit test. Names are unique across
  the hubs (a test checks it).

## 5. Machine rules
- On a cluster nothing heavy runs on the login node; big outputs and `TMPDIR` go to the workspace or node-local disk, not `$HOME`.
- Never `pkill -f`: kill by PID.
- Pre-register a decision rule before looking at any result it decides. Pre-registrations, step-0 notes and dated studies are local
  files that git ignores; the public record of a study is its row in `docs/NEGATIVE_RESULTS_REGISTER.md` and the living document it
  changes. The repository keeps seven Markdown files: add to a chapter instead of creating a document.

## 6. Project rules that are easy to get wrong
- **copies applies only to AS-tied multimapping reads** (a rival alignment within 10 AS of the best: the adapted Eichler filter;
  never write "Eichler's rule" for it; user 2026-10-19). A read with a clear best placement is minimap2's; applying copies to it is
  tautological. copies exists to go beyond minimap2's coin toss: assign ambiguous reads to very similar copies (PSVs, junctions,
  divergence) or abstain. missing flags reads whose PSVs nothing in the genome explains (`docs/FAMILIES.md`).

## 7. Style
- Treat StringTie and other tools as trusted baselines in user-facing text, never as competitors.
- The user prefers one cohesive arc, one example, one metric over parallel concepts; terse answers.
