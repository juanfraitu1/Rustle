# Notes for AI agents (and human collaborators)

Read this first. It says what is safe to change, what is not recoverable, and where the project context lives.

## 1. Git is the safety net
- Remote `git@github.com:juanfraitu1/Rustle.git`; the only branch is `main` (the former working branch
  `dna-from-genome` was fast-forwarded into it on 2026-09-24; retired branch tips are kept as `archive/*` tags).
- `git status` before any non-trivial edit. Never `git reset --hard`, `git clean -fd` or `git checkout .` without
  first seeing what would be discarded. Never force-push.
- Commit or push only when the user explicitly asks.
- Removed files stay recoverable through the `notebook-YYYY-MM-DD*` tags (`git show notebook-2026-09-24:<path>`) and
  the attic at `~/Desktop/Rustle_attic/<date>/` (one `MANIFEST.tsv` per wave).

## 2. What is not recoverable
Input BAMs/FASTAs and bench outputs under `/mnt/linuxdisk` (and `~/_from_wsl/winloci_scratch`) have no backup. Do not
delete them without the user's confirmation.

## 3. Start here
1. `README.md` — what the tool does and how to run it; the three stages (family definition, copy assignment, missing copies) and the binaries are in the last chapter of `docs/PIPELINE.md`.
2. `docs/PIPELINE.md` (chapter 6) — every reported number with its exact command.
3. `tools/rustle_pipeline.sh` — the whole pipeline, one command per stage (`assemble|families|candidates|catalog|assign|flag|all`;
   `assign` reads the families' copy table, the legacy catalog only with `--legacy-catalog`; `candidates` is opt-in,
   `--candidates`, since its first acceptance failed (`docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_2026-10-02.md`; the re-run passed: A13, `docs/archive/2026-10/MISSING_CANDIDATES_ACCEPTANCE_A13_2026-10-03.md`) and Amendment 14's no-deletion
   control failed: `docs/archive/2026-10/MISSING_CANDIDATES_CONTROL_A14_2026-10-03.md`), with a default-on
   intermediate cache in `PREFIX.cache/` and `--inspect` for analyst dumps; `merged` is the genome-wide entry point (assemble + families + assign on the families copy table, byte-identical, resumable; `bench/MERGED_PIPELINE.md`).
   Since November 2026 the driver also has opt-in stages (`guided`, `siblings`, `flairlike`, `altends`, `trunc5`, `chainscore`,
   `shiftdrop`, `shortexons`, `repeatloci`, `exonmap`, `relatives`) and three default side steps of `all` (`earlyends`, `capstarts`, `oneread`):
   `docs/PIPELINE.md`, last chapter, "Stages added in November 2026".
4. `docs/NEGATIVE_RESULTS_REGISTER.md` — every refuted idea; check it before proposing anything.
5. `docs/MODULE_STATUS.md` — what each Rust module is (shipped, opt-in, other binary); a test keeps it in sync.
6. `docs/PIPELINE.md` (chapter 7) — the analysis scripts and the old-name → new-command table.

## 4. Build / verify
```bash
CARGO_TARGET_DIR=/mnt/linuxdisk/home/juanfraitu/rustle_target cargo build --release --bins > build.log 2>&1
CARGO_TARGET_DIR=/mnt/linuxdisk/home/juanfraitu/rustle_target cargo test --release > test.log 2>&1
```
(Those are the laptop's paths. On the Fritz cluster: `pixi run build` / `pixi run test`, target dir `$HOME/rustle_target`, and
pass `--bin $HOME/rustle_target/release` to the driver, whose default is the repo's `target/release`.)
Always `--release`; send cargo output to a file (a pipe hides the exit code). Behaviour-preserving changes are proven
by `cmp` of the products against a build of the previous commit on the same inputs; `tools/identity_check.sh golden|check`
(scripted version: full suite + an end-to-end MCL cmp; `FULL=1` adds a real-data slice) is the harness used for
the 2026-10-05 consolidation and stays the one command to run after any refactor.

**Profiles for iterating (debug mode).** The tree is debug-insensitive (no `debug_assertions` blocks, no timing
tests). Plain `dev` (opt 0) is 10-30x too slow for the alignment-heavy runs; use the pre-defined profiles:
- `cargo test --profile dev-opt` — opt 2, no LTO: the full suite in minutes. THE iterate-on-a-decision loop:
  edit → `cargo test --profile dev-opt` → real numbers still come from `--release` (unchanged rule).
- `cargo build --profile dev-opt --bins` — a run/debug build tolerable on real slices (roughly 1.5-2x release).
- `cargo check --profile quick` — fastest compile for type-check iterations (opt 0, 256 CGUs).

## 5. Machine rules (WSL2, 5 cores, crashes under load)
One heavy process at a time, in the foreground; big outputs and `TMPDIR` under `/mnt/linuxdisk`; never `pkill -f`
(kill by PID). Pre-register a decision rule (`docs/PREREG_*.md`) before looking at any result it decides. Since 2026-12-11 these working notes (pre-registrations, step-0 notes, goals, dated studies) are local files that git ignores: the public record of a study is its row in `docs/NEGATIVE_RESULTS_REGISTER.md` and the living document it changes; `git add -f` publishes a note that others need. Since the consolidation of 2026-12-11 the repository has nine Markdown files (`docs/WALKTHROUGH.md`, `docs/PIPELINE.md`, `docs/FAMILIES.md`, the register, three that tests read, `README.md`, this file): add to a chapter of those instead of creating a document. Every earlier note (pre-registrations, ledgers, archive, the former living documents) was moved to `~/ws/Rustle_attic_2026-12-11/` with the same relative paths (`MANIFEST.txt` there); write new working notes there or in the run's workspace folder, not under `docs/`.

## 6. Project rules that are easy to get wrong
- **copies applies only to AS-tied multimapping reads** (a rival alignment within 10 AS of the best: the adapted Eichler filter, defined in `docs/copy_assignment_definition.md`; never write "Eichler's rule" for it; user
  2026-10-19). A read with a clear best placement is minimap2's; applying copies to it is tautological. copies exists to go beyond
  minimap2's coin toss: assign ambiguous reads to very similar copies (PSVs, junctions, divergence) or abstain. missing flags
  reads whose PSVs nothing in the genome explains (`docs/FAMILIES.md`).

## 7. Style
- Treat StringTie and other tools as trusted baselines in user-facing text, never as competitors.
- The user prefers one cohesive arc, one example, one metric over parallel concepts; terse answers.
