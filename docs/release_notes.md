# Release notes: 0.2.0 — code of the paper builds v11chr / v10chr (2026-12-11)

Branch `release/v11chr` = `main` 5523f7d + a merge of development commit **1d378e1**, the code of the two paper builds:

| Cell | Build id | Cell config |
|---|---|---|
| Jurkat | `20261208-1d378e1-s20261115-v11chr` | `config/cells/jurkat_next.yaml` |
| yeast | `20261206-f606df6-s0-v10chr` | `config/cells/yeast_next.yaml` (commit f606df6 is an ancestor of 1d378e1) |

The earlier paper builds (Jurkat v10, yeast v9) are superseded by these two; `config/paper_builds.yaml` pins all of them.

Tests: the reproduction-preset pins of yeast and yeast_x5_core in `tests/test_pack_switches.py` are updated (the pre-placed index gained the linker-DNA beads and the Hho1 layer); `test_round1` compares positions to 1e-9 nm instead of bit for bit (differences of ~1e-12 nm between machines).

### Main changes since the previous release (`git log 5523f7d..1d378e1`)
- **One assembly rule set for both cells** (assembly preset `unified_v1`, rule revision v8c). Complexes from Complex
  Portal and the curated machine lists with a median copy rule; listed machines are always built; leftover subunits never
  make a complex incomplete; PDB assemblies are chosen by most subunit mass covered, resolution as the tie-break, with a
  SIFTS chain map for both cells.
- **One structure builder for both cells** (library preset `unified_v1`, `wholecell/library/unified.py`). Full-length
  AlphaFold DB models with cleaved peptides removed; disordered regions by a rolling pLDDT rule and represented as coarse
  blobs; AlphaFold homo- and heterodimer models; PDB assemblies built as deposited, with unobserved residues as blobs;
  the same membrane orientation rules in both cells; adaptive sphere trees. Libraries are written as packed files and
  read through one reader by the pack, pre-placed, validation and export stages.
- **Pre-placed structures derived from the library entries.** Ribosome channel and disome pose, Pol I / Pol II
  elongation frames, nucleosome and NPC frames are carried onto the library entries from small reference files in
  `plugins/*/preplaced/data/` (the `.json` next to each `.npz` is a provenance record only).
- **Pack preset `unified_v1`**: step-budget squeeze with a mass guard; float species copies; crowding counts blob volume.
- **Chromatin v9**: one DNA-constrained nucleosome placement for both cells (`wholecell/chromatin`); yeast chromosome
  arms grown by it with the linker histone Hho1 on bound nucleosomes; linker DNA exported and packed; optional GPU
  relaxation of the chain.
- **Jurkat Golgi**: geometry `em_cell1_v9g` = the cell 1 geometry with a Golgi placed from an EM-segmented cell
  (`toolkits/em/jgolgi_place.py`); ER and endosomes trimmed around it.
- **Yeast**: ATP synthase dimers, actin patches, homo-oligomer totals.
- Pack index built in row chunks (identical result, lower memory); a Slurm script for a full build in one job
  (`scripts/slurm/next_build.sbatch`).

### Release edits (no change of build behaviour)
Absolute paths of the development machine that came in with the merge were removed: the provenance `.json` records of
the pre-placed reference files now show `<data_root>`, `<results_root>`, `<yeast_root>` and `<scratch>` instead of
machine paths (no code reads them; the `.npz` files are unchanged); `tests/test_preplaced_libframe.py` and the
`scripts/dev/` checks read the site file (`load_site` / `scripts/dev/_devsite.py`), `make_dnachain_fixture.py` takes the
workspace root as a required argument, and `scripts/slurm/next_build.sbatch` requires `WHOLECELL_SITE`.

# Release notes: 0.1.0-staging (2026-11-23)

This repository is a clean public-release copy of the development repository `wholecell` (private, full history).
It was staged (release commit 885f367319c4c9e8ebffdac23e8fbfa1d3545cf5, "0.1.0-staging") from development `main` at **e5dda5c** (`e5dda5cf36b2bd34647b71b6b6f068954cb54ecf`) with a fresh git (commit ids rewritten 2026-11-23 to drop a stray trailer; tree unchanged, tested tree = same content)
history. The two paper builds were made from development commit **0a3ba79**; `git diff 0a3ba79 e5dda5c` outside
`applications/` is docs-only (the two freeze acceptance addenda), so the pipeline code here is the paper-build code
plus the release edits listed below. Pins: `config/paper_builds.yaml`.

## Contents
| Path | What |
|---|---|
| `wholecell/` | the pipeline package (stages, config loader, build discipline, export) |
| `plugins/jurkat/`, `plugins/yeast/` | cell plugins; `plugins/yeast/engine/` = vendored yeast engine (G. Magnusson; `PORT_PATCHES.md`) |
| `config/` | cell configs (`cells/jurkat.yaml`, `cells/yeast.yaml` = the paper cells; `cells/testcell.yaml`; reference configs, see below), geometry rules, subsets, validation vocabulary, site template, `paper_builds.yaml` |
| `Snakefile`, `workflow/` | the build workflow (Snakemake 8.30) |
| `toolkits/` | geometry toolkits (analytic, EM) and the SEC-MS toolkit |
| `scripts/` | build launchers and checks used for the paper builds; `scripts/dev/` = development / unification checks |
| `tests/` | test scripts (`tests/test_*.py`, run each with `PYTHONHASHSEED=0 python tests/test_X.py`) and `tests/data/` |
| `envs/` | environment exports (core, orchestration, yeast engine) |
| `docs/` | documentation; `docs/reference/history/` and `docs/unification_criteria/` are frozen records (md5s cited in the freeze records; not edited) |
| `data_manifest.tsv`, `docs/data_inputs.md` | every input of the two paper builds: source, licence, size, checksum, deposit |

## Excluded from the development tree (and why)
| Excluded | Why |
|---|---|
| `applications/` (synapse, diffusion and other simulation kits) | moved to the `wholecell-paper` repository (decision 2026-11-23: three repositories) |
| `plugins/yeast/engine/docs/model_validation_and_tuning.pdf` (3.2 MB) | Chromium print of `model_validation_and_tuning.md` (same text and the same 17 figures, all model outputs); regenerated by `plugins/yeast/engine/scripts/md_to_pdf.py`. Listed in `ORIGIN_sha256.json` (origin record, unchanged) |
| git history, branches, tags | fresh history; the development repository keeps everything (paper provenance: tags `paper-jurkat-v8`, `paper-yeast-u1` -> 0a3ba79) |
| build outputs, scratch, `__pycache__`, `.snakemake/`, virtual environments, large data | not code; data are deposited (`docs/data_inputs.md`) |
Nothing else was removed: all tests, docs, plugins, toolkits and configs of development main are included.

## Changes made for the release (no change of build behaviour)
1. **Site template.** `config/site.yaml` is a template with `<...>` placeholders (it held the development machine's
   paths). Env overrides `WHOLECELL_SITE`, `WHOLECELL_DATA_ROOT`, `WHOLECELL_RESULTS_ROOT`, `WHOLECELL_GEOM_ROOT`,
   `WHOLECELL_YEAST_ROOT` (unchanged), plus new optional `afdb_root` / `WHOLECELL_AFDB_ROOT`.
2. **New placeholder `{afdb_root}`** (`wholecell/config.py`). The only absolute path in a cell config,
   `jurkat.yaml frozen_inputs.lib_afdb_human_tar.path`, is now `{afdb_root}/UP000005640_9606_HUMAN_v6.tar` (same file,
   same md5). `{yeast_root}` was already a placeholder; it stays optional (unset = placeholder left unresolved, inputs
   reported MISSING by the frozen check; only the yeast configs use it).
3. **Hidden absolute paths in code.** `wholecell/library/topology.py` read two reference tables from a hard-coded
   development path; they are now read under the site `data_root` (same files; listed as hidden inputs in
   `docs/data_inputs.md`). `tests/test_inventory_freeze_e2e.py` finds its upstream build under `results_root` (env
   `WHOLECELL_E2E_UPSTREAM` overrides). `plugins/yeast/repro/seedspread_x5.py` reads `{yeast_root}/runs` from the site.
   `toolkits/analytic/yeast_stub.py` docstring and `plugins/jurkat/data/preplaced/RIBO80S_channel_transfer.json`
   (provenance record, not read by the build) use `<yeast_root>/`, `<data_root>/`, `<results_root>/`.
4. **Vendored yeast engine** (`plugins/yeast/engine/PORT_PATCHES.md` P5, P6): author-machine paths in two one-off
   analysis scripts -> env variables; npm `"license": "ISC"` default -> `SEE LICENSE IN` the repository licence;
   the PDF dropped (above). The `# origin:` header lines of yeast- and Jurkat-derived files are unchanged; their
   "(no licence yet; local only ...)" wording is historical (`NOTICE.md`).
5. **Development / unification checks moved to `scripts/dev/`** (25 scripts; list below). Their former absolute paths
   are read from the site file through `scripts/dev/_devsite.py` (`VC` = data_root, `RESULTS` = results_root,
   `YEAST` = yeast_root, site python / snakemake). They reproduce development-time checks and need the development tree
   (legacy project tree under `data_root`, development builds under `results_root`, the yeast model tree); kept because
   the frozen criteria in `docs/unification_criteria/` cite them (by their old path `scripts/<name>`). Imports were
   adjusted (`REPO` one level up; `scripts/dev` on `sys.path` for `freeze_check.py`, `step2_combined_check.py` and two tests).
   References were updated to `scripts/dev/<name>` in `docs/stages/`, `docs/methods_secms_bound_fraction.md`,
   `PORTING_STATUS.md`, code docstrings / comments and YAML comments; the frozen records (`docs/unification_criteria/`,
   `docs/reference/history/`), the development log `docs/unification_progress.md` and the vendored test configs keep
   the old paths.
6. **Reference configs** `config/cells/b1r_*.yaml` (7 B1 reduced-benchmark overlays) moved to `config/cells/dev/`
   (`extends: ../jurkat.yaml` / `../yeast.yaml`); `scripts/dev/b1_reduced.py` updated.
7. **Test without git history.** `tests/test_localisation.py` (localisation switch test) read the pre-switch configs
   with `git show a209ad6:...`; copies are now in `tests/data/localisation_switch/` (AFDB tar path -> `{afdb_root}`).
8. **Wording.** YAML comments and SEC-MS dataset descriptor comments that called the lab SEC-MS / surface data
   "CONFIDENTIAL, local only" now say they are no longer confidential (decision 2026-11-23). The `licence:` string
   values of those frozen inputs in `jurkat.yaml` / `yeast.yaml` (and the yeast `licence.data` note) were NOT changed,
   because they are part of the hashed config: they are historical; `data_manifest.tsv` has the current licences.
9. **New files:** `README.md`, `LICENSE` (PolyForm Noncommercial 1.0.0 + Required Notice), `LICENSE-DATA` (CC BY-NC 4.0),
   `COMMERCIAL.md`, `CITATION.cff`, `NOTICE.md` (rewritten), `config/paper_builds.yaml`, `data_manifest.tsv`,
   `docs/data_inputs.md`, this file, `envs/yeast_x5.pip.txt` (package list of the yeast engine environment the yeast
   config runs its vendored scripts with), `.gitignore` additions. Doc edits: `docs/getting_started.md` (site file),
   `docs/README.md` (links), `docs/simulations.md` (pointer to wholecell-paper), `docs/ARCHITECTURE.md` (site template).

### Scripts kept in `scripts/`
`build_isolated.sh`, `ci_testcell.sh`, `ci_compare_builds.py`, `build_downstream_reuse.py`, `freeze_check.py`,
`step2_combined_check.py` (imported by `freeze_check.py`), `inventory_e2e.py`, `secms_dataset_dryrun.py`,
`secms_freepool_dryrun.py`, `hooks/post-commit` and `hooks/post-merge` (testcell CI after a commit or a merge on main; enable with `git config core.hooksPath scripts/hooks`).
Note: `freeze_check.py` checks that a build's commit is on `main`; the paper builds' commit 0a3ba79 exists only in the
development repository, so re-scoring the paper builds needs that repository; new builds from this repository work.

### Scripts moved to `scripts/dev/`
`assembly_x5_check`, `b1_benchmark`, `b1_reduced`, `b2_organisation_check`, `b4_j6_atp_check`,
`b4_polysome_calibration`, `b4_preplaced_check`, `b5_localisation_check`, `b6_geometry_check`, `b6b_crista_rims_check`,
`check_amphiphysin_chirality`, `copies_regression_check`, `copies_yeast_check`, `hpa_nuclear_background`,
`library_a3_check`, `library_b3_check`, `localisation_switch`, `localisation_x5_check`, `organisation_a7_check`,
`pack_a7_yeast_check`, `preplaced_a6_check`, `ribosome_channel_transfer` (generator of the Jurkat ribosome channel /
disome files in `plugins/jurkat/data/preplaced/`), `secms_regression_check`, `step2_subset_test`,
`step3_yeast_secms_dryrun` (all `.py`).

### Reference / reproduction configs kept in `config/cells/`
`jurkat_v7_port.yaml` (v7 reproduction reference; extends jurkat.yaml), `yeast_x5_core.yaml` (yeast X5 reference
settings; extends yeast.yaml), `yeast_x5_port.yaml` (whole-engine reproduction of the yeast X5 build): used by the tests
and by the validation comparisons; reproduction runs need the legacy references (`docs/data_inputs.md`).

## Absolute paths remaining
`grep -rn "/cluster\|/home/\|/Users/\|gmagnus"` over the tree: only the descriptive text of `PORT_PATCHES.md` P5
("`/Users/...`"). Not personal, left as is: the yeast engine's original dev-container paths `/workspace/yc`,
`/workspace/yc3d` in `plugins/yeast/engine/web/{package.sh,test_viewer.py,build_preview.py,tests/dec_js.mjs,tests/cmp_raw.py}`
and `HANDOVER.md` (viewer packaging helpers, not used by the pipeline; `test_viewer.py` has env overrides), and
`~/Downloads` defaults in `plugins/yeast/engine/pipeline/config.py` and `scripts/export_pages.sh`. History and criteria
docs contained no absolute paths. Host names of the development cluster (`eu-g4-002`, ...) appear as provenance in
frozen criteria / history docs and in `PORTING_STATUS.md`.

## Resolved-config check
Both paper cell configs were resolved with this repository's loader (`wholecell.config.load`, as `write_stamp` writes
`config.resolved.json`) with a site file pointing `data_root`, `results_root`, `geom_root`, `yeast_root` at the
development machine's locations and `afdb_root` at the AlphaFold DB v6 folder, then compared leaf by leaf with each
paper build's `config.resolved.json`, after replacing the checkout location (`{repo}`: the build's `_code` worktree vs
this checkout) by `<repo>` on both sides.

| cell | build `config.resolved.json` sha256 | differing leaf keys | config_sha256 (unresolved) |
|---|---|---|---|
| jurkat | dc014f07a3992b6ab7b62c718a6fadcb1a68fc9d45c414f6b0411e66ca87e95a | 2: `_raw.frozen_inputs.lib_afdb_human_tar.path` (absolute path -> `{afdb_root}/...`; the resolved `frozen_inputs.lib_afdb_human_tar.path` is identical), `_site.afdb_root` (new site key) | build d65560b1..., release 9538f87b... (differs because of the placeholder) |
| yeast | ef1ddb50f270f8b59d42f20ba0e9743d4d90d239b38fb0a9e054f2f48f52a5d6 | 1: `_site.afdb_root` (new site key; unused by yeast) | 5cd5487f... both (identical) |

Every resolved value used by the build (frozen inputs, geometry package and manifest, inventory / library / pack /
validate / export parameters, seeds) is identical. Before the `{repo}` normalisation, the only other differences are
paths under the checkout (`_source`, `_site.repo`, `geometry.rules`, plugin data files, `plugins/yeast/engine`).
The yeast `config.resolved.json` was written by the donor build (bedcea9; the downstream-only reuse copies it), so the
yeast check also shows that `yeast.yaml` did not change between bedcea9 and the release. The same comparison against a
resolution with development main's own loader gives no difference besides the checkout location (control).

## Files larger than 1 MB
| File | Size | Why kept |
|---|---|---|
| `plugins/yeast/engine/pipeline/cell_meshes.npz` | 2.66 MB | yeast cell / organelle meshes (EMPIAR-11416 derived, CC0 source); read by the yeast geometry and engine |
| `plugins/yeast/engine/docs/figures/viewer_marks_h3k4me3.png` | 1.52 MB | figure of the engine's validation document (our own viewer screenshot); kept unchanged so it matches `ORIGIN_sha256.json` |
No file is larger than 5 MB.

## Staging test record (2026-11-23, shared node; site file with the development machine's roots)
- **Test suite** (`PYTHONHASHSEED=0 python tests/test_X.py`, each, from the release checkout at 885f367 + reference
  edits; core env vcell): **23 / 23 pass (exit 0), no skips**: test_assembly_steps, test_copies, test_geometry,
  test_inventory, test_inventory_freeze_e2e (full Jurkat inventory, 695 s), test_library, test_localisation,
  test_numba_env, test_pack_numba_threads, test_pack_organisation, test_pack_regions, test_pack_smoke,
  test_pack_switches, test_pm_topology, test_preplaced_b4, test_preplaced_serial, test_secms, test_secms_bound,
  test_secms_lab_formats, test_surface, test_validate_suite (incl. the suite on a testcell CI build), test_yeast_vacuole_log.
  The `tests/check_*.py` scripts are manual checks that need the legacy data (not run).
- **Snakemake dry runs** (`snakemake -n --config cell=<cell>`, orchestration env, results_root in scratch):
  jurkat 37 jobs, yeast 41 jobs, both OK (same job counts as the development dry runs of 2026-11-20).
- **Testcell CI** (`scripts/ci_testcell.sh` at commit ad93956, results_root in scratch, CI_MAX_SECONDS=1800 because
  the node was shared): **PASS**; 8-worker build 427 s, 4-worker 407 s; 8- vs 4-worker builds identical (213 files).
  Compared with the development main testcell CI build `20261122-e5dda5c-s1-ci-w8`: 213 files, only
  `config.resolved.json` differs, and only in `_site.results_root` (scratch) and `_site.afdb_root` (new key): the
  release code builds a content-identical testcell.
