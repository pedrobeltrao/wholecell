# Rebuilding the two paper cells from this repository

This page lists the steps an outside user follows to rebuild the Jurkat T cell and the budding yeast cell of the paper
(Magnusson, Beltrao et al., in preparation) with this pipeline, and to check the result against our published builds.
Background: the input list is in [data_inputs.md](data_inputs.md) and `data_manifest.tsv`; the build stages are in
[stages/](stages/); the published builds are pinned in `config/paper_builds.yaml`.

**Inputs dataset.** The inputs are deposited on Hugging Face as the dataset `pedrobeltrao/wholecell-inputs`
(https://huggingface.co/datasets/pedrobeltrao/wholecell-inputs). `scripts/fetch_inputs.py` downloads it into the roots
of your site file. The build outputs go to a separate builds dataset (not yet deposited).

## 1. What you need

| | Jurkat (`config/cells/jurkat.yaml`) | yeast (`config/cells/yeast.yaml`) | testcell |
|---|---|---|---|
| CPU | one node, 24 cores (paper builds: AMD EPYC 7742) | one node, 24 cores | 8 cores |
| GPU | none | 1 NVIDIA GPU with CUDA 12, for the vendored validation step `validate_all` only | none |
| wall time | about 12.5-15 h at 24 cores (stage times below) | about 7-8 h (packing about 2.2 h; `validate_all` about 2.7 h on the GPU) | about 6 min, plus 2 min for its geometry |
| disk for the build | about 50 GB (the v8 build is 49 GB) | about 9 GB (the u1 donor build is 8.3 GB) | < 1 GB |
| inputs | about 22 GB under `data_root` (of which 15.3 GB is the local PDB assembly set; only the files listed in `<build>/library/work/pdb_assemblies_read.tsv` are read), 5.2 GB AlphaFold DB human tar, 1.4 GB geometry package | about 4 GB (yeast data subset 1.1 GB, AlphaFold DB yeast tar 1.0 GB, AFDB dimers 1.0 GB, PDB cache 0.6 GB, work seed and start library), 87 MB geometry package | none (in the repository) |

Jurkat stage times of the paper build (24 cores): inventory about 10 min, library about 5.5 h, pre-placed structures
about 1.2 h, pack setup about 0.7 h, packing about 5 h, validation about 0.8 h, export about 1.5 h. Peak memory was not
recorded; the paper builds ran on nodes with 512 GB of RAM, and we have not tested smaller machines.

## 2. Inputs

Every input of a cell is declared in its config under `frozen_inputs` (path relative to a site root, md5 or sha256).
`data_manifest.tsv` has one row per input with its source, licence and where to get it. There are four kinds:

1. **Third-party public data** (RNA-seq tables, Geiger 2012, UniProt, HPA tables, Complex Portal, SIFTS, PDB, STRING,
   AlphaFold DB, PaxDb, PRIDE SEC-MS, journal supplements). Where the licence allows it, the exact files the paper
   builds read are in the inputs dataset (their own licence, in its `cc_by/`, `cc0/`, `open/`, `cc_by_sa/` folders):
   exports change over time (UniProt REST answers, AFDB dimer fetches, the RCSB cache), so a new download would not
   match the checksums. Not in the dataset (its `EXCLUDED.tsv`): the AlphaFold DB v6 proteome tars (download from EBI)
   and the third-party tables whose terms do not clearly allow redistribution (fetch them from the journal or database,
   into the same path).
2. **Curated tables in this repository** (`plugins/*/data/`, `config/geometry/`, `tests/data/`): nothing to download.
3. **Deposited derived data and lab data**: the geometry packages (Jurkat from the jrc_jurkat-1 FIB-SEM segmentations,
   yeast analytic), the chromatin model (GPU molecular dynamics, not bitwise reproducible), the U-Net microtubule traces,
   the hold-out gene split, the lab SEC-MS and surface glyco-capture tables (raw files at PRIDE), the yeast start library
   (Boltz-2 tRNA models, builder templates) and work seed. In the inputs dataset (`ours/`, CC BY-NC 4.0).
4. **Inputs derived from earlier builds** (fixed inputs, in the inputs dataset `ours/` with their provenance). The pipeline cannot
   regenerate these from public data in one build, because they were made from the packs of earlier model versions:
   - `inv_v4pack_loc_compare`, `inv_v5pack_loc_compare`: per-gene placed compartment shares of the legacy v4 and v5
     Jurkat packs, read by the localisation rules v5 (C, N, P) and v6 (R2-R6a);
   - `inv_tier2_v5`, `inv_tier2_transfer`: imaging metrics of the v5 pack against HPA Jurkat images (rule v6
     calibration);
   - `pre_cytoskeleton_v7`: the centriole pair and the cortical F-actin of the v7 cytoskeleton (frozen obstacles; there
     is no core builder for the cortex and centrioles yet), with its summaries `inv_cytoskeleton_v7_json`,
     `inv_cytoskeleton_v6_json`;
   - `pre_mrna_v1`: the legacy mRNA beads (transcripts threaded by the polysome builder, and the nuclear mRNAs);
   - the legacy v7 structure library (`lib_structures_v7` / `inv_struct_library`) and its derived tables
     (`inv_membrane_lib_ids`, `inv_tm_route_libs`, `lib_afdb_fragment_index_tmroute`);
   - order and tie-break references `inv_legacy_ingredients_v7`, `inv_legacy_complexes_v0` (they fix row order and
     equal-coverage PDB picks, which the packer's random draws depend on);
   - yeast: `yeast_x5_lib_start` and `yeast_x5_work_seed` (from the earlier X5 run).

   Since v9 the Jurkat lamina consumption (rule L3) comes from the lamina this build makes (it used to be read from the
   legacy v7 lattice).

Optional inputs (a build runs without them): the archived v7 reference for `validate compare_v7` (skipped with a reason
when absent), the suite's no-regression reference builds (rows marked n/a), the legacy inventory tables of
`inventory.verify` (reported missing), and for yeast the 9.7 GB YeastRGB raw image archive
`validation/microscopy/yeastrgb_dubreuil2019/raw/RAW-C_SWAT_GFP-ORF.zip` (YeastRGB, Dubreuil et al. 2019 Nucleic
Acids Res 47:D1245; `fetch_inputs.py --cell yeast --source --with-optional` puts it at that path under
`{yeast_root}/yeast_cell_dev_bundle/pipeline/data/`). The
yeast image N/C validation (`image_nc`, suite check C3) uses the per-ORF measurements cached in the work seed, so it runs
without the archive; `image_nc.json` then records `status: ok_from_cache_raw_archive_absent` and the log a WARNING. If
neither the archive nor the cache exists, the test does not run, `status: not_run_raw_archive_absent` is recorded and
the suite's C3 row carries the warning.

**Yeast data tree.** The yeast cell reads the yeast model's `pipeline/data` folder (`yeast_pipeline_data`). Only the
782 files matched by `plugins/yeast/data/pipeline_data_read_set.txt` (about 1.1 GB) are read; the rest of the 14.5 GB
tree (literature PDFs, raw microscopy, genome tracks) is not needed. The setup step checks the files against
the md5 manifest `{data_root}/data/derived/wholecell_frozen/yeast_x5/manifest_pipeline_data.tsv` (in the inputs
dataset). Files outside the read set may be absent. A file whose modification time differs from the manifest (as in any download) is
accepted when its md5 matches.

**Layout and download.** Every input sits under its root (`data_root`, `yeast_root`, `afdb_root`, `geom_root`) at the
path of `data_manifest.tsv`. With the site file in place:

```
python scripts/fetch_inputs.py --cell jurkat --list        # what comes from the dataset, what from elsewhere
python scripts/fetch_inputs.py --cell jurkat --source      # download (+ the AlphaFold DB tar from EBI)
python scripts/fetch_inputs.py --cell yeast --source       # + 410 third-party yeast files from their sources (below)
python scripts/fetch_inputs.py --cell yeast --group reference   # also the reference presets' inputs (optional)
python scripts/fetch_inputs.py --cell yeast --excluded-only     # recheck the files that are not in the dataset
```

**Inputs that are not in the dataset.** Third-party files whose terms do not allow redistribution are fetched from
their source by `--source`, using the routes of `config/source_routes.tsv`, and checked against the md5 of the paper
builds (a download that differs is kept as `<file>.download` and reported, not installed). For the yeast cell these are
416 files of `pipeline/data` (checked 2026-11-24; all byte-identical to the paper build's files):
- 410 by script: the 399 ChExMix peak files of Rossi et al. 2021 (sparse checkout of
  https://github.com/CEGRcode/2021-Rossi_Nature at a pinned commit), CYCLoPs (4, now served from thecellvision.org),
  GtRNAdb (one member of the sacCer3 tarball), YeastRGB (`C_SWAT_GFP-by-ORF.JSON`), four Springer Nature supplements
  and the PPiSeq Table S4 (OSF project jmhrb);
- 6 by hand, because the journal sites refuse scripted downloads (PMC, pnas.org, cell.com): Morgenstern 2017, Ho 2018,
  Chen 2025, Arava 2003, Riba 2019 and Singh 2020. The script prints, for each, the article page, the file to take and
  the path to save it under (three are renamed). Download them in a browser, save them there, and rerun with
  `--excluded-only` to check their md5.

`--with-optional` also fetches the 9.7 GB YeastRGB raw image archive (see below). Hosts that refuse requests without a
browser User-Agent get one.

`--source` downloads into a hidden temp folder in the target root (`<root>/.fetch_src_*`, on the same file system,
removed at the end; hidden names are ignored by the folder listing checks) and ends with a summary line. It exits with
code 1, listing them again, when a required file is still not in place (a failed download, or a download whose md5
differs, kept as `<file>.download`). The 6 browser-only files are listed but do not count as failures, nor do the
optional files of `--with-optional`. Without `--source` (e.g. `--excluded-only` to recheck) the script only reports and
exits 0. Older copies of the script (before the fix of 2026-11-30 on branch `fix/rebuild-report`, e.g. at `37dcd16`)
downloaded into `$TMPDIR` and lost every download when `$TMPDIR` and the data root were on different file systems
(`download failed: [Errno 18] Invalid cross-device link` in the "not in place" list, exit code 0). With such a copy,
point `TMPDIR` at a folder on the data root's file system:
`mkdir -p <data_root>/tmp && TMPDIR=<data_root>/tmp python scripts/fetch_inputs.py --cell <cell> --source`.

The script checks every file against its md5 and unpacks the tar shards of large folders (the PDB assembly set, the
v7 structure library, the AFDB dimer models). It ends with the list of inputs to fetch by hand (third-party tables
whose terms do not allow redistribution), each with its source. Unpacked shards are recorded in
`<root>/.fetch_markers/`, outside the data folders (the folder listings are checked: the PDB assembly listing md5 in
`frozen` and in `inventory_assembly`); markers that an older copy of the script left inside a data folder
(`.fetched.*`) are moved there on the next run.

Then `PYTHONHASHSEED=0 python -m wholecell frozen --cell <cell> --build <scratch dir>` checks every input before a
build. For the yeast cell this includes the file-by-file check of the yeast setup step (the `pipeline/data` read set,
the work seed, the PDB cache and the AFDB dimers against their manifests), so a missing hand-fetched file is reported
here and not once the build is running.

## 3. Software

```
conda create -p <envs>/vcell --file envs/vcell.explicit.txt && <envs>/vcell/bin/pip install -r envs/vcell.pip.txt
conda env create -f envs/wholecell_smk.yaml -p <envs>/wholecell_smk
# yeast only: the yeast engine environment (CPython 3.11; CUDA 12 for validate_all)
uv venv --python 3.11.16 <envs>/yeast_x5 && uv pip install --python <envs>/yeast_x5/bin/python -r envs/yeast_x5.pip.txt
```

The yeast engine environment can live anywhere. Its default location is `<data_root>/conda_envs/yeast_x5` (the
install line of the README and of `envs/yeast_x5.pip.txt`); if you create it elsewhere, as above, set `yeast_python`
in the site file (section 4), else the yeast build looks for the interpreter at the default path and fails.

Where `conda` is not available (e.g. inside a container), use `micromamba`:
`micromamba create -p <envs>/vcell -f envs/vcell.explicit.txt` creates the core environment from the explicit file
(a drop-in replacement in an outside check, 2026-11-28); `micromamba create -p <envs>/wholecell_smk -f
envs/wholecell_smk.yaml` reads the orchestration environment file the same way.

Optional, yeast: the PDF copy of the yeast validation report (`model_validation_and_tuning.pdf`, rendered at the end of
`validate_all` by Playwright's headless Chromium) needs the system library `libglib-2.0` (on Debian/Ubuntu
`libglib2.0-0`) plus Chromium's other shared libraries (`playwright install-deps chromium` lists them), which the
environments do not provide. Without them the PDF step prints `PDF failed (non-fatal ...)` and the build goes on;
the Markdown report and every result file are made either way.

Platform of the paper builds: Linux x86_64, Python 3.12 (core), Snakemake 8.30. The exact package versions are in
`envs/`.

## 4. Site file

Copy `config/site.yaml` outside the checkout, fill it in and export `WHOLECELL_SITE`:

```
data_root: /data/wholecell_inputs
results_root: /data/wholecell_builds
geom_root: /data/wholecell_geom
yeast_root: /data/yeast_cell_model           # yeast only
afdb_root: /data/alphafold_v6                # Jurkat only: holds UP000005640_9606_HUMAN_v6.tar
yeast_python: <envs>/yeast_x5/bin/python     # yeast only; REQUIRED unless the env is at <data_root>/conda_envs/yeast_x5
python: <envs>/vcell/bin/python
snakemake: <envs>/wholecell_smk/bin/snakemake
max_workers: 24
```

Builds refuse a dirty working tree and run from a frozen `git worktree` of HEAD, so keep the site file outside the
checkout.

## 5. Commands

```
export WHOLECELL_SITE=/path/to/site.yaml
PY=<envs>/vcell/bin/python

# 1. testcell (no downloads): geometry once, then the build (about 6 min)
PYTHONHASHSEED=0 $PY -m toolkits.analytic.generate toolkits/analytic/specs/testcell.yaml
scripts/build_isolated.sh testcell mytest 8

# 2. check the inputs of a paper cell before a long build: writes <dir>/frozen_inputs.tsv and fails, naming every
#    input that is missing or has another checksum
PYTHONHASHSEED=0 $PY -m wholecell frozen --cell jurkat --build /tmp/check_jurkat
PYTHONHASHSEED=0 $PY -m wholecell frozen --cell yeast --build /tmp/check_yeast

# 3. dry run of the workflow (Jurkat 38 jobs, yeast 40); check that the exit code is 0
<envs>/wholecell_smk/bin/snakemake -n --cores 24 --config cell=jurkat build_tag=dry
<envs>/wholecell_smk/bin/snakemake -n --cores 24 --config cell=yeast build_tag=dry

# 4. the builds (each prints its build folder and runs detached; progress in <build>/snakemake.log)
scripts/build_isolated.sh jurkat rebuild 24
scripts/build_isolated.sh yeast rebuild 24
```

**Resuming a build that stopped** (node reset, killed job): `scripts/resume_build.sh <build>`. The launcher refuses an
existing build folder, so the resume script takes the Snakemake command recorded in `<build>/launch.log`, runs it once
with `--unlock` (a killed run leaves its lock behind, and the next run stops with `Directory cannot be locked`), and
relaunches it detached from the build folder as `build_isolated.sh` does: `PYTHONHASHSEED=0`, `setsid nohup`, output
appended to `<build>/snakemake.log`. The recorded `--rerun-incomplete` reruns the jobs that were interrupted. The
script refuses while a Snakemake process of that build still runs on the same machine; a run on another node it cannot
see, so check that it is gone first. The manual equivalent:

```
cd <build>
PYTHONHASHSEED=0 <command from launch.log> --unlock      # only if the previous run was killed
PYTHONHASHSEED=0 setsid nohup <command from launch.log> >> snakemake.log 2>&1 < /dev/null &
```

A yeast build that was interrupted at step 35 of 40 and resumed this way was identical to an uninterrupted one
(outside check, 2026-11-27).

The testcell geometry you generate does not match the pinned manifest checksum, because the manifest records the
generating commit and time and the last bits of two files depend on the code version. The testcell config sets
`geometry.on_mismatch: warn`, so the build records the mismatch in `geometry/package.json` and goes on. A testcell built
this way from a fresh clone was content-identical to our CI build (same tiles, counts and validation results; only
paths and timings differ). The paper cells keep the strict check, so use the deposited geometry packages for them.

## 6. Checking a rebuild against the published builds

1. **Inputs.** Compare your `<build>/frozen_inputs.tsv` with the one in the published build: same names and checksums.
2. **Code and configuration.** `<build>/BUILD_STAMP.json` has the commit and `config_sha256`; compare them with
   `config/paper_builds.yaml` (or the published build's stamp). A different commit or configuration explains any
   difference that follows.
3. **Content.** `python scripts/ci_compare_builds.py <your build> <published build> --out cmp.json` compares the two
   folders by content and ignores what legitimately differs (build id, paths, wall-clock fields, logs, gzip header
   times, numba caches). It lists the known run-to-run variable files of the yeast diffusion validation (below)
   separately and does not count them as differences; `--strict` compares without these rules. Builds of the same
   commit and configuration are identical, **except for the yeast BD diffusion validation** (below): with different
   worker counts (testcell CI), and in an outside check (2026-11-24 to 28) on different cluster nodes and after an
   interrupted and resumed yeast build (testcell, yeast and Jurkat at `37dcd16`). We have not tested other CPUs or
   library versions; floating-point differences there could change the packing.
4. **Numbers.** Compare `pack/summary.json` (placed instances, placed mass fraction) and `validate/suite.json` (the
   validation checks C1-C17) with the published build.

**The yeast diffusion validation varies between runs.** The vendored yeast validation (`validate_all`) simulates
Brownian dynamics (BD) of boxes cut from the packed cell on the GPU (`plugins/yeast/engine/simgpu/engine.py`) and
scores the resulting diffusion coefficients against literature measurements. The engine is seeded
(`cp.random.default_rng(seed)`), but it sums forces and torques with floating-point `atomicAdd` / `cp.add.at`, whose
order of additions changes from run to run; floating-point addition is not associative, so the trajectories and the
per-tracer D values differ completely between two runs of the same build. Affected files (everything else of the
model and of the validation is identical):
- `engine/work/sweeps/*_mf.json` (the crowding sweeps of this build),
- `engine/work/sweeps_multi/*` (the pooled sweeps),
- `engine/work/validation/diffusion_benchmark.{json,tsv}` (the benchmark scores computed from them; also the report
  figure `diffusion_benchmark.png`, written into the build's code copy `_code/plugins/yeast/engine/docs/figures/`).

Test-set values (held-out papers) of three rebuilds with byte-identical models (v9 configuration, commit `37dcd16`;
outside check 2026-11-28):

| | run 1 | run 2 | run 3 | recorded spread (older configurations X5 / W4 / port, `docs/reference/history/yeast_x5_criteria_addendum_2026-11-17.md`, V3) |
|---|---|---|---|---|
| crowding: RMSE log10 absolute / ratio | 0.203 / 0.091 | 0.213 / 0.094 | 0.217 / 0.092 | 0.207-0.218 / 0.090-0.095 |
| crowding + binding: RMSE log10 absolute / ratio | 0.234 / 0.154 | 0.249 / 0.171 | 0.262 / 0.197 | 0.241-0.263 / 0.163-0.196 |
| crowding + binding: Spearman (ratio) | 0.9 | 0.7 | 0.4 | not scored |

The size-blind null model (Stokes-Einstein x constant) does not use the simulation and is identical in every run. The
test set has 15 absolute values and 5 within-paper ratios, so the ratio Spearman moves in steps of 0.1. Do not report a
single Spearman value (or a single RMSE) of this benchmark without its spread over several runs; compare a rebuild's
values with the range above, not with one published number. Making the force sums deterministic (sorted or
fixed-point reduction) would remove this variation; the vendored engine is left unchanged.

## 7. Structure library rules and build checks (v10)

- **Structure pick.** `library.species.struct_src_from` (Jurkat): every species the v7 table
  (`plugins/jurkat/data/library/species_v7.tsv.gz`) covers takes its v7 library structure; the inventory's `struct_src`
  only for the species the v7 table lacks (117 recovered in v9 and any new one). `library/species.tsv` records both
  (`struct_src_inventory`, `struct_src_from`). (v9 took the inventory pick for all: e.g. HLA-A;B2M from 6EQA with a bound
  TCR, CD98 from 8KDG with a Fab, ATP synthase from 8H9T.)
- **Chain rule** (`library.chain_filter`, `wholecell/library/chains.py`). Every chain of a model built from a PDB
  assembly or an AFDB complex model is (1) a member, kept with all copies (UniProt accession of the species by SIFTS or
  the AFDB model, a gene of the species, a declared accession / chain, an unmapped or non-human chain named as a member,
  a declared nucleic acid: `nucleic_acid_parts.tsv`); a protein species keeps one chain; (2) foreign, removed
  (antibody / Fab / nanobody / TCR chains, other human proteins of a species whose accession list is complete, chains
  named as such proteins, fusion segments, ribosomal RNA of a species that does not declare it and tRNA / mRNA next to
  it); (3) flagged, kept and listed for review (unmapped chains and peptides such as an MHC-bound peptide, other
  undeclared nucleic acids, non-human chains not identified by name, paralogues of a member, species with an empty
  accession entry). Per species `library/species_ledger.tsv` lists `chains_kept`, `chains_flagged`, `chains_removed`,
  `subunits_missing`, `accs_unverifiable`, `gene_matched` and accepted `known_issue`s (`known_issues.tsv`);
  `library/chain_check.tsv`: the library stage FAILS if a model still holds a class-2 chain, lacks its chain record or
  has more beads than its kept chains plus added ones (TM grafts, built helices). A complex without a member chain is
  split into its subunits by the fallback step (`library/decomposed.tsv`).
- **ATP synthase guard.** `core.atp_synthase_dimers` fails the build when the placed dimers are below
  `min_placed_frac` (0.5) of min(requested = pool / 2, rim capacity = traced rim length / spacing) instead of returning
  the rest to the pack pool (v8: 63%; v9 after the monomer change: 0.2%).
- **Library vs the previous paper build** (`library.compare_reference`, report only): `library/compare_reference.tsv`
  per species source, chain set, beads, Rg and, for plasma-membrane units, the ectodomain height (structural part of the
  synapse kit rule), flagging source changes, |dH| > 1 nm, |dRg| > 10%, bead count > 10%; counts in
  `compare_reference.json`.

## 8. Known limits

- The inputs of item 4 in section 2 come from earlier models; rebuilding them needs the legacy pipeline (in the inputs
  dataset, group `reference`, as `jurkat/yc/pipeline`) and the earlier packs. They are fixed inputs of this pipeline, not outputs.
- The yeast code falls back to downloading from RCSB when an entry is missing from the deposited PDB cache or
  `rcsb_cache.json`. With the deposited cache no download happens. Without it, the result depends on the RCSB state on
  the day of the build.
- If `genome/nucleosome_dyads.tsv.gz` is missing from the yeast data tree, the yeast engine rebuilds it and writes it
  into that tree. It is in the read set, so keep it.
- `inputs/yeast_organelle_meshes.zip` (yeast) is read by one non-fatal geometry report script. It is not a declared
  input (it is in the inputs dataset, group `optional`).
- The reference preset `yeast_x5_core.yaml` reads the per-pair PAE table of the lab's pooled AlphaFold 3 screen
  (`yeast_af3_pool_pairs`; source https://github.com/jurgjn/pooled-ppi-yeast). The public release v26.1 gives the same
  value for 7,082,835 of its 7,631,089 pairs but covers fewer pairs (10,264,748 in the table the build read), so the
  table itself is in the inputs dataset (`af3_pool/`, AlphaFold 3 output terms). `yeast.yaml` does not read it.
