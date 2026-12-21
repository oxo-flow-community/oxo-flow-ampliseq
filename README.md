# oxo-flow-ampliseq — Amplicon sequencing (16S/ITS): DADA2 denoising, taxonomy assignment, QIIME2 diversity/ANCOM, PICRUSt, SBDI export, phyloseq/TSE objects and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-ampliseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-ampliseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`nf-core/ampliseq`](https://github.com/nf-core/ampliseq) @ `3.1.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Turn raw paired-end amplicon reads (16S or ITS) into a published, quality-checked
DADA2 analysis: FastQC quality control, cutadapt primer trimming with a trimming
summary, DADA2 denoising (quality profiles, automatic truncation lengths,
filterAndTrim, error model learning, denoising, paired-end merging, chimera
removal and read tracking), taxonomy assignment against the curated SBDI-GTDB
reference (assignTaxonomy + addSpecies) — or, alternatively, phylogenetic
placement (PPLACE: clustalo → epa-ng → gappa), Kraken2, SINTAX or VSEARCH LCA
taxonomy, each feeding the same QIIME2 taxonomy slot plus per-tool
phyloseq/TreeSummarizedExperiment objects —, an overall per-sample read-tracking
summary, and a MultiQC report. A QIIME2 taxa barplot over your sample metadata
is also ported but gated behind `run_qiime2 = true` (default `false` — the
QIIME2 conda environment is large and must be built first).
Optional branches (off by default) add the SBDI Sweden biodiversity submission
export, phyloseq / TreeSummarizedExperiment R objects, and an Rmd-based HTML
summary report that aggregates everything into one document.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.36.1**. Install the prebuilt release binary
(recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

> Validated with **oxo-flow 0.36.1+b6702d36**: `validate` reports 0 errors
> and `lint` reports 0 errors (advisory shell-idiom/output-collision warnings
> only), and the default, SIDLE, readthrough and QIIME2 branches plan successfully
> (the earlier empty-scatter-domain plan failure on v0.30.1/v0.31.0 is fixed
> by the documented non-empty `sidle_regions = "V4"` placeholder in
> `main.oxoflow`). CI pins the v0.36.1 release tarball (see
> `.github/workflows/ci.yml`) and runs the SIDLE plan test (`test/sidle_test.sh`)
> and the branch plan matrix in `test/test_engine_plan.py`.

Alternatively, conda users may `conda install -c bioconda oxo-flow-cli` — note
the bioconda package may lag behind the release binary; other platform binaries
are available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-ampliseq.git
cd oxo-flow-ampliseq
```

### 3. Requirements

- **Input data** — raw paired-end FASTQ reads per sample
  (`<raw_dir>/<sample>_R1.fastq.gz` / `<sample>_R2.fastq.gz`; config key
  `raw_dir`, default `test/fixtures/raw` — point it at your real data
  directory), a sample groups file
  listing the sample IDs (default `test/fixtures/groups.tsv`), and a sample
  metadata TSV used by the QIIME2 taxa barplot (config key `metadata_file`,
  default `test/fixtures/metadata.tsv`). The SBDI-GTDB taxonomy reference
  database is downloaded automatically by the workflow — you do not provide it.
- **Compute** — up to **10 CPUs / 20 GB** per rule: `dada2_denoising`
  (48 h time limit) and `dada2_taxonomy` (24 h time limit). Most rules need
  1–6 CPUs / 1–6 GB (FastQC, cutadapt, DADA2 quality/stats, QIIME2 imports).
- **Tool delivery** — every rule except the system-backend
  `download_taxonomy_db` (which uses host `curl`) runs in a pinned conda
  environment file under `envs/`; all optional branches (QIIME2, PPLACE,
  Kraken2, SINTAX, VSEARCH-LCA, PICRUSt2, SIDLE, ITSx) are covered. No Docker
  or Singularity runtime is required; upstream image tags are retained as
  provenance comments/rows, and the fidelity table names key env files (the
  full inventory is `envs/`). The host additionally needs `curl` and `gzip`
  for the taxonomy-database download rule and network access to figshare;
  building the QIIME2 env needs network access to the QIIME2 channel.

## Usage

```bash
# 1. install oxo-flow (see Installation)
# 2. prepare data: <raw_dir>/<sample>_R1.fastq.gz / _R2.fastq.gz
#    and set raw_dir in main.oxoflow [config] (default test/fixtures/raw/)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run
oxo-flow run main.oxoflow -j 8
# 5. run a subset
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

Configuration lives in the `[config]` section of `main.oxoflow`. The primer
sequences `primer_fwd` / `primer_rev` default to empty strings (no adapter
trimming); cutadapt behavior is controlled by `cutadapt_min_overlap` and
`cutadapt_max_error_rate`. DADA2 filtering/denoising knobs (`trunc_qmin`,
`min_len`, `max_ee`, `sample_inference`, `mergepairs_strategy`, …) mirror the
upstream parameters, and `run_id` names the run-level outputs.
`mergepairs_strategy` accepts `merge` (default), `concatenate`, and
`consensus` — consensus runs the upstream conditional merge/concatenate
reconciliation using the `mergepairs_consensus_*` defaults (match 1,
mismatch -2, gap -4, minOverlap 12, maxMismatch 0, percentile cutoff 0.001);
unsupported values fail explicitly. `seed` is applied via `set.seed()` in the
DADA2 R scripts (learn errors, denoising, assignTaxonomy, addSpecies) and via
`vsearch --randseed`, and `illumina_pe_readthrough` requires non-empty
`primer_fwd`/`primer_rev`. `raw_dir`
is the directory the reads are read from (`<raw_dir>/<sample>_R1/_R2.fastq.gz`;
default `test/fixtures/raw` — point it at your real data directory, e.g.
`raw_dir = "raw"`). `metadata_file`
points at the sample metadata TSV for the barplot (default
`test/fixtures/metadata.tsv`). All `skip_*` flags map 1:1 to the upstream
`params.skip_*` — all default to `false`, so the DADA2 default path
(including taxonomy when the reference download is available) runs;
`skip_fastqc` requires `skip_multiqc` too, and `skip_taxonomy` /
`skip_dada_taxonomy` additionally gate the QIIME2 taxonomy import and barplot.
**`run_qiime2`** (default `false`) gates all QIIME2 rules — they are not part
of the port's default execution path: they run in the `envs/qiime2.yaml`
conda environment built from the official QIIME2 2026.1 amplicon channel
(a large multi-hundred-package environment; URL channel, so CN users may
need to proxy/configure a mirror for it). Upstream runs qiime2 always — set
`run_qiime2 = true` after building the environment to enable.

Branches ported on top of the default path (all off by default, matching
upstream's `params` defaults):

- **ITS analysis** — `illumina_pe_readthrough = true` adds the read-through
  cutadapt pass over the reverse-complemented primers (upstream
  CUTADAPT_READTHROUGH; non-empty `primer_fwd`/`primer_rev` are required)
  and disables DADA2 truncation (the `trunclen_fw`/`trunclen_rv` rules still
  emit zero-valued `trunclenf.txt`/`trunclenr.txt` placeholders so
  `dada2_filtntrim`'s declared inputs always exist); `cut_its` (`none`
  | `full` | `its1` | `its2`) together with `its_extractor` (`itsx` |
  `itsxrust`) and `its_partial` extract ITS regions before the length
  filter (`filter_len_itsx`) and ITS-specific taxonomy assignment.
- **QIIME2 downstream analyses** (gated by `run_qiime2` plus
  `skip_qiime_downstream`, both default `false`): alpha/beta diversity
  (tree, rarefaction, core metrics, group significance, emperor plots,
  adonis — `skip_alpha_rarefaction`, `skip_diversity_indices`,
  `diversity_rarefaction_depth`, `qiime_adonis_formula`), abundance table
  exports (`skip_abundance_tables`, `tax_agglom_min`/`max`), ANCOM /
  ANCOM-BC / ANCOM-BC2 differential abundance (`ancom`, `ancombc`,
  `ancombc2`, `ancombc_formula`, `ancombc2_formula`,
  `ancombc_effect_size`, `ancombc_significance`), and a QIIME2 taxonomy
  classifier pipeline (`qiime_ref_taxonomy` +
  `qiime_ref_taxonomy_urls`, or a pre-trained `qiime_classifier`).
- **Multi-run merge** — `merge_runs = true` makes `dada2_merge` merge
  all run-level stats/ASV tables (upstream `mergeSequenceTables`
  branch, `repeats="error"`, `orderBy="abundance"`). The rule runs under
  `set -euo pipefail`, collects matches with `shopt -s nullglob` into bash
  arrays, and fails closed when either glob (`results/dada2/*.stats.tsv` or
  `intermediates/dada2/*.ASVtable.rds`) is empty instead of handing an empty
  argument string to Rscript; declared outputs are cleared, validated
  non-empty and removed on failure.
- **PICRUSt2** — `picrust = true` runs functional predictions from the
  DADA2 ASV table (see fidelity table for the source-branch deviation).
- **SBDI export** — `sbdiexport = true` writes the SBDI Sweden biodiversity
  submission tables (`results/SBDI/`: event, dna, emof, asv-table, plus a
  re-annotated taxonomy annotation table) from the DADA2 ASV and taxonomy
  tables. Upstream also defaults this to off.
- **phyloseq / TreeSummarizedExperiment objects** —
  `skip_phyloseq` / `skip_tse` (default `true` in the port; upstream builds
  them by default) write `results/phyloseq/dada2_phyloseq.rds` and
  `results/treesummarizedexperiment/dada2_TreeSummarizedExperiment.rds`
  from the ASV, taxonomy and metadata tables. Set them to `false` to enable.
- **Summary report** — `skip_report` (default `true` in the port; upstream
  renders it by default) renders `results/summary_report/summary_report.html`
  from `assets/report_template.Rmd`: QC plots, DADA2 filter/error stats,
  taxonomy reference info, the SBDI/phyloseq/TSE artifacts (when present) and
  the ITS-cut summary are passed as rmarkdown parameters. Set it to `false`
  to enable.
- **Alternative classification chains** — set `skip_dada_taxonomy = true`
  to replace the DADA2/SBDI-GTDB taxonomy with one of these chains
  (priority order mirrors upstream: pplace-pair > DADA2 > SINTAX > Kraken2 >
  native QIIME2 > VSEARCH LCA). The native QIIME2 classifier/ref branch
  (`qiime_ref_taxonomy` or `qiime_classifier`) may also run alongside DADA2
  taxonomy — it always occupies the QIIME2 taxonomy slot, and
  `skip_dada_taxonomy = true` is recommended to avoid also running DADA2
  taxonomy:
  - **PPLACE phylogenetic placement** — set the `pplace_tree` /
    `pplace_aln` / `pplace_taxonomy` triple (upstream `fasta` + `tree` +
    `tree_taxonomy`). Reads are aligned to the reference with clustalo,
    placed with epa-ng (jplace) and re-grafted with gappa; taxonomy comes
    from `gappa assign` over the placement taxonomy (`pplace_format_tax` /
    `pplace_reformat_tax` normalize the output). With `run_qiime2 = true`
    the placed taxonomy lands in the QIIME2 taxonomy slot
    (`qiime2_intax_pplace`) and the grafted tree replaces the de-novo
    diversity tree (`qiime2_intree_pplace`); the DADA2 intax /
    diversity-tree / classify paths are gated off. `skip_phyloseq` /
    `skip_tse` additionally produce `phyloseq_pplace.rds` /
    `tse_pplace.rds`.
  - **Kraken2** — point `kraken2_ref_tax_custom` at a prepared Kraken2
    database directory (pre-built, as upstream's custom-DB path);
    `kraken2_db_prep` stages it, `kraken2_classify` + 
    `kraken2_format_taxresults` produce the taxonomy table that
    `qiime2_intax_kraken2` imports into the QIIME2 taxonomy slot, and
    per-tool `phyloseq_kraken2` / `tse_kraken2` objects follow.
  - **SINTAX** — point `sintax_ref_tax_custom` at a reference FASTA;
    `sintax_format_db` reformats it (vbmoth format), `sintax_classify`
    runs vsearch `--sintax` and `sintax_format_tax` normalizes the output
    for `qiime2_intax_sintax` / `phyloseq_sintax` / `tse_sintax`.
  - **VSEARCH LCA** — point `vsearch_lca_ref_tax_custom` at a reference
    FASTA; `vsearch_lca_format_db` builds the reference DB,
    `vsearch_lca_classify` runs `--usearch_global --lca` and
    `vsearch_lca_format_tax` normalizes the output for
    `qiime2_intax_vsearch_lca` / `phyloseq_vsearch_lca` /
    `tse_vsearch_lca`. This is the only classification branch that can
    combine with the native QIIME2 classifier path (upstream priority:
    native wins for the QIIME2 slot; the vsearch objects are still
    produced).
  All branches respect `skip_taxonomy` (kills the whole taxonomy layer) and
  feed the same downstream consumers (barplot, summary report) as the
  DADA2 taxonomy.

## Live-test scope and offline profile

The fleet live-test bench (status on the catalog's `/status/` page) runs on a
compute host with no outbound egress. Its profile for this workflow launches
with

```bash
--arg skip_taxonomy=true --arg skip_dada_taxonomy=true
```

so the live run exercises the default path up to and including DADA2
denoising, the ASV table, the read-tracking summary and MultiQC, with the
taxonomy and QIIME2 layers gated off. In particular, live evidence does
**not** exercise:

- `download_taxonomy_db` (figshare reference download; requires network)
- `format_taxonomy` (reference database reformatting)
- `dada2_taxonomy` and `dada2_taxonomy_its` (assignTaxonomy + addSpecies,
  including the chunked-taxonomy success and failure paths)
- all QIIME2 rules (`qiime2_inasv`, `qiime2_intax`, `qiime2_barplot`, …;
  additionally gated by `run_qiime2 = false` by default)

The shipped config defaults remain the default path
(`skip_taxonomy = false`, `skip_dada_taxonomy = false`): a normal run with
network access to `dada_ref_taxonomy_urls` executes the taxonomy rules and
needs `curl` and `gzip` on the host. A passing bench verdict must not be read
as evidence that the DADA2 taxonomy or download paths were executed. The
offline tests in `test/offline_test.sh` cover chunk-failure handling and
download 416/complete-file behavior with local stubs only (no network).
`test/sidle_test.sh` covers SIDLE planning; `test/test_engine_plan.py`
exercises the real engine dry-run matrix for the default, readthrough,
QIIME2 (default / user-classifier / classifier-with-DADA-taxonomy / skip
flags), offline bench profile and skip-flag combinations;
`test/test_rule_shells.py` and `test/test_qiime2_sidle_shells.py` execute
the actual rule shells from clean scratch trees with strict boundary stubs
(cutadapt, qiime, biom, multiqc, fastqc, ITSx, itsxrust, gappa, epa-ng,
clustalo, kraken2, vsearch, picrust2/add_descriptions, Rscript, python3,
curl, unzip) that fail on missing parent directories or missing input paths,
including failure/rerun/stale-output assertions, `<2`-taxa and empty-category
warning branches, atomic rename links, strict mktemp-based filter_len/
format_taxonomy/multiqc shells, the no-tree phyloseq/TSE fallback, the ITS
mapping rule, shared-root concurrent SIDLE scatter regions, and the
2026-12-21 hardness matrix: `dada2_merge` empty-glob branches, per-rule
mktemp scratch cleanup and failure-on-rerun stale-output removal for every
non-strict work-dir rule (PPLACE, phyloseq/TSE/SBDI, ITSx/ITSxRust, PICRUSt2,
Kraken2/SINTAX/VSEARCH chains), with shell-level absolute, tilde and
relative resolver cases for the PPLACE, phyloseq/TSE/SBDI metadata,
SINTAX/VSEARCH and raw-dir rules (the tilde cases exercise the shell
resolver only; the real-engine preflight boundary is asserted separately in
`test/test_engine_paths.py`), plus `sidle_tablerecon`/SIDLE reference paths
and the kraken2 DB, ITSx `full`/`its1`/`its2` × `its_partial` and ITSxRust region
and no-QC-JSON branches, success and empty-output paths for the eight
single-line Rscript wrappers, `pplace_model`, kraken2 `.tgz` and gzip-magic
passthrough branches, mutation checks restoring the old `"$ROOT/{input[N]}"`
prefix and dropping the resolver source line, plus the strict-shell static
guard and its real-rule mutations in `test/test_guard.py`;
`test/test_engine_paths.py` checks the real-engine config-path preflight
contract (relative/absolute declared inputs execute, literal tilde declared
inputs fail with the documented boundary, shell-only tilde runs) and
`--workdir` source linking; `test/test_engine_runtime.py`
executes the empty-category rule shells through the real oxo-flow engine
(with a mutation test restoring the old exit-0/no-output shell);
`test/test_audit_fixes.py` executes the real R helpers (ITS full-sequence
mapping, post-chimera/dotted-name/sort-order read tracking with mutation checks, and the
non-empty tree guard); `test/test_env_pins.py` statically audits every env
spec pin; and `test/test_behavior.py` executes the taxonomy parser,
rank-column filter, consensus merge and filtered-pair helpers with real
Rscript (CI installs base R for this step; hosts without R report the
subtest as skipped explicitly). These are offline branch tests,
not a live run of the taxonomy download or QIIME2 environments.

## Source

Ported from **[nf-core/ampliseq](https://github.com/nf-core/ampliseq)**,
version `3.1.0` (commit `b9bd579c0480ee23ecf24655f51c0c67777cd6b3`, MIT
license, see `LICENSE.upstream`). Created 2026-08-15; re-ported onto 3.1.0 on
2026-11-18 (from the 2.18.0 baseline `2723d4c298d48321594920d0324697e14d73ee94`);
this workflow may lag behind upstream releases — check the commit above and
the fidelity table below for the exact ported state. Attribution details are
in `NOTICE.md`.

## Fidelity

The `Tool (version)` column records the port's conda env/tool where a rule
was converted (all env specs live under `envs/`); upstream image/container
tags are kept as provenance, and QIIME2 rows state both the port's 2026.1
pin and upstream's 2026.4 module declaration.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| RENAME_RAW_DATA_FILES | `rename_raw_data_files` | nf-core/ubuntu 20.04 (envs/ubuntu2004.yaml) | identical command (soft links). Upstream 3.0.0 (#1092) moved the process to the Seqera lock image `community.wave.seqera.io/library/bash_coreutils:25e9437236fbb54f`; the port reproduces the baseline-tested `quay.io/nf-core/ubuntu:20.04` tool set in `envs/ubuntu2004.yaml` (documented deviation, see below) |
| FASTQC | `fastqc` | fastqc 0.12.1 (envs/fastqc.yaml) | identical command; upstream publishes only `*.html` — the port also declares the `*.zip` files because MultiQC consumes them |
| CUTADAPT_BASIC | `cutadapt` | cutadapt 5.2 (envs/cutadapt.yaml) | identical `ext.args` (`-O 3 -e 0.1 -g/-G`), with `--discard-untrimmed` applied only when primers are configured (empty-primer default means nothing to trim/discard); strict `set -euo pipefail` shell, explicit output-directory creation, stale-output cleanup, `illumina_pe_readthrough` primer guard, and readthrough pass with primer reverse-complements |
| CUTADAPT_SUMMARY | `cutadapt_summary` | python 3.8.3 (envs/cutadapt-summary.yaml) | `bin/cutadapt_summary.py` (`paired_end` mode) — the 2.18.0 and 3.1.0 bin scripts only split at the first `.`, truncating dotted sample names; the port strips the known output suffixes (`basic_1/2.fastq.gz`, `trimmed_1/2[.trim].fastq.gz`, `.fastq.gz`) so `work/cutadapt/sample.one.basic_1.fastq.gz` normalizes to `sample.one`, matching `merge_stats`'s sample keys (same key-normalization rationale as the `dada2_filtntrim` `ID` column deviation) |
| CUTADAPT_SUMMARY_MERGE | `cutadapt_summary_merge` | — | copy action |
| DADA2_QUALITY1 / DADA2_QUALITY2 | `dada2_quality_fw`, `dada2_quality_rv`, `dada2_quality_fw_preprocessed`, `dada2_quality_rv_preprocessed` | r-base 4.2 / dada2 1.26.0 (envs/dada2.yaml pins; the upstream module env pins bioconductor-dada2 1.38.0 / r-base 4.5.2) | upstream runs the same process twice per stage with different prefixes; the port splits each into one rule per prefix |
| TRUNCLEN | `trunclen_fw`, `trunclen_rv` | pandas 1.1.5 (envs/pandas.yaml) | verbatim `bin/trunclen.py`; the rules run unconditionally (no `when` gate) and write `0` placeholders under `illumina_pe_readthrough`, so `dada2_filtntrim`'s declared `trunclenf.txt`/`trunclenr.txt` inputs always have a producer |
| DADA2_FILTNTRIM | `dada2_filtntrim` | dada2 1.26.0 | identical `filterAndTrim` args; args file renamed `{sample}.filterAndTrim.args.txt` (all oxo-flow rules share one workdir, upstream name would collide); `ID` column uses the file basename so read-tracking sample names match upstream; reads its declared trunclen inputs under `set -euo pipefail` with numeric validation and forces truncLen 0 under readthrough |
| DADA2_ERR | `dada2_err` | dada2 1.26.0 | identical `learnErrors` args + `checkConvergence`/`plotErrors` outputs |
| DADA2_DENOISING | `dada2_denoising` | dada2 1.26.0 | identical `dada` (incl. `getDadaOpt` defaults) + `mergePairs` + `makeSequenceTable`; `params.sample_inference` wired to `pool =` (upstream only records it in the args file); default `pooled` adopted from upstream 3.0.0 (#1027, upstream `main.nf` `sample_inference: String = 'pooled'`; the `pool =` mapping matches `conf/modules.config` pseudo/TRUE/FALSE); `mergepairs_strategy` supports `merge`, `concatenate` and upstream-faithful `consensus` (merge + `justConcatenate` reconciled at the `mergepairs_consensus_percentile_cutoff` overlap quantile, with the configurable `mergepairs_consensus_*` defaults; invalid values fail closed); `seed` applied via `set.seed()` at the start of denoising; input FASTQs come from the rule's declared current-sample inputs (explicit args, no directory glob), so stale files in `intermediates/dada2` cannot enter the ASV table; strict shell + output cleanup; retries=3 (upstream `error_retry`), 48h limit (`process_long`) |
| DADA2_RMCHIMERA | `dada2_rmchimera` | dada2 1.26.0 | identical `removeBimeraDenovo` args |
| DADA2_STATS | `dada2_stats` | dada2 1.26.0 | identical read-tracking table, with two scientific fixes beyond the upstream transcription: the `nonchim` column is read from the post-chimera `.ASVtable.rds` (produced by `dada2_rmchimera`) instead of the pre-chimera `.seqtab.rds`, and dotted sample names (e.g. `sample.one`) are normalized consistently by stripping only known read-file suffixes (`scripts/dada2_stats_helpers.R`) instead of truncating at the first `.`; the multi-sample branch merges per-stage counts on that normalized key (upstream 3.1.0 #1057 fixed the positional-cbind prefix-mislabeling only) |
| DADA2_MERGE | `dada2_merge` | dada2 1.26.0 / r-digest 0.6.36 (envs/dada2.yaml pinned to the latest r-base 4.2 build; the upstream module lock pins 0.6.39, which only builds for r-base >=4.4) | both branches: single-run path, and `merge_runs = true` merges all run-level stats/ASV tables (unique rbind + `mergeSequenceTables` `repeats="error", orderBy="abundance", tryRC=FALSE`); the port passes the run-level files as argv (upstream globs `*.stats.tsv`/`*.ASVtable.rds` in its cwd) — see `scripts/dada2_merge.R`. Strict shell with `nullglob` arrays and explicit non-empty glob checks (no `ls | tr` command substitution), stale-output clearing, non-empty output validation and an EXIT cleanup trap (2026-12-21 audit A1) |
| ITSX_CUTASV | `itsx_cutasv` | itsx 1.1.3 (envs/itsx.yaml) | identical `ITSx` call (`--save_regions` from `cut_its`, `--partial` from `its_partial`); the config-dependent outfile is copied to the fixed `intermediates/itsx/ASV_ITS_seqs.fasta` so downstream rules have static inputs |
| ITSXRUST_CUTASV | `itsxrust_cutasv` | itsxrust 0.3.0 + hmmer 3.4 (envs/itsxrust.yaml; upstream module env pins both) | identical `itsxrust extract` (HMM from `share/itsxrust/hmm/F.hmm`), same region outputs + `sed` header cleanup; upstream module was bumped to itsxrust 0.3.0 (`quay.io/biocontainers/itsxrust:0.3.0--h70df5c0_0`) with upstream 3.0.0 (#1035 — ~6x lower peak memory, extraction output unchanged per upstream) |
| FILTER_LEN_ITSX | `filter_len_itsx` | biostrings 2.66.0 (R 4.2 build; upstream `modules/local/filter_len/environment.yml` pins bioconductor-biostrings 2.58.0 on r-base 4.0.3) | the FILTER_LEN module's inline R transcribed to `scripts/filter_len.R` (upstream ships it inline in `modules/local/filter_len.nf` at 2.18.0, `modules/local/filter_len/main.nf` from 3.x — there is no `bin/filter_len.R`) with the ITSX `ext.args` folded in (the `withName: FILTER_LEN_ITSX` block pins `ext.min_len_asv = 50`; the module default max is 1000000), argv-adapted for the shared workdir; strict shell with a per-run `mktemp -d` scratch directory, stale-output clearing, output validation and an EXIT trap |
| DADA2_TAXONOMY_WF (ITS) | `dada2_taxonomy_its` | dada2 1.26.0 | same chunked assignTaxonomy/addSpecies machinery as `dada2_taxonomy`, on the ITS-cut length-filtered fasta with the `.ASV_ITS_tax.<ref>` suffix, then `scripts/add_full_sequence_to_taxfile.R` (base R, no pandas, so it runs in the R-only dada2 env) maps the taxonomy back onto the full ASV fasta — same published `ASV_tax.<ref>.tsv` / `ASV_tax_species.<ref>.tsv` paths as the default branch (the two rules are mutually exclusive via their gates); strict shell validating full-ASV row counts and identical ASV_ID sets before publishing |
| QIIME2_INASV / QIIME2_INSEQ (ITS) | `qiime2_inasv_its`, `qiime2_inseq_its` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | same imports as the default variants but over the ITS-cut length-filtered table/seqs; they share the `intermediates/qiime2/table.qza` / `rep-seqs.qza` output paths with the default rules (mutually exclusive gates) |
| METADATA_ALL / METADATA_PAIRWISE | `qiime2_metadata_categories` | r-base 4.2 (envs/dada2.yaml) | verbatim `bin/metadata_all.r` / `bin/metadata_pairwise.r` in a conda rule; runs in the DADA2 R env rather than the larger QIIME2 env, only when the QIIME2 downstream analyses need categories |
| QIIME2_TREE | `qiime2_diversity_tree` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical mafft → mask → fasttree → midpoint-root chain; rooted tree exported as `tree.nwk` |
| QIIME2_ALPHARAREFACTION | `qiime2_alphararefaction` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical: max-depth = min-read-count of `results/overall_summary.tsv` (via `bin/count_table_minmax_reads.py`, same file format as upstream MERGE_STATS_STD output) capped at 75000, steps 250 or maxdepth/20, 10 iterations |
| QIIME2_DIVERSITY_CORE | `qiime2_diversity_core` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical core-metrics (sampling depth = min-read-count with `diversity_rarefaction_depth` floor, `UNIFRAC_USE_GPU=N`); the qza outputs feed the alpha/beta/betaord/adonis rules, the 4 distance matrices are exported as tsv |
| QIIME2_DIVERSITY_ALPHA / BETA / BETAORD / ADONIS | `qiime2_diversity_alpha`, `qiime2_diversity_beta`, `qiime2_diversity_betaord`, `qiime2_diversity_adonis` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical commands (beta: `--p-pairwise` per distance × metadata category; adonis: `--p-n-jobs 1`, `--p-formula` per comma-separated `qiime_adonis_formula`); upstream fans channels out, the port loops over the category/formula lists in-shell — **data-dependent outputs**: the declared file sets assume the default fixture metadata ("group") / configured formulas; an empty category list emits explicit WARNING placeholder artifacts for every declared output (`scripts/emit_empty_category_outputs.sh`) so the engine output contract still validates |
| QIIME2_EXPORT_ABSOLUTE / RELASV / RELTAX | `qiime2_export_absolute`, `qiime2_export_relasv`, `qiime2_export_reltax` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical export + biom convert + collapse/relative-frequency loops over `tax_agglom_min`..`tax_agglom_max` (default 2..6, so the declared outputs cover that range) |
| QIIME2_ANCOM / ANCOMBC / ANCOMBC2 | `qiime2_ancom`, `qiime2_ancombc`, `qiime2_ancombc2` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical per-category filtering (`--p-where "${cat}<>''"`), ASV + per-level analyses, `<2`-taxa WARNING branch, ANCOMBC `--p-prv-cut 0.1 --p-lib-cut 500 --p-alpha 0.05 --p-conserve` + da-barplot thresholds, ANCOMBC2 `--p-p-adjust-method "holm" --p-prevalence-cutoff 0.1 --p-alpha 0.05` + `bin/ancombc_volcanoplot.r`; `ancombc_formula`/`ancombc2_formula` variants run on the unfiltered table like upstream. Upstream's error-ignore `<2`-taxa branch is preserved: level outputs are declared as result directories containing either the exported `index.html` or a `WARNING.txt` message, so warning levels succeed without requiring a missing html; the empty-category branch likewise emits explicit WARNING placeholders for every declared output (`scripts/emit_empty_category_outputs.sh`) instead of exiting 0 without outputs |
| QIIME2_PREPTAX (incl. EXTRACT + TRAIN) | `qiime2_preptax` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical: downloads the `qiime_ref_taxonomy_urls` qza pair, `bin/taxref_reformat_qiime_silva138.sh`, imports, `extract-reads` with `primer_fwd`/`primer_rev` (upstream meta keys renamed in 3.0.0 #1027/#1028, the rendered command is unchanged), `fit-classifier-naive-bayes` → `intermediates/qiime2/classifier.qza`; also runs when a user-supplied `qiime_classifier` is set and stages that file to the same declared `classifier.qza` path (skips download/training; upstream renamed `--classifier` → `--qiime_classifier` in 3.0.0 #1027), so `qiime2_classify`'s declared input always has a producer; strict shell with schema/primer/file checks and stale cleanup |
| QIIME2_TAXONOMY (classify) | `qiime2_classify` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical `classify-sklearn --p-n-jobs` + tabulate + export to `results/qiime2/taxonomy/`; consumes the staged `intermediates/qiime2/classifier.qza` (trained by preptax or staged from `qiime_classifier`); strict shell with directory creation, stale-output cleanup and fail-closed output validation. In classifier mode the DADA2-taxonomy import (`qiime2_intax`) is gated off and the classifier taxonomy takes over the same `intermediates/qiime2/taxonomy.qza` path. The gate encodes the upstream dispatch priority: classify is skipped when the pplace-pair, SINTAX or Kraken2 branch is active (they rank above native QIIME2) but not by the VSEARCH LCA branch (ranks below — native wins the shared `taxonomy.qza` slot via the `qiime2_intax_vsearch_lca` gate while the vsearch per-tool objects are still produced) |
| PICRUST | `picrust` | picrust2 2.6.3 (envs/picrust2.yaml) | identical `picrust2_pipeline.py -t epa-ng --remove_intermediate --in_traits EC,KO` + `add_descriptions.py` ×3 (EC/KO/METACYC); the upstream source-message file (filename == message text) is written as `picrust_message.txt`; resource hint process_high + process_medium_memory = 10 cpus / 50G |
| FASTA_NEWICK_EPANG_GAPPA as PPLACE_STANDARD (clustalo branch) | `pplace_clustalo_align`, `pplace_epang_split`, `pplace_epang_place`, `pplace_gappa_graft`, `pplace_gappa_heattree` | clustalo 1.2.4 (envs/clustalo.yaml), epa-ng 0.3.8 (envs/epa-ng.yaml), gappa 0.9.0 (envs/gappa.yaml) | upstream profile-aligns query to the reference alignment with clustalo (`--profile1`), splits with `epa-ng --split fullaln.fa refphylogeny.tree`, places with `epa-ng --ref-msa --tree --query` (jplace gz), grafts with `gappa examine graft` and renders the per-branch heat tree (`examine heat-tree` + the `grep '^ *At'` colours step) — all args identical; with upstream 3.0.0/3.1.0 the port adopted the nf-core module bumps: the clustalo compressed branch writes `ASV.aln.fa`, validates it, then compresses with `pigz -p {threads} -c` (or `gzip -c` when pigz is absent), checks the `.gz` is non-empty and atomically publishes it (avoiding the upstream process-substitution truncation race without `… >(pigz …) && wait $!`) and the gappa rules pin `gappa:0.9.0--h077b44d_0` (upstream was 0.9.0 since the #1089 module update); upstream's hmmer/mafft alignmethod branches and the `pplace_sheet` variant are not ported (the clustalo/standard path is the upstream default, `pplace_alnmethod = 'clustalo'`) |
| FORMAT_PPLACETAX as PPLACEFORMATTAX_STANDARD | `pplace_format_tax`, `pplace_reformat_tax` | dada2 env (envs/dada2.yaml) / pandas 1.1.5 (envs/pandas.yaml) | identical per-ASV max-LWR selection (single max → fewer taxopath entries → iterative suffix reduction) producing `*.per_query_unique.tsv` + `{pplace_name}.taxonomy.tsv` (upstream FORMAT_PPLACETAX, the module's inline R extracted into `scripts/format_pplacetax.R` — the 2.18.0-era `modules/local/format_pplacetax.nf`, argv-adapted as the script's header self-labels); `pplace_reformat_tax` runs the PHYLOSEQ_INTAX helper `reformat_tax_for_phyloseq.py` (pandas 1.1.5 container matches upstream `phyloseq_intax.nf`) to build the per-tool phyloseq/TSE input |
| KRAKEN2_TAXONOMY_WF | `kraken2_db_prep`, `kraken2_classify`, `kraken2_format_taxresults` | kraken2 2.1.6 + coreutils 9.5 + pigz 2.8 (envs/kraken2.yaml; upstream module env, replacing the `kraken2_coreutils_pigz` Wave container), r-base 4.2.1 (envs/r-base.yaml) | upstream UNTARs a `.tar.gz`/`.tgz` DB or accepts a directory (non-tar/dir inputs error); the port's `kraken2_db_prep` stages a pre-built directory and writes a `db.ready` pointer. Classify args identical (`--use-names --confidence` from `kraken2_confidence`); FORMAT_TAXRESULTS_KRAKEN2 extracted from the 2.18.0-era `modules/local/format_taxresults_kraken2.nf` inline R with the argv/versions.yml adaptations the port script self-labels (R) with the default `taxlevels = "D,P,C,O,F,G,S"`, emitting the `.keys/.complete/.tsv/.into-qiime2.tsv` table set. All three rules run under `set -euo pipefail` in per-run `mktemp -d` scratch dirs (db_prep stages the persistent DB in `work/kraken2_db_prep`, cleared before each run and kept as the `db.ready` target), validate tool outputs before atomic publish and remove stale outputs on failure; the 2026-12-21 audit additionally fixed the missing `ASV_tax` prefix argument on the `format_taxresults_kraken2.R` call (the script expects `<prefix> <report> <classifiedreads> <taxlevels>`) |
| SINTAX_TAXONOMY_WF | `sintax_format_db`, `sintax_classify`, `sintax_format_tax` | `envs/biocontainers-base.yaml` (POSIX tools reproducing the legacy `docker.io/biocontainers/biocontainers:v1.2.0_cv1` FORMAT_TAXONOMY image and `biocontainers/python:3.9` helper; upstream 3.1.0 declares the Seqera lock image — #1086 — so the legacy tool set is a documented baseline-era deviation, like `nf-core/ubuntu:20.04`), vsearch 2.31.0 (envs/vsearch.yaml) | `sintax_format_db` replicates FORMAT_TAXONOMY_SINTAX's gzip magic-byte check (`head -c2 | od -An -t u1` == "31 139" → `cp -fL` else `gzip -c`) and the `ref_taxonomy_*.txt` "dbversion label: user_supplied" bookkeeping; classify args identical (`--gzip_decompress --sintax_cutoff {config.sintax_cutoff} --randseed {seed} --tabbedout`; upstream `conf/modules.config` ext.args — 2.18.0 hard-coded `--sintax_cutoff 0.8`, 3.0.0 #1066 parameterized it as `${params.sintax_cutoff}` with the same 0.8 default, mirrored by the port's `sintax_cutoff` config key); the converter script (`bin/convert_sintax_output.py`, verbatim from the 2.18.0 baseline — the 3.1.0 version extends the rank-prefix-stripping regex with the `t` rank and an anchored rewrite, which the port's 2.18.0-form input does not need) normalizes to the per-ASV table. Upstream's `ASV_tax_ITS_tax…` cut_its name switch does not exist in the port (single output path per rule). Upstream 3.1.0 #1123 additionally admits the DADA2 database catalogue for `--sintax_ref_taxonomy` — the port only implements the custom-file path (`sintax_ref_tax_custom`), so the catalogue is not ported |
| VSEARCH_LCA_TAXONOMY_WF | `vsearch_lca_format_db`, `vsearch_lca_classify`, `vsearch_lca_format_tax` | `envs/biocontainers-base.yaml` (POSIX tools reproducing the legacy `docker.io/biocontainers/biocontainers:v1.2.0_cv1` FORMAT_TAXONOMY image and `biocontainers/python:3.9` helper; upstream 3.1.0 declares the Seqera lock image — #1086 — so the legacy tool set is a documented baseline-era deviation, like `nf-core/ubuntu:20.04`), vsearch 2.31.0 (envs/vsearch.yaml) | same FORMAT_TAXONOMY gzip check as the SINTAX rule; classify args identical (`--usearch_global --id {vsearch_lca_id} --gzip_decompress --top_hits_only --output_no_hits --maxaccepts/--maxrejects/--lca_cutoff/--query_cov from config --n_mismatch --notrunclabels`, ext.args from upstream `conf/modules.config` — 3.1.0 appends `--blast6out ${meta.id}.txt` per #1070 and publishes the raw hit table alongside the LCA output: adopted as `--blast6out ASV_tax.txt` + the `intermediates/vsearch_lca/ASV_tax_vsearch_lca.txt` output); the converter script (`bin/convert_vsearch_lca_output.py`) expands the LCA lineages over the default `vsearch_lca_taxlevels` — synced to the 3.1.0 version (resolves the `d:`/`k:` top-rank prefixes against the taxlevels instead of hard-coding Kingdom; behaviour unchanged for the port's Kingdom-first default) |
| QIIME2_INTAX (per-chain variants) | `qiime2_intax_pplace`, `qiime2_intax_sintax`, `qiime2_intax_kraken2`, `qiime2_intax_vsearch_lca` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical imports into the shared `intermediates/qiime2/taxonomy.qza` slot (each branch's gate is mutually exclusive per the upstream dispatch priority); pplace/sintax/vsearch use the same `bin/parse_dada2_taxonomy.r` path as `qiime2_intax`; the kraken2 variant replicates the upstream quirk where KRAKEN2_TAXONOMY_WF's qiime2_tsv keeps its header row and QIIME2_INTAX_KRAKEN2 runs an empty script (plain `cp`) — imported as HeaderlessTSV with the header consumed as a data row, exactly as upstream carries it |
| QIIME2_TREE (PPLACE replacement) | `qiime2_intree_pplace` | qiime2 2026.1 (envs/qiime2.yaml) | on the PPLACE branch the grafted `intermediates/pplace/grafted.newick` (GAPPA_GRAFT output) is imported as the rooted tree and replaces the de-novo mafft→mask→fasttree `qiime2_diversity_tree` run, mirroring upstream's `ch_trees_for_qiime` switch |
| SIDLE_TAXONOMY_WF (custom-DB path) | `sidle_db_prep`, `sidle_indb`, `sidle_indbaligned`, `sidle_dbfilt`, `sidle_in`, `sidle_trim`, `sidle_dbextract`, `sidle_align`, `sidle_dbrecon`, `sidle_tablerecon`, `sidle_taxrecon`, `sidle_filttax`, `sidle_seqrecon`, `sidle_treerecon` | pipesidle 0.1.0-beta (envs/sidle.yaml: qiime2 2021.4 + rescript 2021.4.0 + q2-sidle 0.1.0-beta + q2-fragment-insertion + sepp 4.3.10) | multi-region OTU picking (`sidle_wf`): stage a custom full-length reference (tax+seq[, aln][, sepp tree qza] via `sidle_ref_*_custom`, fail-fast checks in `sidle_db_prep`), import (HeaderlessTSVTaxonomyFormat), rescript cull/taxa-filter, biom-convert + import the DADA2 ASV table/seqs, per-region trim-dada2-posthoc / extract-reads / prepare-extracted-region / align-regional-kmers (scattered over `sidle_regions`), reconstruct-database/-counts/-taxonomy/-fragment-rep-seqs + SEPP fragment insertion, prefilter + filter/merge taxonomy via `scripts/sidle_prefilter_tablerecon.sh` (transcribed from upstream `bin/prefilter_sidle_tablerecon.sh`) + `scripts/sidle_filttax.R` (the SIDLE_FILTTAX inline R transcribed — upstream `modules/local/sidle_filttax.nf` at the 2.18.0 baseline, argv-adapted as the script header self-labels). `sidle_min_counts` maps to the prefilter arg (upstream `task.ext.min_counts`, default 0). Only the `sidle_ref_tax_custom` custom-db path is ported — the FORMAT_TAXONOMY_SIDLE standard-db path, the nanopore branch, syncom controls and the PPLACE_SHEET/hmmer/mafft pplace variants are not ported |
| QIIME2_INTAX/INTREE (SIDLE replacement) | `qiime2_intax_sidle`, `qiime2_intree_sidle` | pipesidle 0.1.0-beta (envs/sidle.yaml) | the reconstructed taxonomy + table are imported into the SHARED `intermediates/qiime2/taxonomy.qza`/`table.qza` slots (the SIDLE table REPLACES the DADA2 ASV table downstream, as upstream — "any ASV postprocessing is not allowed"); the SEPP `results/sidle/reconstructed_tree.nwk` replaces the de-novo `qiime2_diversity_tree` on the full SIDLE branch (tree + aln + tax all set). When no SIDLE tree is configured the de-novo tree still runs on the DADA2 rep-seqs |
| — (not ported) | — | — | nanopore branch (`--sequencing_type nanopore`, renamed from `--nanopore` in 3.0.0 #1027 — the 2.18.0 codebase had no nanopore code, docs only), syncom controls (`params.syncom` — absent from the 2.18.0 codebase, never revived), the PPLACE_SHEET variant (`params.pplace_sheet`, hmmer-based) and the hmmer/mafft `pplace_alnmethod` branches — not ported; the non-clustalo placement branches are non-default upstream |
| — (upstream 3.0.0/3.1.0 additions, not ported — see "Declined 3.x deltas" below) | — | — | Savont ONT/PacBio ASV calling (`--asv_calling`, `SAVONT_ASV`/`SAVONT_EXPORT`, CHOPPER/PORECHOP_ABI #1026), the `--sequencing_type`/`--input` samplesheet rework (#1027/#1032), expected-data comparison (`--expected_*`, COMPARE_* #1021), multi-database DADA2 taxonomy + `--consolidate_taxonomies` (#1056/#1062/#1133), summary tables `ampliseq.counts.tsv.gz`/parquet/`ampliseq.taxonomy.*.tsv.gz` (#1052/#1063, DUCKDB_TABLE2PARQUET), per-rank `<rank>_confidence` taxonomy columns (#1042), top-rank Domain semantics (#1084), MIDORI2/GloSED database catalogue additions (#1078/#1132) — all documented un-adopted with rationale below |
| softwareVersionsToYAML + `versions.yml` collection (`pipeline_info/nf_core_ampliseq_software_mqc_versions.yml`, mixed into MultiQC inputs) | engine-native export: `oxo-flow report --versions-yml <file> main.oxoflow` | — | oxo-flow ≥ 0.36.1 (report export introduced in 0.17.0) exports an nf-core-style `versions.yml` derived statically from the workflow declarations: one entry per rule with the pinned conda env file + its sha256, plus a `references:` section fed by the workflow's `[[reference_db]]` blocks (SBDI-GTDB R11-RS232-1 here). Deviation: it is a standalone CI-diff artifact, not a per-process runtime capture — upstream records each tool's runtime version at execution time and mixes the collected file into MultiQC, while the export reflects the pinned versions in the definition (resolved runtime package versions depend on the execution environment). Per-rule `versions.yml` emission inside every command is deliberately not replicated (it would change every rule's command while the default plan stays byte-identical). |
| MERGE_STATS_STD | `merge_stats` | r-base 4.2 (envs/dada2.yaml pin; upstream declares the Wave image bioconductor-dada2_r-base_r-digest_tbb:38acac09bac46f36 — a lock digest tag carrying no human-readable tool version) | identical merge by `sample` |
| DB download (launcher) | `download_taxonomy_db` | curl | upstream downloads the reference DB in the Nextflow launcher (`file(url)`); the port makes it an explicit system-backend rule using `scripts/download_verified_gz.sh`: existing gzip-valid outputs are skipped without network, partial `.part` downloads resume, range rejection (curl rc 22/33/36, e.g. HTTP 416) or a curl-8.x rc-0 416/corrupt part restarts once from byte 0, and outputs publish only after `gzip -t` passes |
| FORMAT_TAXONOMY | `format_taxonomy` | nf-core/ubuntu 20.04 (envs/ubuntu2004.yaml) | `bin/taxref_reformat_sbdi-gtdb.sh` from the 2.18.0 baseline (upstream reworked that script in 3.x: the 2.18.0-side `file -L` gzip sniff was replaced by a content-based `gunzip -c … | head -n 1` probe and a domain-repeat de-duplication `sed` handling incl. the `Reversed:_` prefix was added — the port keeps the baseline 2.18.0 form, none of the 3.x rework; its `scripts/` copy self-labels accordingly and adds port hardening (`set -eu`, `gzip -t` integrity check so truncated/corrupt archives fail closed, explicit unmatched-input errors)); runs in a per-run `mktemp -d` scratch dir under `set -euo pipefail` (the script globs `*`), validates non-empty FASTA-header outputs and metadata, clears stale outputs, and cleans the scratch dir via EXIT trap. Upstream 2.18.0 declared the legacy `biocontainers:v1.2.0_cv1` container; 3.0.0 (#1086, fixes the hanging legacy singularity pull) moved FORMAT_TAXONOMY* and RENAME_RAW_DATA_FILES to the Seqera lock images `community.wave.seqera.io/library/bash_coreutils_findutils_gawk_pruned:63fbf75c749fd019` / `bash_coreutils:25e9437236fbb54f`; the port reproduces its baseline-tested `quay.io/nf-core/ubuntu:20.04` tool set in `envs/ubuntu2004.yaml` (documented deviation — adopting an un-tested image swap needs a fresh live test) |
| DADA2_TAXONOMY + DADA2_ADDSPECIES + collectFile | `dada2_taxonomy` | dada2 1.26.0 | **merged**: upstream splits `ASV_seqs.fasta` into 10000-sequence chunks (`splitFasta by: 10000`) and runs assignTaxonomy + addSpecies per chunk, then concatenates chunk tables with header + sorted rows (`collectFile keepHeader, skip 1, sort`). The port replicates chunking with `awk` + per-chunk `Rscript` calls + `head`/`tail -n +2 | sort` concatenation — same chunk files, same args, same outputs — via `scripts/run_chunked_taxonomy.sh` under `set -euo pipefail`: stale chunks/outputs are cleared first, any chunk Rscript failure fails the rule, every expected chunk table's existence/header/row count is verified, and tables are published only after validation. addSpecies resource hint (1 cpu/50G) becomes rule-level 10 cpus/20G, 24h limit |
| QIIME2_INASV | `qiime2_inasv` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical: biom convert + `tools import` `BIOMV210Format`; strict `set -euo pipefail` shell with explicit work/intermediate/cache directory creation, stale-output cleanup and fail-closed output validation (the same hardening applies to every `qiime2_*` rule, including the downstream diversity/export/ANCOM/classifier rules) |
| QIIME2_INSEQ | `qiime2_inseq` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical `FeatureData[Sequence]` import |
| QIIME2_INTAX | `qiime2_intax` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | `bin/parse_dada2_taxonomy.r` (optional argv[2] output path for the shared workdir) synced with upstream 3.1.0: reads columns as character (no logical `NA` ranks) and excludes non-rank columns — `ASV_ID`, `sequence`, `confidence`, `classifier`, `database`, `SH`, `BOLD_bin`, and `*_confidence`/`*_exact` suffixes (so `Species_exact`/`confidence` cannot become bogus ranks); shared helper `scripts/rank_columns.R`; + `HeaderlessTSVTaxonomyFormat` import |
| QIIME2_BARPLOT | `qiime2_barplot` | qiime2 2026.1 (envs/qiime2.yaml; upstream 2026.4) | identical `taxa barplot` + `tools export`; creates the work/export directories, clears the export dir before writing, validates `results/qiime2/barplot/index.html` (the previously declared phantom `barplot.html` output was removed), and installs an EXIT trap that removes declared outputs on failure |
| MULTIQC | `multiqc` | multiqc 1.35 | identical command in a per-run `mktemp -d` scratch dir (`multiqc` scans cwd `.`) under `set -euo pipefail`; stale report/data/plot outputs are cleared before publishing (no nested copies under existing result directories) and the scratch dir is removed via EXIT trap; `assets/multiqc_config.yml` is the port's trimmed variant of upstream's config (report_comment only — upstream's `report_section_order` block targets the upstream sections); MultiQC 1.34→1.35 adopted with upstream 3.0.0 (#1077) |
| SBDIEXPORT | `sbdiexport` | r-base + SBDI export scripts (envs/sbdiexport.yaml pins: r-tidyverse 1.2.1 (the 2.18.0 SBDIEXPORT module's pin) and r-lubridate 1.7.8 (the compatible R 3.5 build; `sbdiexportreannotate.R` calls `lubridate::today()`); the `scripts/sbdiexport.R` helper is byte-identical to the 2.18.0 `bin/sbdiexport.R`) | identical `sbdiexport()` call (paired mode, `primer_fwd`/`primer_rev` — the config keys follow the upstream 3.0.0 rename #1027, dada2 taxmethod); writes `results/SBDI/{event,dna,emof,asv-table}.tsv`. **Upstream removed the SBDIEXPORT/SBDIEXPORTREANNOTATE modules and `--sbdiexport` in 3.0.0 (#1083 — submission files move to a separate pipeline); the port retains the 2.18.0-era rules as port extras pending a maintainer deprecation decision** |
| SBDIEXPORTREANNOTATE | `sbdiexportreannotate` | r-base + SBDI export scripts | identical re-annotation table (`annotation.tsv`); the barrnap-prediction arg is omitted (no barrnap branch in the port — the R script treats it as `NA`, same as upstream when no predictions exist) |
| PHYLOSEQ | `phyloseq` | phyloseq 1.50.0 (upstream biocontainers/bioconductor-phyloseq:1.50.0--r43hdfd78af_0, env pin 1.50.0) | identical inline R (`make_phyloseq` path), synced to the 3.1.0 version (#1038 `storage.mode(otu_mat) <- "integer"`; #1042 per-rank-confidence/classifier/database column filter + `comment.char = ""`); the filter uses shared `scripts/rank_columns.R` and also excludes `*_exact` (e.g. `Species_exact`), bare `confidence`, `SH`/`BOLD_bin`, `sequence` and identifier columns so phyloseq treats only true taxonomic ranks as ranks; prefix literal `dada2`, tree arg = nonexistent `none.tree` (no de-novo tree in the default branch — `usable_tree_file` guard skips it, as upstream when no tree is staged), and an empty tree file is also skipped instead of being parsed. The per-tool variants pass `tree.newick` only when the grafted PPLACE tree exists and is non-empty (`-s`), otherwise `none.tree` (never an empty `cp /dev/null tree.newick`). Per-tool variants (`phyloseq_pplace` / `phyloseq_kraken2` / `phyloseq_sintax` / `phyloseq_vsearch_lca`) consume the alternative-chain taxonomy tables through the same inline R (upstream PHYLOSEQ_INTAX pre-formats each chain's table with `reformat_tax_for_phyloseq.py` — the port folds that normalization into `pplace_reformat_tax` / `kraken2_format_taxresults` / the sintax/vsearch converter scripts, so the variants read the already-per-ASV tables) |
| TREESUMMARIZEDEXPERIMENT | `treesummarizedexperiment` | TreeSummarizedExperiment 2.10.0 (upstream biocontainers/bioconductor-treesummarizedexperiment:2.10.0--r43hdfd78af_0, env pins: bioconductor-treesummarizedexperiment 2.10.0, r-base 4.3.2, bioconductor-biostrings 2.70.1, r-ape 5.7_1) | identical inline R, synced to the 3.1.0 version (#1038 integer storage mode, #1042 taxonomy column filter + `comment.char = ""`, as for PHYLOSEQ); shared `scripts/rank_columns.R` filter also excludes `*_exact`, bare `confidence`, classifier/database/identifier columns; referenceSeq slot filled from the taxonomy `sequence` column (which the helper preserves for TSE); same `none.tree` / `usable_tree_file` convention on the default branch. Per-tool variants (`tse_pplace` / `tse_kraken2` / `tse_sintax` / `tse_vsearch_lca`) mirror the phyloseq ones; the alt-chain variants fall back to the PPLACE grafted tree (`intermediates/pplace/grafted.newick`) in-shell only when it exists and is non-empty, else pass `none.tree` (upstream receives the grafted tree through the channel — the in-shell fallback is the port's static-input equivalent) |
| SUMMARY_REPORT | `summary_report` | r-base 4.2 + rmarkdown | identical `rmarkdown::render` of `assets/report_template.Rmd` with the upstream params-list contract (params_list_named, all string values single-quoted); SBDI/phyloseq/TSE/ITS sections are `[ -f ]`-conditional in-shell (their artifacts are not declared inputs — see deviations); `mqc_plot`/picrust sections omitted (see deviations); on the alt-classification chains the per-tool phyloseq/TSE RDS paths are passed as the same comma-joined `phyloseq=`/`tse=` params upstream builds from its mixed channel |

Other notes:

- `params.primer_fwd`/`primer_rev` (renamed from `FW_primer`/`RV_primer` with
  upstream 3.0.0 #1027 — the port's config keys follow the upstream names)
  default to `null` upstream, which renders
  a literal `null` adapter into the cutadapt command; the port defaults
  them to empty strings (`-g ""`/`-G ""` = no 5'/3' adapter trimming), the
  behavior the upstream docs describe.
- All skip flags map 1:1 to `params.skip_*` (default false, so the DADA2
  default path including taxonomy runs; QIIME2 remains gated by
  `run_qiime2 = false`).
  `skip_fastqc` requires `skip_multiqc` too — the MultiQC rule consumes the
  FastQC zips. `skip_qiime` gates every QIIME2 rule (including the downstream
  analyses and classifier path), `skip_qiime_downstream` gates the downstream
  analyses only, and `skip_taxonomy`/`skip_dada_taxonomy` additionally gate
  the QIIME2 taxonomy import and barplot, mirroring upstream's empty-taxonomy
  channel handling.
- **QIIME2 and SIDLE shell hardening**: all `qiime2_*` and `sidle_*` rules
  run under `set -euo pipefail`, create their `work/` / intermediate /
  result / cache directories explicitly (cache env paths are absolute under
  `$ROOT` so they remain valid after a rule `cd`s), clear stale outputs
  before writing, validate declared file outputs are non-empty and declared
  result-directory outputs exist and are non-empty (metadata category lists
  are existence-checked; empty category sets emit explicit warning
  placeholders for every declared output), and
  install an EXIT trap that removes declared outputs when the rule fails.
  SIDLE scatter rules (`sidle_trim`, `sidle_dbextract`, `sidle_align`) use a
  per-region scratch directory (`work/<rule>/<region>`) so parallel region
  instances do not share scratch files. `qiime2_barplot` declares the actual
  exported `results/qiime2/barplot/index.html` (the phantom `barplot.html`
  output was removed).
- **Fixed reference label / output names**: the port implements only the
  SBDI-GTDB R11-RS232-1 reference. `dada_ref_taxonomy`,
  `dada_ref_taxonomy_urls` and the title/citation/dbversion keys exist in
  `[config]`, but the published output names are fixed to the literal label
  `sbdi-gtdb_R11-RS232-1` (`results/dada2/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv`,
  `ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv`,
  `results/dada2/ref_taxonomy.sbdi-gtdb_R11-RS232-1.txt`), the
  `ref_taxonomy.*.txt` metadata text and the downstream rule inputs are
  hardcoded too (not derived from `dada_ref_taxonomy`). Switching to another
  database also requires renaming those outputs/consumers and replacing
  `scripts/taxref_reformat_sbdi-gtdb.sh`; changing the config keys alone is
  not supported.
- Chunked DADA2 taxonomy (`dada2_taxonomy`, `dada2_taxonomy_its`) runs
  through `scripts/run_chunked_taxonomy.sh` under `set -euo pipefail`: stale
  chunk files and previous outputs are cleared at start, any per-chunk
  `Rscript` failure fails the rule, and the concatenated tables are
  published only after every expected chunk's table exists with the expected
  row count and header. The ITS branch additionally validates the mapped
  table row count and ASV_ID set before moving outputs into `results/dada2/`.
- `download_taxonomy_db` runs through `scripts/download_verified_gz.sh`
  under `set -euo pipefail`: a gzip-valid existing output is skipped without
  contacting the network (so `--rerun` does not hit HTTP 416), partial
  downloads resume from `$output.part`, a range rejection (curl rc
  22/33/36) or a curl-8.x rc-0 416/integrity failure discards the partial
  and restarts once from byte 0, and the output is only published after
  `gzip -t` passes. A `$output.source_url` sidecar records the source URL so
  a changed URL re-downloads; to force a re-download manually, remove the
  output and its sidecar.
- `metadata_file` is a config key (default `test/fixtures/metadata.tsv`);
  upstream takes it from the samplesheet.
- The workflow declares an `[[reference_db]]` block for the SBDI-GTDB
  taxonomy (R11-RS232-1), which the engine's versions.yml export
  (`oxo-flow report --versions-yml <file> main.oxoflow`) surfaces in its
  `references:` section; upstream records the equivalent in its
  `workflow_manifest`/summary report instead.
- Deviations: the QIIME2 rules pin the conda distribution at 2026.1
  (`envs/qiime2.yaml`, the port's original QIIME2 baseline, adding
  coreutils/grep/gzip/tar/unzip for compute nodes; upstream 3.1.0 modules
  declare the 2026.4 amplicon image; QIIME2 rules are not exercised by the
  offline bench profile, which also gates them off by `run_qiime2 = false`);
  `skip_qiime_downstream`
  scopes to the newly ported downstream rules (diversity, exports, ANCOM,
  classifier) and does not turn off the taxonomy import/barplot;
  data-dependent outputs (metadata categories, `tax_agglom_min`/`max`,
  adonis formulas, `<2`-taxa WARNING branches) declare the file set for the
  default fixture/parameters; the `<2`-taxa warning branches write
  `WARNING.txt` inside the declared level result directories, and empty
  category branches emit explicit WARNING placeholder artifacts for every
  declared output (`scripts/emit_empty_category_outputs.sh`), so both exit
  0 with a valid engine output contract; PICRUSt always uses the
  DADA2 source
  (upstream switches to the QIIME2-filtered table when `run_qiime2` +
  abundance tables + a taxonomy are available — the port documents the
  DADA2 basis in `results/picrust/picrust_message.txt`); the rarefaction
  WARNING txt files (upstream `error_ignore` emits) are not declared as
  rule outputs; the phyloseq/TSE/summary-report gates default to `true`
  (i.e. off) while upstream runs them by default — flip
  `skip_phyloseq`/`skip_tse`/`skip_report` to `false` to match upstream;
  the summary report's optional sections (SBDI, phyloseq, TSE, ITS-cut) are
  `[ -f ]`-conditional in-shell rather than declared inputs, so a cold run
  with those gates enabled may race the report (re-run once the upstream
  rules finish — the engine's staleness check re-triggers the report);
  the summary report omits the upstream `mqc_plot` and picrust sections
  (`mqc_plot` has no ported counterpart wiring; the upstream picrust
  report section references a params list that is dead in the ported
  codebase (unchanged in 3.1.0);
  the report's `workflow_manifest_version` is the constant `'3.1.0'`
  and its taxonomy title is "Release R11-RS232-1" (upstream hardcodes the
  typo "R10"); no barrnap branch exists in the port, so
  `sbdiexportreannotate` omits the prediction-file arg (R treats it as
  `NA`, the same path upstream takes when no predictions exist).
- Alt-classification chains (PPLACE / Kraken2 / SINTAX / VSEARCH LCA),
  added 2026-09-07: `pplace_gappa_assign` hardcodes the optional-emits
  flags upstream enables conditionally (`--per-query-results --krona
  --sativa`) and `pplace_gappa_heattree` hardcodes the tree-format flags
  upstream passes via `ext.args` (`--write-nexus-tree
  --write-phyloxml-tree --write-svg-tree`); only the standard clustalo
  placement path is implemented (upstream default, see the not-ported
  row above); the Kraken2 DB is staged from a pre-built directory via a
  `db.ready` marker instead of upstream's UNTAR channel, and the Kraken2
  chain runs in `envs/kraken2.yaml` (upstream module pins kraken2 2.1.6 +
  coreutils 9.5 + pigz 2.8, replacing the upstream Wave container) and the
  SINTAX/VSEARCH format rules in `envs/biocontainers-base.yaml` (POSIX
  tools reproducing the legacy `biocontainers:v1.2.0_cv1` /
  `biocontainers/python:3.9` tool sets); the per-tool
  phyloseq/TSE variants read already-normalized tables (the
  PHYLOSEQ_INTAX `reformat_tax_for_phyloseq.py` step is folded into the
  chain's format rule) and the TSE variants fall back to the grafted
  tree in-shell rather than through a channel; `format_pplacetax.R`
  runs in a conda env (`envs/pplacetax.yaml`) instead of upstream's
  Wave container.
- SIDLE multi-region OTU picking, added 2026-09-08: the port implements
  the `sidle_ref_tax_custom` custom-database path only (the
  standard-DB FORMAT_TAXONOMY_SIDLE path is not ported); upstream
  requires `skip_report = true` when SIDLE runs (its report template
  has no SIDLE section) — the port's `summary_report` is
  `[ -f ]`-conditional and has no SIDLE section either. Deviations:
  per-region DADA2_SPLITREGIONS output is not replicated — SIDLE
  consumes the merged `results/dada2/ASV_table.tsv`/`ASV_seqs.fasta`
  (single-sample-inference path, the same files `qiime2_inasv` reads);
  `qiime2_inseq` still imports the DADA2 rep-seqs (upstream switches
  to the reconstructed fragments for phyloseq/TSE — the shared
  `rep-seqs.qza` slot keeps the DADA2 sequences); regions are
  processed in `config.sidle_regions` declaration order (upstream
  uses `toSortedList`); scattered outputs are named `{region}`-only
  (upstream appends the trim length, e.g. `V4_253`); and
  `sidle_min_counts` feeds the prefilter script directly (upstream
  `task.ext.min_counts`, default 0). Every SIDLE rule now runs under
  `set -euo pipefail` with explicit directory creation, stale-output
  cleanup, fail-closed output validation and an EXIT cleanup trap; the
  scattered rules use per-region scratch directories. All SIDLE rules run in
  `envs/sidle.yaml`, a conda equivalent of the upstream
  `modules/local/envs/pipesidle-0-1-0-beta.yml` env /
  `nf-core/pipesidle:0.1.0-beta` image: it retains the full QIIME2 2021.4
  package pins (including upstream's `rescript=2021.4.0`, which resolves to
  the QIIME2 2021.4 tested-channel build `2021.4.0.dev0+6.g073ccf0`, and
  `q2-fragment-insertion`/`sepp 4.3.10`) and installs `q2-sidle` from its
  immutable `0.1.0-beta` commit `35589ef2df684df597369ed722dc31e84208a3b2`
  (with pinned `git`/`regex` build helpers).
- Declined 3.0.0/3.1.0 deltas (deliberately un-adopted in this re-port —
  each needs a live-test or a semantic judgement beyond validate/lint/
  dry-run coverage; the fidelity rows above keep the port's state):
  - **#1042 per-rank `<rank>_confidence` columns** in the DADA2 taxonomy
    tsv/rds (plus the `as.matrix(rank_confidence)` rds form): changes the
    default-branch output schema and its downstream readers (QIIME2
    taxonomy import string, sbdiexport, the report). The downstream
    *reader* fixes are now adopted: `parse_dada2_taxonomy.r` reads character
    columns and filters non-rank columns, and the phyloseq/TSE filters use
    `scripts/rank_columns.R` to exclude `_confidence`/`_exact`/confidence/
    classifier/database fields. Emitting the per-rank confidence columns in
    the taxonomy tables themselves remains declined until a live test wave
    can verify the changed default-branch schema.
  - **#1084 top-rank `Kingdom`→`Domain` per database**: depends on the
    reference-database file contents (the SBDI-GTDB R11-RS232-1 rank set),
    not on repo files — unverifiable from the port's side without
    running the download path. The vsearch converter's taxlevels-based
    resolution (#1084's bin-script part) is adopted; the rank-name change
    itself is declined.
  - **#1085/#1058 QIIME2 runtime details** (`export XDG_CACHE_HOME=./xqcache`,
    `process_low`/`process_cpu_single` label retune): upstream's caches are
    per-task-cwd by design; oxo-flow rules share one working directory (cf.
    the `dada2_filtntrim` args-file deviation), so copying the exports would
    make parallel rules share one cache dir. Needs an engine-aware design,
    not a text copy.
  - **#1026/#1027 Savont ASV calling + `--sequencing_type`/`--asv_calling`
    rework**: an entire new branch (ONT R10.4/SUP, PacBio via Savont) with its
    own modules/containers/fixtures; the port's illumination is illumina_pe
    only. The pure-rename part of #1027 IS adopted (primer_fwd/primer_rev,
    qiime_classifier, illumina_pe_readthrough, sample_inference default);
    the `--input_folder`/`--extension`/`--multiple_sequencing_runs` removals
    are no-ops (the port never exposed them).
  - **#1021 `--expected_*` comparison suite, #1052/#1063 summary tables
    (+parquet, DUCKDB_TABLE2PARQUET), #1056/#1062/#1133 multi-database +
    `--consolidate_taxonomies`, #1123/#1078/#1132 named-database catalogues,
    #1065 `--max_ee_r`, #1119 `--dada_assign_chunksize`**: new features/
    parameters; all render identically to 2.18.0 behavior under the port's
    single-database (SBDI-GTDB R11-RS232-1, chunksize default 10000) and
    default-parameter configuration, so the port stays faithful without
    them until they can be ported with fixtures + live coverage.

## Shell hardening (2026-12-21 audit)

Every one of the 100 rule shells starts with `set -euo pipefail` (enforced by
`test/test_guard.py`, including mutation tests that remove the line, clear a
work scratch dir, drop an EXIT trap, restore a `$(ls ... | tr ...)`
substitution or remove a direct/transitive script input and assert the guard
fails). Scratch handling is exact:
- 29 rules use a per-run `mktemp -d` scratch directory with an `EXIT` trap:
  26 under `$ROOT/work/.<rule>.XXXXXX` (`cutadapt`, `itsx_cutasv`,
  `itsxrust_cutasv`, `kraken2_classify`, `kraken2_format_taxresults`,
  `phyloseq`, `phyloseq_pplace`, `picrust`, the eight `pplace_*` rules
  (`pplace_clustalo_align`, `pplace_epang_split`, `pplace_epang_place`,
  `pplace_gappa_graft`, `pplace_gappa_assign`, `pplace_gappa_heattree`,
  `pplace_format_tax`, `pplace_reformat_tax`), `sbdiexport`,
  `sbdiexportreannotate`, `sintax_classify`, `sintax_format_db`,
  `sintax_format_tax`, `treesummarizedexperiment`, `tse_pplace`,
  `vsearch_lca_classify`, `vsearch_lca_format_db`,
  `vsearch_lca_format_tax`), plus three under `${TMPDIR:-/tmp}`
  (`filter_len_itsx`, `format_taxonomy`, `multiqc`).
  `rename_raw_data_files` uses `mktemp` for its atomic symlink temp file.
- 55 rules use a cleared fixed `work/<rule>` directory (cleared before each
  run; **not** mktemp-isolated): the 29 `qiime2_*` rules and 14 `sidle_*`
  rules, `dada2_taxonomy`, `dada2_taxonomy_its`, `kraken2_db_prep` (persistent
  `work/kraken2_db_prep` because `db.ready` points at it),
  `phyloseq_kraken2`, `phyloseq_sintax`, `phyloseq_vsearch_lca`,
  `tse_kraken2`, `tse_sintax`, `tse_vsearch_lca`, `summary_report`,
  `trunclen_fw`, `trunclen_rv`. `dada2_taxonomy`, `dada2_taxonomy_its`,
  `trunclen_fw` and `trunclen_rv` remove their fixed scratch dir on exit;
  `summary_report` removes `work/summary_report` (and a partial report) on
  failure but keeps it on success like the other cleared fixed dirs.
- 3 rules have no EXIT trap: `dada2_denoising`, `dada2_filtntrim`,
  `download_taxonomy_db`. They use no temp/scratch directory; the first two
  clear declared outputs before running and let the tools write them directly
  (the engine verifies declared outputs), and `download_verified_gz.sh`
  manages `.part`/`.source_url` resume state and validates `gzip -t` before
  publishing.

Declared outputs are cleared before a rerun and hardened shells validate
tool products non-empty. 30 of the 100 shells publish declared outputs via a
destination-local `.tmp.$$` temporary followed by `mv -f`: the 26
mktemp-scratch rules listed above (all except `filter_len_itsx`,
`format_taxonomy`, `multiqc`) plus `cutadapt_summary`,
`cutadapt_summary_merge`, `kraken2_db_prep` and `summary_report`. 10 more
(`fastqc`, `merge_stats`, `dada2_merge`, `dada2_err`, `dada2_quality_fw`,
`dada2_quality_rv`, `dada2_quality_fw_preprocessed`,
`dada2_quality_rv_preprocessed`, `dada2_rmchimera`, `dada2_stats`) mention
`.tmp.$$` only when clearing stale files and let the tool write declared
paths directly (their EXIT traps remove partial declared outputs on failure).
The remaining 60 shells write declared outputs directly (`mv` from scratch
for `filter_len_itsx`/`format_taxonomy`/`multiqc`, Rscript/QIIME2/SIDLE
tools, `run_chunked_taxonomy.sh`) and therefore do **not** have universal
atomic no-partial-output semantics on failure; the 3 trap-less rules above
are among these direct writers and rely on stale-output clearing and engine
output verification. Rules with an EXIT trap clean their per-run scratch and
remove partial declared outputs on failure where the cleanup lists them
(e.g. `cutadapt`, `summary_report`, `trunclen_fw`/`trunclen_rv`,
`dada2_taxonomy`/`dada2_taxonomy_its`; QIIME2/SIDLE cleanup traps remove
declared outputs on failure). The single-line wrappers (`fastqc`,
`cutadapt_summary*`, `dada2_quality_*`, `dada2_err`, `dada2_rmchimera`,
`dada2_stats`, `merge_stats`) follow the clear/validate/cleanup contract.

Config-supplied paths: the engine's missing-input preflight resolves declared
rule `input` paths against the workflow root (relative) or accepts absolute
paths; it does **not** expand `~`. Any path-valued config key that appears in
a scheduled rule's declared `input` — `metadata_file`, `pplace_aln`,
`pplace_tree`,
`pplace_taxonomy`, `sintax_ref_tax_custom`, `vsearch_lca_ref_tax_custom`,
`kraken2_ref_tax_custom`, `raw_dir`, `sidle_ref_tax_custom`,
`sidle_ref_tree_custom` — must therefore be relative to the workflow root or
absolute (for staged bench/home references pass the expanded absolute path,
e.g. `--arg metadata_file="$HOME/oxo-bench/refdata/<repo>/metadata.tsv"`).
A literal `~/...` in a declared input is rejected by engine preflight before
any shell runs (e.g. `rule 'sbdiexport': input '~/refs/metadata.tsv' does not
exist and no rule produces it`), on both engine v0.36.1 and v0.38.0; this is
an engine boundary, not a shell limitation. The shell resolver
(`scripts/resolve_input_path.sh`: relative -> `$ROOT/...`, absolute
unchanged, `~`/`~/...` -> `$HOME/...`) is used by the staging/direct config
paths (`kraken2_db_prep`, `qiime2_preptax`, `sidle_db_prep`,
`sidle_indbaligned`, `sidle_treerecon`, `sidle_tablerecon`, and the
scratch-staging rules), so literal `~` still works for shell-only config
paths that never enter engine preflight (e.g. `qiime_classifier` on
`qiime2_preptax`, and `sidle_ref_seq_custom`/`sidle_ref_aln_custom` when the
declared SIDLE tax/tree paths are relative or absolute).
`test/test_guard.py` forbids the old `"$ROOT/{input[N]}"`/`"$ROOT/{config.*}"`
prefix (which broke absolute paths), requires any rule using the resolver to
source it, and requires every workflow script invoked directly or
transitively by a rule shell (including nested calls inside helper scripts
such as `run_chunked_taxonomy.sh` -> `dada2_assign_taxonomy.R`/
`dada2_add_species.R`, and sourced R helpers such as `rank_columns.R`,
`dada2_stats_helpers.R`, `filtered_pairs.R`, `consensus_merge.R`) to be
declared in that rule's `input` so the engine's `--workdir` source linker
symlinks it. `test/test_rule_shells.py` executes the shell-level
relative/absolute/tilde cases, proves the old prefix fails, covers cutadapt
0-byte-output failure/atomic-publish cleanup and scratch-trap mutation
checks, and exercises `dada2_taxonomy`/`dada2_taxonomy_its` scratch cleanup
on success and injected failure; `test/test_engine_paths.py` asserts the
real-engine contract: relative and absolute declared config inputs run
end-to-end, literal tilde declared inputs fail preflight with the documented
error (while a shell-only `qiime_classifier=~/...` runs through the engine),
and representative real shells (`phyloseq`, `cutadapt_summary`, `cutadapt`,
`pplace_clustalo_align`, `qiime2_metadata_categories`, `qiime2_preptax`,
`dada2_taxonomy`, `dada2_taxonomy_its`) run from an external `--workdir`
with the resolver and nested/helper scripts symlinked.

## Test

```bash
bash test/run.sh
```

Runs `validate` + `lint` + the tracked-file container-directive guard and
its mutation/unit tests (`test/check_no_container_directives.py`,
`test/test_guard.py`, `test/test_env_pins.py`) + `dry-run` (with `--samples first:1`) against
`main.oxoflow`, the branch-flip dry-run tests (PPLACE, Kraken2, SINTAX,
VSEARCH LCA, SIDLE), and the engine plan matrix in `test/test_engine_plan.py`
(default, readthrough, QIIME2 default/user-classifier/skip flags, offline
bench profile, skip_fastqc/skip_multiqc, R-objects/report and consensus).
It then executes `test/test_behavior.py` (dotted cutadapt sample names; R
taxonomy-parser, rank-column, consensus-merge and filtered-pair helper tests
with real `Rscript` — CI installs base R, and `RSCRIPT=/path/to/Rscript` can
override the binary; hosts without R report the subtest as skipped),
`test/test_rule_shells.py` (readthrough trunclen/cutadapt/filtntrim/
summary_report shells and explicit-input denoise args with strict boundary
stubs), `test/test_qiime2_sidle_shells.py` (all 29 `qiime2_*` and 14
`sidle_*` rule shells from clean trees, `<2`-taxa and empty-category warning
branches, failure/stale/rerun assertions, exact SIDLE_TABLERECON filtered
path checks, and shared-root concurrent SIDLE scatter execution), and the
offline stub tests in `test/offline_test.sh` (chunked-taxonomy failure/
success, download 416/complete-file logic, and header/docs assertions; no
network or engine needed for the offline script itself). The suite must exit
0.

## License

Apache-2.0 (this workflow, see `LICENSE` and `NOTICE.md`); upstream
nf-core/ampliseq is MIT (`LICENSE.upstream`).
