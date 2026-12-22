# oxo-flow-ampliseq — Amplicon sequencing (16S/ITS): DADA2, taxonomy and QIIME2

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-ampliseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-ampliseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-ampliseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`nf-core/ampliseq`](https://github.com/nf-core/ampliseq) @ `3.1.0` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Turn raw paired-end amplicon reads (16S or ITS) into a quality-checked DADA2
analysis: FastQC, cutadapt primer trimming and summary, DADA2 quality
profiles, automatic truncation lengths, `filterAndTrim`, error-model learning,
denoising, paired-end merging, chimera removal and read tracking, taxonomy
assignment against the SBDI-GTDB reference (`assignTaxonomy` + `addSpecies`),
an overall read-tracking summary and a MultiQC report. Optional branches add
QIIME2 analyses (barplot, diversity, ANCOM/ANCOM-BC/ANCOM-BC2, classifier),
ITS extraction, alternative taxonomy chains (PPLACE, Kraken2, SINTAX, VSEARCH
LCA), SIDLE multi-region OTU picking, PICRUSt2, SBDI export, phyloseq /
TreeSummarizedExperiment objects and an HTML summary report.

The shipped configuration describes the default path (FastQC → cutadapt →
DADA2 → SBDI-GTDB taxonomy → MultiQC). QIIME2 is gated behind
`run_qiime2 = true` (default `false`; its conda environment is large), and
the optional branches below are off by default. The fixture cohort is
`S1,S2`, with tiny synthetic reads for wiring checks.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.36.1** (tested floor; validated with the upstream
v0.36.1 release build, tag commit `31233c53`, and CI-pinned to the x86_64
Linux release tarball below by SHA-256). Install the prebuilt release binary
(recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Other platform binaries are on the
[releases page](https://github.com/Traitome/oxo-flow/releases); conda users
may `conda install -c bioconda oxo-flow-cli` (the bioconda package may lag
the release binary). GitHub CI pins the same v0.36.1 x86_64 Linux release
tarball with SHA-256 verification and runs the acceptance suite.

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-ampliseq.git
cd oxo-flow-ampliseq
```

### 3. Requirements

- **Input data** — paired-end reads at `<raw_dir>/<sample>_R1.fastq.gz` and
  `<raw_dir>/<sample>_R2.fastq.gz`. `raw_dir` defaults to `test/fixtures/raw`
  (fixture samples `S1`, `S2`). The sample cohort is declared in a groups
  TSV (`name<TAB>samples`, comma-separated IDs) referenced by
  `[workflow] sample_groups_file` (default `test/fixtures/groups.tsv`) or
  replaced per run with `--samples @groups.tsv`; see
  [Run on your own data](#run-on-your-own-data). A sample metadata TSV
  (`config.metadata_file`, default `test/fixtures/metadata.tsv`) needs a
  `sample` column matching the sample IDs plus grouping columns for the
  QIIME2 barplot, diversity/ANCOM analyses and phyloseq/TSE objects.
- **Taxonomy reference** — the SBDI-GTDB R11-RS232-1 database is downloaded
  automatically by `download_taxonomy_db` from the figshare URLs in
  `dada_ref_taxonomy_urls`; you do not provide it. The download rule needs
  host `curl` and `gzip` and network access to figshare. **Only SBDI-GTDB
  R11-RS232-1 is supported** — output names and the format script are fixed
  to it; see [Known limitations](#known-limitations).
- **Compute** — up to **10 CPUs / 20 GB** per rule (`dada2_denoising`,
  `dada2_taxonomy`, `dada2_taxonomy_its`, `qiime2_preptax`,
  `qiime2_classify`); `picrust` needs 10 CPUs / 50 GB and the SIDLE
  reconstruction rules up to 16 GB. Most rules need 1–6 CPUs / 1–6 GB.
- **Tools / environments** — every rule except the system-backend
  `download_taxonomy_db` (host `curl`) runs in a pinned conda environment
  file under `envs/`. **Conda or mamba is required.** `oxo-flow run` creates
  each file-backed environment on first use under its content-addressed name
  `<yaml-stem>-<sha256(spec)[:8]>` and reuses it; no Docker or Singularity
  runtime is required. Inspect rule environments with
  `oxo-flow env list main.oxoflow` and check backend/spec readiness with
  `oxo-flow env check main.oxoflow` (it does not build environments). To
  pre-stage an environment (e.g. for an offline run), create the exact
  runtime name with `conda env create -n <stem>-<hash8> -f envs/<spec>`;
  note `oxo-flow env create <SPEC>` creates a plain-name env from a spec file
  and is not the runtime name. The QIIME2 environment is large — see
  [QIIME2 environment](#qiime2-environment).
- **Network / disk** — the default run downloads the taxonomy reference from
  figshare; classifier training and env creation need network access to the
  configured conda channels. Allow disk for `intermediates/`, `results/`,
  the reference download and any conda environments. `validate`, `lint` and
  `dry-run` need no network.

## Usage

```bash
# 1. Install oxo-flow (see Installation).
# 2. Fixture quickstart (shipped tiny synthetic reads, cohort S1/S2):
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 8
# 3. Run a subset:
oxo-flow run main.oxoflow -t multiqc --samples first:1
```

The default config has `skip_taxonomy = false` and `skip_dada_taxonomy = false`,
so a normal run downloads the SBDI-GTDB reference from figshare and therefore
needs network access plus host `curl`/`gzip`. For a no-network smoke run on
the fixtures, add `--arg skip_taxonomy=true --arg skip_dada_taxonomy=true` (see
[Verification scope and offline runs](#verification-scope-and-offline-runs)).

### Run on your own data

**1. Reads and cohort sheet.** Put paired-end reads at
`<raw_dir>/<sample>_R1.fastq.gz` and `<raw_dir>/<sample>_R2.fastq.gz`. Declare
the sample set in a TSV with a header and comma-separated samples:

```tsv
name	samples
cohort	P1,P2
```

`name` is the group name; `samples` is the comma-separated list of sample IDs.
The sheet path may be relative to the workflow root or absolute. Either edit
`[workflow] sample_groups_file` in `main.oxoflow` to point at your sheet, or
keep the default and select your sheet per run with `--samples @cohort.tsv`. `--samples @path` **replaces** the workflow sample
set (use `+@path` to append a sheet, and explicit sample names / `first:N` to
filter). `sample_groups_file` is a `[workflow]` key, not a `[config]` key, so
`--arg sample_groups_file=...` is reported as an unknown override and ignored.

**2. Sample metadata.** `metadata_file` must be a TSV with a `sample` column
matching the cohort sample IDs and any grouping columns used by QIIME2 /
phyloseq analyses:

```tsv
sample	group
P1	control
P2	treated
```

**3. Primers.** Set `primer_fwd` and `primer_rev` (5'→3') to your amplicon
primers so cutadapt trims them and discards untrimmed pairs. Both default to
empty strings, which disables primer trimming (useful only for already
primer-free reads).

**4. Preview and run.** Paths may be absolute or relative to the workflow
root (literal `~` in declared inputs is rejected by engine preflight; use an
absolute path or `$HOME/...`). `--arg` overrides `[config]` keys:

```bash
oxo-flow dry-run main.oxoflow --samples @cohort.tsv \
    --arg raw_dir=/data/project/reads \
    --arg metadata_file=/data/project/metadata.tsv \
    --arg primer_fwd=GTGCCAGCMGCCGCGGTAA \
    --arg primer_rev=GGACTACNVGGGTWTCTAAT
# replace dry-run with run (add -j 8 / --samples as needed)
oxo-flow run main.oxoflow -j 8 --samples @cohort.tsv \
    --arg raw_dir=/data/project/reads \
    --arg metadata_file=/data/project/metadata.tsv \
    --arg primer_fwd=GTGCCAGCMGCCGCGGTAA \
    --arg primer_rev=GGACTACNVGGGTWTCTAAT
```

Successful completion leaves `results/overall_summary.tsv`,
`results/dada2/ASV_table.tsv`, the taxonomy tables and
`results/multiqc/multiqc_report.html`; see [Outputs and QC](#outputs-and-qc).
For a first layout check on your own paths without downloading the taxonomy
database, add `--arg skip_taxonomy=true --arg skip_dada_taxonomy=true`.

### QIIME2 environment

`run_qiime2` gates every QIIME2 rule (import, barplot, diversity, abundance
exports, ANCOM, classifier). Most `qiime2_*` rules use the large
multi-hundred-package `envs/qiime2.yaml` conda environment, built from the
official QIIME2 2026.1 amplicon URL channel (plus conda-forge/bioconda). Two
exceptions reuse smaller environments: `qiime2_metadata_categories` runs its
base-R scripts in `envs/dada2.yaml`, and the SIDLE imports
(`qiime2_intax_sidle`, `qiime2_intree_sidle`) run in `envs/sidle.yaml`
(which provides QIIME2 2021.4 for `q2-sidle`). The engine creates the
content-addressed environment
`qiime2-<sha256(envs/qiime2.yaml)[:8]>` on first use; for the shipped spec
the hash prefix is `0fdadae9`, i.e. `qiime2-0fdadae9`. Prebuilding or checking
it explicitly:

```bash
# optional prebuild (requires network access to the QIIME2 URL channel);
# the engine creates this same env on first use if it is absent:
conda env create -n "qiime2-$(sha256sum envs/qiime2.yaml | cut -c1-8)" -f envs/qiime2.yaml
# check that every rule's environment spec/backend is resolvable (does not build):
oxo-flow env check main.oxoflow
# enable QIIME2 rules for a run:
oxo-flow dry-run main.oxoflow --arg run_qiime2=true
oxo-flow run main.oxoflow -j 8 --arg run_qiime2=true
```

Allow substantial time, disk and memory for building the QIIME2 environment;
for an offline or pre-staged host, build the environment with the exact
content-addressed name above before running (the engine will use it as-is).
`run_qiime2 = true` also requires non-empty `primer_fwd`/`primer_rev` when
training a classifier from `qiime_ref_taxonomy_urls`.

### Optional branches

Branches ported on top of the default path (all off by default; upstream
builds phyloseq/TSE/report by default, as noted below):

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
  DADA2 ASV table (see [PORTING.md](PORTING.md) for the source-branch deviation).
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

## Outputs and QC

Outputs are written under `results/` and `intermediates/` in the workflow
root (`work/` holds rule scratch directories).

**Default path**

- `results/overall_summary.tsv` — per-sample read tracking across raw,
  trimmed, filtered, denoised, merged and non-chimeric stages (primary QC
  table).
- `results/dada2/ASV_table.tsv`, `DADA2_table.tsv`, `DADA2_stats.tsv`,
  `ASV_seqs.fasta`, `DADA2_table.rds` — ASV abundance table, sequences and
  run stats; `results/dada2/<run_id>.stats.tsv` is the per-run table.
- `results/dada2/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv`,
  `ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv` — taxonomy assignment and
  species calls; `results/dada2/ref_taxonomy.sbdi-gtdb_R11-RS232-1.txt` —
  reference metadata.
- `results/fastqc/<sample>_{1,2}_fastqc.html` and `.zip`;
  `results/cutadapt/cutadapt_summary.tsv` and
  `results/cutadapt/<sample>.trimmed.cutadapt.log`.
- DADA2 QC: `results/dada2/QC/FW_qual_stats.pdf`,
  `RV_qual_stats.pdf`, `FW_preprocessed_qual_stats.pdf`,
  `RV_preprocessed_qual_stats.pdf`,
  `results/dada2/QC/<run_id>_{1,2}.err.pdf` and
  `results/dada2/QC/<run_id>_{1,2}.err.convergence.txt`;
  `results/dada2/log/<run_id>.err.log`; exact tool arguments under
  `results/dada2/args/*.args.txt`.
- `results/multiqc/multiqc_report.html` (+ `multiqc_data/`,
  `multiqc_plots/`) — combined report.
- ITS branch: `results/itsx/ASV_ITS_seqs.summary.txt`,
  `ASV_len_orig.tsv`, `ASV_len_filt.tsv`, `stats.len.tsv`.

**Optional branches**

- QIIME2 (`run_qiime2 = true`): `results/qiime2/barplot/index.html`;
  `results/qiime2/phylogenetic_tree/tree.nwk`;
  `results/qiime2/alpha-rarefaction/index.html`;
  `results/qiime2/diversity/{alpha_diversity,beta_diversity}/...`;
  `results/qiime2/abundance_tables/feature-table.tsv` and
  `abs-abund-table-*.tsv`; `results/qiime2/rel_abundance_tables/rel-table-*.tsv`;
  `results/qiime2/ancom*/...`; `results/qiime2/taxonomy/taxonomy.tsv`.
- Alternative taxonomy chains: `results/pplace/<name>.taxonomy.tsv`,
  `results/kraken2/ASV_tax.kraken2.tsv`,
  `results/sintax/ASV_tax.sintax_format.tsv`,
  `results/vsearch_lca/ASV_tax.vsearch_lca_format.tsv`.
- SIDLE: `results/sidle/reconstructed_merged.tsv`,
  `reconstructed_taxonomy.tsv`, `reconstructed_fragments.fasta`,
  `reconstructed_tree.{qza,nwk}`.
- PICRUSt2: `results/picrust/EC_pred_metagenome_unstrat_descrip.tsv`,
  `KO_pred_metagenome_unstrat_descrip.tsv`,
  `METACYC_path_abun_unstrat_descrip.tsv` and `picrust_message.txt`.
- SBDI export: `results/SBDI/{event,dna,emof,asv-table,annotation}.tsv`.
- R objects: `results/phyloseq/*.rds`,
  `results/treesummarizedexperiment/*.rds`.
- Summary report: `results/summary_report/summary_report.html`.

**QC checklist before interpreting results**

- **Read tracking:** inspect `results/overall_summary.tsv`; a steep drop at
  cutadapt suggests primer mismatch or overly strict primer matching (or
  `--discard-untrimmed` on reads without adapters); a steep DADA2 filter drop
  suggests `trunc_qmin`/`trunc_rmin`/`max_ee`/`min_len` tuning; a low merged
  fraction suggests truncation lengths or amplicon overlap.
- **Read and trim quality:** review MultiQC/FastQC and
  `cutadapt_summary.tsv` for per-base quality and adapter/read-length
  distributions.
- **DADA2 model:** check the error-learning logs/convergence curves and
  quality-profile PDFs, and confirm no samples were dropped unexpectedly.
- **ASV table:** check ASV count, total reads, and per-sample depths; confirm
  the table is non-empty and fixtures are only wiring checks.
- **Taxonomy:** review the proportion of reads assigned at genus/species,
  bootstrap support (`dada_min_boot`), and `ref_taxonomy...txt` for the
  reference identity. For ITS, inspect `ASV_ITS_seqs.summary.txt` and the
  length-filter stats.
- **QIIME2 (when enabled):** confirm a sensible rarefaction depth and inspect
  alpha/beta diversity, barplot composition and ANCOM outputs; verify the
  metadata columns used in formulas/categories are complete.

## Configuration

All workflow parameters live in `main.oxoflow`. The 96 `[config]` keys are
listed below by group with defaults and units/allowed values; booleans are
`true`/`false`, and path values may be relative to the workflow root or
absolute (literal `~` is rejected by engine preflight for declared inputs).
Override any `[config]` key with `--arg KEY=VALUE` (or positional
`KEY=VALUE`); `[workflow]` keys are edited in the file (`sample_groups_file`
is replaced per run with `--samples @sheet.tsv`). The `[[reference_db]]` block
declares the SBDI-GTDB reference for `oxo-flow report --versions-yml`.

| `[workflow]` key | default | notes |
|---|---|---|
| `name` | `oxo-flow-ampliseq` | workflow name |
| `version` | `3.1.0` | port release; tracks the upstream nf-core/ampliseq release |
| `description` | (text) | workflow description |
| `author` | `oxo-flow-community` | workflow author |
| `sample_groups_file` | `test/fixtures/groups.tsv` | default sample groups TSV (`name<TAB>samples`); edit here or use `--samples @sheet.tsv` |

### Primers and cutadapt

| key | default | allowed / units / notes |
|---|---|---|
| `primer_fwd` | `""` | string; forward primer 5'->3' (`-g`) for cutadapt; empty = no forward trimming |
| `primer_rev` | `""` | string; reverse primer 5'->3' (`-G`); empty = no reverse trimming. When either primer is set, untrimmed pairs are discarded (`--discard-untrimmed`); with both empty no trimming or discarding is applied |
| `cutadapt_min_overlap` | 3 | int, bp (minimum 1); `-O` minimum overlap |
| `cutadapt_max_error_rate` | 0.1 | float, 0-1; `-e` maximum error rate |

### DADA2 filtering, denoising and merging

| key | default | allowed / units / notes |
|---|---|---|
| `trunc_qmin` | 25 | int, Phred score; quality threshold for automatic truncation length |
| `trunc_rmin` | 0.75 | float, 0-1 fraction; fraction of reads needed at `trunc_qmin` |
| `quality_type` | `"Auto"` | string; DADA2 `qualityType` (default `Auto`; e.g. `Auto`, `FastqQuality`) |
| `truncq` | 2 | int, Phred score; `truncQ` (truncate at first base <= this quality) |
| `min_len` | 50 | int, bp; `minLen` after filtering |
| `max_len` | `"Inf"` | int, bp, or `Inf`; `maxLen` after filtering |
| `max_ee` | 2 | number; maximum expected errors per read (`maxEE`) |
| `seed` | 100 | int; random seed for the DADA2 R scripts (`set.seed`) and vsearch `--randseed` |
| `sample_inference` | `"pooled"` | `pooled` (default) \| `independent` \| `pseudo`; DADA2 sample inference mode |
| `mergepairs_strategy` | `"merge"` | `merge` (default) \| `concatenate` \| `consensus`; `consensus` runs the conditional merge/concatenate reconciliation |
| `mergepairs_consensus_match` | 1 | int, alignment score; consensus match reward (default 1; only with `mergepairs_strategy = "consensus"`) |
| `mergepairs_consensus_mismatch` | -2 | int, alignment score; mismatch penalty (default -2) |
| `mergepairs_consensus_gap` | -4 | int, alignment score; gap penalty (default -4) |
| `mergepairs_consensus_minoverlap` | 12 | int, bp; minimum overlap (default 12) |
| `mergepairs_consensus_maxmismatch` | 0 | int, bases; maximum mismatches (default 0) |
| `mergepairs_consensus_percentile_cutoff` | 0.001 | float, 0-1; consensus percentile cutoff (default 0.001) |

### DADA2 taxonomy and SBDI-GTDB reference

| key | default | allowed / units / notes |
|---|---|---|
| `dada_min_boot` | 50 | int, 0-100 percent; minimum bootstrap for assignTaxonomy |
| `dada_taxonomy_rc` | false | bool; `tryRC` for assignTaxonomy/addSpecies |
| `dada_addspecies_allowmultiple` | false | bool; allow multiple species matches in addSpecies |
| `dada_assign_chunksize` | 10000 | int, sequences per chunk; DADA2 taxonomy chunk size (default 10000) |
| `dada_assign_taxlevels` | `"Domain,Kingdom,Phylum,Class,Order,Family,Genus,Species"` | comma-separated ranks; default `Domain,Kingdom,Phylum,Class,Order,Family,Genus,Species` |
| `dada_ref_taxonomy` | `"sbdi-gtdb=R11-RS232-1"` | string; fixed SBDI-GTDB label `sbdi-gtdb=R11-RS232-1` (the only supported reference; changing it alone is unsupported — see Known limitations) |
| `dada_ref_taxonomy_urls` | `"https://ndownloader.figshare.com/files/64711203,https://ndownloader.figshare.com/files/64711218"` | comma-separated pair of URLs (assignTaxonomy file, addSpecies file; order matters); downloaded by `download_taxonomy_db` |
| `dada_ref_taxonomy_title` | `"SBDI-GTDB - Sativa curated 16S GTDB database - Release R11-RS232-1"` | string; title written to the `ref_taxonomy...txt` metadata output |
| `dada_ref_taxonomy_citation` | `"Lundin D, Andersson A. SBDI Sativa curated 16S GTDB database. FigShare. doi: 10.17044/scilifelab.14869077.v12"` | string; citation written to the metadata output |
| `dada_ref_taxonomy_dbversion` | `"SBDI-GTDB-R11-RS232-1 (https://figshare.scilifelab.se/articles/dataset/SBDI_Sativa_curated_16S_GTDB_database/14869077/10)"` | string; database version written to the metadata output and SBDI re-annotation |

### Run, input paths and step gates

| key | default | allowed / units / notes |
|---|---|---|
| `run_id` | `"1"` | string label (default `1`); prefixes per-run DADA2 intermediates/results and `results/dada2/<run_id>.stats.tsv` |
| `metadata_file` | `"test/fixtures/metadata.tsv"` | path; sample metadata TSV (relative to workflow root or absolute; literal `~` is rejected by engine preflight). Needs a `sample` column matching sample IDs plus grouping columns used by QIIME2/phyloseq |
| `raw_dir` | `"test/fixtures/raw"` | path; directory holding `<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz` |
| `skip_fastqc` | false | bool; skip FastQC (also requires `skip_multiqc = true` because MultiQC consumes FastQC zips) |
| `skip_multiqc` | false | bool; skip MultiQC |
| `skip_qiime` | false | bool; gate all QIIME2 rules (imports, barplot, downstream analyses, classifier) |
| `skip_barplot` | false | bool; skip the QIIME2 taxa barplot (barplot also requires `run_qiime2 = true`) |
| `skip_taxonomy` | false | bool; gate the entire taxonomy layer (download/format, DADA2/ITS taxonomy and taxonomy-dependent consumers) |
| `skip_dada_taxonomy` | false | bool; disable DADA2 taxonomy (use to enable an alternative taxonomy chain); also gates the default QIIME2 taxonomy import/barplot |
| `run_qiime2` | false | bool; gate all QIIME2 rules (default `false`; requires the large `envs/qiime2.yaml` environment, with two env exceptions — see Usage) |

### ITS branch

| key | default | allowed / units / notes |
|---|---|---|
| `illumina_pe_readthrough` | false | bool; ITS long-read read-through pass (revcomp primer cutadapt pass + truncLen=0 placeholders); requires non-empty `primer_fwd`/`primer_rev` |
| `cut_its` | `"none"` | `none` (default) \| `full` \| `its1` \| `its2`; extract ITS regions before length filtering/taxonomy |
| `its_partial` | 0 | int; `--partial N` value for ITS extraction (default 0) |
| `its_extractor` | `"itsx"` | `itsx` (default) \| `itsxrust`; ITS extraction tool |

### Multi-run merge

| key | default | allowed / units / notes |
|---|---|---|
| `merge_runs` | false | bool; merge run-level DADA2 stats/ASV tables (multiple runs; upstream `mergeSequenceTables` branch) |

### QIIME2 downstream analyses and classifier

| key | default | allowed / units / notes |
|---|---|---|
| `skip_qiime_downstream` | false | bool; gate QIIME2 downstream analyses (diversity, exports, ANCOM, classifier) but not import/barplot |
| `skip_abundance_tables` | false | bool; skip QIIME2 absolute and relative abundance table exports |
| `skip_alpha_rarefaction` | false | bool; skip QIIME2 alpha-rarefaction visualization/TSVs |
| `skip_diversity_indices` | false | bool; skip core-metrics and alpha/beta diversity outputs |
| `diversity_rarefaction_depth` | 500 | int, reads; minimum sampling depth floor for core-metrics rarefaction (default 500) |
| `qiime_adonis_formula` | `""` | comma-separated formulas (e.g. `group`); non-empty enables PERMANOVA (`qiime2_diversity_adonis`) |
| `tax_agglom_min` | 2 | int, taxonomic level (2 = phylum; default 2); minimum agglomeration level for abundance exports/ANCOM |
| `tax_agglom_max` | 6 | int, taxonomic level (default 6 = genus); maximum agglomeration level |
| `ancom` | false | bool; enable QIIME2 ANCOM |
| `ancombc` | false | bool; enable ANCOM-BC over metadata categories |
| `ancombc2` | false | bool; enable ANCOM-BC2 over metadata categories |
| `ancombc_formula` | `""` | comma-separated ANCOM-BC formulas; non-empty enables ANCOM-BC with these formulas |
| `ancombc2_formula` | `""` | comma-separated ANCOM-BC2 formulas; non-empty enables ANCOM-BC2 with these formulas |
| `ancombc_effect_size` | 1 | number, log-fold-change threshold; default 1 |
| `ancombc_significance` | 0.05 | float, 0-1 significance threshold; default 0.05 |
| `qiime_ref_taxonomy` | `""` | string; non-empty activates QIIME2 classifier training from `qiime_ref_taxonomy_urls` (requires `primer_fwd`/`primer_rev`) |
| `qiime_ref_taxonomy_urls` | `"https://data.qiime2.org/2023.7/common/silva-138-99-seqs.qza,https://data.qiime2.org/2023.7/common/silva-138-99-tax.qza"` | comma-separated pair of URLs (reference sequences `.qza`, reference taxonomy `.qza`) for training |
| `qiime_classifier` | `""` | path to a pre-trained classifier `.qza`; non-empty activates QIIME2 classify without training |

### PICRUSt2, SBDI export and R objects/report

| key | default | allowed / units / notes |
|---|---|---|
| `picrust` | false | bool; run PICRUSt2 functional prediction from the DADA2 ASV table (10 CPUs / 50 GB rule) |
| `sbdiexport` | false | bool; write SBDI Sweden submission tables (`results/SBDI/`) from DADA2 ASV/taxonomy tables |
| `skip_phyloseq` | true | bool; default `true` (off); set `false` to build phyloseq RDS from DADA2 taxonomy |
| `skip_tse` | true | bool; default `true` (off); set `false` to build TreeSummarizedExperiment RDS |
| `skip_report` | true | bool; default `true` (off); set `false` to render `results/summary_report/summary_report.html` |

### Alternative taxonomy chains (Kraken2, SINTAX, VSEARCH LCA)

| key | default | allowed / units / notes |
|---|---|---|
| `kraken2_ref_tax_custom` | `""` | path; pre-built Kraken2 database directory or `.tar.gz`; non-empty activates the Kraken2 chain |
| `sintax_ref_tax_custom` | `""` | path; FASTA with SINTAX taxonomy headers (plain or gzipped); non-empty activates the SINTAX chain |
| `sintax_cutoff` | 0.8 | float, 0-1; SINTAX classification confidence cutoff (default 0.8) |
| `vsearch_lca_ref_tax_custom` | `""` | path; FASTA with taxonomy headers (plain or gzipped); non-empty activates the VSEARCH LCA chain |
| `kraken2_confidence` | 0.0 | float, 0-1; Kraken2 confidence threshold (default 0.0) |
| `kraken2_assign_taxlevels` | `""` | comma-separated rank codes; empty uses `D,P,C,O,F,G,S` |
| `sintax_assign_taxlevels` | `""` | comma-separated ranks; empty uses `Kingdom,Phylum,Class,Order,Family,Genus,Species` |
| `vsearch_lca_assign_taxlevels` | `""` | comma-separated ranks; empty uses `Kingdom,Phylum,Class,Order,Family,Genus,Species` |
| `vsearch_lca_id` | 0.9 | float, 0-1; VSEARCH `--id` minimum identity (default 0.9) |
| `vsearch_lca_maxaccepts` | 0 | int; VSEARCH `--maxaccepts` (default 0) |
| `vsearch_lca_maxrejects` | 0 | int; VSEARCH `--maxrejects` (default 0) |
| `vsearch_lca_lca_cutoff` | 0.9 | float, 0-1; LCA confidence cutoff (default 0.9) |
| `vsearch_lca_query_cov` | 1.0 | float, 0-1; query coverage threshold (default 1.0) |

### PPLACE phylogenetic placement

| key | default | allowed / units / notes |
|---|---|---|
| `pplace_tree` | `""` | path; reference phylogeny (Newick); non-empty activates the PPLACE placement chain |
| `pplace_aln` | `""` | path; reference alignment matching the tree tips |
| `pplace_taxonomy` | `""` | path; reference taxonomy TSV for GAPPA assign (optional for tree-only placement; required for taxonomy outputs) |
| `pplace_name` | `"user_tree"` | string; output name prefix (default `user_tree`) |
| `pplace_model` | `""` | string; EPA-NG substitution model (empty = EPA-NG default; e.g. `GTR+F+I+I+R3`) |
| `pplace_alnmethod` | `"clustalo"` | string; alignment method; only `clustalo` is implemented |

### SIDLE multi-region taxonomy

| key | default | allowed / units / notes |
|---|---|---|
| `sidle_ref_tax_custom` | `""` | path; headerless database taxonomy TSV (`seq-id<TAB>lineage`); non-empty activates SIDLE |
| `sidle_ref_seq_custom` | `""` | path; unaligned database sequences FASTA matching the taxonomy IDs |
| `sidle_ref_aln_custom` | `""` | path; optional aligned database FASTA; enables fragment/sequence reconstruction |
| `sidle_ref_tree_custom` | `""` | path; optional SEPP reference tree `.qza`; enables tree reconstruction |
| `sidle_regions` | `"V4"` | comma-separated region names (default `V4`); must be non-empty (scatter domain) |
| `sidle_trim_lengths` | `""` | comma-separated integers, bp; positionally aligned with `sidle_regions` |
| `sidle_fw_primers` | `""` | comma-separated sequences; forward primers positionally aligned with `sidle_regions` |
| `sidle_rv_primers` | `""` | comma-separated sequences; reverse primers positionally aligned with `sidle_regions` |
| `sidle_min_counts` | 0 | int, reads (default 0); keep samples with at least this many total counts across regions |

## Verification scope and offline runs

Automated verification covers plan-time checks for all branches (`validate`,
`lint`, dry-run branch flips and the engine plan matrix) and executes rule
shells and helper scripts offline with deterministic stubs (including
QIIME2, SIDLE, ITS, alternative taxonomy chains and failure/rerun paths). It
does **not** download the SBDI-GTDB reference database or run the QIIME2,
PPLACE, SIDLE, Kraken2, SINTAX or VSEARCH environments end-to-end; the
shipped fixture reads are tiny synthetic sequences for wiring checks. A
passing offline suite is not evidence that a network download or a large
external environment ran.

For a no-network run of the default path up to DADA2 denoising, the ASV
table, read tracking and MultiQC:

```bash
oxo-flow run main.oxoflow -j 8 --arg skip_taxonomy=true --arg skip_dada_taxonomy=true
```

This skips `download_taxonomy_db`, `format_taxonomy`, `dada2_taxonomy`,
`dada2_taxonomy_its` and taxonomy-dependent QIIME2 rules; QIIME2 is also
gated by `run_qiime2 = false` by default. The shipped config defaults remain
`skip_taxonomy = false` and `skip_dada_taxonomy = false`, so a normal run
executes the taxonomy path and needs network access to figshare plus host
`curl` and `gzip`. `download_taxonomy_db` (via
`scripts/download_verified_gz.sh`) validates gzip integrity, resumes partial
downloads and records the source URL; `test/offline_test.sh` exercises its
failure/416/complete-file logic with local stubs only.

## Known limitations

- **Fixed reference label / output names**: the port implements only the
  SBDI-GTDB R11-RS232-1 reference. `dada_ref_taxonomy`,
  `dada_ref_taxonomy_urls` and the title/citation/dbversion keys exist in
  `[config]`, but published output names are fixed to the literal label
  `sbdi-gtdb_R11-RS232-1` (`results/dada2/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv`,
  `ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv`,
  `results/dada2/ref_taxonomy.sbdi-gtdb_R11-RS232-1.txt`), and the
  `ref_taxonomy` metadata text and downstream rule inputs are hard-coded.
  Switching to another database also requires renaming outputs/consumers and
  replacing `scripts/taxref_reformat_sbdi-gtdb.sh`; changing the config keys
  alone is not supported. `download_taxonomy_db` fails fast if
  `dada_ref_taxonomy` is changed away from `sbdi-gtdb=R11-RS232-1`.
- **QIIME2 version and environment**: QIIME2 rules are off by default
  (`run_qiime2 = false`); when enabled they pin the conda distribution at
  2026.1 (`envs/qiime2.yaml`), while upstream 3.1.0 modules declare 2026.4.
  The environment is large and needs network access to the QIIME2 URL
  channel for its first build. QIIME2 rules are not exercised end-to-end by
  the offline test suite.
- **Default-off optional outputs**: `skip_phyloseq`, `skip_tse` and
  `skip_report` default to `true` in this port (upstream builds them by
  default); set them to `false` to match upstream. `skip_fastqc = true`
  requires `skip_multiqc = true` (MultiQC consumes the FastQC zips).
- **Summary report ordering**: the report reads optional SBDI/phyloseq/TSE/
  ITS artifacts conditionally at run time rather than as declared inputs, so
  a cold run with those gates enabled can race the report; re-run once the
  upstream rules finish to refresh it.
- **PICRUSt2**: always uses the DADA2 ASV table (upstream switches to a
  QIIME2-filtered table when available); this is recorded in
  `results/picrust/picrust_message.txt`.
- **Alternative chains and SIDLE**: PPLACE implements the standard
  clustalo/EPA-NG/GAPPA path; SIDLE implements the custom-reference path only
  (`sidle_ref_tax_custom`), not the standard-database SIDLE branch; Kraken2
  expects a pre-built database; PPLACE/SIDLE only produce their downstream
  taxonomy/phyloseq/TSE outputs when their gating keys are set. See
  [PORTING.md](PORTING.md) for per-rule deviations.
- **Upstream 3.x deltas not adopted**: the Savont ONT/PacBio ASV branch,
  multi-database DADA2 taxonomy/catalogues, per-rank `<rank>_confidence`
  columns in taxonomy tables, and the top-rank `Kingdom`→`Domain` change are
  not ported; see [PORTING.md](PORTING.md). The workflow
  `[workflow] version` tracks the upstream nf-core/ampliseq release
  (`3.1.0`), not a separate port semantic version.

## Test

```bash
bash test/run.sh
```

The acceptance suite is **non-destructive**: before any clean-tree step it
moves pre-existing `results/`, `.oxo-flow/` and `logs/` to a sibling backup
and restores them on exit (including failure); if any restore step fails the
backup is kept and reported and the suite exits nonzero, so it is safe to run
in a checkout containing real outputs. `test/preserve_outputs_test.sh`
exercises nested/invalid paths, backup and restore failure injection
(including the real `test/run.sh`) and runs first; `test/check_markdown_tables.py`
guards Markdown table syntax across the root docs (`README.md`, `PORTING.md`,
`NOTICE.md`); and `test/check_documented_outputs.py` verifies that every
output path in the README Outputs/QC map is declared by a workflow rule. The
suite needs `oxo-flow` (the pinned v0.36.1 floor/release used by CI), `bash`
and `python3`; it runs offline and uses temporary directories and
deterministic boundary stubs for external tools. Base `Rscript` is used for R
helper tests where available (the subtest is skipped if R is absent).

Coverage includes: `validate`, `lint`, the tracked-file container-directive
guard, environment-pin and docs-consistency checks, documented output-path
and Markdown-table guards, default dry-run/debug, branch-flip dry-runs
(PPLACE, Kraken2, SINTAX, VSEARCH LCA, SIDLE), the engine plan matrix
(readthrough, QIIME2 variants, offline skip flags, R objects/report,
consensus), executed rule-shell tests for QIIME2/SIDLE/ITS and core DADA2
shells with strict stubs and failure/stale-output assertions, R helper tests,
and the offline download/chunked-taxonomy tests. See
[PORTING.md](PORTING.md) for implementation-level details.

## Source

Ported from **[nf-core/ampliseq](https://github.com/nf-core/ampliseq)**,
version `3.1.0` (commit `b9bd579c0480ee23ecf24655f51c0c67777cd6b3`, MIT
license, see `LICENSE.upstream`). Created 2026-08-15; re-ported onto 3.1.0 on
2026-11-18 (from the 2.18.0 baseline `2723d4c298d48321594920d0324697e14d73ee94`);
this workflow may lag behind upstream releases. Attribution details are in
[NOTICE.md](NOTICE.md). Detailed provenance and deviations:
[PORTING.md](PORTING.md).

## License

Apache-2.0 (this workflow, see `LICENSE` and `NOTICE.md`); upstream
nf-core/ampliseq is MIT (`LICENSE.upstream`).
