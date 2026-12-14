# Project Coprolite Viromes
The scripts in this repository comprise the bioinformatic pipeline used to 
collect and analyze publicly available human gut metagenomic sequence data. 
Samples in this project were from modern-industrial, modern-non-industrial, and 
paleofecal samples, known as coprolites. The pipeline can be run in a Linux 
environment. Statistical analysis and visualization were performed in .Rmd
files. NOTE: Associated paper labels historical periods as pre-historic,
non-industrial modern, and industrial modern. Prefixes for variables and files
in this pipeline use "pal" for pre-historic, "pre" for non-industrial modern,
and "ind" for industrial modern. The written paper does not use these
conventions.

## Overview of Pipeline

The supported analysis workflow has four major stages:

1. Download and assemble: `pipeline/1_download_and_assembly.sh`
2. Predict phage characteristics and annotate phage contigs:
   `pipeline/2_predict_viral_character.sh`
3. Align phage proteins to VFDB: `pipeline/3_align_phages_to_dbs.sh`
4. Analyze complete CheckV genomes for both trimming filters:
   `pipeline/4_analyze_checkv_genomes.sh`

Run stages 1--3 for every included origin with `run_step.sh`, completing
the stages in order. After stage 2 has completed for all origins, run
`pipeline/2a_get_prediction_counts.sh` with the `all` origin. It produces
`lifestyle_counts.csv`, `bac_on_phage_ec_counts.csv`, and
`vir_on_phage_ec_counts.csv`. The active contig report uses only the lifestyle
counts. The supporting scripts are in `pipeline/2a_supplement/` and use the
`2b_{number}_...` name pattern.

Stages 3 and 4 search **every bacterial-mode Prokka FAA protein**, joining
exact FAA identifiers to GFF CDS identifiers. Hypothetical proteins, EC-labeled
proteins, named proteins without EC numbers, and hypothetical proteins with EC
numbers all enter the search pool. Complete existing Prokka outputs are
reused without modifying or recompressing them.
Duplicates, unmatched FAA/GFF identifiers, invalid coordinates, and unknown
HMMER targets fail validation. Biological no-phage and zero-FAA stage-3 skips
and alignment QC exclusions remain in effect.

Both stages retain their three-argument interfaces and search these references
independently, using the existing `hmmsearch --incE 1e-5` arguments:

* `${ref_db}/VFDB_setA_pro_20230917.txt`
* `${ref_db}/VFDB_setB_pro_20260923.txt`

Raw `table.txt` and `results.txt` are retained in new directories, separate from
historical searches:

* Contigs: `alignment/vfdb_all_orfs/<version>/<sample>_vf/`, where `<sample>`
  is the existing `<origin>_<sample_id>` label.
* CheckV: `checkv_genomes/<filter>/vf_alignment_all_orfs/<version>/`.

`<version>` is `VFDB_setA` or `VFDB_setB`. A `search_manifest.json` records the
full-pool marker, exact protein count, FAA and database SHA-256 digests, and
sample/filter search scope. Cached searches require both complete HMMER outputs
ending in `[ok]`, matching provenance, and valid target identifiers. Partial or
stale cached outputs fail; move them aside before rerunning that search.

After stage 3 has completed for all origins, run
`pipeline/3a_get_alignment_counts.sh` with the `all` origin. Each version
publishes the following files under `data/`:

* `all_vf_hits.csv`: raw combined HMMER rows.
* `phage_vf_orfs.csv`: every bacterial ORF, including non-hit ORFs.
* `phage_vf_stats.csv`: per-contig qualifying counts and interval-union coverage.
* `sample_vf_stats.csv`: pooled sample counts, prevalence, and coverage.
* `phage_vf_stats_qc.csv` and `vf_alignment_qc.csv`: aggregation and search QC.
* `vf_alignment_counts.csv` and `vf_alignment_contig_hits.csv`: legacy
  E-value-only diagnostics; these are not scientific prevalence inputs.

Set B uses the filenames above. Set A inserts `_VFDB_setA` before `.csv` for
all products, including `phage_vf_orfs_VFDB_setA.csv` and
`sample_vf_stats_VFDB_setA.csv`.

Step 4 runs once per trimming filter. `run_step.sh` submits one single-task
array for each of `checkv-conservative` and `checkv-aggressive`. Prepare the
following inputs for both filters before submitting stage 4:

* `checkv_input/<filter>/genomes.fa.gz`
* `checkv_input/<filter>/quality_summary.tsv`
* `checkv_input/<filter>/complete_contigs.txt`

PhaTYP, PhaGCN, raw bacterial and viral Prokka results, filtered annotation-map
features, and VFDB search results are written under `checkv_genomes/<filter>/`.
Filtered bacterial/viral map features still require an EC number and a
non-hypothetical product. This display subset does **not** restrict the VFDB
search pool. VF map features include every qualifying bacterial ORF, including
hypothetical and non-EC proteins.

After both filter jobs finish, run
`pipeline/4a_get_checkv_genome_stats.sh`. It validates both filters independently
for both reference versions and publishes these six files under `data/`:

* `checkv_genome_metadata.csv`
* `checkv_genome_features.csv`
* `checkv_genome_vf_hits.csv`
* `checkv_genome_vf_stats.csv`
* `checkv_genome_orfs.csv`
* `checkv_genome_qc.csv`

Stage 4a also writes `checkv_viral_cds_conservative.csv`, containing every
conservative viral Prokka CDS. It reads completed stage-4 outputs and refreshes
the summary and supplemental tables when rerun.

Set A uses `_VFDB_setA.csv` suffixes; set B is unsuffixed. The ORF inventories
retain sample, contig/genome, ORF ID, coordinates, strand, Prokka product, EC
number, independent `is_hypothetical`/`has_ec_number` flags, and the best
qualifying VFDB hit and scores. Non-hit ORFs have blank hit fields. ORF
inventories and scientific summaries identify `vfdb_version` and
`orf_pool = all_bacterial_prokka_cds`.

Scientific counts apply full-sequence **E-value ≤ 1e-10, score ≥ 25, and
score ≥ 10 × bias**, retaining the existing deterministic best qualifying hit
per ORF. An ORF counts once. Summaries include total and qualifying ORFs,
hypothetical and EC-labeled totals/hits, and their intersection. These allow
annotation-overlap queries without restricting the original search.

`vf_orf_prevalence = qualifying_vf_orfs / total_bacterial_orfs`. Positive
ORF totals with no hits give zero; zero denominators give missing prevalence.
Sample prevalence pools counts across contigs. Coverage retains the union of
qualifying full-CDS intervals per contig and pooled covered/total contig bases
per sample. CheckV summaries use `total_bacterial_orfs` in place of the old
`eligible_bacterial_orfs` field.

The active reports are `analysis/analysis_contigs.Rmd` and
`analysis/analysis_checkvhits.Rmd`. Both analyze VFDB set A inputs from the
configured data directory and reject tables without compatible full-pool
provenance.

Both reports export lower camel case SVG and CSV filenames. Lifestyle
summaries, ORF counts, and SourceTracker exports go at the output root.
EC and VF results go in their figure-family folders, with separate numbered
folders for downsampling examples. The default export folder is `outputs`
alongside the top-level `data` folder. Use the `coprolite.figs.dir` R option to
override it. HTML reports and knitr images are kept separately.

The contig report reads the ORF inventory in 100,000-row chunks for VF-category
analysis. ORF count tables summarize total and EC-labeled ORFs by category in
both reports and by population in the contig report. The contig report retains
lifestyle summaries, EC labeling, VF prevalence, mapped-category composition,
presence/absence, downsampling summaries and examples, and SourceTracker
figures and summary data. The CheckV report retains conservative-trimming
genome composition and presence/absence, balanced downsampling summaries and
examples, and annotated genome maps. Contig composition and presence summaries
display All, Lytic, and Temperate; All pools
known-lifestyle counts before proportions are calculated. Unknown or
unclassified lifestyles are excluded and reported in figure captions. Sample
VF prevalence comes from `sample_vf_stats`. The prevalence plots retain samples
with more than 100 lifestyle predictions and more than 5 bacterial ORFs
(`MIN_TOTAL_ORFS <- 5L`). The EC-labeled ORF fraction uses the same lifestyle
cutoff and at least one ORF, with group, population, and balanced group
comparisons. Qualifying VFDB IDs without reference metadata remain in
hit-count tables. The denominator label is “Qualifying VFDB-hit ORFs / all
Prokka ORFs”; these are bacterial-mode calls on predicted phage contigs.

The CheckV report consumes regenerated full-pool products and analyzes only
conservative trimming. Both active reports reject missing or incompatible
pool/version markers.

### Render the reports locally

With R, Pandoc, the report packages, and the prepared input tables available
locally, set `BASE.DIR` to this checkout's `metagenomic_pipeline/analysis/`
directory and `data.dir` to the local input directory in each report's setup.
Run either report from the repository root.

```bash
Rscript -e 'rmarkdown::render("metagenomic_pipeline/analysis/analysis_contigs.Rmd")'
Rscript -e 'rmarkdown::render("metagenomic_pipeline/analysis/analysis_checkvhits.Rmd")'
```

The reports read the prepared input tables directly and can be rerun without
submitting cluster jobs.

Rerun order: validate representative Hoffman2 searches for both databases,
complete stages 3 and 4 (both references and both CheckV filters), complete
stages 3a and 4a, copy regenerated products to the report's configured
`data.dir`, then render the reports. Historical restricted-pool results must
not be relabeled or activated as full-pool results.

`pipeline/1a_get_combined_contig_stats.sh` is optional assembly/QC metadata;
it is not required for the active analysis workflow.

### External and manual analysis prerequisites

Copy the following inputs into the configured local `data.dir` before
rendering:

* Both reports use VFDB metadata as `VFs.csv`.
* The contig report uses `mixing_proportions.txt` and
  `mixing_proportions_stds.txt` in `sourcetracker_output/`.
* The CheckV report uses `checkv_viral_cds_conservative.csv` from stage 4a and
  `gene_features_selected9.tsv`. It also reads `checkv_hmms.tsv` when the
  feature table's genome IDs match the selected genomes.

## Description of Pipeline Files and Directories in `main`
The associated pipeline stage is shown in brackets at the end of each heading.

### `./run_step.sh` [General/All]
`run_step.sh` is the supported Slurm launcher for pipeline entrypoints. It
uses `$SCRATCH/project_coprolite_viromes` as the processing directory. From
the repository root, set the code directory and pass one script path, as in
the stage 1 example below.

```bash
export VIROME_CODE_DIR="$PWD/metagenomic_pipeline"
cd "$VIROME_CODE_DIR"
./run_step.sh pipeline/1_download_and_assembly.sh
```

For stages 1--3, it prompts for a sample group and submits one job array for
each origin in that group. For auxiliary scripts with a `{number}a_` prefix,
it submits a single `all` task. Stage 4 submits two single-task arrays, named
`checkv-conservative.4_analyze_checkv_genomes` and
`checkv-aggressive.4_analyze_checkv_genomes`.

### `./run_ori.sh` [General/All]
`run_ori.sh` is the lower-level Hoffman2 Slurm submission wrapper used by
`run_step.sh`. It submits a job array for an individual origin, or a
single-task job for `all` and filter-specific CheckV origins. Its valid sample
origins include paleofecal (`pal-*`), industrial (`ind-*`), and non-industrial
(`pre-*`) origins, as well as the source/soil controls. Use `run_step.sh` for
the supported workflow rather than calling this wrapper directly.

```
./run_ori.sh -p <project_directory> -d <data_per_core> -c <cores> \
    -s <script> -o <origin>
```

### `./samples/` [General/All]
The `samples` directory contains per-origin sample manifests. The corresponding
copy in the processing project directory determines the samples submitted by
the workflow.

### `./general_bash_functions/` [General/All]
The `general_bash_functions` directory contains shared shell helpers and
`configure.sh`.

### `./pipeline/` [General/All]
The `pipeline` directory contains the supported entrypoints. Run stages 1--3
for each included sample origin, then run their corresponding aggregates with
the `all` origin. Stage 4 instead runs once for each CheckV trimming filter,
followed by its `all` aggregate.

* Stage 1: `1_download_and_assembly.sh`
* Optional stage-1 QC aggregation: `1a_get_combined_contig_stats.sh`
* Stage 2: `2_predict_viral_character.sh`
* Stage-2 aggregation: `2a_get_prediction_counts.sh`
* Stage 3: `3_align_phages_to_dbs.sh`
* Stage-3 VFDB aggregation: `3a_get_alignment_counts.sh`
* Stage 4: `4_analyze_checkv_genomes.sh`
* Stage-4 CheckV aggregation: `4a_get_checkv_genome_stats.sh`

The stage-2 aggregate calls the lifestyle and bacterial and viral EC count
helpers in `pipeline/2a_supplement/`.

### `./download/` [1]
The `download` directory contains scripts that download SRA runs with
`prefetch` and `fasterq-dump`, perform adapter trimming and quality control
with Trim Galore, and remove human reads with Bowtie2. Paired reads are retained
when they fail to align concordantly to the human reference.

### `./megahit_assembly/` [1]
The `megahit_assembly` directory assembles cleaned reads with MEGAHIT and
prepares the contig FASTA used by later contig-level stages. Eligible
paleofecal assemblies run PyDamage; `pal-AWC`, `pal-BMS`, `pal-ZAP`, and all
non-paleofecal origins do not. For a PyDamage-eligible assembly, the workflow
retains an unfiltered backup,
`<origin>_<sample>_all_contigs.fa.unfiltered.fa`. Stages 2 and 3 read
`<origin>_<sample>_all_contigs.fa`, which falls back to the unfiltered contigs
if no results CSV is available or filtering yields an empty FASTA. PyDamage
results are retained under the assembly's `pydamage/` directory.

### `./prokka_annotations/` [2]
The `prokka_annotations` directory annotates predicted phage contigs with
Prokka for bacterial and viral gene calls. Stage 3 uses the bacterial-on-phage
annotations when it evaluates VFDB hits.

### `./phabox_predictions/` [2]
Stage 2 uses PhaBOX for phage-contig identification and lifestyle prediction.
The directory also contains standalone family and host prediction helpers.

### `./hmm_alignment/` [3]
The `hmm_alignment` directory runs the active VFDB HMM alignment for proteins
from bacterial-on-phage Prokka annotations. The CAZy alignment helper remains
in this directory but is not called by the active stage-3 entrypoint.

### `./data_wrangling/` [All Auxiliary Steps]
The `data_wrangling` directory contains the aggregation utilities used by
stages 1a, 2a, 3a, and 4a. These include contig metadata collection,
prediction-count aggregation, VFDB hit and phage-statistics collection, and
CheckV genome-statistics validation and aggregation. It also retains helpers
for historical analyses that are not active pipeline entrypoints.

### `./source_tracking/` [Manual QC/Analysis]
Run `source_tracking/get_biom.sh` to profile cleaned reads with MetaPhlAn.
The wrapper requires the `mpa` environment and the `bowtie2/2.4.2` module.
Set the scratch project and MetaPhlAn database paths in the wrapper for your
installation.
After the profiling jobs finish, run these commands from the directory
containing the profiles.

```bash
conda activate mpa
merge_metaphlan_tables.py *_fastq_clean_profile.out > combined_profile.out

# retain the header and species-level taxa
awk 'NR == 2 || $1 ~ /\|s__/' combined_profile.out \
    > combined_profile_species_only.tsv

# convert relative abundances to integer pseudo-counts
awk '
    BEGIN {FS = OFS = "\t"}
    NR == 1 {print; next}
    {for (i = 2; i <= NF; i++) $i = int($i * 1000 + 0.5); print}
' combined_profile_species_only.tsv > combined_profile_species_only_counts.tsv

biom convert \
    -i combined_profile_species_only_counts.tsv \
    -o combined_profile_species_only_counts.biom \
    --table-type="OTU table" \
    --to-hdf5
biom summarize-table -i combined_profile_species_only_counts.biom

# assign source environments and identify coprolite sinks
{
    printf 'SampleID\tSourceSink\tEnv\n'
    sed -n '2p' combined_profile.out | tr '\t' '\n' | tail -n +2 | awk '
        /^ind-source_/ {print $1 "\tsource\tIndustrial"; next}
        /^pre-source_/ {print $1 "\tsource\tNonIndustrial"; next}
        /^soil_/ {print $1 "\tsource\tSoil"; next}
        /^pal-/ {print $1 "\tsink\tCoprolite"; next}
    '
} > mapping.txt

conda activate st2_real
sourcetracker2 gibbs \
    -i combined_profile_species_only_counts.biom \
    -m mapping.txt \
    -o sourcetracker_output \
    --source_rarefaction_depth 2500 \
    --sink_rarefaction_depth 2500 \
    --jobs 4
```

Copy the resulting `sourcetracker_output/` directory into the report's
configured data directory before rendering.

## Overview of Statistical Analysis

The `analysis` directory holds the reports and their statistics, graphing,
and miscellaneous helpers:

* `analysis/analysis_contigs.Rmd` is the active contig-level report.
* `analysis/analysis_checkvhits.Rmd` is the active CheckV-genome report and
  includes annotated maps of the top VF-bearing genomes.
