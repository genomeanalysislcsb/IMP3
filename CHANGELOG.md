# Changelog

IMP3 is the successor of IMP (Narayanasamy et al., *Genome Biol* 2016;17:260). Code DOI for all versions:
[doi:10.5281/zenodo.24005282](https://doi.org/10.5281/zenodo.24005282); Apptainer image:
[doi:10.5281/zenodo.24003090](https://doi.org/10.5281/zenodo.24003090).

## unreleased (3.1.0)

- **Summary in every run** (`summary` is added to `steps` when missing, `stats` to `summary_steps`): every sample gets
  `Stats/all_stats.tsv` and, with binning, `Stats/all_bin_stats.tsv`. `gather_stats` no longer requires
  assembly, gene and annotation statistics in runs without these steps (e.g. `preprocessing taxonomy remap`).
- **Summary without R** (workflow/scripts/summarize_all_stats.py replaces summarize_all_stats.R): the same rows, columns
  and number formatting as before; `Stats/all_stats.Rdata` (an R workspace) is no longer written. Two differences:
  the total assembly length is written also above 2^31 bases (R wrote NA, integer overflow), and Mantis databases are
  found by their exact file names `<omic>.mantis.<db>.counts.tsv.summary`.
- **posthoc_summary.py: all_bin_stats by the bins table**, not only by `binning` in the steps, so a finished run
  that was binned afterwards gets its bin summary too.
- **Mantis terms per MAG of a run's own binning** (rule `bin_functions`, with analysis + binning in steps):
  `Analysis/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv`, summed from the per-contig count
  tables as the remap module does for another run's MAGs (`workflow/scripts/remap_bins.py functions`, which now sums
  every count column, so IMP3's combined tables with paired + single columns are added up correctly).
- **Contig taxonomy: threads** (`contig_taxonomy: threads`, default 64 as `imp3 contigtax`): the rule asked for all
  cores of a node, which only waits longer in the queue. Docs: contig taxonomy as part of the run
  (docs/steps/taxonomy.md) and building conda environments by hand (docs/installation.md), after the test on BHC01
  (same MMseqs2 version and classification rates as `imp3 contigtax`; 158 of 372,341 contigs with another LCA, 0.04 %,
  MMseqs2 is not bitwise reproducible across thread counts).
- **`imp3 run --target` keeps the run's Snakemake archive**: a target run on a finished sample writes its Snakemake
  metadata to `.snakemake.target_<date_time>.tar.gz` instead of replacing the run's `.snakemake.tar.gz` (seen on
  the BHC03 test).
- **Docs: `imp3 run --target`** (docs/portable.md) and remap targets on finished runs (docs/steps/remap.md), after the
  test on Expobiome MT-Ext.
- **Fixes for `imp3 run --target` and contig taxonomy** (tests on Expobiome): the targets go right after
  `--snakefile` (a `--` before them made Snakemake read the profile's options, which it appends at the end, as
  targets: "you need to specify the maximum number of CPU cores"); the IMP_mmseqs2 environment gets Python for the
  contig taxonomy script ("python: command not found" in the rule; the environment has to be built again).
- **`imp3 run --target`: single targets on finished samples**, e.g. a new remap target
  (`--target status/remapping_mgext.done`) or contig taxonomy (`--target status/contig_taxonomy.done`). Takes the
  samples that lack the target (finished ones included; `--force`: all), lets only the target's rules run
  (`--allowed-rules`; `--rules` for other targets, `all` for no limit), so preprocessing, whose intermediate files a
  finished run no longer has, is not redone; `--rerun-triggers mtime`; the run's `sample.config.yaml` is kept; new
  text files are gzipped afterwards as at the end of a run. The Snakefile runs on a finished sample only with
  `--config finished_sample_targets=True`, which `--target` sets. Also: options after `--` now come before the
  project's `snakemake_args`, so a target can no longer be read as a value of an option such as `--set-threads`.
- **Contig taxonomy in the run** (rule `contig_taxonomy_mmseqs2`, taxonomy step with an assembly): MMseqs2 + GTDB on
  the contigs as part of every new run, with the script and outputs of `imp3 contigtax`
  (`Analysis/taxonomy/mmseqs2/<ass>.mmseqs2.*`, `status/contig_taxonomy.done`, IMP_mmseqs2 environment). Settings
  `contig_taxonomy: run, db (default <db_path>/mmseqs2/gtdb/SeqDB, as installed by the install workflow),
  split_memory_limit, extra`; `run: true` in `config.imp.yaml` and the sample config template, off for configs without
  the section (running projects get no new jobs). `imp3 contigtax` stays for finished runs and skips samples that
  have the marker.
- **Remap summary without featureCounts .summary files**: the remap counting rules run in a shadow folder that keeps
  only the count tables, so `remap_stats.py` takes the reads per feature and per Mantis database from the tables
  (sum of the fractional counts = featureCounts' Assigned) when no `.summary` exists; non-integer values with two
  decimals.
- **Several remap targets** (`remap: targets: <name>: {assembly_dir: ...}`): the reads are also mapped to further
  runs of the same sample, each with the same outputs as `remapping/` in `remapping_<name>/` (marker
  `status/remapping_<name>.done`), counted on that run's annotation and MAGs as they are (no second annotation).
  For MT-Ext: `remapping/` on the intracellular co-assembly, `remapping_mgext/` on the MG-Ext assembly. Keys not
  given for a target are taken from `remap:`. `remap_stats.py --remap-dir`. `remapping/` keeps its paths; the remap
  logs move to `logs/remap/<folder>/`. Existing runs get a target alone with
  `imp3 run ... -- status/remapping_<name>.done`.
- **Remap summary** (`remapping/Stats/remap_stats.tsv`, rule `remap_stats`, workflow/scripts/remap_stats.py): per omic
  reads, mapped reads and mapped fraction on the other run's assembly (flagstat), reads assigned per feature and per
  Mantis database, MAGs with reads, reads and share in the other run's MAGs; a separate file next to the run's own
  `Stats/all_stats.tsv`.
- **workflow/scripts/posthoc_summary.py**: the summary files of finished samples that ran without them, as a finished
  run has them (`Stats/all_stats.tsv.gz`, `all_bin_stats.tsv.gz`, `remapping/Stats/remap_stats.tsv.gz`,
  `status/stats.done`, `summary.done`), read from the gzipped files of the run; `--remove-rdata` removes the old
  `Stats/all_stats.Rdata`. It also
  writes the remap per-bin Mantis counts again from per-contig tables that were recounted after the run
  (`--countReadPairs`).
- **Per-sample proteomics database without human proteins by default** (`proteomics.extra_proteomes`): the sample
  config template no longer sets the human proteome (GRCh38 + T2T) as an extra proteome, so new projects get only the
  sample's own proteins (+ cRAP); host proteins are added when named in `extra_proteomes`. Existing projects keep their
  setting.
- **Kraken2 on large read libraries** (`kraken_reads`): the per-read output goes straight into gzip instead of an
  uncompressed file in the shadow folder (tens of GB for a large metaT library, held in memory with the default
  `tmp_root` /dev/shm), and the memory grows by `kraken.retry_mem_step` (default 0.5 of the first request) per retry.
  The first request stays the database size x 1.3. Found with an Expobiome metaT library 5x the usual size (OOM).
- **Read filtering without false host removal** (`filtering.method`). `bwa_any`, the behaviour up to 3.0.3, removed a
  pair whenever BWA-MEM2 reported a mate as mapped; with short-insert libraries its pairing and mate rescue mark many
  microbial pairs as mapped: on 10 Expobiome stool metagenomes 12–31 % of the pairs, against 0.02–1.1 % human reads
  by Deacon and Hostile, with a GC-dependent loss (low-GC Bacillota most). New methods:
  - `deacon` (default): Deacon for every filter reference: [Deacon](https://github.com/bede/deacon) 0.20 with the
    human pangenome index `panhuman-1` for the host genome and transcriptome steps, and an index built from the
    fasta for PhiX and other references (`<db>/filtering/deacon/<name>.k31w15.idx`, by the installer or on first use);
  - `bwa`: BWA-MEM2 for all references, a read counts as aligned only when ≥ 80 % of it aligns (≥ 30 bases, ≤ 5 %
    mismatches), and the mate of a removed read is no longer lost (`scripts/host_filter_reads.py`).
  Both remove 0.01–0.1 % on these samples. On Expobiome metatranscriptomes (72–79 % overlapping mates) `bwa_any`
  removed 44–53 % of the non-rRNA pairs, `bwa` and `deacon` 0.04–0.12 %. `deacon` is also used when
  `filtering.method` is missing; set `bwa_any` to reproduce earlier runs. The installer fetches the Deacon index with `deacon: index: panhuman-1`; `deacon` is added to
  the IMP_mapping environment (the Apptainer image needs a rebuild).

- **Single-end metatranscriptomes** (single-omic mt runs with one read file): the preprocessing rules now use the
  same compressed file names as the paired-end rules (trimming, RiboDetector rRNA separation, host filtering and the
  final `mt.se.preprocessed.fq.gz` no longer disagree on `.fq` / `.fq.gz` and on step names), so a single-end stranded
  total-RNA library runs through preprocessing, assembly and annotation.
- **`featureCountsStranding: auto`**: the strand of a library is detected from its reads on the assembly (`-s 1` vs
  `-s 2` on the CDS; ≥ 3× decides, otherwise unstranded) and used by all featureCounts rules;
  `Stats/<omic>/<omic>.strandedness.json` keeps the counts.

- **Remapping step** (`steps: ... remap`, `remap: assembly_dir`): a run's preprocessed reads (e.g. an extracellular
  fraction) are mapped to the assembly of another IMP3 run of the same sample and counted on its annotation (genes,
  Mantis databases, per contig) and per MAG (reads, depth, Mantis terms), with strand detection (`stranding: auto`);
  outputs in `remapping/`. Replaces the manual Expobiome remapping scripts.

- **Term counts from the merged annotation**: the per-database counts (`<omic>.mantis.<db>.counts.tsv`, per contig,
  per MAG) now use the merged annotation `annotation_CDS_RNA_hmms.gff` (all sources), split into one line per gene and
  term; Pfam domains reported by Mantis under both accession and name (`PF00483` / `NTP_transferase`) are counted once,
  as accession (NAME / ACC of `Pfam-A.hmm`); KEGG pathways given as `ko` and `map` are counted once (`ko`). Before, a
  domain could be counted under two terms with different values, and with `-O --fraction` a read was split over the
  duplicates.

- **Bakta fork moved to `genomeanalysislcsb/bakta`** (from `ohickl/bakta`, branch `dynamic_db_fetch`), with a fix
  for assemblies without tmRNA: the fork read Aragorn's summary line by column and failed (`ValueError: 'found'`)
  when no chunk had a tmRNA, e.g. small single-end metaT assemblies. `annotate` also gives Bakta no more threads
  than the assembly has contigs.

- **`kraken_reads` for single-end metatranscriptomes**: the rRNA reads to add were a param, so they were missing
  from the shadow directory and the rule stopped without a message. They are now an input (`.fq.gz`), and the
  reads and rRNA reads are decompressed one after the other (zcat was given an already decompressed stream).

- **`setup_bakta_functions_from_fork`** copied `main.py`, `config.py`, `utils.py` etc. from `bakta/bakta/` in the
  clone, which does not exist; the files are in `bakta/`.

- **Slurm job status**: `runscripts/status.py` failed on the bare job id that `sbatch --parsable` prints when no
  cluster is set (only `<id>;<cluster>` and `Submitted batch job …` were accepted), which stopped the run right after
  the first submissions ("Failed to obtain job status").

- **Bakta temporary database**: `annotate` passed `/dev/shm` itself as `--tmp_db_path`; the fork removes all files
  there after each step and failed on directories (`IsADirectoryError`). Bakta now gets its own directory below the
  run's temporary directory, removed afterwards; the fork removes only files (genomeanalysislcsb/bakta).

- **Per-contig term counts, single-end**: the single-end rules wrote `per_contig_counts/<type>.mantis.<db>.counts.tsv`
  (and the same for hmmer), the paired-end ones and the aggregation `<type>.mantis.<db>.per_contig.counts.tsv`; the
  aggregation then matched `db=<db>.per_contig` and asked for a non-existing GFF (MissingInputException).

- Deacon's filter summary (JSON) is appended to the step's log (the file next to it was not kept); the Deacon index
  of PhiX / other references is built with 4 threads; `compress_text_files` also gzips `.tsv` tables that `file`
  does not report as text (very short count tables, e.g. remap CRISPR counts).

- With `filtering.method: deacon` the filter jobs ask for 16 threads (`filtering.deacon_threads`) and regular
  memory instead of a whole big-memory node (128 cores), which waited long in the queue for a step of minutes.

- `imp3 status`: a master cancelled while its successor for the same sample had already started removed the
  successor's `.running` marker when it shut down, so running samples showed as `stopped`. A master now removes only
  its own marker.

## 3.0.3 (2026-11-23)

Fixes in the launcher and the summary statistics. The 3.0.0 Apptainer image is unchanged and still used.

- `imp3 run`: all bound folders are bound while probing the temporary root. Before, the probe of the second and
  later samples bound only the folders not yet checked and reported the temporary folder as not shared with the
  container, so a multi-sample `imp3 run` stopped after the first sample.
- Summary statistics (`summarize_all_stats.R`): the mapping rows are read from `contig_flagstat.txt` for both
  samtools layouts (16 lines since samtools 1.13, 13 lines before). With samtools ≥ 1.13 the fixed positions read the
  wrong lines (mapped segments 0, both / one partner mapped taken from the read1 / read2 counts). Rerun the summary
  rule to correct the statistics of existing runs.
- Docs: link to the documentation of the unpublished 2020 version (imp3.readthedocs.io); licence line names the
  LCSB; README and docs give the code DOI for all versions.

## 3.0.2 (2026-11-19)

- Summary statistics: bin quality tiers (HQ / MQ / LQ drafts) and the binned length were always 0, because the bins
  table now has the CheckM2 / MetaWRAP header (Completeness, Contamination, Genome_Size); columns are matched
  case-insensitively.

## 3.0.1 (2026-11-18)

Launcher fixes from the first large run (80 metagenomes on ULHPC). Uses the 3.0.0 image.

- `imp3 run --submit -j N`: at most N sample masters at a time, the others chained with `--dependency=afterany`
  (a failed sample does not hold up its chain); masters get `--time 24:00:00` in the default QoS.
- `imp3 init --site ulhpc --container`: `pre_commands` load the Apptainer module where `module` exists; container
  mount points are read from the image label, `tmp_root` is set to `$SCRATCH`, no site paths are built in.
- `mantis_annot` works in a job-private folder in the shadow directory instead of `/dev/shm`.
- Docs: Mantis out of memory (oom_kill after finishing) → run `mantis_annot` on large-memory nodes.

## 3.0.0 (2026-11-06)

First release of IMP3, with an Apptainer image on Zenodo.

- Preprocessing: fastp (adapter detection, quality trimming, pair merging); BWA-MEM2 against one or more
  contaminants and a host genome and transcriptome (default PhiX and human T2T-CHM13v2.0), batch size fixed so that
  results do not depend on the number of threads; RiboDetector for rRNA reads of the metatranscriptome; Nonpareil.
- Assembly: iterative metaG + metaT co-assembly with MEGAHIT (metaSPAdes and the long-read hybrid assembly removed).
- Annotation and quantification: Bakta; Mantis consensus annotation (KOfam, Pfam, eggNOG, TCDB and others);
  featureCounts per term and omic.
- Taxonomy: Kraken 2 with Bracken, mOTUs, contig taxonomy.
- Binning: CONCOCT, MetaBAT 2, MetaDecoder, SemiBin2, COMEBin and binny, combined by DAS Tool and refined with
  MetaWRAP; CheckM2 quality, GTDB-Tk taxonomy, MIMAG tiers, GRiD.
- `imp3` launcher: `init`, `run`, `status`, `tools`, `containerize`; one project with many samples on Slurm or a
  single machine, natively with conda or in an Apptainer image that holds all environments.
- Documentation renewed with MkDocs (installation, databases, inputs, workflow steps, outputs, FAQ, credits);
  references for every tool; gzipped test reads.
