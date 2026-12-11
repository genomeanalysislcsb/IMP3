# IMP3: to do

Open points that are known but not scheduled. Add an item when something is removed, postponed or found
missing; remove it when it is done (the commit says so).

## Removed, could come back

- Removed together with their (never installed) environments: MaxBin and abawaca binners, BBNorm coverage
  normalization of metaT reads, EukDetect, HMMER annotation (`annotation: hmmer`, `hmm_DBs`), the MongoDB summary
  (`summary_steps: DB`), and GRiD (already disabled). Old rules are in the history before the commit that removed
  them; configs that ask for them stop with a message.

## Inputs

- metaG single-end reads: the Snakefile includes `modules/single_omics/mg/Preprocessing_SE.smk`, which does not
  exist (there is a half-finished `PreprocessingSE.smk` that asks for r1/r2 files); mg-only single-end runs stop.

## Assembly

- **metaSPAdes as assembler (removed in 04d0fa5).** Bring it back as an alternative to MEGAHIT, at least for
  metaG-only samples. The old rules are in the history (`git show 04d0fa5^:workflow/rules/Assembly/common/metaspades.smk`,
  `.../hybrid/metaspades.smk`). What did not work: the hybrid rules ran `METASPADES_ASSEMBLY_SHELL` as a command
  (the shell text was never filled in), and the integrative module includes `Assembly/hybrid/<assembler>.hybrid.smk`,
  which never existed for metaSPAdes. To do: rules for metaG (and, if useful, metaT with rnaSPAdes), the
  `assembler` value in the schema, cluster configs (big memory), docs; `spades` is still in `IMP_assembly.yaml`.
- **Long reads.** They were only used by the metaSPAdes hybrid assembly (`LongReads` now stops with a message).
  Options: metaSPAdes hybrid again, or Flye (already in `IMP_assembly.yaml`) followed by the short-read polishing
  and merging of the current workflow.

## Binning

- **Mobile genetic elements out of the MAGs** (branch `mge-binning`, decided 2026-12-11; merge after the Expobiome
  rerun). [geNomad](https://github.com/apcamargo/genomad) (+ [CheckV](https://bitbucket.org/berkeleylab/checkv) for
  the viruses) on the assembly before binning. Virus and plasmid contigs are taken out of the binners' input and
  reported as bins of their own: one per virus contig (CheckV completeness / quality) and one per plasmid contig, with a
  type column (`MAG`, `virus`, `plasmid`) in `Binning/MetaWrap/bins.contigs` and `Stats/all_bin_stats.tsv`; MAG
  completeness and contamination then no longer include them. Proviruses inside bacterial contigs stay in their MAG
  and are flagged with their coordinates. To do: rules, environments (geNomad, CheckV) in the workflow and the image,
  databases in the installer, docs (binning step, outputs). Used by sRNA-IMP (contig origin of sRNA loci, protospacer
  search of the crRNAs) and imp-explorer (virus / plasmid bins next to the MAGs).
- **Eukaryotic contigs** the same way, after the MGE step (e.g. Tiara or Whokaryote; EukDetect was removed, see
  above).

## Analysis

- **featureCounts: count fragments, not mates** (after the Expobiome rerun). The paired count rules in
  `featureCount.smk` use `-p` without `--countReadPairs`; since Subread 2.0.2 (IMP3 uses 2.0.6) that counts every mate,
  so a pair on a gene counts 2 and a pair with one mate on it 1 ("assigned on the single-end mode" in the logs). The
  remap module and the strandedness check already count pairs (`-p --countReadPairs`), so intra and remap counts differ
  by about a factor 2. Fix: add `--countReadPairs` to the paired rules (singletons stay 1 each), note it in the
  CHANGELOG, test on one finished sample, then rerun only the featureCounts and combine rules of finished projects
  (`--forcerun`; the BAMs are kept) and export the releases again. Not during a running study: one unit per study.
- **Fractional counting of overlapping terms.** All featureCounts rules use `-O --fraction -M --fraction`. For the
  term counts (`<omic>.mantis.<db>.counts.tsv`, per contig, per MAG, also in `remap`) this splits a read over all
  terms of one database on the same gene: a read on a gene with two Pfam domains gives 0.5 to each, a gene with one
  domain gives 1, so term counts depend on how many terms a gene carries. Option: `-O` without `--fraction` for the
  term counts (each term gets the whole read; multi-mapping stays fractional), keep `-O --fraction` for the gene
  counts. Left as is in 3.1.0 (the duplicate Pfam name / accession terms that made it visible are merged since
  then); decide before the next comparison of term counts across runs.
- **metaT non-coding module** (branch `metat-ncrna`, decided 2026-12-11; motivated by Papenfort, Bacterial small
  regulatory RNAs, *Nat. Rev. Microbiol.* 25:24–37, 2027, doi:10.1038/s41579-026-01353-4), three parts:
  1. *Transcribed non-coding regions*: stranded metaT coverage outside CDS / tRNA / rRNA on the sense strand —
     intergenic, 5′ UTR, 3′ UTR — and antisense to genes, as candidate ncRNA loci with Rfam (cmscan), intrinsic
     terminator and U-tail; the same locus rules as sRNA-IMP (`srna_loci.py`: context classes, stem-loop scan at
     ≤ −8 kcal/mol, chaperones of the bin), so both tools agree.
  2. *Transcription units / operons*: gene order and strand plus continuous metaT coverage across the gaps between
     genes; gives transcript and UTR boundaries for part 1 and tells 3′ UTR-derived sRNAs from mRNA 3′ ends.
  3. *Biosynthetic gene clusters* with [GECCO](https://github.com/zellerlab/GECCO) (first choice: light, Python;
     antiSMASH heavier, an old `antiSMASH6` branch exists), with metaG and metaT counts per cluster; the per-cluster
     GenBank files feed imp-explorer's gene cluster families (IGUA).
- **imp-explorer and Pfam accessions.** Since 3.1.0 the Pfam term counts use accessions only (`PF00483`, no names);
  check that imp-explorer's Pfam layers and term names read them (and old releases with names).

## Taxonomy

- **MMseqs2 contig taxonomy as a step.** `imp3 contigtax` runs it after the run; add a rule in the taxonomy step
  (`taxonomy: contigs: kraken | mmseqs2 | both`) calling `workflow/scripts/taxonomy/mmseqs2_contigs.py`, after the
  Expobiome rerun. Then: IMP_mmseqs2 in
  the image, imp-explorer reading `Analysis/taxonomy/mmseqs2/` (contig and MAG pages, comparison with Kraken2).

## Configuration

- **Config designer for IMP3, imp-explorer and sRNA-IMP.** A small tool (command-line questions or a web form) that
  writes the configuration files of a study for all three, with two kinds of settings kept apart:
  - method parameters (what is computed: filter method, thresholds, assembler, Kraken2 database name, binners,
    sRNA module settings, cohort groups / blocks / models): per study, versioned and stored with the results, defaults
    visible, the same on every site;
  - inputs, outputs and site settings (where: sample sheet and read paths, output and temporary folders, database and
    environment paths, Slurm / container settings): per project and site, from one site profile that all three tools
    read (e.g. ULHPC: /work/projects/imp/db, /work/projects/imp/envs, scratch).
  It checks the values (IMP3 schemas, sRNA-IMP --check, imp-explorer cohort settings), shows which ones differ from
  the defaults, and both parts go into the provenance of a run. Today both kinds are mixed in one file (IMP3 config
  template, sRNA-IMP srna_pipeline.config.sh, which needed a site override file for Expobiome; imp-explorer
  cohort --config).

## Installation and tests

- `config/config_test.yaml` is older than the workflow: it lacks keys the rules read (e.g. `mantis: params`), so the
  test run stops while parsing. Regenerate it from `config/config.imp.yaml` with the test reads and test paths.
- Bakta copies its database (72 GB on ULHPC) to `/dev/shm` (`--tmp_db_path`), which counts against the job's memory;
  with `max_threads: 16` (test runs) the annotate job gets too little memory and is OOM-killed while Bakta seems to
  hang ("predict CRISPR arrays..." is the last log line). Size the annotate job's memory from the database size (or
  read the database from disk when the job is small), and say so in the docs of `max_threads`.
- `localrules` names `prepare_input_data`, which no longer exists (Snakemake warns at every start).
- Snakemake 7 (`imp_sm_classic`) with mamba >= 2: Snakemake creates the environment folder before
  `mamba env create --prefix`, and mamba 2 aborts ("Non-conda folder exists at prefix"). Workaround: create the
  environment with `micromamba create -p <conda-prefix>/<hash>_ -f <conda-prefix>/<hash>_.yaml`, or use
  `--conda-frontend conda` / mamba < 2 in the Snakemake environment. Fix in the installation docs (or move to
  Snakemake 8).

- Bakta fork: IMP3 clones `genomeanalysislcsb/bakta` (branch `dynamic_db_fetch`, fork of `ohickl/bakta`, Bakta
  1.9.4) and copies its `features/*.py`, `main.py`, `config.py`, `utils.py`, ... into the conda Bakta 1.9.3. Since
  3.1.0 these files really are copied (the path was wrong before, so earlier runs used conda's own main.py etc.).
  Keep the fork in sync with upstream, pin the commit IMP3 clones instead of the branch, and either install the fork
  as a package (matching version) or move to upstream Bakta once its database handling suffices. Our fixes on the
  fork: tmRNA summary parsing, tmp_db_path cleanup of files only.
- Single-end metatranscriptome runs (MT-Ext) were fixed rule by rule in 3.1.0 (strandedness, kraken_reads, mapping
  link, per-contig count names, Bakta on tiny assemblies): add a single-end test sample to the test data.

## Container

- Tool caches in the sample folder: in the container Snakemake sets `--home` to the sample's output folder, so
  matplotlib, Java, Keras and GNU parallel leave `.cache/`, `.java/`, `.keras/`, `.parallel/` there (harmless, a few
  files). Could point HOME to the run's temporary folder instead.
  The container run also left `nltk_data/` (NLTK stopwords downloaded by a tool) in the sample folder.
