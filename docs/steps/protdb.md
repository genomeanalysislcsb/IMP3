# Protein search databases (after IMP3)

`imp3 protdb` builds the protein databases for metaproteomics searches of a whole project: the proteins of all
finished samples (IMP3 CDS and the smORFs of [`imp3 smorf`](smorf.md)), non-redundant, with one unified annotation per
protein. It runs any time after `imp3 run` and `imp3 smorf`, as one job for the project, and writes to
`<project>/protdb`; the sample folders are only read. IMP3's per-sample database
(`Analysis/annotation/proteomics.final.faa.gz`, [Analysis](analysis.md)) is not used.

## Running it

```bash
imp3 protdb -p <project> --dry-run                     # the command
imp3 protdb -p <project>                               # sample and cohort databases (default --scope sample,cohort)
imp3 protdb -p <project> --scope group --groups groups.tsv      # one database per group of samples
imp3 protdb -p <project> --host human --crap yes       # + host proteome and cRAP in every database
imp3 protdb -p <project> --families 0.9               # + protein families of all proteins (settings below)
imp3 protdb -p <project> --step db --scope sample      # only rebuild databases from the collected samples
imp3 protdb -p <project> --step families --families 0.9,0.5 --families-cov-mode 1   # only cluster again
```

Only samples with `status/all.done` and `status/smorf.done` are taken (`--samples S01,S02` for a subset). With
`executor: slurm` it is one Slurm job (`protdb_threads` 16, `protdb_mem_gb` 64, `protdb_time` 24:00:00,
`protdb_sbatch`); log `imp_run_logs/protdb_<job>.log`. Samples already collected are skipped (`--force` collects them
again); samples added later are collected and merged without changing the IDs of existing proteins.

`groups.tsv`: two columns, sample and database name (e.g. the study group); a sample can be in several databases.

The scope only decides which FASTA files are written: merging, the protein IDs, the unified annotation and the
protein families always cover all samples of the project. `--scope cohort` alone gives the one database over all
samples.

## How the proteins are combined

1. **collect**, per sample: CDS and smORFs translated from the GFF and the assembly (table 11, first codon as M, as
   Bakta), with their contig, position, complete gene (start and stop codon), Mantis terms and product, smORF
   attributes and read support, and the contig lineage of [contig taxonomy](taxonomy.md) when present.
2. **merge**, over all samples: one record per distinct sequence, ID `<prefix>_<16 hex of the MD5 of the sequence>`
   (`--prefix` or `protdb_prefix`, default `PROT`). The same protein has the same ID in every database and every run.
   The annotation is unified over all copies: per annotation type the identifiers carried by at least `--min-support`
   (0.5) of the annotated copies (the others under `alternatives` with their counts), the most frequent informative
   product, complete gene if any copy is complete, the lowest common ancestor of the copies' contig lineages. Pfam
   terms are accessions of the Pfam release of the IMP3 database (Mantis' Pfam-A.hmm); Pfam names from annotation
   sources with another Pfam release are left out (`parts/<sample>/pfam_not_in_release.tsv.gz`).
3. **db**, per database: the distinct proteins of its samples, minus new smORFs without evidence
   (`--smorf-evidence`, default any of support, gmsc, pfam, start, rbs, samples2, validated; IMP3 CDS are always kept),
   with **contained sequences folded**: a protein that is an exact substring of a longer protein of the same database
   (fragments at contig ends, alternative starts, smORFs inside a CDS) is left out and listed with its container.
   Candidates come from MMseqs2 (`easy-linclust`, 100 % identity, full coverage of the shorter sequence), every pair
   is checked as an exact substring. Then the host proteome (deduplicated, IDs `<host-prefix>_<hash>`; entries
   identical to a microbial protein of the database are left out and listed) and cRAP (unchanged).

MMseqs2: `protdb_mmseqs` in `imp3.yaml` (else `contigtax_mmseqs`, else `mmseqs` on the PATH). Release 19 finds more
contained fragments than 18 (Expobiome, 3 samples: cohort 36,403 vs 33,885 folded, all but one of release 18's
included); the version is recorded in the log and in `protdb.databases.tsv`.

## Protein families

Optional MMseqs2 clusters of all distinct proteins of the project (`proteins.nr.faa.gz`), one table per identity.
Settings in `imp3.yaml` (or the options of the same name for one run); the log records the settings used, the
MMseqs2 version and the number of families:

| `imp3.yaml` | option | MMseqs2 | default |
|---|---|---|---|
| `protdb_families` | `--families` | `--min-seq-id`, one or more identities, e.g. `0.9` or `0.95,0.5` | none (no families) |
| `protdb_families_cov` | `--families-cov` | `-c` | 0.8 |
| `protdb_families_cov_mode` | `--families-cov-mode` | `--cov-mode`: 0 both sequences covered (fragments and smORFs stay in families of their own), 1 the member covered (fragments join the family of their full-length protein) | 0 |
| `protdb_families_mode` | `--families-mode` | `easy-linclust` / `easy-cluster`; auto = linclust from identity 0.9 on | auto |
| `protdb_families_args` | `--families-args` | further options, e.g. `--linclust-version 1` (MMseqs2 ≥ 19: clustering of release 18) | – |

Expobiome, 3 samples, 1,395,450 proteins, MMseqs2 19: cov-mode 0 gave 1,218,446 families at 0.95 and 743,544 at 0.5;
cov-mode 1 gave 1,040,712 at 0.9 and 570,158 at 0.5 (2–4 min each on 8 cores).

## Outputs (`<project>/protdb`)

| file | content |
|---|---|
| `dbs/sample/<sample>.faa.gz`, `dbs/group/<name>.faa.gz`, `dbs/cohort/cohort.faa.gz` | search databases (header: length, samples, smORF and evidence) |
| `dbs/<scope>/<name>.folded.tsv.gz` | fragment, container of the folded proteins |
| `dbs/<scope>/<name>.host_identical.tsv.gz` | host proteins left out as identical to a microbial protein |
| `proteins.nr.faa.gz` | all distinct proteins of the project |
| `proteins.annotation.tsv.gz` | per protein: length, samples, copies, sources (cds, smorf_imp3, smorf_new), complete, smORF evidence and GMSC, product, gene, lineage, Mantis terms (kegg_ko, pfam, cog, enzyme_ec, go, tigrfam, cazy, tcdb, arcog, eggnog, kegg_module, kegg_pathway, kegg_reaction), alternatives |
| `proteins.members.tsv.gz` | every copy: id, sample, protein (Bakta locus tag), source, contig, start, end, strand, length, complete |
| `protdb.samples.tsv`, `protdb.databases.tsv` | per sample and per database: counts, folded, host added, seconds, folding method and MMseqs2 version |
| `protein_families_<identity>.tsv.gz` | with `--families`: MMseqs2 clusters of all distinct proteins (family = representative, protein); settings above |
| `parts/<sample>/` | collected sample (reused by later runs) |

A search result maps back to samples, contigs and genes through `proteins.members.tsv.gz`, and to the annotation
through `proteins.annotation.tsv.gz`, by the protein ID.

Example (Expobiome, 3 samples, 16 cores, about 7 min): 1,477,282 proteins -> 1,395,450 distinct; cohort database
1,359,036 proteins after folding (+125 cRAP, + 184,101 human proteins with `--host human`).
