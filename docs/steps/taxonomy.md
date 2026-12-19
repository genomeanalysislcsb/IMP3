# Taxonomy

The community composition is profiled from the reads (Kraken2 + Bracken, mOTUs), the contigs are classified, and the
MAGs get a GTDB taxonomy (see [Binning](binning.md)). Output: `Analysis/taxonomy/`.

| method | input | output |
|---|---|---|
| [Kraken2](https://github.com/DerrickWood/kraken2) | preprocessed reads of each omic (pairs and singletons; reports combined) | `kraken/{omic}.kraken.report`, `…unfiltered.report` |
| [Bracken](https://github.com/jenniferlu717/Bracken) | Kraken2 reports, per rank (`bracken.levels`, default domain … species) | `bracken/{omic}/{rank}.bracken` |
| Kraken2 on contigs | the assembly; per-contig taxonomic entropy | `kraken/mgmt.kraken.contig.*` |
| [MMseqs2](https://github.com/soedinglab/MMseqs2) taxonomy on contigs (`imp3 contigtax`, after the run) | the assembly; ORFs against GTDB proteins, LCA per contig | `mmseqs2/{ass}.mmseqs2.contig.*` |
| [mOTUs](https://github.com/motu-tool/mOTUs) | preprocessed reads | `mOTUs/{omic}.mOTU.{counts,rel_abun}.tsv` |
| mOTU links | marker genes on the contigs (fetchMG) linked to mOTUs | `mOTU_links/` |

Kraken2 settings: `kraken.krakendb`, `kraken.confidence` (default 0.501), `kraken.min_hit_groups` (3). The database
decides the names (NCBI or GTDB): see [Databases](../databases.md#choosing-the-kraken2-database). An experimental
dual-database mode classifies against a GTDB and an NCBI nt database in one run.

By default Kraken2 loads its database into memory: the threads are sized from the database size and the
big-memory specs (`cluster_specs`), and on ULHPC the rules go to iris bigmem (`profiles/slurm/cluster.ulhpc.yaml`).
With `kraken.memory_mapping: true` it runs with `--memory-mapping` (the database is read through the page cache)
on a whole regular node instead. That only pays off when the database fits into a regular node's memory, where it
stays cached for the following Kraken2 jobs; a larger one (core_nt, ~280 GB, vs ~210 GB per aion node) is re-read
from disk again and again. On ULHPC, also remove the iris bigmem entries of the Kraken2 rules from the project's
`profile/cluster.yaml`.

## Contig taxonomy with MMseqs2

Kraken2 classifies a contig from its exact k-mer matches. MMseqs2's taxonomy workflow
([Mirdita et al., *Bioinformatics* 2021](https://doi.org/10.1093/bioinformatics/btab184)) translates the contig's
ORFs, searches them against a protein database with taxonomy (GTDB by default), gives every ORF a 2bLCA assignment
and the contig the taxon most of its ORFs agree on. Protein searches tolerate the divergence of genomes that are not
in the database, so more contigs and more base pairs get a taxon than with k-mers, at a much higher compute cost.

It is part of the taxonomy step of every run with an assembly (rule `contig_taxonomy_mmseqs2`), with the settings
`contig_taxonomy` in the sample config:

```yaml
contig_taxonomy:
  run: true                     # false: no contig taxonomy in the run
  db: "mmseqs2/gtdb/SeqDB"      # relative to db_path (or absolute): SeqDB, SeqDB_taxonomy, SeqDB_mapping
  threads: 64
  split_memory_limit: ""        # MMseqs2 --split-memory-limit; empty: 80 % of the job's memory
  extra: ""                     # further options for 'mmseqs taxonomy'
```

A config without the `contig_taxonomy` section leaves it out (so a running project gets no new jobs); the configs
written by this version have `run: true`. Finished samples get it with
`imp3 run -p <project> --target status/contig_taxonomy.done`
([single targets on finished samples](../portable.md#single-targets-on-finished-samples---target)).

Runs from before this version, and samples of other IMP3 versions, use the same script as a separate command, one
job per sample:

```bash
imp3 contigtax -p <project> [--samples S1,S2] [--threads 64] [--db <SeqDB>] [--dry-run] [--force]
```

Both write the same files and the same marker, and both skip samples that already have `status/contig_taxonomy.done`.
MMseqs2 is not bitwise reproducible: with another thread count or memory limit the row order changes and a few
contigs get another LCA (BHC01, 64 against 128 threads: 158 of 372,341 contigs, 0.04 %; classified contigs 95.9 % in
both).

With `executor: slurm` the jobs of `imp3 contigtax` are submitted in `parallel_samples` chains (like
`imp3 run --submit`), logs `imp_run_logs/contigtax_<sample>_<job>.log`; `status/contig_taxonomy.done` marks a
finished sample. The script,
`workflow/scripts/taxonomy/mmseqs2_contigs.py`, needs only Python 3 and `mmseqs`, and runs `mmseqs createdb`,
`taxonomy --tax-lineage 1`, `createtsv` and `taxonomyreport` (the steps of `easy-taxonomy`) on the sample's assembly
(`mgmt`, else `mg`, else `mt`).

| file in `Analysis/taxonomy/mmseqs2/` | content |
|---|---|
| `{ass}.mmseqs2.contig.taxonomy.tsv.gz` | every contig: length, taxid, rank, name, domain … species, ORFs (fragments), ORFs with a hit (assigned), ORFs agreeing with the contig's taxon, support; unclassified contigs taxid 0 |
| `{ass}.mmseqs2.contig.lca.tsv.gz` | MMseqs2's result as written (`createtsv`) |
| `{ass}.mmseqs2.contig.report` | Kraken-style report (counts are contigs) |
| `{ass}.mmseqs2.contig.krona.html` | Krona view |
| `{ass}.mmseqs2.contig.stats.tsv` | contigs and bp classified, overall and per rank |
| `{ass}.mmseqs2.provenance.json` | MMseqs2 version, database files and notes (`SOURCE`), command, assembly, run time |
| `{ass}.mmseqs2.log` | MMseqs2 log |

Settings of `imp3 contigtax` in `imp3.yaml` (the rule in the run uses `contig_taxonomy` in the sample config):

| key | default | |
|---|---|---|
| `contigtax_db` | `<db_path>/mmseqs2/gtdb/SeqDB`, else `<db_path>/../mmseqs2/gtdb/SeqDB` (next to the IMP3 database folder, shared with other tools) | database with taxonomy (`SeqDB`, `SeqDB_taxonomy`, `SeqDB_mapping`) |
| `contigtax_mmseqs` | IMP_mmseqs2 environment, else PATH | path to `mmseqs` |
| `contigtax_threads` | 64 | threads per sample |
| `contigtax_mem_gb` | cluster default per core | memory per sample (`--mem`) |
| `contigtax_time` | `24:00:00` | time limit per sample |
| `contigtax_split_memory_limit` | 80 % of the Slurm job's memory | MMseqs2 `--split-memory-limit`; MMseqs2 sizes its search from the node's memory, not the job's, so without it a job can run out of memory |
| `contigtax_tmp` | output folder | root of the temporary folder (removed at the end) |
| `contigtax_args` | – | extra options for `mmseqs taxonomy` (e.g. `--lca-mode 3`, `-s 2`) |
| `contigtax_sbatch` | – | extra sbatch options |

Run time and memory, BHC01 (co-assembly of 347,000 contigs, 463 Mb, against GTDB): 64 threads with the default
memory per core on aion (109 GB) took 4 h 09 min (155 CPU-hours, 58 % of the reserved core time) and classified
96.3 % of the contigs (98.6 % of the bp; Kraken2 on the same contigs: 30.9 % / 38.7 %). More threads shorten the run
less than they add to the core-hours, and a 128-core job needs a whole node; 64 is the default.

The `mmseqs` program comes from `workflow/envs/IMP_mmseqs2.yaml` (the rule in the run uses that environment; it
also holds the Python for the script). Where Snakemake cannot create an environment (newer mamba versions refuse the
empty folder Snakemake prepares: "Non-conda folder exists at prefix"), build it once by hand at the prefix the run
names, with `micromamba create -y -p <prefix> -f workflow/envs/IMP_mmseqs2.yaml && touch <prefix>/env_setup_done`.
For `imp3 contigtax` the same environment under the IMP3 `conda_prefix` (its error message prints the command), or
`contigtax_mmseqs`. The database: `mmseqs databases
GTDB <db>/mmseqs2/gtdb/SeqDB <tmp>`, or the installer (`mmseqs2: gtdb: database: GTDB` in `config.install.yaml`),
which also writes `SOURCE` with the date and MMseqs2 version (the GTDB release is the one current at download; note
it there, it is copied into every provenance file). Kraken2 (`kraken.krakendb`), GTDB-Tk and this database each have
their own GTDB release: compare their names only with the releases in mind.
