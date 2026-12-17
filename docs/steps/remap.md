# Remapping to another run

A study can sequence further fractions of the same samples, e.g. the extracellular DNA and RNA next to the
intracellular material of the main runs. With `remap` in `steps`, a run maps its preprocessed reads to the assembly
of another IMP3 run of the same sample and counts them on that run's annotation and MAGs, with the same featureCounts
settings as the main workflow. The fraction is then directly comparable with the other run's own reads, gene by gene,
term by term and MAG by MAG.

```yaml
steps: "preprocessing remap"            # e.g. an extracellular metaT library, reads only
remap:
  assembly_dir: /path/IMP/intra_MGMT/S01
  stranding:
    mt: auto
```

A fraction can also get a full run of its own (`steps: "preprocessing assembly analysis taxonomy binning remap"`):
its own assembly and MAGs, plus the remapping.

Further runs to map to (`remap: targets`) each get the same outputs in `remapping_<name>/`; keys not given are
taken from `remap:`. Example: the extracellular metaT on the intracellular co-assembly and on the extracellular metaG
assembly of the same sample, both counted on the annotation and MAGs those runs already have:

```yaml
remap:
  assembly_dir: /path/IMP/intra_MGMT/S01        # -> remapping/
  targets:
    mgext:
      assembly_dir: /path/IMP/ext_MG/S01        # -> remapping_mgext/
```

Finished runs get a new target alone with `imp3 run -p <project> --target status/remapping_mgext.done`
([single targets on finished samples](../portable.md#single-targets-on-finished-samples---target)): only the remap
rules run, the existing `remapping/` and the preprocessing stay as they are.

`<folder>/Stats/remap_stats.tsv` per target: reads, mapped reads and fraction, reads per feature and per Mantis
database (from the count tables; featureCounts' `.summary` files are not kept), MAGs with reads and the share in MAGs
when the target has MAGs.

| step | output |
|---|---|
| bwa-mem2 index of the other run's assembly (`remap.assembly`) | `remapping/Assembly/remap.assembly.fa.*` |
| mapping (pairs and singletons, or single-end reads) | `remapping/Assembly/<omic>.reads.sorted.bam`, `remapping/Stats/<omic>/<omic>.flagstat.txt` |
| reads and depth per contig (`samtools coverage`) | `remapping/Stats/<omic>/<omic>.contig_coverage.tsv` |
| strand of the library (`stranding: auto`: `-s 1` vs `-s 2` on the CDS, ≥ 3× decides, else 0) | `remapping/Stats/<omic>/<omic>.strandedness.json` |
| genes (`ID`, `Name` × CDS, rRNA, tRNA, ncRNA, CRISPR, …) | `remapping/annotation/<omic>.<ID\|Name>.<feature>_counts.tsv` |
| Mantis terms per database | `remapping/annotation/<omic>.mantis.<db>.counts.tsv` |
| the same per contig | `remapping/annotation/per_contig_counts/` |
| reads per MAG (`remap.bins`) | `remapping/Stats/<omic>/<omic>.bin_abundance.tsv` (contigs, length, reads, share, mean depth; `unbinned`) |
| Mantis terms per MAG | `remapping/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv` (bin, term, count) |

The term counts use the other run's merged annotation `annotation_CDS_RNA_hmms.gff`, split into one line per gene
and term as in the main workflow (Pfam names turned into accessions, KEGG pathways once as `koNNNNN`). featureCounts counts multi-mapping and overlapping reads fractionally (`-O --fraction -M
--fraction`), paired reads with `-p`, as in the main workflow. imp-explorer reads the counts with
`imp-explorer fraction --imp-root <folder of the fraction runs> --suffix ext` (omics `<omic>_ext_remap`).
