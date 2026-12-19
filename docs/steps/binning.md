# Binning

Contigs are grouped into metagenome-assembled genomes (MAGs) by several binners; the bins are combined and refined,
checked for completeness and contamination, and classified. Output: `Binning/`, `Stats/all_bin_stats.tsv`.

```mermaid
flowchart LR
  c[(contigs + metaG/metaT coverage)] --> b1[CONCOCT] & b2[MetaBAT 2] & b3[MetaDecoder] & b4[SemiBin] & b5[COMEBin] & b6[binny]
  b1 & b2 & b3 & b4 & b5 & b6 & b7 --> das[DAS Tool]
  b1 & b2 & b3 & b4 & b5 & b6 & b7 --> mw[MetaWrap bin refinement<br/>CheckM2]
  das --> mw
  mw --> fin[(final bins)] --> gt[GTDB-Tk]
```

1. **Binners**: the binners in `binning.binners` run on the contigs above their length cut-off, using metaG and
   metaT coverage: [CONCOCT](https://github.com/BinPro/CONCOCT), [MetaBAT 2](https://bitbucket.org/berkeleylab/metabat),
   [MetaDecoder](https://github.com/liu-congcong/MetaDecoder), [SemiBin](https://github.com/BigDataBiology/SemiBin),
   [COMEBin](https://github.com/ziyewang/COMEBin) and [binny](https://github.com/a-h-b/binny). Each writes `Binning/<binner>/contig2bin.tsv`.
2. **Combination and refinement**: [DAS Tool](https://github.com/cmks/DAS_Tool) selects a non-redundant set from all
   binners; [MetaWrap](https://github.com/bxlab/metaWRAP)'s bin refinement, with
   [CheckM2](https://github.com/chklovski/CheckM2) quality estimates, produces the final bins
   (`binning.MetaWrap.min_completeness` 60 %, `max_contamination` 10 %).
3. **Taxonomy**: [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) classifies the final bins.

The final bins are in `Binning/MetaWrap/` (`bins/`, `bins.contigs` = contig → bin), all per-bin results in
`Binning/per_bin_results.tar.gz`, and one table of all bins (completeness, contamination, N50, size, GC, GTDB
classification, closest reference) in `Stats/all_bin_stats.tsv` and `Stats/mgmt/mgmt.bins.tsv`.

With the analysis step and the Mantis annotation, the reads per MAG and Mantis term are summed from the per-contig
count tables (rule `bin_functions`): `Analysis/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv`
(bin, term, count; contigs in no bin as `unbinned`) — the same tables the [remap step](remap.md) writes for the MAGs
of another run.

!!! note "Planned: mobile genetic elements as bins of their own"
    Virus and plasmid contigs (geNomad, CheckV) will be taken out of the binners' input and reported as bins of their
    own (type `virus` / `plasmid`), proviruses flagged inside their MAG; eukaryotic contigs later the same way.
    Branch `mge-binning`; see `TODO.md`.
