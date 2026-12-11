# Binning

Contigs are grouped into metagenome-assembled genomes (MAGs) by several binners; the bins are combined and refined,
checked for completeness and contamination, and classified. Output: `Binning/`, `Stats/all_bin_stats.tsv`.

```mermaid
flowchart LR
  a[(assembly)] -. binning.mge: genomad .-> mge[geNomad + CheckV] --> mb[(virus / plasmid bins)]
  mge -. without MGE contigs .-> c
  a --> c[(contigs + metaG/metaT coverage)]
  c --> b1[CONCOCT] & b2[MetaBAT 2] & b3[MetaDecoder] & b4[SemiBin] & b5[COMEBin] & b6[binny]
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

## Mobile genetic elements as bins of their own (`binning.mge: genomad`)

With `binning.mge: genomad` (default `none`), virus and plasmid contigs are taken out before the binners run, so they
neither end up in MAGs nor inflate MAG contamination:

1. [geNomad](https://github.com/apcamargo/genomad) (`genomad end-to-end`, `binning.genomad.splits`, optional
   `--conservative`) calls virus and plasmid contigs and proviruses inside host contigs on the assembly.
2. [CheckV](https://bitbucket.org/berkeleylab/checkv) rates the virus sequences (quality, MIUViG quality,
   completeness, contamination; `binning.checkv.run`).
3. Every whole virus or plasmid contig of at least `binning.genomad.min_length` (1,000 nt) becomes a bin of its own
   (`virus.N`, `plasmid.N`); a contig called both goes to the class with the higher geNomad score (`also_called`).
   The binners, including binny, then read `Binning/input/<ass>.binning.fa` and
   `Binning/input/<ass>.binning.contig_depth.txt` without them. The BAM-based binners (MetaDecoder, SemiBin,
   COMEBin) keep the full read mapping and only use the coverage of the contigs in their assembly. DAS Tool and the
   annotation still use the whole assembly.
4. Proviruses stay in their host contig (they are part of a bacterial genome) and are listed per MAG after MetaWrap.

Output in `Binning/MGE/`: `mge_contigs.tsv` (contig, bin, type, geNomad scores, topology, hallmarks, taxonomy,
conjugation and AMR genes, CheckV quality), `virus.fa`, `plasmid.fa`, `proviruses.tsv`, `mag_proviruses.tsv`
(provirus → MAG or `unbinned`) and the raw `genomad/` and `checkv/` results; `Binning/all_bins.contigs.tsv` lists
MAG and MGE bins together (contig, bin, type `MAG` / `virus` / `plasmid`); `Stats/mge_bins.tsv` counts them.
`Binning/MetaWrap/bins.contigs` is unchanged and lists the MAGs only. The databases come from the installer
(`mge` in `config.install.yaml`, see [Databases](../databases.md)). Needs metaG data: a metaT-only run bins the whole
assembly. Eukaryotic contigs are planned the same way (see `TODO.md`).
