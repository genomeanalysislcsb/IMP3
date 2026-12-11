# include rules for the Binning part of the workflow

# DAStool
include:
    '../../../Binning/DAStool/dastool.smk'

# MetaWrap
include:
    '../../../Binning/MetaWrap/metawrap.smk'

mw_min_comp = config['binning']['MetaWrap']['min_completeness']
mw_max_cont = config['binning']['MetaWrap']['max_contamination']
inputs_binning = ["status/binning_GTDBtk.done","Binning/MetaWrap/bins.stats"]

## Mobile genetic elements (binning: mge): virus and plasmid contigs as bins of their own, before the binners
if BIN_MGE != 'none':
    include:
        '../../../Binning/MGE/mge.smk'
    inputs_binning += ["Binning/all_bins.contigs.tsv", "Stats/mge_bins.tsv"]

## CONCOCT
if "CONCOCT" in BIN_STEPS:
    inputs_binning.append("Binning/CONCOCT/contig2bin.tsv")
    include:
        '../../../Binning/CONCOCT/concoct.smk'

## binny
if "binny" in BIN_STEPS:
    inputs_binning.append("Binning/binny/contig2bin.tsv")
    include:
        '../../../Binning/binny/binny_subworkflow.smk'

## MetaBAT
if "MetaBAT" in BIN_STEPS:
    inputs_binning.append("Binning/MetaBAT/contig2bin.tsv")
    include:
        '../../../Binning/MetaBAT/metabat.smk'

## MetaDecoder
if "MetaDecoder" in BIN_STEPS:
    inputs_binning.append("Binning/MetaDecoder/contig2bin.tsv")
    include:
        '../../../Binning/MetaDecoder/metadecoder.smk'
## SemiBin
if "SemiBin" in BIN_STEPS:
    inputs_binning.append("Binning/SemiBin/contig2bin.tsv")
    include:
        '../../../Binning/SemiBin/semibin.smk'
## COMEBin
if "COMEBin" in BIN_STEPS:
    inputs_binning.append("Binning/COMEBin/contig2bin.tsv")
    include:
        '../../../Binning/COMEBin/comebin.smk'

## GRiD
# include:
#     '../../../Binning/GRiD/grid_dynamic.smk'

## master command
rule BINNING:
    input:
        inputs_binning
    output:
        touch('status/binning.done')
