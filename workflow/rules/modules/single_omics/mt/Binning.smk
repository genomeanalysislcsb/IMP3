# include rules for the Binning part of the workflow

# DAStool
include:
    '../../../Binning/DAStool/dastool.smk'

# MetaWrap
include:
    '../../../Binning/MetaWrap/metawrap.smk'

mw_min_comp = config['binning']['MetaWrap']['min_completeness']
mw_max_cont = config['binning']['MetaWrap']['max_contamination']
inputs_binning = ["Binning/DASTool/selected_DASTool_summary.txt",  # "Binning/DASTool.tar.gz",
                  "Binning/MetaWrap/bins.stats"]

## MetaBAT
if "MetaBAT" in BIN_STEPS:
    inputs_binning.append("Binning/MetaBAT/contig2bin.tsv")
    # inputs_binning.append("Binning/MetaBAT.tar.gz")
    include:
        '../../../Binning/MetaBAT/metabat.mt.smk'


## GRiD isn't run, but it contains a rule used by GTDBtk
# include:
#     '../../../Binning/GRiD/grid_dynamic.smk'

# if not 'taxonomy' in IMP_STEPS:
#     inputs_binning.append("Binning/per_bin_results.tar.gz")

## tar annotation
# if 'analysis' in IMP_STEPS:
#     inputs_binning.append("Analysis/annotation/intermediary.tar.gz")

## Mantis terms per MAG (needs the Analysis step's per-contig counts)
if "analysis" in IMP_STEPS and config["annotation"] == "mantis":
    include:
        '../../../Binning/bin_functions.smk'
    inputs_binning.append(bin_functions_tables)

## master command
rule BINNING:
    input:
        inputs_binning
    output:
        touch('status/binning.done')
