# Mantis terms per MAG of this run's own binning: the per-contig count tables of the Analysis step summed over the
# contigs of each final bin (the same step the remap module does for the MAGs of another run, workflow/scripts/
# remap_bins.py). Needs analysis + binning in steps and the Mantis annotation.
#   Analysis/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv   bin, term, count ('unbinned' too)


def bin_functions_tables(wildcards):
    """one per omic and Mantis database, from the databases the annotation produced (checkpoint makegff_mantis)"""
    checkpoints.makegff_mantis.get(**wildcards).output[0]
    return expand("Analysis/annotation/per_bin_counts/{type}.mantis.{mdb}.per_bin.counts.tsv", type=TYPES,
                  mdb=glob_wildcards("Analysis/annotation/intermediary/mantis/ref_gff/consensus_annotation.mantis.{i}.gff").i)


rule bin_functions:
    wildcard_constraints:
        type = "mg|mt",
        mdb = "[A-Za-z0-9_-]+"
    input:
        counts = "Analysis/annotation/per_contig_counts/{type}.mantis.{mdb}.per_contig.counts.tsv",
        bins = "Binning/MetaWrap/bins.contigs"
    output:
        "Analysis/annotation/per_bin_counts/{type}.mantis.{mdb}.per_bin.counts.tsv"
    params:
        script = os.path.join(SRCDIR, "remap_bins.py")
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        1
    log:
        "logs/binning/bin_functions.{type}.{mdb}.log"
    message:
        "bin_functions: {wildcards.type} Mantis {wildcards.mdb} per MAG."
    shell:
        "python {params.script} functions --counts {input.counts} --bins {input.bins} --out {output} > {log} 2>&1"
