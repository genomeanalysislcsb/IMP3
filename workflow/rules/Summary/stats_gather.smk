import math

localrules: ALL_stats

gathered = [report("Stats/all_stats.tsv",category="Stats")]
            
if "binning" in IMP_STEPS:
    gathered.append(report("Stats/all_bin_stats.tsv",category="Binning"))

import os
import math

bracken_levels_cfg = config['bracken']['levels'].split()

def check_step(step):
    return step in IMP_STEPS


HAS_ASM = check_step("assembly") or bool(CONTIGS)

# Define helper functions for conditional inputs
def get_annotation_files(wildcards):
    ann = config["annotation"]
    files = []
    if ann == "mantis":
        checkpoint_output = checkpoints.makegff_mantis.get(**wildcards).output[0]
        refs = glob_wildcards('Analysis/annotation/intermediary/mantis/ref_gff/consensus_annotation.mantis.{i}.gff').i
        for t in TYPES:
            files += expand("Analysis/annotation/{type}.mantis.{ref}.counts.tsv", type=TYPES, ref=refs)
            files += expand("Analysis/annotation/{type}.mantis.{ref}.counts.tsv.summary", type=TYPES, ref=refs)
    return files

def get_binning_contigs(wildcards):
    checkpoint_output = checkpoints.getBins.get(**wildcards).output[0]
    return expand("Binning/MetaWrap/bins/{bin}/contigs.bed", bin=glob_wildcards('Binning/MetaWrap/bins/{i}/contigs.fasta').i) + ["Binning/MetaWrap/bins.contigs"]

rule gather_stats:
    input:
        # Control Files
        wf_control="status/workflow.done",
        prep_control=lambda wildcards: "status/preprocessing.analysed" if not check_step("preprocessing") else [],
        cont_control=lambda wildcards: "status/assembly.analysed" if CONTIGS else [],
        
        # Statistics and Reports
        stats_files = expand("Stats/{type}/{type}.read_stats.tsv", type=TYPES),
        krak_reps = expand("Analysis/taxonomy/kraken/{type}.kraken.report", type=TYPES) if check_step("taxonomy") else [],
        bracken = expand("Analysis/taxonomy/bracken/{type}/{level}.bracken", type=TYPES, level=bracken_levels_cfg) if check_step("taxonomy") and MG else [],
        motus_counts = expand("Analysis/taxonomy/mOTUs/{type}.mOTU.counts.tsv", type=TYPES) if check_step("taxonomy") else [],
        
        # Annotation Files
        annotation_files = get_annotation_files if check_step("analysis") else [],

        # Assembly Stats
        # runs without an assembly of their own (e.g. preprocessing taxonomy remap) have no assembly / gene stats
        assembly_contig_flagstat = expand("Stats/{type}/{ass}.assembly.contig_flagstat.txt", type=TYPES, ass=ASS) if HAS_ASM else [],
        assembly_length = expand("Stats/{ass}/{ass}.assembly.length.txt", ass=ASS) if HAS_ASM else [],
        assembly_gc_content = expand("Stats/{ass}/{ass}.assembly.gc_content.txt", ass=ASS) if HAS_ASM else [],
        assembly_contig_depth = expand("Stats/{type}/{ass}.assembly.contig_depth.txt", type=TYPES, ass=ASS) if HAS_ASM else [],
        assembly_breadth_thresholds = expand("Stats/{type}/{ass}.assembly.thresholds.bed.gz", type=TYPES, ass=ASS) if HAS_ASM else [],
        
        # Kraken Assembly Parsed
        kraken_assembly_parsed = expand("Analysis/taxonomy/kraken/{ass}.kraken.contig.unfiltered.report", ass=ASS) if HAS_ASM and check_step("taxonomy") else [],
        
        # Annotation GFF Files
        gene_gff_mantis = "Analysis/annotation/annotation_CDS_RNA_hmms.gff" if check_step("analysis") else [],
        gene_gff_filt = "Analysis/annotation/bakta/annotation.filt.gff" if check_step("analysis") else [],
        
        # Gene Length and Depth
        gene_length = expand("Stats/{type}/{type}.gene.len", type=TYPES) if check_step("analysis") else [],
        gene_depth = expand("Stats/{type}/{type}.gene_depth.avg", type=TYPES) if check_step("analysis") else [],
        
        # Binning Stats
        binning_stats = expand("Stats/{ass}/{ass}.bins.tsv", ass=ASS) if 'binning' in IMP_STEPS else [],
        binning_contigs = get_binning_contigs if 'binning' in IMP_STEPS else [],
        
        # mOTU Links
        mOTU_links = "Analysis/taxonomy/mOTU_links/bestPresentHitPhylogeny.tsv" if check_step("taxonomy") and check_step("analysis") else []
    output:
        gathered = "Stats/all_stats.tsv",
        gathered_bins = "Stats/all_bin_stats.tsv" if 'binning' in IMP_STEPS else [],
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    params:
        steps = IMP_STEPS,
        ass = ASS,
        types = TYPES,
        ann = config["annotation"],
        hmmer_dbs = "",                     # HMMER annotation was removed (Mantis only)
        mantis_dir = "Analysis/annotation/" if config["annotation"] == "mantis" else ""
    log:
        "logs/misc/gather_stats.log"
    message:
        "gather_stats: Summarizing stats."
    threads:
        # Ensure at least 5gb of mem
        max(int(math.ceil(5 / (int(MAIN_MEMCORE[:-1]) * to_gb_dict[config['cluster_specs']["mem_unit"]]))), 1)
    conda:
        os.path.join(ENVDIR, "IMP_annotation.yaml")
    shadow: "copy-minimal"
    script:
        SRCDIR + "/summarize_all_stats.py"
         
rule ALL_stats:
    input:
        gathered
    output:
        touch("status/stats.done")

