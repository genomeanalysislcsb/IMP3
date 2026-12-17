# include rules for the Taxonomy part of the workflow

include:
    "../../../Taxonomy/mOTUlink.smk"

if len(MG) == 2:
    include:
        "../../../Taxonomy/kraken_reads.smk"
    include:
        "../../../Taxonomy/mOTUs.smk"
else:
    include:
        "../../../Taxonomy/kraken_reads_SE.smk"
    include:
        "../../../Taxonomy/mOTUs_SE.smk"
include:
    "../../../Taxonomy/kraken_contigs.smk"
include:
    "../../../Taxonomy/gtdbtk_bins.smk"
if "assembly" in IMP_STEPS or CONTIGS:
    include:
        "../../../Taxonomy/mmseqs2_contigs.smk"
# master command
if MG or MT:
    # Since we now combine both reports we need to track only the report here
    tax_ctrl = expand("Analysis/taxonomy/kraken/{type}.kraken.{outfile}",type=TYPES,outfile="report")
    tax_ctrl.append(expand("status/{type}.bracken.done",type=TYPES)),
    tax_ctrl.append(expand("Analysis/taxonomy/mOTUs/{type}.mOTU.{out_type}.tsv", type=TYPES, out_type=["counts", "rel_abun"]))
if "assembly" in IMP_STEPS:
    tax_ctrl.append("Analysis/taxonomy/kraken/%s.kraken.contig.output.gz" % ASS)
    if "analysis" in IMP_STEPS:
        tax_ctrl.append("Analysis/taxonomy/mOTU_links/bestPresentHitPhylogeny.tsv")
if CONTIGS:
    tax_ctrl = ["Analysis/taxonomy/kraken/%s.kraken.contig.output.gz" % ASS]
    if MG or MT:
        tax_ctrl.append(expand("Analysis/taxonomy/kraken/{type}.kraken.{outfile}",type=TYPES,outfile=["output.gz","report"]))
        if "analysis" in IMP_STEPS:
            tax_ctrl.append("Analysis/taxonomy/mOTU_links/bestPresentHitPhylogeny.tsv")
if ("assembly" in IMP_STEPS or CONTIGS) and CONTIGTAX_RUN:
    tax_ctrl.append("status/contig_taxonomy.done")
if "binning" in IMP_STEPS:
    tax_ctrl.append("status/taxonomy_GTDBtk.done")

rule TAXONOMY:
    input:
        tax_ctrl
    output:
        touch('status/taxonomy.done')
