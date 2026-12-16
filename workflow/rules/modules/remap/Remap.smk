# Remapping (steps: ... remap): the preprocessed reads of this run (e.g. an extracellular fraction) are mapped to the
# assembly of another IMP3 run of the same sample and counted on its annotation and its MAGs, with the counting rules
# of the main workflow. Targets:
#   remap: assembly_dir ...                  -> remapping/          (e.g. the intracellular MG/MT co-assembly)
#   remap: targets: <name>: assembly_dir ... -> remapping_<name>/   (further runs, e.g. MT-Ext on the MG-Ext assembly;
#                                                                     keys not given are taken from remap:)
# Outputs of each target folder <R>:
#   <R>/Assembly/<omic>.reads.sorted.bam                         reads on the other run's assembly (bwa-mem2)
#   <R>/Stats/<omic>/<omic>.{flagstat.txt,contig_coverage.tsv,strandedness.json,bin_abundance.tsv}
#   <R>/annotation/<omic>.{ID,Name}.<feature>_counts.tsv         genes (as Analysis/annotation)
#   <R>/annotation/<omic>.mantis.<db>.counts.tsv                 terms of the merged annotation per database
#   <R>/annotation/per_contig_counts/...                         the same per contig
#   <R>/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv   Mantis terms per MAG
#   <R>/Stats/remap_stats.tsv                                    summary (type, step, number), like Stats/all_stats.tsv
#   status/remapping_<name>.done for further targets; status/remap.done when all targets are done
import glob as _glob

REMAP = config.get("remap", {}) or {}
REMAP_DEFAULT_DBS = ("eggnog cazy enzyme_ec cog arcog go is_essential_gene kegg_brite kegg_ko kegg_module kegg_pathway "
                     "kegg_reaction pfam tcdb tigrfam")
REMAP_FEATURES = ["CRISPR", "CDS", "crispr-repeat", "crispr-spacer", "ncRNA", "oriC", "oriT", "regulatory_region",
                  "rRNA", "tmRNA", "tRNA"]


def _remap_target(rdir, cfg):
    """paths of one remap target (keys missing in cfg are taken from remap:)"""
    get = lambda k, d=None: cfg.get(k, REMAP.get(k, d))
    adir = str(get("assembly_dir", "") or "").replace("__SAMPLE__", SAMPLE)
    base = os.path.abspath(os.path.expandvars(adir))
    if not adir or not os.path.isdir(base):
        raise Exception("remap (%s) needs assembly_dir, the output folder of the IMP3 run to map to (%s)" % (rdir, base))

    def find(key, default, required=True):
        rel = str(get(key, default))
        for cand in [rel, rel[:-3] if rel.endswith(".gz") else rel + ".gz"]:
            hits = sorted(_glob.glob(os.path.join(base, cand)))
            if hits:
                return hits[0]
        if required:
            raise Exception("remap (%s): %s not found in %s (key %s)" % (rdir, rel, base, key))
        return None

    return {"dir": base,
            "assembly": find("assembly", "Assembly/*.assembly.merged.fa.gz"),
            "gff": find("gff", "Analysis/annotation/annotation_CDS_RNA_hmms.gff.gz"),
            "bins": find("bins", "Binning/MetaWrap/bins.contigs.gz", required=False),
            "mantis_dbs": str(get("mantis_dbs", REMAP_DEFAULT_DBS)).split(),
            "stranding": get("stranding") or {}}


REMAP_TARGETS = {"remapping": _remap_target("remapping", {})}
for _name, _cfg in ((REMAP.get("targets") or {}).items()):
    if not re.match(r"^[A-Za-z0-9]+$", str(_name)):
        raise Exception("remap: targets: names are letters and digits only (%s)" % _name)
    REMAP_TARGETS["remapping_%s" % _name] = _remap_target("remapping_%s" % _name, _cfg or {})
REMAP_RDIRS = "|".join(re.escape(r) for r in REMAP_TARGETS)
# the first target as before (scripts and other rules refer to these)
REMAP_DIR = REMAP_TARGETS["remapping"]["dir"]
REMAP_ASSEMBLY = REMAP_TARGETS["remapping"]["assembly"]
REMAP_GFF = REMAP_TARGETS["remapping"]["gff"]
REMAP_BINS = REMAP_TARGETS["remapping"]["bins"]
REMAP_MANTIS_DBS = REMAP_TARGETS["remapping"]["mantis_dbs"]

wildcard_constraints:
    rdir = REMAP_RDIRS


def RT(wildcards):
    return REMAP_TARGETS[wildcards.rdir]


def remap_paired(wildcards):
    return (wildcards.type == "mg" and len(MG) >= 2) or (wildcards.type == "mt" and len(MT) >= 2)


def remap_reads(wildcards):
    reads = ["r1", "r2", "se"] if remap_paired(wildcards) else ["se"]
    return expand("Preprocessing/{type}.{read}.preprocessed.fq.gz", type=wildcards.type, read=reads)


def remap_stranding(wildcards):
    return str(RT(wildcards)["stranding"].get(wildcards.type, config["featureCountsStranding"][wildcards.type])).lower()


def remap_fc_flags(wildcards):
    return "-p --countReadPairs -O --fraction -M --fraction" if remap_paired(wildcards) else "-O --fraction -M --fraction"


def remap_outputs(rdir):
    """all outputs of one target"""
    t, T = REMAP_TARGETS[rdir], TYPES
    out = ["%s/Stats/remap_stats.tsv" % rdir]
    out += expand("{r}/Assembly/{type}.reads.sorted.bam.bai", r=rdir, type=T)
    out += expand("{r}/Stats/{type}/{type}.{f}", r=rdir, type=T, f=["flagstat.txt", "contig_coverage.tsv", "strandedness.json"])
    out += expand("{r}/annotation/{type}.{db}.{feature}_counts.tsv", r=rdir, type=T, db=["ID", "Name"], feature=REMAP_FEATURES)
    out += expand("{r}/annotation/per_contig_counts/{type}.{db}.{feature}_per_contig.counts.tsv", r=rdir, type=T,
                  db=["ID", "Name"], feature=REMAP_FEATURES)
    out += expand("{r}/annotation/{type}.mantis.{mdb}.counts.tsv", r=rdir, type=T, mdb=t["mantis_dbs"])
    out += expand("{r}/annotation/per_contig_counts/{type}.mantis.{mdb}.per_contig.counts.tsv", r=rdir, type=T,
                  mdb=t["mantis_dbs"])
    if t["bins"]:
        out += expand("{r}/Stats/{type}/{type}.bin_abundance.tsv", r=rdir, type=T)
        out += expand("{r}/annotation/per_bin_counts/{type}.mantis.{mdb}.per_bin.counts.tsv", r=rdir, type=T,
                      mdb=t["mantis_dbs"])
    return out


REMAP_PFAM_HMM = (config.get("annotation_terms", {}) or {}).get("pfam_hmm", "") or \
    os.path.join(DBPATH, "mantis", "pfam", "Pfam-A.hmm")


rule remap_split_terms:
    input:
        gff = lambda wildcards: RT(wildcards)["gff"]
    output:
        temp("{rdir}/Assembly/terms/annotation.{mdb}.gff")
    wildcard_constraints:
        mdb = "[A-Za-z0-9_-]+"
    params:
        script = os.path.join(SRCDIR, "split_annotation_terms.py"),
        pfam = ("--pfam-hmm %s" % REMAP_PFAM_HMM if os.path.exists(REMAP_PFAM_HMM) else "") + (" --pfam-metadata %s" % os.path.join(os.path.dirname(REMAP_PFAM_HMM), "metadata.tsv") if os.path.exists(os.path.join(os.path.dirname(REMAP_PFAM_HMM), "metadata.tsv")) else "")
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        1
    log:
        "logs/remap/{rdir}/annotation_terms.{mdb}.log"
    message:
        "remap_split_terms: {wildcards.mdb} terms of the other run's merged annotation ({wildcards.rdir})."
    shell:
        "python {params.script} --gff {input.gff} --db {wildcards.mdb} {params.pfam} --out {output} > {log} 2>&1"


rule remap_index:
    input:
        lambda wildcards: RT(wildcards)["assembly"]
    output:
        expand("{{rdir}}/Assembly/remap.assembly.fa.{ext}", ext=["0123", "amb", "ann", "bwt.2bit.64", "pac"])
    params:
        prefix = "{rdir}/Assembly/remap.assembly.fa"
    resources:
        runtime = SHORT_RUNTIME,
        mem_mb = MAIN_BIGMEMCORE_MB
    threads:
        getThreads(MAIN_BIGCORENO, bigmem=True)
    conda:
        os.path.join(ENVDIR, "IMP_mapping.yaml")
    log:
        "logs/remap/{rdir}/index.log"
    message:
        "remap_index: indexing the assembly to map to ({wildcards.rdir})."
    shell:
        """
        echo "Assembly: {input}" > {log}
        bwa-mem2 index -p {params.prefix} {input} >> {log} 2>&1
        """


rule remap_mapping:
    wildcard_constraints:
        type = "mg|mt"
    input:
        reads = remap_reads,
        index = expand("{{rdir}}/Assembly/remap.assembly.fa.{ext}", ext=["0123", "amb", "ann", "bwt.2bit.64", "pac"])
    output:
        bam = "{rdir}/Assembly/{type}.reads.sorted.bam",
        bai = "{rdir}/Assembly/{type}.reads.sorted.bam.bai",
        flagstat = "{rdir}/Stats/{type}/{type}.flagstat.txt"
    params:
        prefix = "{rdir}/Assembly/remap.assembly.fa",
        paired = lambda wildcards: "yes" if remap_paired(wildcards) else "no",
        rg = lambda wildcards: "@RG\\tID:%s_%s_%s\\tSM:%s\\tLB:%s\\tPL:ILLUMINA" % (
            SAMPLE, wildcards.type, wildcards.rdir.replace("remapping", "remap"), SAMPLE, wildcards.type),
        # read files as params: Snakemake formats the whole shell text, so {input.reads[1]} in the paired-end branch
        # would fail for single-end runs even though the branch is not taken
        r1 = lambda wildcards, input: input.reads[0] if remap_paired(wildcards) else "",
        r2 = lambda wildcards, input: input.reads[1] if remap_paired(wildcards) else "",
        se = lambda wildcards, input: input.reads[-1],
        mem = str(max(int(MAIN_MEMCORE_MB * 0.75), 1)) + "M"
    resources:
        runtime = SHORT_RUNTIME,
        mem_mb = MAIN_BIGMEMCORE_MB
    threads:
        getThreads(MAIN_BIGCORENO, bigmem=True)
    conda:
        os.path.join(ENVDIR, "IMP_mapping.yaml")
    log:
        "logs/remap/{rdir}/mapping.{type}.log"
    message:
        "remap_mapping: {wildcards.type} reads on the assembly of another run ({wildcards.rdir})."
    shadow: "minimal"
    shell:
        """
        parts=""
        if [[ "{params.paired}" == "yes" ]]; then
            bwa-mem2 mem -v 1 -K {BWA_BATCH} -t {threads} -R '{params.rg}' {params.prefix} \\
                {params.r1} {params.r2} 2>> {log} | \\
                samtools sort -@ {threads} -m {params.mem} -o paired.bam - >> {log} 2>&1
            parts="paired.bam"
        fi
        se={params.se}
        if [[ -s $se ]]; then
            bwa-mem2 mem -v 1 -K {BWA_BATCH} -t {threads} -R '{params.rg}' {params.prefix} $se 2>> {log} | \\
                samtools sort -@ {threads} -m {params.mem} -o single.bam - >> {log} 2>&1
            parts="$parts single.bam"
        fi
        set -- $parts
        if [[ $# -gt 1 ]]; then
            samtools merge -@ {threads} -f {output.bam} $parts >> {log} 2>&1
        else
            mv $1 {output.bam}
        fi
        samtools index {output.bam} >> {log} 2>&1
        samtools flagstat -@ {threads} {output.bam} > {output.flagstat} 2>> {log}
        """


rule remap_coverage:
    wildcard_constraints:
        type = "mg|mt"
    input:
        bam = "{rdir}/Assembly/{type}.reads.sorted.bam",
        bai = "{rdir}/Assembly/{type}.reads.sorted.bam.bai"
    output:
        "{rdir}/Stats/{type}/{type}.contig_coverage.tsv"
    resources:
        runtime = SHORTISH_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        getThreads(4)
    conda:
        os.path.join(ENVDIR, "IMP_mapping.yaml")
    log:
        "logs/remap/{rdir}/coverage.{type}.log"
    message:
        "remap_coverage: reads and depth per contig ({wildcards.type}, {wildcards.rdir})."
    shell:
        "samtools coverage {input.bam} > {output} 2> {log}"


rule remap_strandedness:
    wildcard_constraints:
        type = "mg|mt"
    input:
        map = "{rdir}/Assembly/{type}.reads.sorted.bam",
        gff = lambda wildcards: RT(wildcards)["gff"]
    output:
        txt = "{rdir}/Stats/{type}/{type}.strandedness.txt",
        json = "{rdir}/Stats/{type}/{type}.strandedness.json"
    params:
        stranding = remap_stranding,
        paired = lambda wildcards: "-p --countReadPairs" if remap_paired(wildcards) else "",
        min_ratio = 3
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        getThreads(8)
    conda:
        os.path.join(ENVDIR, "IMP_annotation.yaml")
    log:
        "logs/remap/{rdir}/strandedness.{type}.log"
    message:
        "remap_strandedness: strand of the {wildcards.type} library on the remapped reads ({wildcards.rdir})."
    shadow: "minimal"
    shell:
        """
        if [[ "{params.stranding}" != "auto" ]]; then
            echo {params.stranding} > {output.txt}
            printf '{{"type": "%s", "stranding": %s, "detected": false}}\\n' {wildcards.type} {params.stranding} > {output.json}
            exit 0
        fi
        for s in 1 2; do
            featureCounts {params.paired} -t CDS -g ID -s $s -a {input.gff} -T {threads} -o fc.s$s.tsv {input.map} >> {log} 2>&1
        done
        s1=$(awk '$1 == "Assigned" {{print $2}}' fc.s1.tsv.summary)
        s2=$(awk '$1 == "Assigned" {{print $2}}' fc.s2.tsv.summary)
        choice=$(awk -v a="$s1" -v b="$s2" -v r={params.min_ratio} 'BEGIN {{ if (b >= r * a && b > 0) print 2; else if (a >= r * b && a > 0) print 1; else print 0 }}')
        echo $choice > {output.txt}
        printf '{{"type": "%s", "assigned_s1": %s, "assigned_s2": %s, "min_ratio": %s, "stranding": %s, "detected": true}}\\n' \\
            {wildcards.type} $s1 $s2 {params.min_ratio} $choice > {output.json}
        """


rule remap_fc_gene:
    input:
        map = "{rdir}/Assembly/{type}.reads.sorted.bam",
        strand = "{rdir}/Stats/{type}/{type}.strandedness.txt",
        gff = lambda wildcards: RT(wildcards)["gff"]
    output:
        "{rdir}/annotation/{type}.{db}.{feature}_counts.tsv"
    wildcard_constraints:
        type = "mg|mt",
        db = "ID|Name"
    params:
        flags = remap_fc_flags,
        per_contig = ""
    resources:
        runtime = SHORTISH_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        getThreads(12)
    conda:
        os.path.join(ENVDIR, "IMP_annotation.yaml")
    log:
        "logs/remap/{rdir}/featurecount.{type}.{db}.{feature}.log"
    message:
        "remap_fc: {wildcards.type} reads, {wildcards.db} {wildcards.feature} ({wildcards.rdir})."
    shadow: "minimal"
    shell:
        """
        featureCounts {params.flags} {params.per_contig} -t {wildcards.feature} -g {wildcards.db} \\
                      -s $(cat {input.strand}) -a {input.gff} -T {threads} -o {output} {input.map} > {log} 2>&1 \\
            || {{ echo "no {wildcards.feature} features counted" >> {log}; touch {output}; }}
        """


use rule remap_fc_gene as remap_fc_gene_per_contig with:
    output:
        "{rdir}/annotation/per_contig_counts/{type}.{db}.{feature}_per_contig.counts.tsv"
    params:
        flags = remap_fc_flags,
        per_contig = "-f"
    log:
        "logs/remap/{rdir}/featurecount.per_contig.{type}.{db}.{feature}.log"


rule remap_fc_mantis:
    wildcard_constraints:
        type = "mg|mt"
    input:
        map = "{rdir}/Assembly/{type}.reads.sorted.bam",
        strand = "{rdir}/Stats/{type}/{type}.strandedness.txt",
        gff = "{rdir}/Assembly/terms/annotation.{mdb}.gff"
    output:
        "{rdir}/annotation/{type}.mantis.{mdb}.counts.tsv"
    params:
        flags = remap_fc_flags,
        per_contig = ""
    resources:
        runtime = SHORTISH_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        getThreads(12)
    conda:
        os.path.join(ENVDIR, "IMP_annotation.yaml")
    log:
        "logs/remap/{rdir}/featurecount.mantis.{type}.{mdb}.log"
    message:
        "remap_fc: {wildcards.type} reads, Mantis {wildcards.mdb} ({wildcards.rdir})."
    shadow: "minimal"
    shell:
        """
        featureCounts {params.flags} {params.per_contig} -t CDS -g {wildcards.mdb} \\
                      -s $(cat {input.strand}) -a {input.gff} -T {threads} -o {output} {input.map} > {log} 2>&1 \\
            || {{ echo "no {wildcards.mdb} terms counted" >> {log}; touch {output}; }}
        """


use rule remap_fc_mantis as remap_fc_mantis_per_contig with:
    output:
        "{rdir}/annotation/per_contig_counts/{type}.mantis.{mdb}.per_contig.counts.tsv"
    params:
        flags = remap_fc_flags,
        per_contig = "-f"
    log:
        "logs/remap/{rdir}/featurecount.per_contig.mantis.{type}.{mdb}.log"


rule remap_bin_abundance:
    input:
        coverage = "{rdir}/Stats/{type}/{type}.contig_coverage.tsv",
        bins = lambda wildcards: RT(wildcards)["bins"] or []
    output:
        "{rdir}/Stats/{type}/{type}.bin_abundance.tsv"
    params:
        script = os.path.join(SRCDIR, "remap_bins.py")
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        1
    log:
        "logs/remap/{rdir}/bin_abundance.{type}.log"
    message:
        "remap_bins: {wildcards.type} reads per MAG ({wildcards.rdir})."
    shell:
        "python {params.script} abundance --coverage {input.coverage} --bins {input.bins} --out {output} > {log} 2>&1"


rule remap_bin_functions:
    input:
        counts = "{rdir}/annotation/per_contig_counts/{type}.mantis.{mdb}.per_contig.counts.tsv",
        bins = lambda wildcards: RT(wildcards)["bins"] or []
    output:
        "{rdir}/annotation/per_bin_counts/{type}.mantis.{mdb}.per_bin.counts.tsv"
    params:
        script = os.path.join(SRCDIR, "remap_bins.py")
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        1
    log:
        "logs/remap/{rdir}/bin_functions.{type}.{mdb}.log"
    message:
        "remap_bins: {wildcards.type} Mantis {wildcards.mdb} per MAG ({wildcards.rdir})."
    shell:
        "python {params.script} functions --counts {input.counts} --bins {input.bins} --out {output} > {log} 2>&1"


def remap_stats_inputs(wildcards):
    r, t = wildcards.rdir, RT(wildcards)
    out = expand("{r}/Stats/{type}/{type}.flagstat.txt", r=r, type=TYPES)
    out += expand("{r}/Stats/{type}/{type}.bin_abundance.tsv", r=r, type=TYPES) if t["bins"] else []
    out += expand("{r}/annotation/{type}.ID.{feature}_counts.tsv", r=r, type=TYPES, feature=REMAP_FEATURES)
    out += expand("{r}/annotation/{type}.mantis.{mdb}.counts.tsv", r=r, type=TYPES, mdb=t["mantis_dbs"])
    return out


rule remap_stats:
    input:
        remap_stats_inputs
    output:
        "{rdir}/Stats/remap_stats.tsv"
    params:
        script = os.path.join(SRCDIR, "remap_stats.py"),
        types = " ".join(TYPES)
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    threads:
        1
    log:
        "logs/remap/{rdir}/remap_stats.log"
    message:
        "remap_stats: summary of the remapping ({wildcards.rdir})."
    shell:
        "python {params.script} --sample-dir . --remap-dir {wildcards.rdir} --types '{params.types}' --out {output} > {log} 2>&1"


rule remap_target_done:
    input:
        lambda wildcards: remap_outputs(wildcards.rdir)
    output:
        touch("status/{rdir}.done")


rule REMAP:
    input:
        # remapping/ as before (no marker of its own, so finished runs are not asked for a new file); further targets
        # by their marker status/remapping_<name>.done (single target of an existing run: snakemake status/remapping_<name>.done)
        remap_outputs("remapping"),
        expand("status/{rdir}.done", rdir=[r for r in REMAP_TARGETS if r != "remapping"])
    output:
        touch("status/remap.done")
