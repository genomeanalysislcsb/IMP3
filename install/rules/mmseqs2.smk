##################################################
# MMseqs2 database with taxonomy for the contig taxonomy (imp3 contigtax), e.g. GTDB
##################################################
rule mmseqs2_taxonomy_db:
    output:
        db = "mmseqs2/{name}/SeqDB",
        taxonomy = "mmseqs2/{name}/SeqDB_taxonomy",
        mapping = "mmseqs2/{name}/SeqDB_mapping",
        source = "mmseqs2/{name}/SOURCE"
    wildcard_constraints:
        name = "|".join(config.get("mmseqs2", {}).keys()) or "no_db"
    params:
        db = lambda wildcards: config["mmseqs2"][wildcards.name]["database"],
        tmp = "mmseqs2/{name}/tmp"
    threads:
        16
    log:
        "mmseqs2/{name}/install.log"
    conda:
        os.path.join(MAIN_ENV_DIR, "IMP_mmseqs2.yaml")
    message:
        "Taxonomy: MMseqs2 database {params.db} -> mmseqs2/{wildcards.name}"
    shell:
        """
        mkdir -p {params.tmp}
        mmseqs databases {params.db} {output.db} {params.tmp} --threads {threads} > {log} 2>&1
        rm -rf {params.tmp}
        printf 'mmseqs databases %s\\ndate %s\\nmmseqs %s\\n' "{params.db}" "$(date +%F)" "$(mmseqs version)" > {output.source}
        """
