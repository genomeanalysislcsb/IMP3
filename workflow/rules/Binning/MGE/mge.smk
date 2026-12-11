# Mobile genetic elements before binning (binning: mge: genomad)
#
# geNomad calls virus and plasmid contigs (and proviruses inside host contigs) on the assembly; CheckV rates the
# viral sequences. Whole virus and plasmid contigs become bins of their own (Binning/MGE) and are removed from the
# assembly and the depth table the binners read (BIN_ASSEMBLY, BIN_DEPTH in config.smk); proviruses stay in their
# host contig and are reported per MAG after MetaWrap. Binning/all_bins.contigs.tsv lists MAG and MGE bins together.

GENOMAD_DB = os.path.join(DBPATH, config['binning'].get('genomad', {}).get('db', 'genomad/genomad_db'))
CHECKV_DB = os.path.join(DBPATH, config['binning'].get('checkv', {}).get('db', 'checkv/checkv-db'))
GENOMAD_SPLITS = int(config['binning'].get('genomad', {}).get('splits', 8))
GENOMAD_CONSERVATIVE = '--conservative' if str(config['binning'].get('genomad', {}).get('conservative', False)).lower() in ['true', '1', 'yes'] else ''
MGE_MIN_LENGTH = int(config['binning'].get('genomad', {}).get('min_length', 1000))
RUN_CHECKV = str(config['binning'].get('checkv', {}).get('run', True)).lower() in ['true', '1', 'yes']
# geNomad names its outputs after the input file name
GENOMAD_STEM = f"{ASS}.assembly.merged"


rule genomad:
    input:
        assembly = f"Assembly/{ASS}.assembly.merged.fa",
        db = GENOMAD_DB
    output:
        virus = f"Binning/MGE/genomad/{GENOMAD_STEM}_summary/{GENOMAD_STEM}_virus_summary.tsv",
        plasmid = f"Binning/MGE/genomad/{GENOMAD_STEM}_summary/{GENOMAD_STEM}_plasmid_summary.tsv",
        virus_fna = f"Binning/MGE/genomad/{GENOMAD_STEM}_summary/{GENOMAD_STEM}_virus.fna",
        out_dir = directory("Binning/MGE/genomad")
    params:
        splits = GENOMAD_SPLITS,
        conservative = GENOMAD_CONSERVATIVE,
        tmp_dir = TMPDIR
    threads:
        getThreads(32)
    resources:
        runtime = MEDIUM_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    conda:
        os.path.join(ENVDIR, "IMP_genomad.yaml")
    log:
        "logs/binning/genomad.log"
    message:
        "geNomad: calling virus and plasmid contigs."
    shell:
        """
        export TMPDIR={params.tmp_dir}
        genomad --version > {log} 2>&1
        # --splits: the MMseqs2 marker search runs in that many chunks, so it fits into the memory of a regular node
        genomad end-to-end --cleanup {params.conservative} --splits {params.splits} --threads {threads} \
            {input.assembly} {output.out_dir} {input.db} >> {log} 2>&1
        """


rule checkv:
    input:
        virus_fna = rules.genomad.output.virus_fna,
        db = CHECKV_DB
    output:
        quality = "Binning/MGE/checkv/quality_summary.tsv",
        out_dir = directory("Binning/MGE/checkv")
    params:
        tmp_dir = TMPDIR
    threads:
        getThreads(16)
    resources:
        runtime = SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    conda:
        os.path.join(ENVDIR, "IMP_checkv.yaml")
    log:
        "logs/binning/checkv.log"
    message:
        "CheckV: rating the geNomad virus sequences."
    shell:
        """
        export TMPDIR={params.tmp_dir}
        mkdir -p {output.out_dir}
        if [[ ! -s {input.virus_fna} ]]; then
          echo "no virus sequences" > {log}
          printf "contig_id\\tcontig_length\\tprovirus\\tproviral_length\\tgene_count\\tviral_genes\\thost_genes\\tcheckv_quality\\tmiuvig_quality\\tcompleteness\\tcompleteness_method\\tcontamination\\tkmer_freq\\twarnings\\n" > {output.quality}
          exit 0
        fi
        checkv end_to_end {input.virus_fna} {output.out_dir} -d {input.db} -t {threads} --remove_tmp > {log} 2>&1
        """


rule mge_contigs:
    input:
        assembly = f"Assembly/{ASS}.assembly.merged.fa",
        depth = f"Stats/mg/{ASS}.assembly.contig_depth.txt",
        virus = rules.genomad.output.virus,
        plasmid = rules.genomad.output.plasmid,
        checkv = rules.checkv.output.quality if RUN_CHECKV else []
    output:
        table = "Binning/MGE/mge_contigs.tsv",
        proviruses = "Binning/MGE/proviruses.tsv",
        virus = "Binning/MGE/virus.fa",
        plasmid = "Binning/MGE/plasmid.fa",
        assembly = BIN_ASSEMBLY,
        depth = BIN_DEPTH
    params:
        checkv = "--checkv Binning/MGE/checkv/quality_summary.tsv" if RUN_CHECKV else "",
        min_length = MGE_MIN_LENGTH,
        script = os.path.join(SRCDIR, "binning/mge_contigs.py")
    threads:
        getThreads(1)
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    conda:
        os.path.join(ENVDIR, "IMP_genomad.yaml")
    log:
        "logs/binning/mge_contigs.log"
    message:
        "MGE: virus and plasmid contigs as bins of their own; assembly and depth table for the binners."
    shell:
        """
        python3 {params.script} split \
            --assembly {input.assembly} --depth {input.depth} \
            --virus {input.virus} --plasmid {input.plasmid} {params.checkv} \
            --min-length {params.min_length} \
            --table {output.table} --proviruses {output.proviruses} \
            --virus-fa {output.virus} --plasmid-fa {output.plasmid} \
            --out-assembly {output.assembly} --out-depth {output.depth} > {log} 2>&1
        """


rule mge_bins:
    input:
        mags = "Binning/MetaWrap/bins.contigs",
        table = rules.mge_contigs.output.table,
        proviruses = rules.mge_contigs.output.proviruses
    output:
        all_bins = "Binning/all_bins.contigs.tsv",
        stats = "Stats/mge_bins.tsv",
        mag_proviruses = "Binning/MGE/mag_proviruses.tsv"
    params:
        script = os.path.join(SRCDIR, "binning/mge_contigs.py")
    threads:
        getThreads(1)
    resources:
        runtime = VERY_SHORT_RUNTIME,
        mem_mb = MAIN_MEMCORE_MB
    conda:
        os.path.join(ENVDIR, "IMP_genomad.yaml")
    log:
        "logs/binning/mge_bins.log"
    message:
        "MGE: MAG and MGE bins in one table, proviruses per MAG."
    shell:
        """
        python3 {params.script} merge \
            --mags {input.mags} --table {input.table} --proviruses {input.proviruses} \
            --all-bins {output.all_bins} --stats {output.stats} --mag-proviruses {output.mag_proviruses} > {log} 2>&1
        """
