##################################################
# Mobile genetic elements before binning (binning: mge: genomad): geNomad and CheckV databases
# genomad/genomad_db and checkv/checkv-db (a link to the versioned CheckV folder), as config.imp.yaml expects them
##################################################
rule genomad_db:
    output:
        db = directory("genomad/genomad_db"),
        source = "genomad/SOURCE"
    log:
        "genomad/install.log"
    conda:
        os.path.join(MAIN_ENV_DIR, "IMP_genomad.yaml")
    message:
        "MGE: geNomad database -> genomad/genomad_db"
    shell:
        """
        mkdir -p genomad
        genomad download-database genomad > {log} 2>&1
        printf 'genomad download-database\\ndate %s\\ngenomad %s\\ndatabase %s\\n' "$(date +%F)" \
            "$(genomad --version 2>&1 | tail -1)" "$(cat {output.db}/version.txt 2>/dev/null)" > {output.source}
        """

rule checkv_db:
    output:
        db = directory("checkv/checkv-db"),
        source = "checkv/SOURCE"
    log:
        "checkv/install.log"
    conda:
        os.path.join(MAIN_ENV_DIR, "IMP_checkv.yaml")
    message:
        "MGE: CheckV database -> checkv/checkv-db"
    shell:
        """
        mkdir -p checkv
        checkv download_database checkv > {log} 2>&1
        version=$(ls -d checkv/checkv-db-v* | sort -V | tail -1)
        ln -sfn $(basename $version) {output.db}
        printf 'checkv download_database\\ndate %s\\ndatabase %s\\n' "$(date +%F)" "$(basename $version)" > {output.source}
        """
