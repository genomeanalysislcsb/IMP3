# Contig taxonomy with MMseqs2 (taxonomy workflow: ORFs of the contigs against a protein database with taxonomy, by
# default GTDB from 'mmseqs databases GTDB' in <db_path>/mmseqs2/gtdb; 2bLCA per ORF, weighted vote per contig).
# Same script and outputs as 'imp3 contigtax' for finished runs (workflow/scripts/taxonomy/mmseqs2_contigs.py):
#   Analysis/taxonomy/mmseqs2/<ASS>.mmseqs2.contig.{lca.tsv.gz,taxonomy.tsv.gz,report,krona.html,stats.tsv}
#   Analysis/taxonomy/mmseqs2/<ASS>.mmseqs2.provenance.json, status/contig_taxonomy.done
# Settings: contig_taxonomy: run (true in new configs; off when missing), db (relative to db_path or absolute),
# threads, split_memory_limit, extra.

import shlex

CONTIGTAX = config.get("contig_taxonomy", {}) or {}
# without the setting (configs written before contig taxonomy was part of the run) it stays off, so running projects do
# not get new jobs; new configs (config.imp.yaml, the sample config template) switch it on
CONTIGTAX_RUN = str(CONTIGTAX.get("run", False)).lower() in ("true", "1", "yes")
CONTIGTAX_DB = os.path.join(DBPATH, os.path.expandvars(str(CONTIGTAX.get("db", "mmseqs2/gtdb/SeqDB"))))
if CONTIGTAX_RUN and not all(os.path.exists(CONTIGTAX_DB + x) for x in ("", "_taxonomy", "_mapping")):
    raise Exception("contig_taxonomy: no MMseqs2 database with taxonomy at %s (SeqDB, SeqDB_taxonomy, SeqDB_mapping). "
                    "Install it with the install workflow (mmseqs2: gtdb: database: GTDB) into <db_path>/mmseqs2/gtdb, "
                    "set contig_taxonomy: db, or contig_taxonomy: run: false" % CONTIGTAX_DB)
CONTIGTAX_OUT = "Analysis/taxonomy/mmseqs2/%s.mmseqs2" % ASS


rule contig_taxonomy_mmseqs2:
    input:
        "Assembly/%s.assembly.merged.fa" % ASS
    output:
        lca = CONTIGTAX_OUT + ".contig.lca.tsv.gz",
        taxonomy = CONTIGTAX_OUT + ".contig.taxonomy.tsv.gz",
        report = CONTIGTAX_OUT + ".contig.report",
        stats = CONTIGTAX_OUT + ".contig.stats.tsv",
        provenance = CONTIGTAX_OUT + ".provenance.json",
        done = touch("status/contig_taxonomy.done")
    params:
        script = os.path.join(SRCDIR, "taxonomy", "mmseqs2_contigs.py"),
        db = CONTIGTAX_DB,
        split = ("--split-memory-limit %s" % CONTIGTAX["split_memory_limit"]) if CONTIGTAX.get("split_memory_limit") else "",
        extra = ("--extra %s" % shlex.quote(str(CONTIGTAX["extra"]))) if CONTIGTAX.get("extra") else ""
    resources:
        runtime = MEDIUM_RUNTIME,
        mem_mb = MAIN_BIGMEMCORE_MB
    threads:
        # 64 as 'imp3 contigtax': more threads shorten the run less than they add to the core hours, and a job with
        # all cores of a node waits much longer in the queue
        getThreads(int(CONTIGTAX.get("threads", 64) or 64), bigmem=True)
    conda:
        os.path.join(ENVDIR, "IMP_mmseqs2.yaml")
    log:
        "logs/analysis/taxonomy/contig_taxonomy_mmseqs2.log"
    message:
        "contig_taxonomy_mmseqs2: MMseqs2 taxonomy of the contigs against {params.db}."
    shell:
        """
        python {params.script} --sample-dir . --db {params.db} --threads {threads} --mmseqs "$(command -v mmseqs)" \\
            {params.split} {params.extra} > {log} 2>&1
        """
