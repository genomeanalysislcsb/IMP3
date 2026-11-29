#!/usr/bin/env python3
"""Contig taxonomy with MMseqs2 (taxonomy workflow: ORFs of the contigs against a protein database with taxonomy,
e.g. GTDB from 'mmseqs databases GTDB'; 2bLCA per ORF, weighted vote per contig), for a finished IMP3 sample.

  mmseqs2_contigs.py --sample-dir imp/<SAMPLE> --db <db>/mmseqs2/gtdb/SeqDB [--threads 32] [--outdir DIR]

Outputs in <sample>/Analysis/taxonomy/mmseqs2 (or --outdir), <ASS> = mgmt | mg | mt as in the assembly name:
  <ASS>.mmseqs2.contig.lca.tsv.gz     MMseqs2 result per contig (query, taxid, rank, name, fragments, assigned,
                                      agreeing, support, lineage)
  <ASS>.mmseqs2.contig.taxonomy.tsv.gz  one row per contig of the assembly: length, taxid, rank, name, domain ...
                                      species, fragments, assigned, agreeing, support (unclassified contigs: taxid 0)
  <ASS>.mmseqs2.contig.report         Kraken-style report (counts = contigs)
  <ASS>.mmseqs2.contig.krona.html     Krona view
  <ASS>.mmseqs2.contig.stats.tsv      contigs and bp classified per rank
  <ASS>.mmseqs2.provenance.json       MMseqs2 version, database, parameters, inputs, run time
Plain Python 3 (no packages); mmseqs from --mmseqs, else the PATH.
"""
import argparse, glob, gzip, hashlib, json, os, platform, shlex, shutil, socket, subprocess, sys, tempfile, time

T0 = time.time()
RANKS = [("d", "domain"), ("p", "phylum"), ("c", "class"), ("o", "order"), ("f", "family"), ("g", "genus"),
         ("s", "species")]
PREFIX = {"d": "domain", "k": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
          "s": "species"}


def log(msg):
    sys.stderr.write("[%7.1f s] %s\n" % (time.time() - T0, msg))
    sys.stderr.flush()


def opn(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def assembly(sample_dir):
    """the IMP3 assembly of the sample: mgmt, else mg, else mt (Assembly/<ASS>.assembly.merged.fa[.gz])"""
    for ass in ("mgmt", "mg", "mt"):
        for ext in (".fa.gz", ".fa"):
            p = os.path.join(sample_dir, "Assembly", "%s.assembly.merged%s" % (ass, ext))
            if os.path.exists(p) and os.path.getsize(p) > 0:
                return ass, p
    sys.exit("no Assembly/{mgmt,mg,mt}.assembly.merged.fa[.gz] in %s" % sample_dir)


def contig_lengths(p):
    L, name, n = {}, None, 0
    for l in opn(p):
        if l.startswith(">"):
            if name is not None:
                L[name] = n
            name, n = l[1:].split()[0], 0
        else:
            n += len(l.strip())
    if name is not None:
        L[name] = n
    return L


def run(cmd, logfh):
    logfh.write("$ %s\n" % " ".join(shlex.quote(str(x)) for x in cmd))
    logfh.flush()
    r = subprocess.run([str(x) for x in cmd], stdout=logfh, stderr=subprocess.STDOUT)
    if r.returncode:
        sys.exit("failed (exit %d): %s; see the MMseqs2 log" % (r.returncode, " ".join(str(x) for x in cmd[:2])))


def lineage_split(lin):
    out = {}
    for t in lin.split(";"):
        if len(t) > 2 and t[1] == "_" and t[0] in PREFIX:
            out.setdefault(PREFIX[t[0]], t[2:])
    return out


def parse_lca(line):
    """createtsv of a taxonomy result for nucleotide queries: query, taxid, rank, name, then (contigs) fragments,
    assigned, agreeing, support, then (--tax-lineage) the lineage"""
    f = line.rstrip("\n").split("\t")
    r = {"contig": f[0], "taxid": f[1] if len(f) > 1 else "0", "rank": f[2] if len(f) > 2 else "",
         "name": f[3] if len(f) > 3 else "", "fragments": "", "assigned": "", "agreeing": "", "support": "",
         "lineage": ""}
    rest = f[4:]
    if rest and (";" in rest[-1] or (len(rest[-1]) > 1 and rest[-1][1] == "_")):
        r["lineage"] = rest.pop()
    for k, v in zip(("fragments", "assigned", "agreeing", "support"), rest):
        r[k] = v
    return r


def file_id(p):
    if not p or not os.path.exists(p):
        return None
    st = os.stat(p)
    return {"path": p, "bytes": st.st_size, "mtime": int(st.st_mtime)}


def db_info(db):
    d = os.path.dirname(os.path.abspath(db))
    info = {"path": db, "files": {}}
    for suf in ("", "_taxonomy", "_mapping", ".dbtype"):
        x = file_id(db + suf)
        if x:
            info["files"][os.path.basename(db + suf)] = {"bytes": x["bytes"], "mtime": x["mtime"]}
    # notes next to the database: SOURCE (IMP3 installer), <db>.version and <db>.source ('mmseqs databases')
    for name in sorted(set(glob.glob(os.path.join(d, "*version*")) + glob.glob(os.path.join(d, "SOURCE*")) +
                           glob.glob(os.path.join(d, "*.source")))):
        try:
            if os.path.getsize(name) < 10000:
                info.setdefault("notes", {})[os.path.basename(name)] = open(name).read().strip()
        except OSError:
            pass
    return info


def slurm_mem_gb():
    """memory of the Slurm job in GB (SLURM_MEM_PER_NODE, or SLURM_MEM_PER_CPU x CPUs), None outside Slurm"""
    try:
        if os.environ.get("SLURM_MEM_PER_NODE"):
            return int(os.environ["SLURM_MEM_PER_NODE"]) / 1024
        if os.environ.get("SLURM_MEM_PER_CPU"):
            cpus = int(os.environ.get("SLURM_CPUS_ON_NODE") or os.environ.get("SLURM_CPUS_PER_TASK") or 1)
            return int(os.environ["SLURM_MEM_PER_CPU"]) * cpus / 1024
    except ValueError:
        pass
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-dir", required=True, help="imp/<SAMPLE> of a finished IMP3 run")
    ap.add_argument("--sample", default="", help="sample name [folder name]")
    ap.add_argument("--db", required=True, help="MMseqs2 database with taxonomy (e.g. <db>/mmseqs2/gtdb/SeqDB)")
    ap.add_argument("--threads", type=int, default=64)
    ap.add_argument("--mmseqs", default="", help="mmseqs program [PATH]")
    ap.add_argument("--outdir", default="", help="[<sample>/Analysis/taxonomy/mmseqs2]")
    ap.add_argument("--tmp", default="", help="temporary folder root [the output folder]")
    ap.add_argument("--split-memory-limit", default="", help="MMseqs2 --split-memory-limit, e.g. 100G [80 %% of the "
                    "Slurm job's memory; outside Slurm the MMseqs2 default]")
    ap.add_argument("--extra", default="", help="extra options for 'mmseqs taxonomy' (quoted)")
    a = ap.parse_args()

    S = os.path.abspath(a.sample_dir)
    sample = a.sample or os.path.basename(S.rstrip("/"))
    out = os.path.abspath(a.outdir or os.path.join(S, "Analysis", "taxonomy", "mmseqs2"))
    os.makedirs(out, exist_ok=True)
    a.db = os.path.abspath(a.db)
    mm = a.mmseqs or shutil.which("mmseqs")
    if not mm or not os.path.exists(mm):
        sys.exit("mmseqs not found (--mmseqs or the PATH)")
    for suf in ("", "_taxonomy", "_mapping"):
        if not os.path.exists(a.db + suf):
            sys.exit("MMseqs2 database incomplete: %s%s missing (a database with taxonomy, e.g. 'mmseqs databases "
                     "GTDB')" % (a.db, suf))
    ass, fa = assembly(S)
    L = contig_lengths(fa)
    log("%s: %s assembly %s, %d contigs, %d bp; %d threads -> %s" % (sample, ass, fa, len(L), sum(L.values()),
                                                                     a.threads, out))
    pre = os.path.join(out, "%s.mmseqs2.contig" % ass)
    tmp = tempfile.mkdtemp(prefix="mmseqs2_tmp_", dir=a.tmp or out)
    tax_opts = ["--tax-lineage", "1", "--threads", str(a.threads)]
    if not a.split_memory_limit:
        # MMseqs2 sizes the search from the node's memory, not the job's: 80 % of the Slurm job's memory
        gb = slurm_mem_gb()
        if gb:
            a.split_memory_limit = "%dG" % max(1, int(gb * 0.8))
            log("Slurm job memory %.0f GB: --split-memory-limit %s" % (gb, a.split_memory_limit))
    if a.split_memory_limit:
        tax_opts += ["--split-memory-limit", a.split_memory_limit]
    extra = shlex.split(a.extra)
    with open(os.path.join(out, "%s.mmseqs2.log" % ass), "w") as lf:
        q, res = os.path.join(tmp, "query"), os.path.join(tmp, "taxres")
        run([mm, "createdb", fa, q], lf)
        log("createdb done")
        run([mm, "taxonomy", q, a.db, res, os.path.join(tmp, "work")] + tax_opts + extra, lf)
        log("taxonomy done")
        run([mm, "createtsv", q, res, os.path.join(tmp, "lca.tsv"), "--threads", a.threads], lf)
        run([mm, "taxonomyreport", a.db, res, pre + ".report", "--report-mode", "0"], lf)
        run([mm, "taxonomyreport", a.db, res, pre + ".krona.html", "--report-mode", "1"], lf)
    lca = {}
    with open(os.path.join(tmp, "lca.tsv")) as fh, gzip.open(pre + ".lca.tsv.gz", "wt") as o:
        for l in fh:
            o.write(l)
            r = parse_lca(l)
            lca[r["contig"]] = r
    cols = ["contig", "length", "taxid", "rank", "name"] + [n for _, n in RANKS] + \
           ["fragments", "assigned", "agreeing", "support"]
    per = {n: [0, 0] for _, n in RANKS}
    n_cl = bp_cl = 0
    with gzip.open(pre + ".taxonomy.tsv.gz", "wt") as o:
        o.write("\t".join(cols) + "\n")
        for c, n in L.items():
            r = lca.get(c) or {"taxid": "0", "rank": "no rank", "name": "unclassified"}
            lin = lineage_split(r.get("lineage", ""))
            if r["taxid"] not in ("0", ""):
                n_cl += 1
                bp_cl += n
            for _, k in RANKS:
                if lin.get(k):
                    per[k][0] += 1
                    per[k][1] += n
            o.write("\t".join([c, str(n), r["taxid"], r.get("rank", ""), r.get("name", "")] +
                              [lin.get(k, "") for _, k in RANKS] +
                              [r.get(k, "") for k in ("fragments", "assigned", "agreeing", "support")]) + "\n")
    tot, tbp = len(L), sum(L.values())
    with open(pre + ".stats.tsv", "w") as o:
        o.write("sample\tassembly\tlevel\tcontigs\tcontigs_pct\tbp\tbp_pct\n")
        o.write("%s\t%s\tall\t%d\t100.0\t%d\t100.0\n" % (sample, ass, tot, tbp))
        o.write("%s\t%s\tclassified\t%d\t%.1f\t%d\t%.1f\n" % (sample, ass, n_cl, 100 * n_cl / max(tot, 1), bp_cl,
                                                            100 * bp_cl / max(tbp, 1)))
        for _, k in RANKS:
            o.write("%s\t%s\t%s\t%d\t%.1f\t%d\t%.1f\n" % (sample, ass, k, per[k][0], 100 * per[k][0] / max(tot, 1),
                                                          per[k][1], 100 * per[k][1] / max(tbp, 1)))
    shutil.rmtree(tmp, ignore_errors=True)
    log("classified %d of %d contigs (%.1f %%; %.1f %% of bp); genus %.1f %%, species %.1f %% of bp"
        % (n_cl, tot, 100 * n_cl / max(tot, 1), 100 * bp_cl / max(tbp, 1), 100 * per["genus"][1] / max(tbp, 1),
           100 * per["species"][1] / max(tbp, 1)))
    try:
        ver = subprocess.run([mm, "version"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             universal_newlines=True).stdout.strip()
    except OSError:
        ver = ""
    prov = {"sample": sample, "assembly": ass, "script": os.path.abspath(__file__),
            "script_md5": hashlib.md5(open(os.path.abspath(__file__), "rb").read()).hexdigest(),
            "mmseqs": {"path": mm, "version": ver}, "database": db_info(a.db),
            "commands": {"taxonomy": "mmseqs taxonomy <query> <db> <res> <tmp> " + " ".join(tax_opts + extra),
                         "reports": "taxonomyreport --report-mode 0 (Kraken-style) and 1 (Krona)"},
            "inputs": {"assembly": file_id(fa)}, "host": socket.gethostname(), "python": platform.python_version(),
            "date": time.strftime("%Y-%m-%dT%H:%M:%S"), "runtime_s": round(time.time() - T0, 1),
            "stats": {"contigs": tot, "classified": n_cl, "bp": tbp, "bp_classified": bp_cl,
                      "per_rank_contigs": {k: v[0] for k, v in per.items()}}}
    with open(os.path.join(out, "%s.mmseqs2.provenance.json" % ass), "w") as fh:
        json.dump(prov, fh, indent=1)
    log("done: %s.*" % pre)


if __name__ == "__main__":
    main()
