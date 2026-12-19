#!/usr/bin/env python3
"""Summary files of a finished IMP3 sample that ran without the summary step (or without remap_stats), written as a
finished run has them (same names, gzipped like compress_text_files does):

  Stats/all_stats.tsv.gz, Stats/all_bin_stats.tsv.gz (where the run has bins)            gather_stats
  remapping/Stats/remap_stats.tsv.gz                                                     remap_stats (remap runs)
  remapping/annotation/per_bin_counts/<omic>.mantis.<db>.per_bin.counts.tsv.gz           again from the per-contig
      counts (remap runs whose per-contig tables were recounted, e.g. as fragments, after the run)
  status/stats.done, status/summary.done

gather_stats uses IMP3's summarize_all_stats.py on the gzipped files of the finished run (no copy needed).
--remove-rdata removes the Stats/all_stats.Rdata of the former R summary.

Usage: posthoc_summary.py --sample-dir <imp/S> [--what stats,remap,bins] [--force] [--remove-rdata]
"""
import argparse, glob, gzip, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import remap_stats  # noqa: E402
import remap_bins  # noqa: E402
import summarize_all_stats  # noqa: E402

def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def sample_config(d):
    """steps and remap settings of the run (sample.config.yaml[.gz] in the sample folder, else config/)"""
    for p in [os.path.join(d, "sample.config.yaml.gz"), os.path.join(d, "sample.config.yaml")] + \
            sorted(glob.glob(os.path.join(os.path.dirname(os.path.dirname(d)), "config",
                                          "imp_config_%s.yaml" % os.path.basename(d)))):
        if os.path.exists(p):
            text = opener(p).read()
            try:
                import yaml
                return yaml.safe_load(text) or {}
            except ImportError:
                cfg = {}
                m = re.search(r'^steps:\s*"?([^"\n]*)"?', text, re.M)
                if m:
                    cfg["steps"] = m.group(1)
                m = re.search(r'^remap:\s*\n((?:[ \t]+.*\n)+)', text, re.M)
                if m:
                    cfg["remap"] = dict(re.findall(r'^\s+(\w+):\s*"?([^"\n]*)"?', m.group(1), re.M))
                return cfg
    return {}


def gz_or_plain(path):
    return next((p for p in (path, path + ".gz") if os.path.exists(p)), "")


def omics_of(d):
    return [o for o in ("mg", "mt") if os.path.isdir(os.path.join(d, "Stats", o))]


def assembly_of(d, types):
    for p in sorted(glob.glob(os.path.join(d, "Assembly", "*.assembly.merged.fa*"))):
        return os.path.basename(p).split(".assembly.")[0]
    return "mgmt" if len(types) == 2 else (types[0] if types else "mg")


def gz_into(src, dst):
    tmp = dst + ".part"
    with open(src, "rb") as fi, gzip.open(tmp, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    os.replace(tmp, dst)


def run_stats(d, a, steps):
    out = os.path.join(d, "Stats", "all_stats.tsv.gz")
    if os.path.exists(out) and not a.force:
        return "Stats/all_stats.tsv.gz exists (--force to redo)"
    types = omics_of(d)
    ass = assembly_of(d, types)
    # bins by the file, not only by the steps: a run that got its bins afterwards (binning on a finished run) has
    # them without 'binning' in its config
    binning = "binning" in steps or bool(gz_or_plain(os.path.join(d, "Stats", ass, "%s.bins.tsv" % ass)))
    tmp = tempfile.mkdtemp(prefix="posthoc_summary_", dir=a.tmp_dir or None)
    try:
        log = []
        n = summarize_all_stats.summarize(d, ass, types, os.path.join(tmp, "all_stats.tsv"),
                                          os.path.join(tmp, "all_bin_stats.tsv") if binning else None, log.append)
        gz_into(os.path.join(tmp, "all_stats.tsv"), out)
        msg = "all_stats (%d rows, types %s, assembly %s)" % (n, ",".join(types), ass)
        if binning:
            gz_into(os.path.join(tmp, "all_bin_stats.tsv"), os.path.join(d, "Stats", "all_bin_stats.tsv.gz"))
            msg += ", all_bin_stats"
        rdata = os.path.join(d, "Stats", "all_stats.Rdata")
        if a.remove_rdata and os.path.exists(rdata):
            os.remove(rdata)
            msg += ", all_stats.Rdata removed"
        os.makedirs(os.path.join(d, "logs", "misc"), exist_ok=True)
        with open(os.path.join(d, "logs", "misc", "gather_stats.log"), "w") as fh:
            fh.write("\n".join(log + ["posthoc_summary: %s" % msg]) + "\n")
        os.makedirs(os.path.join(d, "status"), exist_ok=True)
        for m in ("stats.done", "summary.done"):
            p = os.path.join(d, "status", m)
            if not os.path.exists(p):
                open(p, "w").close()
        return msg
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run_remap(d, a):
    out = "remapping/Stats/remap_stats.tsv.gz"
    if os.path.exists(os.path.join(d, out)) and not a.force:
        return "%s exists (--force to redo)" % out
    remap_stats.main(["--sample-dir", d, "--out", out])
    return out


def run_bins(d, cfg):
    """per-bin Mantis counts again from the per-contig tables (only tables whose first line shows --countReadPairs
    and whose per-bin table is older)"""
    rm = cfg.get("remap") or {}
    base = os.path.expandvars(str(rm.get("assembly_dir", ""))).replace("__SAMPLE__", os.path.basename(d.rstrip("/")))
    rel = str(rm.get("bins", "Binning/MetaWrap/bins.contigs.gz"))
    bins = [p for p in (os.path.join(base, rel), os.path.join(base, rel[:-3] if rel.endswith(".gz") else rel + ".gz"))
            if base and os.path.exists(p)]
    if not bins:
        return "no MAGs of the other run (%s)" % os.path.join(base, rel)
    pc = sorted(glob.glob(os.path.join(d, "remapping", "annotation", "per_contig_counts", "*.mantis.*.per_contig.counts.tsv*")))
    done = 0
    for p in pc:
        if ".summary" in p:
            continue
        with opener(p) as fh:
            if "--countReadPairs" not in fh.readline():
                continue
        name = os.path.basename(p).replace(".per_contig.counts.tsv", ".per_bin.counts.tsv")
        dst = os.path.join(d, "remapping", "annotation", "per_bin_counts", name if name.endswith(".gz") else name + ".gz")
        old = [x for x in (dst, dst[:-3]) if os.path.exists(x)]
        if old and os.path.getmtime(old[0]) > os.path.getmtime(p):
            continue
        tmp = dst[:-3] + ".part"
        remap_bins.functions(argparse.Namespace(counts=p, bins=bins[0], out=tmp))
        gz_into(tmp, dst)
        os.remove(tmp)
        for x in old:
            if x != dst:
                os.remove(x)
        done += 1
    return "%d per-bin tables written again" % done


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-dir", required=True)
    ap.add_argument("--what", default="stats,remap,bins", help="stats, remap, bins [all]")
    ap.add_argument("--tmp-dir", default="", help="where the temporary input copy goes [system temp]")
    ap.add_argument("--force", action="store_true", help="redo existing summary files")
    ap.add_argument("--remove-rdata", action="store_true", help="remove Stats/all_stats.Rdata of the old R summary")
    a = ap.parse_args(argv)
    d = os.path.abspath(a.sample_dir)
    if not os.path.exists(os.path.join(d, "status", "all.done")):
        sys.exit("posthoc_summary: %s is not finished (no status/all.done)" % d)
    cfg = sample_config(d)
    steps = sorted(set(str(cfg.get("steps", "")).split()) | {"summary"})
    what = set(a.what.split(","))
    name = os.path.basename(d)
    rc = 0
    if "stats" in what:
        try:
            print("%s: %s" % (name, run_stats(d, a, steps)))
        except Exception as e:                                       # one sample must not stop a batch
            print("%s: FAILED %s: %s" % (name, type(e).__name__, e))
            rc = 1
    remap = "remap" in steps and os.path.isdir(os.path.join(d, "remapping"))
    if "remap" in what and remap:
        print("%s: %s" % (name, run_remap(d, a)))
    if "bins" in what and remap:
        print("%s: %s" % (name, run_bins(d, cfg)))
    return rc


if __name__ == "__main__":
    sys.exit(main())
