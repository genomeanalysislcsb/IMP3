#!/usr/bin/env python3
"""Summary of IMP3's remap step: remapping/Stats/remap_stats.tsv (type, step, number), next to Stats/all_stats.tsv.

Per omic of the run (the reads of this run mapped to the assembly of another run, remap: assembly_dir):

  reads, mapped reads, mapped fraction          remapping/Stats/<omic>/<omic>.flagstat.txt (primary alignments)
  mapping to <feature>                          remapping/annotation/<omic>.ID.<feature>_counts.tsv.summary (Assigned)
  mapping to <db>                               remapping/annotation/<omic>.mantis.<db>.counts.tsv.summary (Assigned)
  MAGs with reads, reads in MAGs, share in MAGs remapping/Stats/<omic>/<omic>.bin_abundance.tsv (MAGs of the other run)

Assigned = all count columns of featureCounts' Assigned row (paired + single for IMP3's combined tables); without a
.summary file (the remap rules keep only the count table), the sum of the table's counts, which equals Assigned with
fractional counting. Files may be
gzipped (finished runs). Usage: remap_stats.py [--sample-dir .] [--remap-dir remapping|remapping_<target>] [--out ...]
"""
import argparse, glob, gzip, os, re, sys


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def find(base, rel):
    for p in (os.path.join(base, rel), os.path.join(base, rel + ".gz")):
        if os.path.exists(p):
            return p
    return None


def flagstat(path):
    """-> (primary reads, primary mapped) from samtools flagstat (older versions without 'primary': total / mapped)"""
    v = {}
    for line in opener(path):
        m = re.match(r"(\d+) \+ (\d+) (.*)", line.strip())
        if not m:
            continue
        n, rest = int(m.group(1)) + int(m.group(2)), m.group(3)
        if rest.startswith("in total"):
            v["total"] = n
        elif rest.startswith("primary mapped"):
            v["primary_mapped"] = n
        elif rest.startswith("primary") and "duplicates" not in rest:
            v["primary"] = n
        elif rest.startswith("mapped ("):
            v["mapped"] = n
        elif rest.startswith("secondary"):
            v["secondary"] = n
        elif rest.startswith("supplementary"):
            v["supplementary"] = n
    reads = v.get("primary", v.get("total", 0) - v.get("secondary", 0) - v.get("supplementary", 0))
    mapped = v.get("primary_mapped", v.get("mapped", 0) - v.get("secondary", 0) - v.get("supplementary", 0))
    return reads, mapped


def counted(path):
    """reads assigned in a featureCounts table without its .summary (the rule's shadow folder keeps only the table):
    the sum of the count columns; with fractional counting (-M --fraction -O --fraction) this is featureCounts'
    Assigned"""
    total, seen = 0.0, False
    for line in opener(path):
        if line.startswith("#") or line.startswith("Geneid\t"):
            continue
        f = line.rstrip("\n").split("\t")
        for x in f[6:]:
            try:
                total += float(x)
                seen = True
            except ValueError:
                pass
    return total if seen else None


def table_totals(ann, pattern, split):
    """{feature or db: assigned reads}: from the .summary files, else from the count tables"""
    out = {}
    for p in sorted(glob.glob(os.path.join(ann, pattern + ".summary")) + glob.glob(os.path.join(ann, pattern + ".summary.gz"))):
        v = assigned(p)
        if v is not None:
            out[split(re.sub(r"\.summary(\.gz)?$", "", os.path.basename(p)))] = v
    for p in sorted(glob.glob(os.path.join(ann, pattern)) + glob.glob(os.path.join(ann, pattern + ".gz"))):
        k = split(re.sub(r"\.gz$", "", os.path.basename(p)))
        if k not in out:
            v = counted(p)
            if v is not None:
                out[k] = v
    return out


def assigned(path):
    for line in opener(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "Assigned":
            return sum(float(x) for x in f[1:] if x.strip() not in ("", "NA"))
    return None


def num(x):
    return ("%d" % x) if float(x) == int(x) else ("%.2f" % x)


def rows_for(base, omic, rdir="remapping"):
    rows = []
    fs = find(base, "%s/Stats/%s/%s.flagstat.txt" % (rdir, omic, omic))
    if fs:
        reads, mapped = flagstat(fs)
        rows += [(omic, "reads", num(reads)), (omic, "mapped reads", num(mapped)),
                 (omic, "mapped fraction", "%.6f" % (mapped / reads if reads else 0))]
    ann = os.path.join(base, rdir, "annotation")
    feats = table_totals(ann, "%s.ID.*_counts.tsv" % omic,
                         lambda b: re.sub(r"_counts\.tsv$", "", b).split(".ID.", 1)[1])
    rows += [(omic, "mapping to %s" % k, num(feats[k])) for k in sorted(feats)]
    dbs = table_totals(ann, "%s.mantis.*.counts.tsv" % omic,
                       lambda b: re.sub(r"\.counts\.tsv$", "", b).split(".mantis.", 1)[1])
    rows += [(omic, "mapping to %s" % k, num(dbs[k])) for k in sorted(dbs)]
    ba = find(base, "%s/Stats/%s/%s.bin_abundance.tsv" % (rdir, omic, omic))
    if ba:
        n_bins = reads_bins = total = 0
        with opener(ba) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ib, ir = head.index("bin"), head.index("reads")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                r = int(float(f[ir]))
                total += r
                if f[ib] != "unbinned":
                    reads_bins += r
                    n_bins += r > 0
        rows += [(omic, "MAGs with reads", num(n_bins)), (omic, "reads in MAGs", num(reads_bins)),
                 (omic, "share in MAGs", "%.6f" % (reads_bins / total if total else 0))]
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-dir", default=".")
    ap.add_argument("--remap-dir", default="remapping", help="remap output folder: remapping or remapping_<target>")
    ap.add_argument("--out", default="", help="relative to --sample-dir; .gz allowed [<remap-dir>/Stats/remap_stats.tsv]")
    ap.add_argument("--types", default="", help="omics (default: those with remapping/Stats/<omic>/)")
    a = ap.parse_args(argv)
    base, rdir = a.sample_dir, a.remap_dir
    a.out = a.out or os.path.join(rdir, "Stats", "remap_stats.tsv")
    types = [x for x in a.types.split() if x] or sorted(
        os.path.basename(d) for d in glob.glob(os.path.join(base, rdir, "Stats", "*")) if os.path.isdir(d))
    rows = [r for t in types for r in rows_for(base, t, rdir)]
    if not rows:
        sys.exit("remap_stats: no remap outputs in %s/%s" % (base, rdir))
    out = os.path.join(base, a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + ".part"
    with (gzip.open(tmp, "wt") if out.endswith(".gz") else open(tmp, "w")) as fh:
        fh.write("type\tstep\tnumber\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    os.replace(tmp, out)
    print("remap_stats: %d rows -> %s" % (len(rows), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
