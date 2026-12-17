#!/usr/bin/env python3
"""tests of remap_stats.py, summarize_all_stats.py and posthoc_summary.py: a made-up finished remap run (gzipped
outputs as after compress_text_files)"""
import gzip, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import posthoc_summary as PS  # noqa: E402
import remap_stats as RS  # noqa: E402


def w(path, text, gz=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with (gzip.open(path, "wt") if gz else open(path, "w")) as fh:
        fh.write(text)


def main():
    root = tempfile.mkdtemp()
    try:
        intra = os.path.join(root, "intra", "imp", "S1")
        w(os.path.join(intra, "Binning", "MetaWrap", "bins.contigs.gz"), "c1\tbin.1\nc2\tbin.1\nc3\tbin.2\n", gz=True)
        d = os.path.join(root, "mgext", "imp", "S1")
        w(os.path.join(d, "status", "all.done"), "")
        w(os.path.join(d, "sample.config.yaml.gz"),
          'steps: "preprocessing assembly analysis taxonomy remap"\nremap:\n  assembly_dir: "%s/intra/imp/__SAMPLE__"\n'
          % root, gz=True)
        w(os.path.join(d, "remapping", "Stats", "mg", "mg.flagstat.txt.gz"),
          "1000 + 0 in total (QC-passed reads + QC-failed reads)\n980 + 0 primary\n20 + 0 secondary\n0 + 0 supplementary\n"
          "0 + 0 duplicates\n0 + 0 primary duplicates\n900 + 0 mapped (90.00% : N/A)\n880 + 0 primary mapped (89.80% : N/A)\n",
          gz=True)
        w(os.path.join(d, "remapping", "annotation", "mg.ID.CDS_counts.tsv.summary.gz"),
          "Status\tremapping/Assembly/mg.reads.sorted.bam\nAssigned\t400\nUnassigned_NoFeatures\t50\n", gz=True)
        w(os.path.join(d, "remapping", "annotation", "mg.mantis.kegg_ko.counts.tsv.summary.gz"),
          "Status\tx\nAssigned\t300\nUnassigned_NoFeatures\t60\n", gz=True)
        w(os.path.join(d, "remapping", "annotation", "mg.mantis.cog.counts.tsv.gz"),        # no .summary (shadow rule)
          "# Program:featureCounts v2.0.6\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tbam\nCOG1\tc1\t1\t9\t+\t9\t10.5\n"
          "COG2\tc2\t1\t9\t+\t9\t4\n", gz=True)
        w(os.path.join(d, "remapping", "Stats", "mg", "mg.bin_abundance.tsv.gz"),
          "bin\tcontigs\tlength\treads\tshare_mapped\tmean_depth\nbin.1\t2\t3000\t500\t0.5\t3\nunbinned\t5\t1000\t300\t0.3\t1\n"
          "bin.2\t1\t500\t200\t0.2\t2\nbin.3\t1\t400\t0\t0\t0\n", gz=True)
        pc = os.path.join(d, "remapping", "annotation", "per_contig_counts", "mg.mantis.kegg_ko.per_contig.counts.tsv.gz")
        w(pc, "# Program:featureCounts v2.0.6; Command:\"featureCounts\" \"-p\" \"--countReadPairs\" \"-f\"\n"
              "Geneid\tChr\tStart\tEnd\tStrand\tLength\tbam\nK1\tc1\t1\t100\t+\t100\t10\nK1\tc3\t1\t100\t+\t100\t4\n"
              "K2\tc2\t1\t100\t+\t100\t6\nK2\tc9\t1\t100\t+\t100\t2\n", gz=True)
        old = os.path.join(d, "remapping", "annotation", "per_bin_counts", "mg.mantis.kegg_ko.per_bin.counts.tsv.gz")
        w(old, "bin\tterm\tcount\nbin.1\tK1\t20.0000\n", gz=True)
        os.utime(old, (1, 1))                                         # older than the recounted per-contig table
        rc = PS.main(["--sample-dir", d, "--what", "remap,bins"])
        assert rc == 0
        rows = [l.rstrip("\n").split("\t") for l in gzip.open(os.path.join(d, "remapping", "Stats", "remap_stats.tsv.gz"), "rt")]
        got = {(r[0], r[1]): r[2] for r in rows[1:]}
        assert rows[0] == ["type", "step", "number"]
        assert got[("mg", "reads")] == "980" and got[("mg", "mapped reads")] == "880", got
        assert got[("mg", "mapped fraction")] == "%.6f" % (880 / 980)
        assert got[("mg", "mapping to CDS")] == "400" and got[("mg", "mapping to kegg_ko")] == "300"
        assert got[("mg", "mapping to cog")] == "14.50", got                         # from the count table
        assert got[("mg", "MAGs with reads")] == "2" and got[("mg", "reads in MAGs")] == "700"
        assert got[("mg", "share in MAGs")] == "0.700000"
        pb = [l.rstrip("\n").split("\t") for l in gzip.open(old, "rt")]
        assert pb[1:] == [["bin.1", "K1", "10.0000"], ["bin.1", "K2", "6.0000"], ["bin.2", "K1", "4.0000"],
                          ["unbinned", "K2", "2.0000"]], pb
        # all_stats from the gzipped files of the run; the old R image is removed on request
        w(os.path.join(d, "Stats", "mg", "mg.read_stats.tsv.gz"),
          "file\tformat\ttype\tnum_seqs\nmg.r1.fq\tFASTQ\tDNA\t100000\nmg.r2.fq\tFASTQ\tDNA\t1234\n", gz=True)
        w(os.path.join(d, "Analysis", "taxonomy", "kraken", "mg.kraken.report.gz"),
          "10\t200\t200\t0\t0\tU\t0\tunclassified\n90\t1800\t10\t0\t0\tR\t1\troot\n1\t5\t5\t0\t0\tS\t2\tx\n", gz=True)
        w(os.path.join(d, "Stats", "mg", "mg.assembly.contig_flagstat.txt.gz"),
          "\n".join(map(str, [1000, 980, 20, 0, 0, 0, 900, 880, 960, 480, 480, 800, 700, 30, 0, 0])) + "\n", gz=True)
        w(os.path.join(d, "Stats", "all_stats.Rdata"), "x")
        assert PS.main(["--sample-dir", d, "--what", "stats", "--remove-rdata"]) == 0
        st = [l.rstrip("\n").split("\t") for l in gzip.open(os.path.join(d, "Stats", "all_stats.tsv.gz"), "rt")]
        assert st[0] == ["type", "step", "number"] and ["mg", "mg.r1.fq", "1e+05"] in st, st
        assert ["mg", "kraken species", "1"] in st and ["mg", "both partners map", "350"] in st, st
        assert not os.path.exists(os.path.join(d, "Stats", "all_stats.Rdata"))
        assert not os.path.exists(os.path.join(d, "Stats", "all_bin_stats.tsv.gz"))     # no binning in this run
        assert os.path.exists(os.path.join(d, "status", "stats.done"))
        # second run: nothing redone
        out = subprocess.run([sys.executable, os.path.join(HERE, "posthoc_summary.py"), "--sample-dir", d, "--what",
                              "remap,bins"], stdout=subprocess.PIPE, universal_newlines=True).stdout
        assert "exists" in out and "0 per-bin tables" in out, out
        # a not finished sample is refused
        os.remove(os.path.join(d, "status", "all.done"))
        r = subprocess.run([sys.executable, os.path.join(HERE, "posthoc_summary.py"), "--sample-dir", d],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        assert r.returncode != 0 and "not finished" in r.stderr
        print("all tests passed")
    finally:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    main()
