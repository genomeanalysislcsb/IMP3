#!/usr/bin/env python3
"""IMP3 sample summary: Stats/all_stats.tsv (type, step, number) and, with binning, Stats/all_bin_stats.tsv.

Python version of the former summarize_all_stats.R: same rows, order, columns and number formatting (numbers are
written as R wrote them, e.g. 1e+05); the R image Stats/all_stats.Rdata is no longer written. Two deliberate
differences: the total assembly length is written also above 2^31 (R wrote NA there, integer overflow), and Mantis
databases are found by the exact file name <omic>.mantis.<db>.counts.tsv.summary (R matched any file name
containing the omic).

Reads (relative to the sample folder; every file also as .gz, so finished runs can be summarised afterwards):
  Stats/<omic>/<omic>.read_stats.tsv                          preprocessing (step = file, number = num_seqs)
  Analysis/taxonomy/kraken/<omic>.kraken.report               classified / unclassified reads, species, genera
  Analysis/taxonomy/bracken/<omic1>/{G,S}.bracken             genera, species (first omic)
  Analysis/taxonomy/mOTUs/<omic>.mOTU.counts.tsv              mOTU mapping reads, species, genera
  Stats/<omic>/<ass>.assembly.contig_flagstat.txt             reads mapping to the assembly
  Analysis/annotation/<omic>.mantis.<db>.counts.tsv[.summary] reads per Mantis database, categories
  Stats/<ass>/<ass>.assembly.length.txt, Stats/<omic>/<ass>.assembly.{contig_depth.txt,thresholds.bed.gz}
  Analysis/taxonomy/kraken/<ass>.kraken.contig.unfiltered.report
  Analysis/annotation/annotation_CDS_RNA_hmms.gff (else bakta/annotation.filt.gff), Stats/<omic>/<omic>.gene.len,
  Stats/<omic>/<omic>.gene_depth.avg
  Stats/<ass>/<ass>.bins.tsv, Binning/MetaWrap/bins/<bin>/contigs.bed (else Binning/MetaWrap/bins.contigs),
  Analysis/taxonomy/mOTU_links/bestPresentHitPhylogeny.tsv

Snakemake (rule gather_stats): params ass, types; output[0] all_stats.tsv, output[1] (with binning) all_bin_stats.tsv.
Standalone: summarize_all_stats.py --sample-dir imp/S --ass mgmt --types "mg mt" --out-tsv x.tsv [--out-bins y.tsv]
"""
import argparse, collections, glob, gzip, locale, math, os, re, sys

INT_MAX = 2147483647


# ------------------------------------------------------------------------------- numbers as R writes them
def r_dbl(x):
    """a double as R's as.character / write.table writes it: up to 15 significant digits, fixed notation unless
    the scientific one is shorter"""
    if x is None:
        return "NA"
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == 0:
        return "0"
    mant, exp = ("%.14e" % x).split("e")
    mant = mant.rstrip("0").rstrip(".")
    e = int(exp)
    sci = "%se%s%02d" % (mant, "-" if e < 0 else "+", abs(e))
    sig = len(mant.replace("-", "").replace(".", ""))
    dec = max(0, sig - 1 - e)
    fix = "%.*f" % (dec, float(mant + "e" + exp))
    return sci if len(sci) < len(fix) else fix


def r_int(x):
    return "NA" if x is None else "%d" % x


def r_fmt(v, kind):
    if kind == "chr":
        return "NA" if v is None else str(v)
    if kind == "lgl":
        return "NA" if v is None else ("TRUE" if v else "FALSE")
    return r_int(v) if kind == "int" else r_dbl(v)


class Column:
    """the 'number' column of statsTab: R rbinds data frames, so the column is integer, double or character, and
    numbers are turned into text (as.character) at the moment a character block is added"""

    def __init__(self):
        self.kind, self.vals = None, []

    def add(self, vals, kind):
        if self.kind is None:
            self.kind, self.vals = kind, list(vals)
        elif self.kind == "chr":
            self.vals += [v if kind == "chr" else r_fmt(v, kind) for v in vals]
        elif kind == "chr":
            self.vals = [r_fmt(v, self.kind) for v in self.vals] + list(vals)
            self.kind = "chr"
        else:
            self.kind = "dbl" if "dbl" in (self.kind, kind) else "int"
            self.vals += list(vals)

    def strings(self):
        return [r_fmt(v, self.kind) for v in self.vals]


# --------------------------------------------------------------------------------------- reading files
def gz(path):
    """path or path.gz, whichever exists (None if neither)"""
    for p in (path, path + ".gz"):
        if os.path.exists(p):
            return p
    return None


def lines(path):
    p = gz(path)
    if not p:
        return []
    with (gzip.open(p, "rt") if p.endswith(".gz") else open(p)) as fh:
        return fh.read().splitlines()


def table(path, header=False, comment=None):
    """tab-separated rows as read.delim reads them (empty lines skipped, optional comment character)"""
    head, out = None, []
    for ln in lines(path):
        if comment and comment in ln:
            ln = ln[:ln.index(comment)]
        if not ln.strip():
            continue
        f = ln.split("\t")
        if header and head is None:
            head = f
        else:
            out.append(f)
    return (head or [], out) if header else out


def make_names(names):
    """R's make.names(unique = TRUE), as read.delim names columns"""
    out, seen = [], set()
    for n in names:
        s = re.sub(r"[^A-Za-z0-9._]", ".", n)
        if not s or not (s[0].isalpha() or (s[0] == "." and not (len(s) > 1 and s[1].isdigit()))):
            s = "X" + s
        k, i = s, 0
        while k in seen:
            i += 1
            k = "%s.%d" % (s, i)
        seen.add(k)
        out.append(k)
    return out


RE_INT = re.compile(r"^\s*[-+]?\d+\s*$")
RE_DBL = re.compile(r"^\s*([-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?|[-+]?Inf|NaN)\s*$")
LGL = {"T": True, "TRUE": True, "true": True, "True": True, "F": False, "FALSE": False, "false": False, "False": False}


def convert(vals):
    """R's type.convert of a column read by read.delim: (kind, values) with kind lgl, int, dbl or chr"""
    na = lambda v: v is None or v == "NA" or v.strip() == ""
    rest = [v for v in vals if not na(v)]
    if all(v in LGL for v in rest):
        return "lgl", [None if na(v) else LGL[v] for v in vals]
    if all(RE_INT.match(v) and abs(int(v)) <= INT_MAX for v in rest):
        return "int", [None if na(v) else int(v) for v in vals]
    if all(RE_DBL.match(v) for v in rest):
        return "dbl", [None if na(v) else float(v.strip()) for v in vals]
    return "chr", [None if v is None or v == "NA" else v for v in vals]


def column(rows, i):
    return convert([r[i] if len(r) > i else None for r in rows])


def r_sum_int(vals):
    return sum(vals)                       # R: NA above 2^31 (integer overflow); here the real total


def collate_key():
    """sort key of R's sort() on text (the locale's collation; C if no UTF-8 locale is available)"""
    for loc in (os.environ.get("LC_COLLATE") or os.environ.get("LANG") or "", "en_US.UTF-8", "C.UTF-8"):
        try:
            if loc:
                locale.setlocale(locale.LC_COLLATE, loc)
                return locale.strxfrm
        except locale.Error:
            continue
    return lambda s: s


def table_sorted(values, key):
    """sort(table(x), decreasing = TRUE): counts per value (NA left out), ties in collation order"""
    c = collections.Counter(v for v in values if v is not None)
    names = sorted(c, key=key)
    return sorted(((n, c[n]) for n in names), key=lambda kv: -kv[1])


def n50(lengths):
    """as the former R function: the length of the last contig whose cumulative sum is below half the total"""
    tot, cum, idx = sum(lengths), 0, None
    cl = sorted(lengths, reverse=True)
    for i, x in enumerate(cl):
        cum += x
        if cum < tot / 2:
            idx = i
    return cl[idx] if idx is not None else None


def rround(x):
    return float(round(x)) if x is not None and not math.isnan(x) else x   # half to even, as R


# --------------------------------------------------------------------------------------------- summary
def summarize(base, ass, types, out_tsv, out_bins=None, log=print):
    P = lambda *x: os.path.join(base, *x)
    steps, number = [], Column()

    def add(type_, names, vals, kind):
        steps.extend((type_, n) for n in names)
        number.add(vals, kind)

    # preprocessing
    if gz(P("Stats", types[0], "%s.read_stats.tsv" % types[0])):
        log("Reading read stats.")
        for t in types:
            head, rs = table(P("Stats", t, "%s.read_stats.tsv" % t), header=True)
            kind, vals = column(rs, head.index("num_seqs"))
            add(t, [r[head.index("file")] for r in rs], vals, kind)
    # Kraken2 / Bracken
    if gz(P("Analysis", "taxonomy", "kraken", "%s.kraken.report" % types[0])):
        log("Reading Kraken results.")
        for t in types:
            k = table(P("Analysis", "taxonomy", "kraken", "%s.kraken.report" % t))
            kind, v2 = column(k, 1)
            ranks = [r[5] if len(r) > 5 else None for r in k]
            add(t, ["kraken classified reads", "kraken unclassified reads", "kraken species", "kraken genera"],
                [v2[1] if len(v2) > 1 else None, v2[0], ranks.count("S"), ranks.count("G")],
                "dbl" if kind == "dbl" else "int")
    for lvl, name in (("G", "bracken genera"), ("S", "bracken species")):
        p = P("Analysis", "taxonomy", "bracken", types[0], "%s.bracken" % lvl)
        if gz(p):
            head, rs = table(p, header=True)
            i = head.index("name")
            add(types[0], [name], [sum(1 for r in rs if r[i] != "unclassified")], "int")
    # mOTUs
    if gz(P("Analysis", "taxonomy", "mOTUs", "%s.mOTU.counts.tsv" % types[0])):
        log("Reading mOTU results.")
        for t in types:
            p = P("Analysis", "taxonomy", "mOTUs", "%s.mOTU.counts.tsv" % t)
            if len([x for x in lines(p) if x.strip()][:2]) > 1:
                m = table(p, comment="#")
                kind, v2 = column(m, 1)
                add(t, ["mOTU mapping reads", "mOTU species", "mOTU genera"],
                    [v2[0], sum(1 for r in m if "s__" in r[0]), sum(1 for r in m if "g__" in r[0])],
                    "dbl" if kind == "dbl" else "int")
    # reads mapping to the assembly (samtools flagstat numbers: 16 lines since samtools 1.13, 13 before)
    if gz(P("Stats", types[0], "%s.assembly.contig_flagstat.txt" % ass)):
        log("Reading map stats.")
        for t in types:
            fv = []
            for x in lines(P("Stats", t, "%s.assembly.contig_flagstat.txt" % ass)):
                try:
                    fv.append(float(x))
                except ValueError:
                    fv.append(float("nan"))
            if len(fv) >= 16:
                primary, pmapped, paired, read1, both, single = fv[1], fv[7], fv[8], fv[9], fv[12], fv[13]
            else:
                total, sec, sup, mapped = fv[0], fv[1], fv[2], fv[4]
                paired, read1, both, single = fv[5], fv[6], fv[9], fv[10]
                primary, pmapped = total - sec - sup, mapped - sec - sup
            add(t, ["paired reads", "se reads", "primary lines in bam", "segments mapped", "both partners map",
                    "one partner maps"], [read1, primary - paired, primary, pmapped, both / 2, single], "dbl")
    # reads assigned per Mantis database
    fc_sum, dbs = {}, []
    for t in types:
        fc_sum[t] = {}
        for p in sorted(glob.glob(P("Analysis", "annotation", "%s.mantis.*.counts.tsv.summary" % t)) +
                        glob.glob(P("Analysis", "annotation", "%s.mantis.*.counts.tsv.summary.gz" % t))):
            db = re.sub(r"\.counts\.tsv\.summary(\.gz)?$", "", os.path.basename(p))[len(t) + len(".mantis."):]
            fc_sum[t].setdefault(db, p)
            if db not in dbs:
                dbs.append(db)
    if dbs:
        log("Reading map stats for features: %s" % " ".join(dbs))
        for t in types:
            vals, numeric_only = [], True
            for db in dbs:
                p = fc_sum[t].get(db)
                v = 0.0
                if p:
                    head, rs = table(p, header=True)
                    if lines(p) and rs and len(head) >= 3:
                        a, b = column(rs[:1], 1), column(rs[:1], 2)
                        s = (a[1][0] + b[1][0]) if a[1][0] is not None and b[1][0] is not None else 0
                        both_int = a[0] == "int" and b[0] == "int" and abs(s) <= INT_MAX
                        v = r_int(s) if both_int or s == 0 else r_dbl(s)
                        numeric_only = False
                vals.append(v)
            add(t, ["mapping to %s" % db for db in dbs], vals if numeric_only else
                [v if isinstance(v, str) else r_dbl(v) for v in vals], "dbl" if numeric_only else "chr")
    # assembly
    contig_length, depth_ass = [], {}
    if gz(P("Stats", ass, "%s.assembly.length.txt" % ass)):
        log("Reading assembly stats.")
        contig_length = [(r[0], int(r[1])) for r in table(P("Stats", ass, "%s.assembly.length.txt" % ass))]
        lens = [x for _, x in contig_length]
        add(ass, ["contigs", "total assembly length", "N50", "mean contig length"],
            [len(lens), r_sum_int(lens), n50(lens), rround(math.fsum(lens) / len(lens)) if lens else float("nan")],
            "dbl")
        for t in types:
            dep = [(r[0], float(r[1])) for r in table(P("Stats", t, "%s.assembly.contig_depth.txt" % ass))]
            depth_ass[t] = dep
            _, br = table(P("Stats", t, "%s.assembly.thresholds.bed.gz" % ass), header=True)
            x1 = [float(r[4]) for r in br]                     # columns 5:7 of mosdepth thresholds: >=1X, >=10X, >=30X
            x10 = [float(r[5]) for r in br]
            x30 = [float(r[6]) for r in br]
            add(t, ["contigs_max_depth", "contigs_mean_depth>0", "contigs_mean_depth>1", "contigs_breadth>0",
                    "contigs_breadth>=1", "contigs_breadth>=10", "contigs_breadth>=30"],
                [rround(max(d for _, d in dep)), len(dep), sum(1 for _, d in dep if d >= 1), sum(1 for x in x1 if x > 0),
                 sum(1 for x in x1 if x >= 1), sum(1 for x in x10 if x >= 1), sum(1 for x in x30 if x >= 1)], "dbl")
    # contigs classified by Kraken2
    kr = lines(P("Analysis", "taxonomy", "kraken", "%s.kraken.contig.unfiltered.report" % ass))
    if kr:
        f = kr[1].split("\t") if len(kr) > 1 else []
        try:
            v = float(f[1])
        except (IndexError, ValueError):
            v = None
        add(ass, ["kraken classified contigs"], [v], "dbl")
    # annotation
    gff = []
    for g in (P("Analysis", "annotation", "annotation_CDS_RNA_hmms.gff"), P("Analysis", "annotation", "bakta", "annotation.filt.gff")):
        if gz(g):
            for ln in lines(g):
                if ln.startswith("##FASTA"):
                    break
                f = ln.split("\t")
                if len(f) >= 9:
                    gff.append(f)
            break
    gene_depth = {}
    if gz(P("Stats", types[0], "%s.gene.len" % types[0])):
        log("Reading annotation stats.")
        gl = [float(r[1]) for r in table(P("Stats", types[0], "%s.gene.len" % types[0]))]
        cats = []
        for db in dbs:
            p = fc_sum[types[0]].get(db)
            p = gz(re.sub(r"\.summary(\.gz)?$", "", p)) if p else None
            cats.append(float(len(lines(p)) - 2) if p else None)
        feats = collections.Counter(f[2] for f in gff)
        add(ass, ["genes", "mean gene length", "CDSs", "rRNAs", "tmRNAs", "tRNAs"] + dbs + ["%s categories" % d for d in dbs],
            [len(gl), rround(math.fsum(gl) / len(gl)) if gl else float("nan"), feats["CDS"], feats["rRNA"],
             feats["tmRNA"], feats["tRNA"]] + [sum(1 for f in gff if (";%s=" % d) in f[8]) for d in dbs] + cats, "dbl")
        for t in types:
            gd = [(r[3], float(r[4])) for r in table(P("Stats", t, "%s.gene_depth.avg" % t))]
            gene_depth[t] = gd
            add(t, ["max_gene_depth", "genes_mean_depth>0"],
                [rround(max(d for _, d in gd)) if gd else None, sum(1 for _, d in gd if d > 0)], "dbl")
    # binning
    bin_out = None
    bin_in = gz(P("Stats", ass, "%s.bins.tsv" % ass))
    if bin_in:
        if os.path.getsize(bin_in) == 0 or not lines(bin_in):
            bin_out = []                                            # empty all_bin_stats.tsv, as before
        else:
            log("Reading binning stats.")
            bin_out, names, vals = bin_summary(base, ass, types, dbs, gff, contig_length, depth_ass, gene_depth)
            add(ass, names, vals, "dbl")
    with open(out_tsv, "w") as fh:
        fh.write("type\tstep\tnumber\n")
        for (t, s), n in zip(steps, number.strings()):
            fh.write("%s\t%s\t%s\n" % (t, s, n))
    if out_bins and bin_out is not None:
        with open(out_bins, "w") as fh:
            for r in bin_out:
                fh.write(r + "\n")
    elif out_bins:
        open(out_bins, "w").close()
    return len(steps)


EXTRA = ["complete_16S", "partial_16S", "complete_23S", "partial_23S", "any_5S", "tRNAs", "mean_coverage_depth",
         "genes", "expressed_genes", "essential_genes", "unique_essential_genes", "mOTU_phyla", "mOTU_genera", "mOTUs"]
MOTU_COLS = ["subjectID", "queryID", "percIdentity", "alignmentLength", "mismatches", "gapOpens", "q.start", "q.end",
             "s.start", "s.end", "evalue", "bitScore", "kingdom", "phylum", "class", "order", "family", "genus", "mOTU"]


def read_motu_links(path):
    ls_ = lines(path)
    if not ls_ or not ls_[0].split():
        return []
    if not ls_[0].split()[0].startswith("="):
        head, rs = table(path, header=True)
        head = make_names(head)
    elif len(ls_) > 1:
        head, rs = MOTU_COLS, table(path, comment="=")
    else:
        return []
    out = []
    for r in rs:
        d = dict(zip(head, r))
        out.append({k: (None if d.get(k) in (None, "NA") else d[k]) for k in ("queryID", "phylum", "genus", "mOTU")})
    return out


def bin_summary(base, ass, types, dbs, gff, contig_length, depth_ass, gene_depth):
    P = lambda *x: os.path.join(base, *x)
    head, rs = table(P("Stats", ass, "%s.bins.tsv" % ass), header=True)
    head = make_names(head)
    ib = head.index("Bin")
    rs = [r + [None] * (len(head) - len(r)) for r in rs]
    rs = [r for r in rs if r[ib] not in ("", None, "NA", "Bin")]
    bins_contigs = table(P("Binning", "MetaWrap", "bins.contigs"))
    len_of = dict(contig_length)
    dep_mg = dict(depth_ass.get("mg", []))
    motu = read_motu_links(P("Analysis", "taxonomy", "mOTU_links", "bestPresentHitPhylogeny.tsv"))
    key = collate_key()
    by_contig = collections.defaultdict(list)
    for g in gff:
        by_contig[g[0]].append(g)
    extra = {}
    for r in rs:
        b = r[ib]
        v = dict((c, 0.0) for c in EXTRA)
        bed = P("Binning", "MetaWrap", "bins", b, "contigs.bed")
        contigs = [x[0] for x in table(bed)] if gz(bed) else [x[0] for x in bins_contigs if len(x) > 1 and x[1] == b]
        feats = [g for c in sorted(set(contigs)) for g in by_contig.get(c, [])]
        feats.sort(key=lambda g: g[-1] is None)                    # (order does not matter for the counts)
        prods = [re.sub(r".+;product=", "", g[8]) for g in feats if g[2] != "CDS"]
        if prods:
            v["complete_16S"] = float(sum(1 for p in prods if "16S ribosomal RNA" in p and "partial" not in p))
            v["partial_16S"] = float(sum(1 for p in prods if "16S ribosomal RNA" in p and "partial" in p))
            v["complete_23S"] = float(sum(1 for p in prods if "23S ribosomal RNA" in p and "partial" not in p))
            v["partial_23S"] = float(sum(1 for p in prods if "23S ribosomal RNA" in p and "partial" in p))
            v["any_5S"] = float(sum(1 for p in prods if "5S ribosomal RNA" in p))
            v["tRNAs"] = float(len(set(p for p in prods if "tRNA" in p)))
        if "mg" in types:
            pairs = [(dep_mg.get(c, 0.0), len_of[c]) for c in sorted(contigs) if c in len_of]
            den = math.fsum(w for _, w in pairs)
            v["mean_coverage_depth"] = math.fsum(d * w for d, w in pairs) / den if den else float("nan")
        cds_attr = [g[8] for g in feats if g[2] == "CDS"]
        cds = [re.sub(r"ID=([^;]+);.+", r"\1", a) for a in cds_attr]
        v["genes"] = float(len(cds))
        cset = set(cds)
        if "mt" in types:
            v["expressed_genes"] = float(sum(1 for g, d in gene_depth.get("mt", []) if g in cset and d > 0))
        if "essential" in dbs:
            ess = [re.sub(r".+;essential=([^;]+);*", r"\1", a) for a in cds_attr if "essential=" in a]
            v["essential_genes"], v["unique_essential_genes"] = float(len(ess)), float(len(set(ess)))
        elif "is_essential_gene" in dbs:
            v["essential_genes"] = float(sum(1 for a in cds_attr if "is_essential_gene=" in a))
        mm = [m for m in motu if m["queryID"] in cset]
        for col, k in (("mOTU_phyla", "phylum"), ("mOTU_genera", "genus"), ("mOTUs", "mOTU")):
            tt = table_sorted([None if m[k] is None else re.sub(r"[0-9NA]+ ", "", m[k], count=1) for m in mm], key)
            if tt:
                v[col] = ";".join("%s(%d)" % kv for kv in tt)
        extra[b] = v
    # merge(binTab, rnas_bin_tab, by.x = "Bin", by.y = 0): Bin first, rows sorted by Bin
    rs = sorted(rs, key=lambda r: key(r[ib]))
    order = [ib] + [i for i in range(len(head)) if i != ib]
    cols = [column(rs, i) for i in order]
    ekind = {c: ("chr" if any(isinstance(extra[r[ib]][c], str) for r in rs) else "dbl") for c in EXTRA}
    out = ["\t".join([head[i] for i in order] + EXTRA)]
    for j, r in enumerate(rs):
        out.append("\t".join([r_fmt(c[1][j], c[0]) for c in cols] +
                             [(lambda x: x if isinstance(x, str) else r_dbl(x))(extra[r[ib]][c]) for c in EXTRA]))

    def num(names):
        low = [h.lower() for h in head]
        for n in names:
            if n in low:
                i = low.index(n)
                return [None if v is None else float(v) for v in convert([r[i] for r in rs])[1]] \
                    if convert([r[i] for r in rs])[0] in ("int", "dbl") else [None] * len(rs)
        return [None] * len(rs)

    comp, cont, size = num(["completeness"]), num(["contamination"]), num(["size", "genome_size"])
    e = [extra[r[ib]] for r in rs]
    ok = lambda x: x is not None and not math.isnan(x)
    hq = [ok(c) and ok(k) and c > 90 and k < 5 for c, k in zip(comp, cont)]
    rna_all = [(x["complete_16S"] + x["partial_16S"]) > 0 and (x["complete_23S"] + x["partial_23S"]) > 0 and
               x["any_5S"] > 0 and x["tRNAs"] >= 18 for x in e]
    names = ["total_bins", "HQ_drafts", "HQ_drafts_partial_RNAs", "HQ_drafts_minus_RNAs", "MQ_drafts", "LQ_drafts",
             "binned_length"]
    vals = [len(rs),
            sum(1 for h, x in zip(hq, e) if h and x["complete_16S"] > 0 and x["complete_23S"] > 0 and x["any_5S"] > 0
                and x["tRNAs"] >= 18),
            sum(1 for h, x, a in zip(hq, e, rna_all) if h and a and not (x["complete_16S"] > 0 and x["complete_23S"] > 0)),
            sum(1 for h, a in zip(hq, rna_all) if h and not a),
            sum(1 for c, k, h in zip(comp, cont, hq) if ok(c) and ok(k) and c >= 50 and k < 10 and not h),
            sum(1 for c, k in zip(comp, cont) if ok(c) and ok(k) and c < 50 and k < 10),
            math.fsum(x for x in size if ok(x))]
    return out, names, vals


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-dir", default=".")
    ap.add_argument("--ass", required=True, help="assembly prefix: mgmt, mg or mt")
    ap.add_argument("--types", required=True, help="omics, e.g. 'mg mt'")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-bins", default=None)
    a = ap.parse_args(argv)
    n = summarize(a.sample_dir, a.ass, a.types.split(), a.out_tsv, a.out_bins)
    print("summarize_all_stats: %d rows -> %s" % (n, a.out_tsv))
    return 0


if __name__ == "__main__":
    if "snakemake" in globals():
        sm = globals()["snakemake"]
        tps = sm.params.types if isinstance(sm.params.types, (list, tuple)) else str(sm.params.types).split()
        ass_ = sm.params.ass[0] if isinstance(sm.params.ass, (list, tuple)) else str(sm.params.ass)
        with open(sm.log[0], "w") as lg:
            def _log(msg):
                lg.write(msg + "\n")
            n = summarize(".", ass_, list(tps), sm.output[0], sm.output[1] if len(sm.output) > 1 else None, _log)
            _log("summarize_all_stats: %d rows" % n)
    else:
        sys.exit(main())
