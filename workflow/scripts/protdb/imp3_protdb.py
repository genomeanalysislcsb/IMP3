#!/usr/bin/env python3
"""imp3 protdb: protein search databases of an IMP3 project for metaproteomics, non-redundant, with one unified
annotation per protein.

Proteins: the IMP3 CDS (Bakta gene calls) and the smORFs of `imp3 smorf` of every finished sample, translated from
the GFF and the assembly (table 11, first codon as M, as Bakta / the smORF module). Host proteins are not taken
from the samples (IMP3's per-sample proteomics.final.faa.gz is not used); a host proteome and cRAP can be added to
every database at the end (--host, --crap).

One ID per distinct sequence, in every database: <prefix>_<16 hex of the MD5 of the sequence>; the same protein has
the same ID in every run and in every database, and samples added later do not change existing IDs.

Steps (all = collect + merge + db):

  collect   per sample (in parallel; skipped when parts/<sample>/collect.done exists, --force redoes it):
            parts/<sample>/members.tsv.gz, bucket_NN.tsv.gz (with sequence), proteins.faa.gz (the sample's distinct
            proteins). Per copy: contig, position, complete gene (start and stop codon), Mantis terms and product
            from the GFF, smORF attributes and read support (Analysis/smORF/<sample>.smorf_table.tsv), lineage of
            the contig (IMP3 contigtax, Analysis/taxonomy/mmseqs2/*.mmseqs2.contig.lca.tsv.gz).
  merge     per hash bucket (in parallel): one record per distinct sequence ->
            proteins.nr.faa.gz, proteins.members.tsv.gz (every copy), proteins.annotation.tsv.gz:
              unified annotation over the copies of all samples: per annotation type, the identifiers carried by at
              least --min-support of the annotated copies (the others in 'alternatives' with their counts; Mantis'
              consensus already ran per sample), most frequent informative product (generic descriptions as in
              Mantis left out), complete gene in any copy, lineage = lowest common ancestor of the copies' contig
              lineages; smORF evidence: support (MG/MT reads), gmsc (GMSC family / homolog), pfam, start (start
              codon confirmed), rbs (RBS motif), samples2 (in >= 2 samples), validated (metaproteomics).
  db        search databases for the chosen scopes (--scope sample,group,cohort; --groups for 'group'):
              dbs/sample/<sample>.faa.gz, dbs/group/<name>.faa.gz, dbs/cohort/cohort.faa.gz
            Each database holds the distinct proteins of its samples, minus new smORFs without the evidence named in
            --smorf-evidence (IMP3 CDS <= 100 aa are gene calls and always kept), and with contained sequences
            folded: a protein that is an exact substring of a longer protein in the same database (fragments at
            contig ends, alternative start codons, smORFs inside a CDS) is dropped from that database and recorded
            in <name>.folded.tsv.gz (fragment, container). Candidates from MMseqs2 (easy-linclust, 100 % identity,
            full coverage of the shorter sequence; --mmseqs), every pair checked as an exact substring. Then host
            (--host: deduplicated, ids <host-prefix>_<hash>, entries identical to a microbial protein of the
            database left out and listed in <name>.host_identical.tsv) and cRAP (--crap, unchanged).
  families  (with db / all, or alone) --families 0.95,0.5: MMseqs2 clusters of all distinct proteins of the project
            (proteins.nr.faa.gz, all samples, whatever --scope says) -> protein_families_<id>.tsv.gz (family =
            representative, protein); settings and family counts in the log. --families-cov (0.8), --families-cov-mode
            (0: both sequences covered, so fragments do not join full-length proteins; 1: the member covered),
            --families-mode (auto: easy-linclust from 0.9 identity on, else easy-cluster), --families-args (further
            MMseqs2 options, e.g. '--linclust-version 1' for MMseqs2 >= 19 to reproduce release 18).

Usage:
  imp3_protdb.py all --project <IMP3 project> --out <project>/protdb --prefix EXPO --scope sample,cohort \\
      [--groups groups.tsv] [--host human.faa] [--crap crap.fasta] [--mmseqs mmseqs] [--threads 16]
Only samples with status/all.done (and status/smorf.done unless --no-smorf-required) are taken.
Python standard library only; MMseqs2 for folding and families.
"""
import argparse, collections, shlex, glob, gzip, hashlib, math, multiprocessing as mp, os, re, shutil, subprocess, sys, time
from urllib.parse import unquote

BUCKETS = 64
TERMS = ("kegg_ko", "pfam", "cog", "enzyme_ec", "go", "tigrfam", "cazy", "tcdb", "arcog", "eggnog", "kegg_module",
         "kegg_pathway", "kegg_reaction")
SMORF_ATTRS = ("smorf_id", "smorf_set", "smorf_status", "smorf_start", "smorf_rbs", "smorf_gmsc", "smorf_gmsc_family",
               "smorf_gmsc_quality", "smorf_pfam", "smorf_region")
MEMBER_COLS = ["id", "sample", "protein", "source", "contig", "start", "end", "strand", "length", "complete",
               "product", "gene"] + list(TERMS) + list(SMORF_ATTRS) + ["smorf_support", "lineage"]
N_MEMBER_OUT = 10                                  # columns of proteins.members.tsv.gz (id .. complete)
EVIDENCE = ("support", "gmsc", "pfam", "start", "rbs", "samples2", "validated")
DEFAULT_EVIDENCE = "support,gmsc,pfam,start,rbs,samples2,validated"
STARTS = ("ATG", "GTG", "TTG")
# generic descriptions, as in Mantis' consensus (remove_trash_descriptions)
TRASH = {"enzyme", "domain", "protein", "unknown function", "domain of unknown function", "protein of unknown function",
         "uncharacterised protein family", "unknown protein family", "uncharacterized protein", "uncharacterised protein",
         "uncharacterised conserved protein", "uncharacterized conserved protein", "hypothetical protein"}
TRASH_RX = re.compile(r"(protein|domain|family|repeat|region) (of|with) unknown function")
CODE11 = {}
_b = "TCAG"
for i, a in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    CODE11[_b[i // 16] + _b[(i // 4) % 4] + _b[i % 4]] = a
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def zopen(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def first(*pats):
    for p in pats:
        hits = sorted(glob.glob(p))
        if hits:
            return hits[0]
    return None


def translate(dna):
    """-> (protein, complete): table 11, a start codon (ATG / GTG / TTG) read as M, final stop removed; complete =
    start codon and a stop codon at the end"""
    aa = "".join(CODE11.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))
    if not aa:
        return "", False
    start = dna[:3] in STARTS                 # alternative start codons (GTG, TTG) are read as M; a gene running
    complete = start and aa.endswith("*")      # off the contig start keeps its first residue
    return (("M" + aa[1:]) if start else aa).rstrip("*"), complete


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with zopen(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def iter_fasta(path):
    name, head, buf = None, "", []
    with zopen(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, head, "".join(buf)
                head = line[1:].rstrip("\n")
                name, buf = head.split()[0] if head.strip() else "", []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, head, "".join(buf)


def attrs(s):
    out = {}
    for x in s.strip().rstrip(";").split(";"):
        if "=" in x:
            k, v = x.split("=", 1)
            out[k.strip()] = unquote(v.strip())
    return out


def clean(v):
    return v.replace("\t", " ").replace("\n", " ") if v else ""


def protein_id(seq, prefix):
    return "%s_%s" % (prefix, hashlib.md5(seq.encode()).hexdigest()[:16])


def bucket_of(pid):
    return int(pid.rsplit("_", 1)[1][:2], 16) % BUCKETS


def informative(d):
    x = d.strip().lower()
    return bool(x) and x not in TRASH and not TRASH_RX.search(x)


# ---------------------------------------------------------------------------------------------------- collect
def sample_inputs(d):
    ann = d + "/Analysis/annotation"
    gff = first(ann + "/annotation_CDS_RNA_hmms_smORF.gff.gz", ann + "/annotation_CDS_RNA_hmms_smORF.gff",
                ann + "/annotation_CDS_RNA_hmms.gff.gz", ann + "/annotation_CDS_RNA_hmms.gff")
    asm = first(*[d + "/Assembly/%s.assembly.merged.%s" % (t, x) for t in ("mgmt", "mg", "mt") for x in ("fa.gz", "fa")])
    smt = first(d + "/Analysis/smORF/*.smorf_table.tsv", d + "/Analysis/smORF/*.smorf_table.tsv.gz")
    lca = first(d + "/Analysis/taxonomy/mmseqs2/*.mmseqs2.contig.lca.tsv.gz",
                d + "/Analysis/taxonomy/mmseqs2/*.mmseqs2.contig.lca.tsv")
    return gff, asm, smt, lca


def read_support(path):
    """smORF id -> support (MG+MT / MG only / MT only / none)"""
    out = {}
    if not path:
        return out
    with zopen(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        if "smORF" not in head or "support" not in head:
            return out
        i, j = head.index("smORF"), head.index("support")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i, j):
                out[f[i]] = f[j]
    return out


def read_lineages(path):
    """contig -> GTDB lineage (last column of the MMseqs2 LCA table; unclassified contigs left out)"""
    out = {}
    if not path:
        return out
    with zopen(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[1] not in ("0", "1") and f[-1] and f[-1] != "-":
                out[f[0]] = f[-1]
    return out


def pfam_accessions(value, names, dropped=None):
    """Pfam terms of a gene as accessions of the Pfam release in use only: Mantis reports names and accessions
    (Mur_ligase_C,PF02875); names are turned into accessions (Pfam-A.hmm / Mantis metadata), versions dropped. With a
    name table (names), names it does not know (other annotation sources with another Pfam release) are left out
    and counted in dropped; without one, terms are kept as they are."""
    out = []
    for t in value.split(","):
        t = t.strip()
        if not t:
            continue
        if re.match(r"^PF\d{5}(\.\d+)?$", t):
            t = t.split(".")[0]
        elif names:
            if t not in names:
                if dropped is not None:
                    dropped[t] += 1
                continue
            t = names[t]
        if t not in out:
            out.append(t)
    return ",".join(sorted(out))


def collect_one(job):
    name, d, out, prefix, force, pfam_names_ = job
    pd_ = os.path.join(out, "parts", name)
    done = os.path.join(pd_, "collect.done")
    if os.path.exists(done) and not force:
        return name, "skipped (collect.done)"
    t0 = time.time()
    gff, asm, smt, lca = sample_inputs(d)
    if not gff or not asm:
        return name, "missing GFF (%s) or assembly (%s)" % (gff, asm)
    seqs = read_fasta(asm)
    pfam_dropped = collections.Counter()
    support = read_support(smt)
    lineage = read_lineages(lca)
    tmp = pd_ + ".tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    bfh = [gzip.open(os.path.join(tmp, "bucket_%02d.tsv.gz" % b), "wt", compresslevel=3) for b in range(BUCKETS)]
    mfh = gzip.open(os.path.join(tmp, "members.tsv.gz"), "wt", compresslevel=3)
    mfh.write("\t".join(MEMBER_COLS) + "\n")
    own = {}
    n = n_new = n_bad = n_lin = 0
    with zopen(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("##FASTA"):
                    break
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            c, s0, e0, st = f[0], int(f[3]), int(f[4]), f[6]
            if c not in seqs or (e0 - s0 + 1) % 3:
                n_bad += 1
                continue
            dna = seqs[c][s0 - 1:e0]
            if st == "-":
                dna = dna.translate(COMP)[::-1]
            prot, complete = translate(dna)
            if not prot or "*" in prot:
                n_bad += 1
                continue
            a = attrs(f[8])
            new_smorf = f[1] == "smORF_module"
            source = "smorf_new" if new_smorf else ("smorf_imp3" if (a.get("smORF") == "true" or a.get("smorf_set"))
                                                    else "cds")
            n_new += new_smorf
            sid = a.get("smorf_id") or (a.get("ID") if new_smorf else "")
            lin = lineage.get(c, "")
            n_lin += bool(lin)
            pid = protein_id(prot, prefix)
            row = [pid, name, a.get("ID") or a.get("locus_tag", ""), source, c, str(s0), str(e0), st, str(len(prot)),
                   "1" if complete else "0", clean(a.get("product", "")), clean(a.get("gene", ""))] + \
                  [pfam_accessions(clean(a.get(t, "")), pfam_names_, pfam_dropped) if t == "pfam" else clean(a.get(t, ""))
                   for t in TERMS] + [clean(a.get(k, "")) for k in SMORF_ATTRS] + \
                  [clean(support.get(sid, "")) if sid else "", clean(lin)]
            mfh.write("\t".join(row) + "\n")
            bfh[bucket_of(pid)].write("\t".join(row) + "\t" + prot + "\n")
            own.setdefault(pid, prot)
            n += 1
    mfh.close()
    for h in bfh:
        h.close()
    with gzip.open(os.path.join(tmp, "proteins.faa.gz"), "wt", compresslevel=3) as fh:
        for pid, prot in own.items():
            fh.write(">%s\n%s\n" % (pid, prot))
    if pfam_dropped:
        with gzip.open(os.path.join(tmp, "pfam_not_in_release.tsv.gz"), "wt") as fh:
            fh.write("pfam_name\tgenes\n")
            for t, c in pfam_dropped.most_common():
                fh.write("%s\t%d\n" % (t, c))
    with open(os.path.join(tmp, "collect.done"), "w") as fh:
        fh.write("gff\t%s\nassembly\t%s\nsmorf_table\t%s\ncontig_lca\t%s\nproteins\t%d\ndistinct\t%d\nsmorf_new\t%d\n"
                 "skipped_cds\t%d\nwith_lineage\t%d\npfam_names_left_out\t%d\nseconds\t%.0f\n"
                 % (gff, asm, smt or "", lca or "", n, len(own), n_new, n_bad, n_lin, sum(pfam_dropped.values()),
                    time.time() - t0))
    shutil.rmtree(pd_, ignore_errors=True)
    os.replace(tmp, pd_)
    note = "" if "_smORF.gff" in gff else " (no smORF GFF: IMP3 CDS only)"
    return name, "%d proteins, %d distinct, %d new smORFs, %d CDS skipped, lineage for %d, %d Pfam names not in the " \
        "Pfam release left out (%d names), %.0f s%s" % (n, len(own), n_new, n_bad, n_lin, sum(pfam_dropped.values()),
                                                     len(pfam_dropped), time.time() - t0, note)


def find_samples(project, wanted, need_smorf):
    imp = os.path.join(project, "imp")
    out = []
    for name in sorted(os.listdir(imp)):
        d = os.path.join(imp, name)
        if wanted and name not in wanted:
            continue
        if not os.path.exists(os.path.join(d, "status", "all.done")):
            continue
        if need_smorf and not os.path.exists(os.path.join(d, "status", "smorf.done")):
            continue
        out.append((name, d))
    return out


def collect(a):
    wanted = set(x for x in re.split(r"[,\s]+", a.samples) if x) if a.samples else set()
    samples = find_samples(a.project, wanted, not a.no_smorf_required)
    log("collect: %d samples (status/all.done%s) in %s/imp" % (
        len(samples), "" if a.no_smorf_required else " + smorf.done", a.project))
    if wanted and len(samples) < len(wanted):
        log("  not finished or missing: %s" % ", ".join(sorted(wanted - {n for n, _ in samples})))
    names = {}
    if a.pfam_hmm and os.path.exists(a.pfam_hmm):
        sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        from split_annotation_terms import pfam_names
        md = a.pfam_metadata if a.pfam_metadata and os.path.exists(a.pfam_metadata) else None
        names = pfam_names(a.pfam_hmm, md)
        log("  Pfam names -> accessions: %d names (%s)" % (len(names), a.pfam_hmm))
    else:
        log("  Pfam names kept as they are (no --pfam-hmm)")
    bad = 0
    with mp.Pool(max(1, a.threads)) as pool:
        for name, msg in pool.imap_unordered(collect_one, [(n, d, a.out, a.prefix, a.force, names)
                                                           for n, d in samples]):
            log("  %s: %s" % (name, msg))
            bad += msg.startswith("missing")
    return 1 if bad else 0


# ------------------------------------------------------------------------------------------------------ merge
GMSC_RANK = {"family": 2, "homolog": 1}


def lca(lineages):
    """lowest common ancestor of ';'-separated lineages (empty ones left out)"""
    ls = [x.split(";") for x in lineages if x]
    if not ls:
        return ""
    out = []
    for parts in zip(*ls):
        if len(set(p.strip() for p in parts)) != 1:
            break
        out.append(parts[0].strip())
    return ";".join(out)


def consensus(term_counts, n_annotated, min_support):
    """per annotation type: identifiers carried by >= min_support of the copies annotated with that type ->
    (kept {type: [ids]}, alternatives ['type:id(count)'])"""
    kept, alt = {}, []
    for t in TERMS:
        cnt = term_counts.get(t)
        if not cnt:
            continue
        need = max(1, math.ceil(min_support * n_annotated[t] - 1e-9))
        keep = sorted(k for k, v in cnt.items() if v >= need)
        if not keep:                                    # no identifier reaches the threshold: the most frequent ones
            top = max(cnt.values())
            keep = sorted(k for k, v in cnt.items() if v == top)
        kept[t] = keep
        alt += ["%s:%s(%d)" % (t, k, v) for k, v in sorted(cnt.items()) if k not in keep]
    return kept, alt


def merge_bucket(job):
    b, out, min_support = job
    parts = sorted(glob.glob(os.path.join(out, "parts", "*", "bucket_%02d.tsv.gz" % b)))
    recs = {}
    ti = {t: MEMBER_COLS.index(t) for t in MEMBER_COLS}
    mem = gzip.open(os.path.join(out, "merge_tmp", "members_%02d.tsv.gz" % b), "wt", compresslevel=3)
    for p in parts:
        with gzip.open(p, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                pid, prot = f[0], f[-1]
                r = recs.get(pid)
                if r is None:
                    r = recs[pid] = {"seq": prot, "n": 0, "samples": set(), "sources": set(), "complete": 0,
                                     "product": collections.Counter(), "gene": collections.Counter(), "terms": {},
                                     "n_ann": collections.Counter(), "ev": set(), "gmsc": "", "gmsc_family":
                                     collections.Counter(), "gmsc_hq": 0, "smorf_pfam": set(), "lineages": set()}
                elif r["seq"] != prot:
                    raise SystemExit("ID collision: %s has two different sequences" % pid)
                r["n"] += 1
                r["samples"].add(f[ti["sample"]])
                src = f[ti["source"]]
                r["sources"].add(src)
                r["complete"] |= f[ti["complete"]] == "1"
                if informative(f[ti["product"]]):
                    r["product"][f[ti["product"]]] += 1
                if f[ti["gene"]]:
                    r["gene"][f[ti["gene"]]] += 1
                for t in TERMS:
                    v = [x for x in f[ti[t]].split(",") if x]
                    if v:
                        r["n_ann"][t] += 1
                        c = r["terms"].setdefault(t, collections.Counter())
                        for x in set(v):
                            c[x] += 1
                if f[ti["lineage"]]:
                    r["lineages"].add(f[ti["lineage"]])
                if src != "cds" or f[ti["smorf_set"]]:
                    if f[ti["smorf_support"]] in ("MG+MT", "MG only", "MT only"):
                        r["ev"].add("support")
                    if f[ti["smorf_status"]] == "validated":
                        r["ev"].add("validated")
                    if f[ti["smorf_start"]] == "confirmed":
                        r["ev"].add("start")
                    if f[ti["smorf_rbs"]] == "motif":
                        r["ev"].add("rbs")
                    g = f[ti["smorf_gmsc"]]
                    if g in GMSC_RANK:
                        r["ev"].add("gmsc")
                        if GMSC_RANK[g] > GMSC_RANK.get(r["gmsc"], 0):
                            r["gmsc"] = g
                    if f[ti["smorf_gmsc_family"]]:
                        r["gmsc_family"][f[ti["smorf_gmsc_family"]]] += 1
                    r["gmsc_hq"] |= "high" in f[ti["smorf_gmsc_quality"]].lower()
                    if f[ti["smorf_pfam"]]:
                        r["ev"].add("pfam")
                        r["smorf_pfam"].update(x for x in f[ti["smorf_pfam"]].split(",") if x)
                mem.write("\t".join(f[:N_MEMBER_OUT]) + "\n")
    mem.close()
    n_smorf = 0
    with gzip.open(os.path.join(out, "merge_tmp", "nr_%02d.faa.gz" % b), "wt", compresslevel=3) as fa, \
            gzip.open(os.path.join(out, "merge_tmp", "annotation_%02d.tsv.gz" % b), "wt", compresslevel=3) as ft:
        for pid in sorted(recs):
            r = recs[pid]
            smorf = int(bool(r["sources"] - {"cds"}))
            n_smorf += smorf
            if smorf and len(r["samples"]) >= 2:
                r["ev"].add("samples2")
            if "pfam" in r["terms"] and smorf:
                r["ev"].add("pfam")
            kept, alt = consensus(r["terms"], r["n_ann"], min_support)
            ev = ",".join(e for e in EVIDENCE if e in r["ev"]) if smorf else ""
            fa.write(">%s length=%d samples=%d smorf=%d\n%s\n" % (pid, len(r["seq"]), len(r["samples"]), smorf,
                                                                   r["seq"]))
            row = [pid, str(len(r["seq"])), str(len(r["samples"])), str(r["n"]), ",".join(sorted(r["sources"])),
                   str(int(r["complete"])), str(smorf), ev, r["gmsc"],
                   r["gmsc_family"].most_common(1)[0][0] if r["gmsc_family"] else "", str(int(r["gmsc_hq"])),
                   ",".join(sorted(r["smorf_pfam"])),
                   r["product"].most_common(1)[0][0] if r["product"] else "",
                   r["gene"].most_common(1)[0][0] if r["gene"] else "", lca(r["lineages"])] + \
                  [",".join(kept.get(t, ())) for t in TERMS] + [";".join(alt)]
            ft.write("\t".join(row) + "\n")
    return b, len(recs), sum(r["n"] for r in recs.values()), n_smorf


ANN_COLS = ["id", "length", "n_samples", "n_copies", "sources", "complete", "smorf", "smorf_evidence", "gmsc_class",
            "gmsc_family", "gmsc_high_quality", "smorf_pfam", "product", "gene", "lineage_lca"] + list(TERMS) + \
           ["alternatives"]


def concat(out, pattern, dest, header=None):
    tmp = dest + ".tmp"
    with open(tmp, "wb") as fo:
        if header:
            with gzip.open(fo, "wt") as h:
                h.write(header)
        for p in sorted(glob.glob(os.path.join(out, "merge_tmp", pattern))):
            with open(p, "rb") as fi:
                shutil.copyfileobj(fi, fo)
    os.replace(tmp, dest)


def merge(a):
    parts = sorted(glob.glob(os.path.join(a.out, "parts", "*", "collect.done")))
    if not parts:
        sys.exit("merge: no collected samples in %s/parts" % a.out)
    log("merge: %d samples, %d buckets, min_support %.2f" % (len(parts), BUCKETS, a.min_support))
    tmpd = os.path.join(a.out, "merge_tmp")
    shutil.rmtree(tmpd, ignore_errors=True)
    os.makedirs(tmpd)
    tot = [0, 0, 0]
    with mp.Pool(max(1, a.threads)) as pool:
        for b, nr, n, sm in pool.imap_unordered(merge_bucket, [(b, a.out, a.min_support) for b in range(BUCKETS)]):
            tot[0] += nr
            tot[1] += n
            tot[2] += sm
    concat(a.out, "nr_*.faa.gz", os.path.join(a.out, "proteins.nr.faa.gz"))
    concat(a.out, "annotation_*.tsv.gz", os.path.join(a.out, "proteins.annotation.tsv.gz"), "\t".join(ANN_COLS) + "\n")
    concat(a.out, "members_*.tsv.gz", os.path.join(a.out, "proteins.members.tsv.gz"),
           "\t".join(MEMBER_COLS[:N_MEMBER_OUT]) + "\n")
    shutil.rmtree(tmpd, ignore_errors=True)
    with open(os.path.join(a.out, "protdb.samples.tsv"), "w") as fh:
        keys = ["proteins", "distinct", "smorf_new", "skipped_cds", "with_lineage"]
        fh.write("sample\t" + "\t".join(keys) + "\n")
        for p in parts:
            d = dict(l.rstrip("\n").split("\t", 1) for l in open(p) if "\t" in l)
            fh.write(os.path.basename(os.path.dirname(p)) + "\t" + "\t".join(d.get(k, "") for k in keys) + "\n")
    log("merge: %d proteins in %d samples -> %d distinct (%d smORF proteins); %s/proteins.nr.faa.gz"
        % (tot[1], len(parts), tot[0], tot[2], a.out))
    return 0


# --------------------------------------------------------------------------------------------------------- db
def read_groups(path):
    """TSV / CSV: sample, database name (header optional) -> {name: [samples]}"""
    out = collections.OrderedDict()
    sep = "," if path.endswith(".csv") else "\t"
    for i, line in enumerate(open(path)):
        f = [x.strip() for x in line.rstrip("\n").split(sep)]
        if len(f) < 2 or not f[0] or line.startswith("#"):
            continue
        if i == 0 and f[0].lower() in ("sample", "sample_id"):
            continue
        out.setdefault(f[1], []).append(f[0])
    return out


def excluded_ids(out, rule):
    """new smORFs (not also an IMP3 CDS) without any of the evidence kinds in rule -> set of IDs"""
    ann = os.path.join(out, "proteins.annotation.tsv.gz")
    drop, n_smorf = set(), 0
    with gzip.open(ann, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_src, i_ev = head.index("sources"), head.index("smorf_evidence")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i_src] != "smorf_new":
                continue
            n_smorf += 1
            if not (set(f[i_ev].split(",")) & rule):
                drop.add(f[0])
    return drop, n_smorf


def header_info(out):
    """ID -> 'smorf=0|1 ev=..' for the FASTA headers"""
    info = {}
    with gzip.open(os.path.join(out, "proteins.annotation.tsv.gz"), "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_sm, i_ev = head.index("smorf"), head.index("smorf_evidence")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i_sm] == "1":
                info[f[0]] = "smorf=1" + (" ev=%s" % f[i_ev] if f[i_ev] else "")
    return info


def contained_pairs_mmseqs(faa, workdir, mmseqs, threads):
    """candidate (fragment, container) pairs from MMseqs2 easy-linclust (100 % identity, the shorter sequence fully
    covered)"""
    pref = os.path.join(workdir, "lc")
    cmd = [mmseqs, "easy-linclust", faa, pref, os.path.join(workdir, "tmp"), "--min-seq-id", "1.0", "-c", "1.0",
           "--cov-mode", "1", "--threads", str(threads), "-v", "1"]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode:
        raise RuntimeError("mmseqs easy-linclust failed:\n%s" % r.stdout[-2000:])
    pairs = []
    with open(pref + "_cluster.tsv") as fh:
        for line in fh:
            rep, m = line.rstrip("\n").split("\t")[:2]
            if rep != m:
                pairs.append((m, rep))
    return pairs


def contained_pairs_python(seqs, k=6):
    """exact substrings among the sequences (pure Python; small databases / tests): each sequence is folded into the
    longest sequence that contains it"""
    by_kmer = collections.defaultdict(list)
    for pid, s in seqs.items():
        if len(s) >= k:
            by_kmer[s[:k]].append(pid)
    order = sorted(seqs, key=lambda x: (-len(seqs[x]), x))
    container = {}
    for cid in order:
        cs = seqs[cid]
        for i in range(len(cs) - k + 1):
            for fid in by_kmer.get(cs[i:i + k], ()):
                if fid != cid and fid not in container and len(seqs[fid]) < len(cs) and cs.startswith(seqs[fid], i):
                    container[fid] = cid
    return list(container.items())


_DB = {}                                           # settings shared with the database workers (fork)


def build_db(job):
    """one search database: (scope, name, protein FASTA files) -> stats"""
    scope, name, sources, n_samples = job
    a, drop, info = _DB["a"], _DB["drop"], _DB["info"]
    t0 = time.time()
    dd = os.path.join(a.out, "dbs", scope)
    os.makedirs(dd, exist_ok=True)
    work = os.path.join(dd, ".work_" + name)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    raw = os.path.join(work, "in.faa")
    seen, n_in, n_drop = set(), 0, 0
    with open(raw, "w") as fo:
        for src in sources:
            for pid, _, seq in iter_fasta(src):
                if pid in seen:
                    continue
                seen.add(pid)
                n_in += 1
                if pid in drop:
                    n_drop += 1
                    continue
                fo.write(">%s\n%s\n" % (pid, seq))
    folded = {}
    if a.fold != "none" and n_in:
        if a.fold == "python":
            pairs = contained_pairs_python({p: s for p, _, s in iter_fasta(raw)})
        else:
            pairs = contained_pairs_mmseqs(raw, work, a.mmseqs, a.db_threads)
        need = {x for pr in pairs for x in pr}
        seqs = {p: s for p, _, s in iter_fasta(raw) if p in need}
        for fid, cid in pairs:                          # keep only exact substrings
            if fid in seqs and cid in seqs and len(seqs[fid]) < len(seqs[cid]) and seqs[fid] in seqs[cid]:
                folded[fid] = cid
        for fid in list(folded):                        # chains: fold into the final container
            c, hops = folded[fid], 0
            while c in folded and hops < 50:
                c, hops = folded[c], hops + 1
            folded[fid] = c
    final = os.path.join(dd, name + ".faa.gz")
    n_out, kept = 0, set()
    with gzip.open(final + ".tmp", "wt", compresslevel=6) as fo:
        for pid, _, seq in iter_fasta(raw):
            if pid in folded:
                continue
            kept.add(hashlib.md5(seq.encode()).hexdigest())
            fo.write(">%s length=%d %s\n%s\n" % (pid, len(seq), info.get(pid, "smorf=0"), seq))
            n_out += 1
        n_host = n_host_same = 0
        if a.host:
            with gzip.open(os.path.join(dd, name + ".host_identical.tsv.gz"), "wt") as hi:
                hi.write("host_id\thost_header\tidentical_protein\n")
                hseen = set()
                for hid, head, seq in iter_fasta(a.host):
                    seq = seq.upper().rstrip("*")
                    if not seq:
                        continue
                    h = hashlib.md5(seq.encode()).hexdigest()
                    if h in hseen:
                        continue
                    hseen.add(h)
                    if h in kept:
                        n_host_same += 1
                        hi.write("%s_%s\t%s\t%s\n" % (a.host_prefix, h[:16], clean(head), protein_id(seq, a.prefix)))
                        continue
                    fo.write(">%s_%s host=%s\n%s\n" % (a.host_prefix, h[:16], hid, seq))
                    n_host += 1
        if a.crap:
            crap = zopen(a.crap).read()
            fo.write(crap if crap.endswith("\n") else crap + "\n")
    os.replace(final + ".tmp", final)
    with gzip.open(os.path.join(dd, name + ".folded.tsv.gz"), "wt") as fh:
        fh.write("fragment\tcontainer\n")
        for fid in sorted(folded):
            fh.write("%s\t%s\n" % (fid, folded[fid]))
    shutil.rmtree(work, ignore_errors=True)
    return [scope, name, str(n_samples), str(n_in), str(n_drop), str(len(folded)), str(n_out), str(n_host),
            str(n_host_same), "%.0f" % (time.time() - t0)]


def mmseqs_version(exe):
    """'mmseqs version' (e.g. 19.ab57c), recorded in the log and in protdb.databases.tsv"""
    try:
        r = subprocess.run([exe, "version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True,
                           timeout=60)
        v = r.stdout.strip().splitlines()
        return v[-1].strip() if r.returncode == 0 and v else "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def db(a):
    if not os.path.exists(os.path.join(a.out, "proteins.annotation.tsv.gz")):
        sys.exit("db: run merge first (no proteins.annotation.tsv.gz in %s)" % a.out)
    if a.fold == "mmseqs" and not (shutil.which(a.mmseqs) or os.path.exists(a.mmseqs)):
        sys.exit("db: MMseqs2 not found (%s); give --mmseqs or use --fold python (small sets) / none" % a.mmseqs)
    fold = "mmseqs %s" % mmseqs_version(a.mmseqs) if a.fold == "mmseqs" else a.fold
    rule = set(x for x in a.smorf_evidence.split(",") if x)
    bad = rule - set(EVIDENCE) - {"all", "none"}
    if bad:
        sys.exit("db: unknown evidence kinds %s (known: %s, all, none)" % (sorted(bad), ", ".join(EVIDENCE)))
    if "all" in rule:
        drop, n_smorf = set(), 0
    else:
        drop, n_smorf = excluded_ids(a.out, rule if "none" not in rule else set())
    info = header_info(a.out)
    parts = {os.path.basename(os.path.dirname(p)): os.path.join(os.path.dirname(p), "proteins.faa.gz")
             for p in glob.glob(os.path.join(a.out, "parts", "*", "collect.done"))}
    scopes = [x for x in a.scope.split(",") if x]
    jobs = []
    if "sample" in scopes:
        jobs += [("sample", s, [parts[s]], 1) for s in sorted(parts)]
    if "group" in scopes:
        if not a.groups:
            sys.exit("db: --scope group needs --groups <tsv: sample, database name>")
        for g, ss in read_groups(a.groups).items():
            miss = [s for s in ss if s not in parts]
            if miss:
                log("  group %s: samples not collected, left out: %s" % (g, ", ".join(miss)))
            src = [parts[s] for s in ss if s in parts]
            if src:
                jobs.append(("group", re.sub(r"[^A-Za-z0-9._-]", "_", g), src, len(src)))
    if "cohort" in scopes:
        jobs.append(("cohort", "cohort", [os.path.join(a.out, "proteins.nr.faa.gz")], len(parts)))
    log("db: %d databases (%s); new smORFs %d, without evidence (%s) %d left out; folding %s"
        % (len(jobs), ",".join(scopes), n_smorf, ",".join(sorted(rule)), len(drop), fold))
    rows = []
    _DB.update(a=a, drop=drop, info=info)
    para = max(1, a.threads // max(1, a.db_threads))
    small = [j for j in jobs if j[0] == "sample"]
    big = [j for j in jobs if j[0] != "sample"]
    with mp.get_context("fork").Pool(para) as pool:
        for r in pool.imap_unordered(build_db, small):
            rows.append(r)
            log("  %s/%s: %s in, %s smORFs left out, %s folded -> %s proteins (+%s host), %s s"
                % (r[0], r[1], r[3], r[4], r[5], r[6], r[7], r[9]))
    for j in big:
        r = build_db(j)
        rows.append(r)
        log("  %s/%s: %s in, %s smORFs left out, %s folded -> %s proteins (+%s host), %s s"
            % (r[0], r[1], r[3], r[4], r[5], r[6], r[7], r[9]))
    with open(os.path.join(a.out, "protdb.databases.tsv"), "w") as fh:
        fh.write("scope\tname\tsamples\tdistinct_in\tsmorf_left_out\tfolded\tproteins\thost_added\thost_identical\t"
                 "seconds\tfold\n")
        for r in sorted(rows):
            fh.write("\t".join(r + [fold]) + "\n")
    if a.families:
        families(a)
    return 0


def families(a):
    """protein families: MMseqs2 clusters of all distinct proteins of the project (proteins.nr.faa.gz, all samples)
    at the given identities; coverage, coverage mode and algorithm as set (--families-*, project settings
    protdb_families*); the settings used, the MMseqs2 version and the family counts go to the log"""
    src = os.path.join(a.out, "proteins.nr.faa.gz")
    if not os.path.exists(src):
        sys.exit("families: run merge first (no proteins.nr.faa.gz in %s)" % a.out)
    version = mmseqs_version(a.mmseqs)
    for x in [float(v) for v in a.families.split(",") if v]:
        work = os.path.join(a.out, ".fam_%g" % x)
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        mode = a.families_mode if a.families_mode != "auto" else ("linclust" if x >= 0.9 else "cluster")
        cmd = [a.mmseqs, "easy-" + mode, src, os.path.join(work, "f"), os.path.join(work, "tmp"),
               "--min-seq-id", str(x), "-c", str(a.families_cov), "--cov-mode", str(a.families_cov_mode),
               "--threads", str(a.threads), "-v", "1"] + shlex.split(a.families_args)
        t0 = time.time()
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if r.returncode:
            log("families %g: mmseqs failed: %s" % (x, r.stdout[-500:]))
            continue
        dest = os.path.join(a.out, "protein_families_%g.tsv.gz" % x)
        reps, n = set(), 0
        with open(os.path.join(work, "f_cluster.tsv")) as fi, gzip.open(dest + ".tmp", "wt") as fo:
            fo.write("family\tprotein\n")
            for line in fi:
                fo.write(line)
                reps.add(line.split("\t", 1)[0])
                n += 1
        os.replace(dest + ".tmp", dest)
        shutil.rmtree(work, ignore_errors=True)
        log("families %g (mmseqs %s easy-%s --min-seq-id %g -c %s --cov-mode %s%s): %d proteins in %d families, "
            "%.0f s -> %s" % (x, version, mode, x, a.families_cov, a.families_cov_mode,
                              (" " + a.families_args) if a.families_args else "", n, len(reps), time.time() - t0, dest))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=("collect", "merge", "db", "families", "all"))
    ap.add_argument("--project", help="IMP3 project (folder with imp/<sample>/)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default="", help="only these samples (comma-separated)")
    ap.add_argument("--threads", type=int, default=8, help="samples / buckets in parallel [8]")
    ap.add_argument("--prefix", default="PROT", help="ID prefix, e.g. EXPO [PROT]")
    ap.add_argument("--force", action="store_true", help="collect samples again that have collect.done")
    ap.add_argument("--no-smorf-required", action="store_true", help="also samples without status/smorf.done")
    ap.add_argument("--min-support", type=float, default=0.5,
                    help="share of the annotated copies an identifier needs for the unified annotation [0.5]")
    ap.add_argument("--scope", default="sample,cohort", help="databases: sample, group, cohort (comma-separated) "
                    "[sample,cohort]")
    ap.add_argument("--groups", default="", help="for --scope group: TSV/CSV with sample, database name")
    ap.add_argument("--smorf-evidence", default=DEFAULT_EVIDENCE,
                    help="new smORFs enter a database with any of these: %s; 'all' = every smORF, 'none' = no new "
                         "smORF [%s]" % (", ".join(EVIDENCE), DEFAULT_EVIDENCE))
    ap.add_argument("--fold", choices=("mmseqs", "python", "none"), default="mmseqs",
                    help="fold contained sequences: MMseqs2 candidates, pure Python (small sets) or none [mmseqs]")
    ap.add_argument("--mmseqs", default="mmseqs", help="MMseqs2 executable [mmseqs]")
    ap.add_argument("--db-threads", type=int, default=4, help="threads per database for MMseqs2 [4]")
    ap.add_argument("--host", default="", help="host proteome FASTA added to every database (e.g. human)")
    ap.add_argument("--host-prefix", default="HOST", help="ID prefix of the host proteins [HOST]")
    ap.add_argument("--pfam-hmm", default="", help="Pfam-A.hmm(.gz): Pfam names -> accessions in the annotation")
    ap.add_argument("--pfam-metadata", default="", help="Mantis' pfam/metadata.tsv: earlier names of renamed families")
    ap.add_argument("--crap", default="", help="contaminant FASTA added unchanged to every database (e.g. cRAP)")
    ap.add_argument("--families", default="", help="MMseqs2 protein families of all distinct proteins at these "
                    "identities (--min-seq-id), e.g. 0.9 or 0.95,0.5 [none]")
    ap.add_argument("--families-cov", type=float, default=0.8, help="families: -c, minimum coverage [0.8]")
    ap.add_argument("--families-cov-mode", type=int, choices=(0, 1, 2, 3, 4, 5), default=0,
                    help="families: --cov-mode; 0 = both sequences (fragments stay apart), 1 = the member (target), "
                         "2 = the representative (query)  [0]")
    ap.add_argument("--families-mode", choices=("auto", "linclust", "cluster"), default="auto",
                    help="families: easy-linclust or easy-cluster; auto = linclust from 0.9 identity on [auto]")
    ap.add_argument("--families-args", default="", help="families: further MMseqs2 options, e.g. '--linclust-version 1'")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    rc = 0
    if a.step in ("collect", "all"):
        if not a.project:
            sys.exit("--project is needed for collect")
        rc = collect(a)
    if a.step in ("merge", "all"):
        rc = merge(a) or rc
    if a.step in ("db", "all"):
        rc = db(a) or rc
    if a.step == "families":
        if not a.families:
            sys.exit("families: give the identities, e.g. --families 0.9")
        families(a)
    return rc


if __name__ == "__main__":
    sys.exit(main())
