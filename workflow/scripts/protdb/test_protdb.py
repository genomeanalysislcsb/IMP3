#!/usr/bin/env python3
"""tests of imp3_protdb.py on a made-up IMP3 project (3 samples): exact duplicates over samples, a fragment at a
contig end (folded), a variant (kept), a smORF inside a CDS (folded), new smORFs with / without evidence, unified
annotation by majority, contig LCA, scopes sample / group / cohort, host and cRAP"""
import gzip, os, random, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import imp3_protdb as P  # noqa: E402
import glob  # noqa: E402
import collections  # noqa: E402

CODON = {}
for k, v in P.CODE11.items():
    CODON.setdefault(v, k)
REV = str.maketrans("ACGT", "TGCA")


def gene_dna(prot, start="ATG"):
    return start + "".join(CODON[x] for x in prot[1:]) + "TAA"


def rnd_prot(rng, n):
    return "M" + "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(n - 1))


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt") as fh:
        fh.write(text)


def make_project(root):
    rng = random.Random(7)
    A = rnd_prot(rng, 300)            # in all samples, annotated K1 in two copies, K2 in one
    A = A[:50] + "M" + A[51:]         # an internal Met: start of the smORF inside A
    B = rnd_prot(rng, 200)            # S1 complete; S2 only its last 150 aa at a contig start (fragment)
    C = rnd_prot(rng, 250)            # S1; S3 has a one-residue variant
    C2 = C[:100] + ("A" if C[100] != "A" else "G") + C[101:]
    SM_IN = A[50:90]                  # a new smORF inside A, same frame (S1)
    SM_EV = rnd_prot(rng, 40)         # new smORF with MT support (S1, S2)
    SM_NO = rnd_prot(rng, 35)         # new smORF without evidence (S3)
    SM_GTG = rnd_prot(rng, 45)        # new smORF with GTG start and a GMSC family (S2)
    samples = {
        "S1": [("A", A, "K1", "cds"), ("B", B, "K5", "cds"), ("C", C, "K7", "cds"), ("smin", SM_IN, "", "new:none"),
               ("smev", SM_EV, "", "new:MT only")],
        "S2": [("A", A, "K1", "cds"), ("Bfrag", B[50:], "K5", "frag"), ("smev", SM_EV, "", "new:MT only"),
               ("smgtg", SM_GTG, "", "new:none:gmsc")],
        "S3": [("A", A, "K2", "cds"), ("C2", C2, "K7", "cds"), ("smno", SM_NO, "", "new:none")],
    }
    for s, genes in samples.items():
        d = os.path.join(root, "imp", s)
        contigs, gff, smt = [], ["##gff-version 3"], []
        for i, (g, prot, ko, kind) in enumerate(genes):
            c = "%s_c%d" % (s, i)
            pad = "".join(rng.choice("ACGT") for _ in range(30))
            if kind == "frag":                         # gene runs off the contig start: no start codon, contig begins mid-gene
                dna = "".join(CODON[x] for x in prot) + "TAA"
                seq, st, en = dna + pad, 1, len(dna)
            else:
                dna = gene_dna(prot, "GTG" if g == "smgtg" else "ATG")
                strand = "-" if i % 2 else "+"
                seq = pad + (dna if strand == "+" else dna.translate(REV)[::-1]) + pad
                st, en = 31, 30 + len(dna)
            strand = "+" if kind == "frag" else ("-" if i % 2 else "+")
            contigs.append(">%s\n%s" % (c, seq))
            if kind.startswith("new"):
                sid = "%s_smorf_%d" % (s, i)
                parts = kind.split(":")
                attr = "ID=%s;smorf_id=%s;smorf_set=new;smorf_status=predicted;smorf_start=unconfirmed;smorf_rbs=none" \
                       % (sid, sid)
                if len(parts) > 2:
                    attr += ";smorf_gmsc=family;smorf_gmsc_family=GMSC10.90AA.000000001"
                gff.append("%s\tsmORF_module\tCDS\t%d\t%d\t.\t%s\t0\t%s" % (c, st, en, strand, attr))
                smt.append("%s\t%s\t%s" % (sid, s, parts[1]))
            else:
                gff.append("%s\tBakta\tCDS\t%d\t%d\t.\t%s\t0\tID=%s_%s;product=protein %s;kegg_ko=%s"
                           % (c, st, en, strand, s, g, g, ko))
        write(os.path.join(d, "Assembly", "mgmt.assembly.merged.fa"), "\n".join(contigs) + "\n")
        write(os.path.join(d, "Analysis", "annotation", "annotation_CDS_RNA_hmms_smORF.gff.gz"), "\n".join(gff) + "\n")
        write(os.path.join(d, "Analysis", "smORF", "%s.smorf_table.tsv" % s), "smORF\tsample\tsupport\n" +
              "\n".join(smt) + "\n")
        lin = ["%s_c0\t816\tgenus\tBacteroides\t5\t3\t3\t1.0\td_Bacteria;p_Bacteroidota;c_Bacteroidia;g_%s"
               % (s, "Bacteroides" if s != "S3" else "Phocaeicola")]
        write(os.path.join(d, "Analysis", "taxonomy", "mmseqs2", "mgmt.mmseqs2.contig.lca.tsv.gz"), "\n".join(lin) + "\n")
        for f in ("all.done", "smorf.done"):
            write(os.path.join(d, "status", f), "")
    write(os.path.join(root, "host.faa"), ">HSA1 human protein\n%s\n>HSA2 same as A\n%s\n>HSA1dup\n%s\n"
          % (rnd_prot(rng, 120), A, rnd_prot(random.Random(7 * 3), 1) + "W"))
    write(os.path.join(root, "crap.fasta"), ">sp|TRYP_PIG|\nMKTFIFLALLGAAVA\n")
    write(os.path.join(root, "groups.tsv"), "sample\tdb\nS1\tP1\nS2\tP1\nS3\tP2\n")
    return dict(A=A, B=B, C=C, C2=C2, SM_IN=SM_IN, SM_EV=SM_EV, SM_NO=SM_NO, SM_GTG=SM_GTG)


def read_tsv(p):
    with (gzip.open(p, "rt") if p.endswith(".gz") else open(p)) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def faa_ids(p):
    return [h.split()[0] for h, _ in fasta(p)]


def fasta(p):
    out, h, buf = [], None, []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if h:
                    out.append((h, "".join(buf)))
                h, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if h:
        out.append((h, "".join(buf)))
    return out


def main():
    root = tempfile.mkdtemp()
    try:
        S = make_project(root)
        pid = {k: P.protein_id(v, "EXPO") for k, v in S.items()}
        out = os.path.join(root, "protdb")
        rc = P.main(["all", "--project", root, "--out", out, "--prefix", "EXPO", "--threads", "2", "--scope",
                     "sample,group,cohort", "--groups", os.path.join(root, "groups.tsv"), "--fold", "python",
                     "--host", os.path.join(root, "host.faa"), "--host-prefix", "HUMAN",
                     "--crap", os.path.join(root, "crap.fasta")])
        assert rc == 0, rc
        ann = {r["id"]: r for r in read_tsv(os.path.join(out, "proteins.annotation.tsv.gz"))}
        # exact duplicates over samples: one ID, 3 copies; annotation by majority (K1 in 2 of 3, K2 alternative)
        a = ann[pid["A"]]
        assert a["n_samples"] == "3" and a["n_copies"] == "3", a
        assert a["kegg_ko"] == "K1" and "kegg_ko:K2(1)" in a["alternatives"], a
        assert a["lineage_lca"] == "d_Bacteria;p_Bacteroidota;c_Bacteroidia", a["lineage_lca"]
        assert a["complete"] == "1"
        assert ann[pid["B"]]["complete"] == "1"
        bf = P.protein_id(S["B"][50:], "EXPO")
        assert ann[bf]["complete"] == "0", ann[bf]
        # smORF evidence
        assert ann[pid["SM_EV"]]["smorf_evidence"] == "support,samples2", ann[pid["SM_EV"]]
        assert ann[pid["SM_GTG"]]["smorf_evidence"] == "gmsc", ann[pid["SM_GTG"]]
        assert ann[pid["SM_NO"]]["smorf_evidence"] == "", ann[pid["SM_NO"]]
        assert ann[pid["SM_GTG"]]["length"] == str(len(S["SM_GTG"]))   # GTG translated as M
        # databases
        d = os.path.join(out, "dbs")
        s1 = faa_ids(os.path.join(d, "sample", "S1.faa.gz"))
        assert pid["SM_IN"] not in s1, "smORF inside A should be folded in S1"     # no evidence and contained
        f1 = read_tsv(os.path.join(d, "sample", "S1.folded.tsv.gz"))
        assert f1 == [] or all(r["container"] == pid["A"] for r in f1), f1
        s2 = faa_ids(os.path.join(d, "sample", "S2.faa.gz"))
        assert bf in s2, "the fragment stays in S2 (its container is only in S1)"
        assert pid["SM_GTG"] in s2 and pid["SM_EV"] in s2
        s3 = faa_ids(os.path.join(d, "sample", "S3.faa.gz"))
        assert pid["SM_NO"] not in s3, "smORF without evidence left out"
        assert pid["C2"] in s3
        p1 = faa_ids(os.path.join(d, "group", "P1.faa.gz"))
        assert bf not in p1 and pid["B"] in p1, "fragment folded in the group DB (container from S1)"
        coh = fasta(os.path.join(d, "cohort", "cohort.faa.gz"))
        cid = [h.split()[0] for h, _ in coh]
        assert pid["C"] in cid and pid["C2"] in cid, "variants are kept"
        assert bf not in cid and pid["SM_IN"] not in cid
        assert len(set(cid)) == len(cid), "duplicate IDs in the cohort DB"
        hum = [h for h, _ in coh if h.startswith("HUMAN_")]
        assert len(hum) == 2, hum                       # HSA1 + its duplicate collapsed, HSA2 identical to A left out
        hi = read_tsv(os.path.join(d, "cohort", "cohort.host_identical.tsv.gz"))
        assert len(hi) == 1 and hi[0]["identical_protein"] == pid["A"], hi
        assert cid[-1].startswith("sp|TRYP_PIG"), cid[-1]
        smh = [h for h, _ in coh if h.startswith(pid["SM_EV"])][0]
        assert "smorf=1 ev=support,samples2" in smh, smh
        stats = open(os.path.join(out, "protdb.databases.tsv")).read()
        assert "cohort\tcohort" in stats and "group\tP1" in stats and "sample\tS3" in stats
        srows = {(r["scope"], r["name"]): r for r in read_tsv(os.path.join(out, "protdb.databases.tsv"))}
        assert srows[("sample", "S3")]["samples"] == "1", srows
        assert srows[("sample", "S3")]["fold"] in ("python", "none") or srows[("sample", "S3")]["fold"].startswith("mmseqs")
        assert int(srows[("cohort", "cohort")]["samples"]) == len(glob.glob(os.path.join(out, "parts", "*", "collect.done")))
        # Pfam terms as accessions only (names via Pfam-A.hmm, versions dropped)
        dropped = collections.Counter()
        assert P.pfam_accessions("Mur_ligase_C,PF02875.26,PF08245,Newer_dom", {"Mur_ligase_C": "PF02875"}, dropped) == \
            "PF02875,PF08245"                            # one Pfam release: names it does not know are left out
        assert dropped == {"Newer_dom": 1}
        assert P.pfam_accessions("Mur_ligase_C,PF02875", {}) == "Mur_ligase_C,PF02875"   # no name table: as they are
        # rerun: collect skipped, same result
        rc = P.main(["all", "--project", root, "--out", out, "--prefix", "EXPO", "--threads", "2", "--scope", "cohort",
                     "--fold", "python"])
        assert rc == 0
        assert faa_ids(os.path.join(d, "cohort", "cohort.faa.gz"))[:len(cid) - 3] == [x for x in cid if
                                                                                     not x.startswith(("HUMAN", "sp|"))]
        # --smorf-evidence all keeps every new smORF that is not folded
        P.main(["db", "--out", out, "--prefix", "EXPO", "--scope", "sample", "--fold", "python",
                "--smorf-evidence", "all"])
        assert pid["SM_NO"] in faa_ids(os.path.join(d, "sample", "S3.faa.gz"))
        assert pid["SM_IN"] not in faa_ids(os.path.join(d, "sample", "S1.faa.gz")), "smORF inside A folded"
        f1 = read_tsv(os.path.join(d, "sample", "S1.folded.tsv.gz"))
        assert f1 == [{"fragment": pid["SM_IN"], "container": pid["A"]}], f1
        # MMseqs2 path: a stand-in executable writing <prefix>_cluster.tsv (rep, member) like easy-linclust
        fake = os.path.join(root, "mmseqs")
        with open(fake, "w") as fh:
            fh.write("#!%s\nimport sys\nsys.path.insert(0, %r)\nimport imp3_protdb as P\n"
                     "open(sys.argv[0] + '.calls', 'a').write(' '.join(sys.argv[1:]) + '\\n')\n"
                     "faa, pref = sys.argv[2], sys.argv[3]\n"
                     "seqs = {p: s for p, _, s in P.iter_fasta(faa)}\n"
                     "pairs = dict(P.contained_pairs_python(seqs))\n"
                     "open(pref + '_cluster.tsv', 'w').write(''.join('%%s\\t%%s\\n' %% (pairs.get(p, p), p) for p in seqs))\n"
                     % (sys.executable, HERE))
        os.chmod(fake, 0o755)
        P.main(["db", "--out", out, "--prefix", "EXPO", "--scope", "group", "--groups", os.path.join(root, "groups.tsv"),
                "--mmseqs", fake, "--smorf-evidence", "all"])
        g1 = read_tsv(os.path.join(d, "group", "P1.folded.tsv.gz"))
        assert {(r["fragment"], r["container"]) for r in g1} == {(bf, pid["B"]), (pid["SM_IN"], pid["A"])}, g1
        # families: all distinct proteins, settings passed to MMseqs2 and recorded
        P.main(["families", "--out", out, "--mmseqs", fake, "--families", "0.9,0.5", "--families-cov", "0.7",
                "--families-cov-mode", "1", "--families-args", "--linclust-version 1"])
        calls = [c for c in open(fake + ".calls").read().splitlines() if c.startswith(("easy-linclust", "easy-cluster"))]
        assert calls[-2].startswith("easy-linclust") and calls[-1].startswith("easy-cluster"), calls
        assert "--min-seq-id 0.9 -c 0.7 --cov-mode 1" in calls[-2] and calls[-2].endswith("--linclust-version 1"), calls
        assert not os.path.exists(os.path.join(out, "protein_families.settings.tsv"))   # settings: config + log only
        n_nr = len(faa_ids(os.path.join(out, "proteins.nr.faa.gz")))
        fam = read_tsv(os.path.join(out, "protein_families_0.9.tsv.gz"))
        assert len(fam) == n_nr, (len(fam), n_nr)
        print("all tests passed")
    finally:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    main()
