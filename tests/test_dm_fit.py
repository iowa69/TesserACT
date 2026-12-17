#!/usr/bin/env python3
"""Tests of scripts/dm_fit.py (the offline ledger -> matrix fit). Run from the repository root:
python3 tests/test_dm_fit.py. Exit 0 when every check passes."""
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "scripts", "dm_fit.py")
BASE = os.path.join(ROOT, "scripts", "dm_default.tsv")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import dm_fit  # noqa: E402

HEADER = ("seq\ttype\tk\tround\trule\tnode\tlen_bp\tcov\tcompetitor_cov\tratio\tlocal_expected_depth\tin_deg\tout_deg\t"
          "kind\tfrom_node\tfrom_end\tto_node\tto_end\tpairs_from\tpairs_to\tbest_rival\trival_pairs\tthread_reads\t"
          "per_source_split\tdecision\treason")
fails = 0
checks = 0


def check(ok, what):
    global fails, checks
    checks += 1
    if not ok:
        fails += 1
        print("  FAIL  " + what)


def ledger(path, rows, label_col=True):
    """rows: (cell, nominal, label). Writes a decisions.tsv with 26 columns (+ label)."""
    with open(path, "w") as fh:
        fh.write(HEADER + ("\tlabel" if label_col else "") + "\n")
        note = ["1", "note", ".", ".", "TESSERACT_DM"] + ["."] * 19 + ["1"]
        fh.write("\t".join(note + (["."] if label_col else [])) + "\n")
        for i, (cell, nominal, label) in enumerate(rows, start=2):
            reason = f"cell={cell};mode=audit;binding=0;acted=0;nominal={nominal};f:r_lo=0.07"
            cols = [str(i), "graph", "127", "1", "dm:" + cell] + ["."] * 19 + ["remove", reason]
            if label_col:
                cols.append(label)
            fh.write("\t".join(cols) + "\n")


def run(args):
    r = subprocess.run([sys.executable, SCRIPT] + args, capture_output=True, text=True)
    return r


def table(path):
    rows = {}
    head = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                head.append(line)
            elif not line.startswith("class\t"):
                c = line.split("\t")
                rows[c[1]] = c
    return head, rows


# --- statistics agree with the C++ engine's documented values
check(abs(dm_fit.clopper_pearson_upper(196, 3) - 0.039) < 0.0015, "CP 3/196 = 0.039")
check(abs(dm_fit.clopper_pearson_upper(109, 1) - 0.043) < 0.0015, "CP 1/109 = 0.043")
check(abs(dm_fit.clopper_pearson_upper(139, 8) - 0.101) < 0.0015, "CP 8/139 = 0.101")
check(abs(dm_fit.clopper_pearson_upper(50, 0) - (1 - 0.05 ** (1 / 50))) < 1e-9, "CP 0/50 closed form")
check(dm_fit.clopper_pearson_upper(0, 0) == 1.0 and dm_fit.clopper_pearson_upper(5, 5) == 1.0, "CP edge cases")

with tempfile.TemporaryDirectory() as tmp:
    A, B, C = (os.path.join(tmp, d) for d in ("libA", "libB", "libC"))
    for d in (A, B, C):
        os.mkdir(d)

    # libA: CON.2 150 acts, 2 bad; CON.3 60 acts, 9 bad; CON.9 KEEP rows, 3 of them missed
    ra = [("CON.2", "REMOVE", "bad")] * 2 + [("CON.2", "REMOVE", "good")] * 148
    ra += [("CON.3", "REMOVE", "bad")] * 9 + [("CON.3", "REMOVE", ".")] * 51
    ra += [("CON.9", "KEEP", "missed")] * 3 + [("CON.9", "KEEP", ".")] * 40
    ra += [("TIP.1", "REMOVE", "bad")] * 5 + [("TIP.1", "REMOVE", "good")] * 5          # a fixed row
    ledger(os.path.join(A, "decisions.tsv"), ra)
    rb = [("CON.2", "REMOVE", "bad")] * 1 + [("CON.2", "REMOVE", "good")] * 99
    ledger(os.path.join(B, "decisions.tsv"), rb)

    out = os.path.join(tmp, "fit.tsv")
    summ = os.path.join(tmp, "summary.tsv")
    r = run(["--base", BASE, "-o", out, "--summary", summ, "--merge", "A,B", "--unlabelled-as-good", "A=" + os.path.join(A, "decisions.tsv"),
             "B=" + os.path.join(B, "decisions.tsv")])
    check(r.returncode == 0, "runs (rc=%d %s)" % (r.returncode, r.stderr.strip()[-200:]))
    head, rows = table(out)
    check(rows["CON.2"][6:8] == ["250", "3"], "pooled counts n=250 bad=3: %s" % rows["CON.2"][6:9])
    check(abs(float(rows["CON.2"][8]) - dm_fit.clopper_pearson_upper(250, 3)) < 1e-5, "upper written")
    check(rows["CON.2"][4] == "act", "CON.2 passes and acts")
    check(rows["CON.3"][6:8] == ["60", "9"] and rows["CON.3"][4] == "audit", "CON.3 (9/60) fails and is audit")
    check(rows["TIP.1"][4] == "fixed" and rows["TIP.1"][6:8] == ["10", "5"], "a fixed row keeps its status, gets the counts")
    check(rows["CON.9"][6:8] == ["0", "0"], "a KEEP row's counts are not rewritten")
    check(rows["JOIN.2"][6:8] == ["0", "0"], "an unobserved cell is copied")
    check(rows["CON.2"][5] == "len_k<=L_ec;dead_end_delta<=0;r_lo<0.1;d_rel<0.25", "predicates are kept")
    check(any(h.startswith("#tau_remove=0.05") and "#min_n=50" in h for h in head), "header carries the taus")
    with open(summ) as fh:
        srows = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in fh.readlines()[1:]}
    check(srows["CON.9"][6] == "3" and srows["CON.9"][9] == "n/a", "summary: missed counted on the KEEP cell")
    check(srows["CON.2"][8] == "A:150/2;B:100/1" and srows["CON.2"][9] == "pass", "summary: per-library counts")
    check("upper=" in srows["CON.3"][10] and srows["CON.3"][9] == "fail", "summary: reason of the failure")
    check(srows["JOIN.2"][9] == "not observed", "summary: unobserved cells listed")

    # the fit's output is a valid matrix for the C++ loader's grammar: same column count on every row
    with open(out) as fh:
        widths = {len(l.rstrip("\n").split("\t")) for l in fh if not l.startswith("#")}
    check(widths == {10}, "every row has 10 columns")

    # leave-one-library-out: pooled 4/200 passes tau 0.05 (upper 0.045) but without A it is 4/100
    ledger(os.path.join(A, "decisions.tsv"), [("CON.2", "REMOVE", "good")] * 100)
    ledger(os.path.join(B, "decisions.tsv"), [("CON.2", "REMOVE", "bad")] * 4 + [("CON.2", "REMOVE", "good")] * 96)
    for merge, expect in ((None, "audit"), ("A,B", "act")):
        args = ["--base", BASE, "-o", out, "--summary", summ, "A=" + os.path.join(A, "decisions.tsv"), "B=" + os.path.join(B, "decisions.tsv")]
        if merge:
            args += ["--merge", merge]
        r = run(args)
        _, rows = table(out)
        check(r.returncode == 0 and rows["CON.2"][4] == expect,
              "leave-one-library-out with merge=%s: status %s (got %s)" % (merge, expect, rows["CON.2"][4]))
    with open(summ) as fh:
        reason = [l for l in fh if l.startswith("CON.2")][0]
    # merged run: single group, nothing to leave out
    check("without" not in reason, "a single group has no leave-one-out")

    # a library with n >= 20 and a bad share above 2 x tau fails the cell
    ledger(os.path.join(A, "decisions.tsv"), [("CON.2", "REMOVE", "good")] * 5000)
    ledger(os.path.join(B, "decisions.tsv"), [("CON.2", "REMOVE", "bad")] * 4 + [("CON.2", "REMOVE", "good")] * 26)
    r = run(["--base", BASE, "-o", out, "--summary", summ, "A=" + os.path.join(A, "decisions.tsv"), "B=" + os.path.join(B, "decisions.tsv")])
    _, rows = table(out)
    with open(summ) as fh:
        reason = [l for l in fh if l.startswith("CON.2")][0]
    check(rows["CON.2"][4] == "audit" and "B: bad share 4/30" in reason, "a library with 4/30 bad fails the 2 x tau rule")

    # JOIN uses tau_join: 2/300 (0.0198) fails, 0/300 passes
    ledger(os.path.join(A, "decisions.tsv"), [("JOIN.2", "ACCEPT", "bad")] * 2 + [("JOIN.2", "ACCEPT", "good")] * 298)
    r = run(["--base", BASE, "-o", out, "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(out)
    check(rows["JOIN.2"][4] == "audit", "JOIN 2/300 fails tau_join 0.01")
    ledger(os.path.join(A, "decisions.tsv"), [("JOIN.2", "ACCEPT", "good")] * 600)
    r = run(["--base", BASE, "-o", out, "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(out)
    check(rows["JOIN.2"][4] == "act" and rows["JOIN.2"][6:8] == ["600", "0"], "JOIN 0/600 passes (upper 0.005)")

    # labels from a side file; --strict ignores unlabelled act rows
    ledger(os.path.join(A, "decisions.tsv"), [("CON.2", "REMOVE", ".")] * 60, label_col=False)
    lab = os.path.join(tmp, "labels.tsv")
    with open(lab, "w") as fh:
        fh.write("lib\tseq\tlabel\n")
        for s in range(2, 6):
            fh.write("A\t%d\tbad\n" % s)
    r = run(["--base", BASE, "-o", out, "--labels", lab, "--unlabelled-as-good", "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(out)
    check(rows["CON.2"][6:8] == ["60", "4"], "labels from --labels (seq 2-5 bad): %s" % rows["CON.2"][6:8])
    r = run(["--base", BASE, "-o", out, "--labels", lab, "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(out)
    check(rows["CON.2"][6:8] == ["4", "4"], "unlabelled rows are not counted by default: %s" % rows["CON.2"][6:8])

    # dm_ledger-3: a ledger with no label at all cannot promote anything
    ledger(os.path.join(A, "decisions.tsv"), [("JOIN.2", "ACCEPT", ".")] * 300 + [("CON.3", "REMOVE", ".")] * 60)
    outu = os.path.join(tmp, "u.tsv")
    r = run(["--base", BASE, "-o", outu, "A=" + os.path.join(A, "decisions.tsv")])
    check(r.returncode != 0 and "no row is labelled" in r.stderr and not os.path.exists(outu), "zero labels: exit non-zero, no table written")
    r = run(["--base", BASE, "-o", outu, "--unlabelled-as-good", "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(outu)
    check(r.returncode == 0 and rows["JOIN.2"][4] == "act", "--unlabelled-as-good is an explicit opt-in")
    # one labelled row: an unlabelled cell is not promoted on its unlabelled rows
    ledger(os.path.join(A, "decisions.tsv"), [("JOIN.2", "ACCEPT", ".")] * 300 + [("CON.2", "REMOVE", "good")])
    r = run(["--base", BASE, "-o", outu, "A=" + os.path.join(A, "decisions.tsv")])
    _, rows = table(outu)
    check(r.returncode == 0 and rows["JOIN.2"][6:8] == ["0", "0"], "an unlabelled cell is not promoted")

    # finding 2: repeated decisions of one object count once; sample ledgers are refused
    D = os.path.join(tmp, "libD")
    os.mkdir(D)
    with open(os.path.join(D, "decisions.tsv"), "w") as fh:
        fh.write(HEADER + "\tlabel\n")
        seq = 1
        for obj in range(3):
            for k in (21, 33, 55, 77):
                # the node id is renumbered at every k (as in the engine); the stable identity is obj_key
                reason = "cell=CON.2;mode=audit;binding=0;acted=0;nominal=REMOVE;class=CON;obj_key=%d;f:r_lo=0.07" % (1000 + obj)
                cols = [str(seq), "graph", str(k), "1", "dm:CON.2", "n%d_%d" % (obj, k), "100"] + ["."] * 17 + ["remove", reason, "good"]
                fh.write("\t".join(cols) + "\n")
                seq += 1
    outd = os.path.join(tmp, "d.tsv")
    r = run(["--base", BASE, "-o", outd, "--summary", os.path.join(tmp, "d_sum.tsv"), os.path.join(D, "decisions.tsv")])
    hd, rw = table(outd)
    check(r.returncode == 0 and rw["CON.2"][6] == "3", "12 rows of 3 objects count as n=3, got " + str(rw.get("CON.2", [None] * 7)[6]))
    # dm_ledger-4: join rows are merged by (class, obj_key, ends); different objects sharing node and len_bp are not
    J = os.path.join(tmp, "libJ")
    os.mkdir(J)
    with open(os.path.join(J, "decisions.tsv"), "w") as fh:
        fh.write(HEADER + "\tlabel\n")
        seq = 1
        for obj in range(100):
            for rnd in (1, 2, 3):
                reason = ("cell=JOIN.2;mode=audit;binding=0;acted=0;nominal=ACCEPT;class=JOIN;obj_key=%d;from_end=1;to_end=0;f:PP=5" % (500 + obj))
                cols = [str(seq), "join", "77", str(rnd), "dm:JOIN.2", "."] + ["."] * 18 + ["accept", reason, "good"]
                fh.write("\t".join(cols) + "\n")
                seq += 1
        for obj in range(2):   # two other objects with the same node / len_bp as each other and no obj_key: counted one by one
            reason = "cell=JOIN.2;mode=audit;binding=0;acted=0;nominal=ACCEPT;f:PP=5"
            cols = [str(seq), "graph", "77", "1", "dm:JOIN.2", "9", "100"] + ["."] * 17 + ["accept", reason, "good"]
            fh.write("\t".join(cols) + "\n")
            seq += 1
    outj = os.path.join(tmp, "j.tsv")
    r = run(["--base", BASE, "-o", outj, os.path.join(J, "decisions.tsv")])
    _, rw = table(outj)
    check(r.returncode == 0 and rw["JOIN.2"][6] == "102", "300 re-decisions of 100 joins + 2 keyless rows count as n=102, got " + str(rw["JOIN.2"][6]))
    S = os.path.join(tmp, "libS")
    os.mkdir(S)
    with open(os.path.join(S, "decisions.tsv"), "w") as fh:
        fh.write(HEADER + "\tlabel\n")
        reason = "cell=CON.2;mode=audit;binding=0;acted=0;nominal=REMOVE;ledger=sample;f:r_lo=0.07"
        fh.write("\t".join(["1", "graph", "21", "1", "dm:CON.2", "n1", "100"] + ["."] * 17 + ["remove", reason, "good"]) + "\n")
    r = run(["--base", BASE, "-o", outd, os.path.join(S, "decisions.tsv")])
    check(r.returncode != 0 and "sample" in r.stderr, "a sample-mode ledger is refused")

    # errors: not a ledger, missing base
    bad = os.path.join(tmp, "bad.tsv")
    with open(bad, "w") as fh:
        fh.write("hello\n")
    r = run(["--base", BASE, "-o", out, bad])
    check(r.returncode != 0 and "not a decisions.tsv" in r.stderr, "a non-ledger input is refused")
    r = run(["--base", os.path.join(tmp, "nope.tsv"), "-o", out, os.path.join(A, "decisions.tsv")])
    check(r.returncode != 0, "a missing base is an error")

# --- `dm_fit.py label`: labels from alignments of the decided objects (reference and reads)
import gzip

with tempfile.TemporaryDirectory() as tmp:
    L = os.path.join(tmp, "libL")
    os.mkdir(L)
    H27 = HEADER + "\tobj_key"
    objs = {}      # key -> (class, k, len, a, b)
    A150 = "A" * 150

    def dmrow(seq, cell, nominal, key, cls, extra=""):
        reason = f"cell={cell};mode=audit;binding=0;acted=0;nominal={nominal};class={cls};obj_key={key}{extra};f:len_k=3"
        cols = [str(seq), "graph", "21", "1", "dm:" + cell] + ["."] * 19 + ["would_" + nominal.lower(), reason, key]
        return "\t".join(cols) + "\n"
    rows = [
        # (cell, nominal, key, class)
        ("TIP.1", "REMOVE", "101", "TIP"),     # real sequence removed: bad
        ("TIP.1", "REMOVE", "101", "TIP"),     # the same object at another round: the same label
        ("TIP.1", "REMOVE", "102", "TIP"),     # not in the reference: good
        ("TIP.1", "REMOVE", "103", "TIP"),     # two full-length loci: a repeat copy, not labelled
        ("TIP.9", "KEEP", "104", "TIP"),       # an error kept: missed
        ("TIP.9", "KEEP", "105", "TIP"),       # real kept: good
        ("TIP.1", "REMOVE", "106", "TIP"),     # 30 bp: too short, not labelled
        ("JOIN.5", "ACCEPT", "201", "JOIN"),   # flanks collinear: good
        ("JOIN.5", "ACCEPT", "202", "JOIN"),   # flanks on different targets: bad (a misjoin)
        ("JOIN.99", "DEFER", "203", "JOIN"),   # collinear, deferred: missed
        ("JOIN.5", "ACCEPT", "204", "JOIN"),   # flank B does not align: not labelled
        ("JOIN.5", "ACCEPT", "205", "JOIN"),   # minus strand, in order: good
        ("JOIN.5", "ACCEPT", "206", "JOIN"),   # too far apart (20 kb): bad
        ("GAP.1", "ACCEPT", "207", "GAP"),     # a gap: same rules as a join
        ("TIP.1", "REMOVE", "108", "TIP"),     # a ONE-substitution copy of reference sequence (aligns at 0.99): an error, good
        ("TIP.1", "REMOVE", "109", "TIP"),     # a k=55 error tip: its middle 19-mer is shared sequence, its middle 55-mer is not: good
    ]
    with open(os.path.join(L, "decisions.tsv"), "w") as fh:
        fh.write(H27 + "\n")
        for i, (cell, nom, key, cls) in enumerate(rows, start=1):
            fh.write(dmrow(i, cell, nom, key, cls))
    import random
    rng = random.Random(5)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    oseq = {key: rnd(120) for key in ("101", "102", "103", "104", "105")}
    sub = oseq["105"][:60] + ("A" if oseq["105"][60] != "A" else "C") + oseq["105"][61:]   # one substitution in the middle
    for key in ("101", "102", "103", "104", "105"):
        objs[key] = ("TIP", 21, 120, oseq[key], ".")
    objs["108"] = ("TIP", 21, 120, sub, ".")
    objs["106"] = ("TIP", 21, 30, "ACGT" * 7 + "AC", ".")
    # 109: a tip at k=55 made by a read error at base 54 (k-1, right after the shared k-1 bases); every 55-mer of it
    # holds the error, its middle 19-mer ([25, 44)) is genome sequence the reads carry
    g109 = rnd(70)
    tip109 = g109[:54] + ("A" if g109[54] != "A" else "C") + g109[55:]
    objs["109"] = ("TIP", 55, 70, tip109, ".")
    for key in ("201", "202", "203", "204", "205", "206"):
        objs[key] = ("JOIN", 21, 0, "ACGT" * 37 + "AC", "TGCA" * 37 + "TG")
    objs["207"] = ("GAP", 21, 0, "ACGT" * 37 + "AC", "TGCA" * 37 + "TG")
    with open(os.path.join(L, "dm_objects.tsv"), "w") as fh:
        fh.write("obj_key\tclass\tk\tlen_bp\tseq_a\tseq_b\n")
        for key, (c, k, ln, a, b) in objs.items():
            fh.write(f"{key}\t{c}\t{k}\t{ln}\t{a}\t{b}\n")

    def paf(q, qlen, qs, qe, strand, t, tlen, ts, te, ident=1.0):
        alen = qe - qs
        return f"{q}\t{qlen}\t{qs}\t{qe}\t{strand}\t{t}\t{tlen}\t{ts}\t{te}\t{int(alen * ident)}\t{alen}\t60\n"
    # the reference: 101 once, 103 twice (a repeat), 105 once (108 is its one-substitution copy), 104 not at all
    with open(os.path.join(tmp, "ref.fa"), "w") as fh:
        fh.write(">chr\n" + rnd(300) + oseq["101"] + rnd(200) + oseq["103"] + rnd(200) + oseq["103"] + rnd(100) + oseq["105"] + rnd(300) + g109 + rnd(50) + "\n")
    pr = open(os.path.join(tmp, "ref.paf"), "w")
    pr.write(paf("101", 120, 0, 120, "+", "chr", 5000000, 1000, 1120))
    pr.write(paf("103", 120, 0, 120, "+", "chr", 5000000, 5000, 5120))
    pr.write(paf("103", 120, 0, 120, "+", "chr", 5000000, 90000, 90120))
    pr.write(paf("105", 120, 0, 120, "+", "chr", 5000000, 7000, 7120, 0.99))
    pr.write(paf("104", 120, 0, 40, "+", "chr", 5000000, 9000, 9040))        # a third of it: an error
    pr.write(paf("102", 120, 0, 120, "+", "chr", 5000000, 11000, 11120, 0.80))   # below --min-identity
    for q, a_ts, b_ts, ta, tb, sa, sb in (("201", 1000, 1160, "chr", "chr", "+", "+"),
                                          ("202", 1000, 1160, "chr", "plasmid", "+", "+"),
                                          ("203", 3000, 3170, "chr", "chr", "+", "+"),
                                          ("206", 1000, 21160, "chr", "chr", "+", "+")):
        pr.write(paf(q + ":A", 150, 0, 150, sa, ta, 5000000 if ta == "chr" else 90000, a_ts, a_ts + 150))
        pr.write(paf(q + ":B", 150, 0, 150, sb, tb, 5000000 if tb == "chr" else 90000, b_ts, b_ts + 150))
    pr.write(paf("204:A", 150, 0, 150, "+", "chr", 5000000, 1000, 1150))                     # B has no hit
    pr.write(paf("205:A", 150, 0, 150, "-", "chr", 5000000, 5160, 5310))                      # minus strand: B before A on the target
    pr.write(paf("205:B", 150, 0, 150, "-", "chr", 5000000, 5000, 5150))
    pr.write(paf("207:A", 150, 0, 150, "+", "chr", 5000000, 40000, 40150))
    pr.write(paf("207:B", 150, 0, 150, "+", "chr", 5000000, 40160, 40310))
    pr.close()
    lab = os.path.join(tmp, "labels.tsv")
    r = run(["label", os.path.join(L, "decisions.tsv"), "--objects", os.path.join(L, "dm_objects.tsv"), "--paf-ref", os.path.join(tmp, "ref.paf"),
             "--ref", os.path.join(tmp, "ref.fa"), "--lib", "L", "-o", lab])
    check(r.returncode == 0, "label: runs (rc=%d %s)" % (r.returncode, r.stderr.strip()[-300:]))
    got = {}
    with open(lab) as fh:
        for line in fh.readlines()[1:]:
            lib, seq, lb = line.rstrip("\n").split("\t")
            got[int(seq)] = lb
    want = {1: "bad", 2: "bad", 3: "good", 4: ".", 5: "missed", 6: "good", 7: ".",
            8: "good", 9: "bad", 10: "missed", 11: ".", 12: "good", 13: "bad", 14: "good", 15: "good", 16: "good"}
    check(got == want, "label: reference labels %s (wanted %s)" % (got, want))
    check(got.get(1) == got.get(2), "label: an object re-decided at another round carries the one label")

    # the labels feed the fit: the bad TIP.1 removals are counted, the unlabelled ones are not
    outf = os.path.join(tmp, "fitl.tsv")
    r = run(["--base", BASE, "-o", outf, "--labels", lab, "L=" + os.path.join(L, "decisions.tsv")])
    _, rw = table(outf)
    check(r.returncode == 0 and rw["TIP.1"][6:8] == ["4", "1"],
          "label: the fit reads the labels (TIP.1 over obj_key: 101 bad, 102, 108 and 109 good, 103/106 unlabelled): %s" % rw["TIP.1"][6:8])

    # reads: depth of reads decides
    with open(os.path.join(tmp, "reads.fa"), "w") as fh:   # exact k-mer support: 101 on 3 reads (one reverse-complemented), 105 on 2
        rcs = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        fh.write(">r1\n" + rnd(50) + oseq["101"] + rnd(50) + "\n>r2\n" + rnd(20) + rcs(oseq["101"]) + rnd(30) + "\n>r3\n" + oseq["101"] + "\n")
        fh.write(">r4\n" + oseq["105"] + "\n>r5\n" + oseq["105"] + "\n")
        for i in range(4):   # 109's genome on four reads: its middle 19-mer is supported, its error base is on none
            fh.write(">g%d\n" % i + rnd(10) + g109 + rnd(10) + "\n")
    rd = open(os.path.join(tmp, "reads.paf"), "w")
    for i in range(4):   # join 201: three reads carry both flanks, in order
        rd.write(paf("201:A", 150, 0, 150, "+", f"r{i}", 30000, 1000, 1150, 0.92))
        rd.write(paf("201:B", 150, 0, 150, "+", f"r{i}", 30000, 1160, 1310, 0.92))
    for i in range(4):   # join 202: each flank is on four reads, no read has both
        rd.write(paf("202:A", 150, 0, 150, "+", f"a{i}", 30000, 1000, 1150, 0.92))
        rd.write(paf("202:B", 150, 0, 150, "+", f"b{i}", 30000, 1000, 1150, 0.92))
    rd.close()
    labr = os.path.join(tmp, "labels_reads.tsv")
    r = run(["label", os.path.join(L, "decisions.tsv"), "--objects", os.path.join(L, "dm_objects.tsv"), "--paf-reads", os.path.join(tmp, "reads.paf"),
             "--reads", os.path.join(tmp, "reads.fa"), "--lib", "L", "-o", labr])
    gr = {}
    with open(labr) as fh:
        for line in fh.readlines()[1:]:
            lib, seq, lb = line.rstrip("\n").split("\t")
            gr[int(seq)] = lb
    check(r.returncode == 0 and gr[1] == "bad" and gr[6] == ".", "label: reads: 3 reads over an object make it real (bad to remove), 2 do not: %s" % gr)
    check(gr[8] == "good" and gr[9] == "bad", "label: reads: a join carried by reads is good, flanks never on one read are bad: %s" % gr)
    check(gr[16] == "good", "label: reads: an error tip whose middle 19-mer is shared sequence is still an error (least 19-mer of its middle k-mer): %s" % gr)

    # a gzip ledger and gzip objects are read the same
    with open(os.path.join(L, "decisions.tsv"), "rb") as fh, gzip.open(os.path.join(L, "decisions.tsv.gz"), "wb") as zf:
        zf.write(fh.read())
    with open(os.path.join(L, "dm_objects.tsv"), "rb") as fh, gzip.open(os.path.join(L, "dm_objects.tsv.gz"), "wb") as zf:
        zf.write(fh.read())
    labz = os.path.join(tmp, "labels_gz.tsv")
    r = run(["label", os.path.join(L, "decisions.tsv.gz"), "--objects", os.path.join(L, "dm_objects.tsv.gz"), "--paf-ref", os.path.join(tmp, "ref.paf"),
             "--ref", os.path.join(tmp, "ref.fa"), "--lib", "L", "-o", labz])
    check(r.returncode == 0 and open(labz).read() == open(lab).read(), "label: .gz ledger and objects give the same labels")
    r = run(["label", os.path.join(L, "decisions.tsv"), "--objects", os.path.join(L, "dm_objects.tsv"), "--lib", "L", "-o", lab])
    check(r.returncode != 0 and "--ref" in r.stderr, "label: no reference and no reads is an error")
    # the fit reads a gzip ledger directly, and the 27th column is the identity when the reason has none
    r = run(["--base", BASE, "-o", outf, "--labels", labz, "L=" + os.path.join(L, "decisions.tsv.gz")])
    check(r.returncode == 0, "label: the fit reads decisions.tsv.gz")

print("%s: %d checks, %d failures" % ("FAIL" if fails else "ok", checks, fails))
sys.exit(1 if fails else 0)
