#!/usr/bin/env python3
"""dm_fit.py: from labelled decision ledgers to a decision matrix (DECISION_MATRIX.md 5.2, 5.3).

Offline, panel only; nothing here runs inside an assembly.

Input: one or more decisions.tsv written with TESSERACT_DM=audit|act, TESSERACT_LEDGER=1 and
TESSERACT_DM_LEDGER=full (or sample), each carrying a label per decision. A label is one of

    bad      a removal / accepted join that the labelling step found wrong (5.2: a removed unitig
             that is single-copy in the reference and absent from the contigs, or an accepted join
             REFUTED by the reads)
    good     a decision the labelling step checked and found right
    missed   a KEEP / DEFER / REFUSE that the labelling step found should have acted (5.2 "missed")
    .        not labelled: NOT counted (a cell is never promoted on rows nobody checked). Only with
             --unlabelled-as-good is it counted as good for n (the proxy of 4.4, for a ledger whose
             labelling step is the reference check itself). Exit status 1 when no row is labelled.

The label comes from a final column named `label` of the decisions.tsv, or from --labels FILE with
columns  lib <TAB> seq <TAB> label.  The cell and the nominal verdict of a row are read from its
`reason` column ("cell=CON.2;mode=audit;...;nominal=REMOVE;...").

Per cell and per library the tool counts n (rows whose nominal verdict is REMOVE or ACCEPT), bad,
and missed (rows of any other verdict labelled missed), then per cell, pooled over libraries:

    upper    one-sided 95% Clopper-Pearson upper bound of bad / n
    pass     n >= min_n and upper <= tau (tau_remove for graph classes, tau_join for JOIN and GAP),
             the bound also holds with each library (group) left out, and no group with n >= 20 has
             a bad share above 2 x tau.  Libraries named together by --merge count as one group
             (64 and 66 are one strain: --merge 64,66).

Output (-o): the base matrix with the counts replaced for every observed cell. A REMOVE / ACCEPT row
that passes gets status act, one that fails gets status audit; `fixed` rows keep their status;
rows of cells never observed are copied unchanged. --summary writes the per-cell table with the
per-library counts and the reason a cell failed.

    dm_fit.py --base decision_matrix.tsv -o fitted.tsv --summary fit_summary.tsv \\
              --merge 64,66  64=run64/decisions.tsv 66=run66/decisions.tsv 521=run521/decisions.tsv

Labelling (offline; `dm_fit.py label`): a ledger written with TESSERACT_DM=audit, TESSERACT_LEDGER=1,
TESSERACT_DM_LEDGER=full and TESSERACT_DM_OBJECTS=1 comes with dm_objects.tsv(.gz), the sequence of each
decided object under its obj_key. `label` aligns those sequences (minimap2, or a PAF you made) to a
reference and/or to long reads and writes the lib<TAB>seq<TAB>label file the fit reads with --labels:

    dm_fit.py label run64/decisions.tsv.gz --objects run64/dm_objects.tsv.gz --ref ref.fasta \\
              [--reads ont.fastq.gz] --lib 64 -o 64.labels.tsv

    graph object (TIP, BULGE, CON, ISO)   EXACT k-mer membership of the object's middle k-mer (the object's
                                          own k; against reads, the least supported 19-mer inside that k-mer,
                                          since a middle 19-mer alone can lie in the k-1 bases a tip or a
                                          connector shares with its neighbour), never an alignment: a one-base error arm
                                          aligns end to end at 0.996 identity, so identity cannot tell it from
                                          real sequence. Against a reference FASTA (--ref): no copy = ERROR,
                                          exactly one locus = REAL, two or more = a repeat copy (not labelled:
                                          removing one copy of a repeat is not losing sequence). Against reads
                                          (--reads): >= --min-support occurrences = REAL, none = ERROR, in
                                          between = not labelled.
    join (JOIN, GAP)                      the two flanks (150 bp either side of the junction) align; the join
                                          is SUPPORTED when some alignment of one and some of the other lie on
                                          the same target and strand, in order, at most --max-gap apart (and no
                                          more than k + 50 overlapped); REFUTED when both flanks align (each
                                          with >= --min-support reads, for reads) and nothing supports it.
    label                                 REMOVE / ACCEPT rows: real object or refuted join = bad, error object
                                          or supported join = good. Other verdicts: error object kept, or a
                                          supported join refused / deferred = missed, else good. Unclear = '.'.
    Objects under 50 bp, flanks under 30 bp, and anything unclear are not labelled (never promoted).

Every object is aligned once: the ledger's rows are mapped to labels by obj_key, so the many re-decisions
of one object at different k and rounds all carry the one label.
"""
import argparse
import csv
import gzip
import math
import os
import re
import sys

GRAPH_ACT = ("REMOVE",)
ACT_LABELS = ("REMOVE", "ACCEPT")


# ---------------------------------------------------------------------------- statistics

def _betacf(a, b, x):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, 10001):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def clopper_pearson_upper(n, bad, confidence=0.95):
    """One-sided upper bound p with P(X <= bad | n, p) = 1 - confidence; 1.0 when n == 0 or bad >= n.
    Same function as dm::clopperPearsonUpper in src/decision_matrix.cpp."""
    if n <= 0 or bad >= n:
        return 1.0
    bad = max(bad, 0)
    target = 1.0 - confidence
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _betai(float(n - bad), float(bad + 1), 1.0 - mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------- reading ledgers

class Counts:
    __slots__ = ("n", "bad", "missed", "seen")

    def __init__(self):
        self.n = self.bad = self.missed = self.seen = 0


def parse_reason(reason):
    """(cell, nominal, identity) of a matrix row. identity is (class, obj_key, from_end, to_end) from the
    `class=`, `obj_key=`, `from_end=` and `to_end=` items the engine writes, or None when the hook
    gave no obj_key (such a row cannot be merged with its re-decisions and is counted one by one)."""
    cell = nominal = None
    kv = {}
    for part in reason.split(";"):
        if part.startswith("cell="):
            cell = part[5:]
        elif part.startswith("nominal="):
            nominal = part[8:]
        elif "=" in part and not part.startswith("f:"):
            k, v = part.split("=", 1)
            kv[k] = v
    ident = None
    if kv.get("obj_key"):
        cls = kv.get("class") or (cell.split(".")[0] if cell else "")
        ident = (cls, kv["obj_key"], kv.get("from_end", "."), kv.get("to_end", "."))
    return cell, nominal, ident


def open_text(path):
    """A text file, gzip-compressed or not (decisions.tsv.gz, dm_objects.tsv.gz)."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, newline="")


def read_labels(path):
    out = {}
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 3 or row[0].startswith("#") or row[0] == "lib":
                continue
            out[(row[0], row[1])] = row[2]
    return out


def read_ledger(lib, path, labels, strict, counts, allow_sample=False, dedupe=True):
    """Adds the rows of one decisions.tsv to counts[cell][lib]. Returns (rows read, rows labelled).

    The same object is re-decided at every k and round, so rows are collapsed to one decision per
    (class, obj_key[, ends]), the last by (k, round, seq): counting them separately inflates n and
    makes the Clopper-Pearson bound, min_n and the leave-one-library-out test too optimistic. The
    identity is the stable obj_key the engine writes into the reason (node ids are renumbered at every
    compaction, so (node, len_bp) is not an identity). Rows without an obj_key cannot be collapsed and
    are counted one by one. A ledger written
    with TESSERACT_DM_LEDGER=sample is a biased mixture and is refused unless allow_sample."""
    read = labelled = 0
    final = {}      # identity -> (order, cell, nominal, label)
    loose = []      # rows with no identity
    with open_text(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = None
        for row in rd:
            if not row or row[0].startswith("#"):
                continue
            if header is None:
                if row[0] != "seq":
                    raise SystemExit(f"{path}: not a decisions.tsv (first line must be the header)")
                header = {name: i for i, name in enumerate(row)}
                if "reason" not in header:
                    raise SystemExit(f"{path}: no `reason` column")
                continue
            if len(row) <= header["reason"]:
                continue
            reason = row[header["reason"]]
            if ";ledger=sample" in reason and not allow_sample:
                raise SystemExit(f"{path}: written with TESSERACT_DM_LEDGER=sample (a biased subsample); "
                                 "rerun with =full, or pass --allow-sample to accept the bias")
            cell, nominal, ident = parse_reason(reason)
            if cell is None:
                continue
            if ident is None and "obj_key" in header and len(row) > header["obj_key"] and row[header["obj_key"]] not in ("", "."):
                # a ledger whose reason has no obj_key= (older hook): the 27th column is the same identity
                ident = (cell.split(".")[0], row[header["obj_key"]], ".", ".")
            seq = row[header["seq"]]
            label = None
            if "label" in header and len(row) > header["label"]:
                label = row[header["label"]]
            if (label is None or label == ".") and (lib, seq) in labels:
                label = labels[(lib, seq)]
            label = (label or ".").lower()
            read += 1
            if label != ".":
                labelled += 1

            def col(name):
                i = header.get(name)
                return row[i] if i is not None and i < len(row) else "."

            def num(name):
                try:
                    return float(col(name))
                except ValueError:
                    return -1.0
            rec = ((num("k"), num("round"), num("seq")), cell, nominal, label)
            if dedupe and ident is not None:
                if ident not in final or rec[0] >= final[ident][0]:
                    final[ident] = rec
            else:
                loose.append(rec)
    for _, cell, nominal, label in list(final.values()) + loose:
        c = counts.setdefault(cell, {}).setdefault(lib, Counts())
        c.seen += 1
        if nominal in ACT_LABELS:
            if label == ".":
                if strict:
                    continue
                label = "good"
            c.n += 1
            if label == "bad":
                c.bad += 1
        elif label == "missed":
            c.missed += 1
    return read, labelled


# ---------------------------------------------------------------------------- the matrix file

class BaseMatrix:
    def __init__(self, path):
        self.head = []          # leading comment lines
        self.rows = []          # lists of >= 10 columns
        self.tau_remove, self.tau_join, self.min_n = 0.05, 0.01, 50
        self.colhead = "class\tcell\tprio\tverdict\tstatus\tpredicate\tn\tbad\tupper\tsource"
        with open(path, newline="") as fh:
            for line in fh:
                line = line.rstrip("\r\n")
                if not line.strip():
                    continue
                if line.startswith("#"):
                    self.head.append(line)
                    for tok in line.split():
                        m = re.fullmatch(r"#(tau_remove|tau_join|min_n)=(.+)", tok)
                        if m:
                            v = float(m.group(2))
                            if m.group(1) == "tau_remove":
                                self.tau_remove = v
                            elif m.group(1) == "tau_join":
                                self.tau_join = v
                            else:
                                self.min_n = int(v)
                    continue
                col = line.split("\t")
                if col[0] == "class":
                    continue
                if len(col) < 6:
                    raise SystemExit(f"{path}: row with fewer than 6 columns: {line!r}")
                col += [""] * (10 - len(col))
                self.rows.append(col)

    def tau(self, cls):
        return self.tau_join if cls in ("JOIN", "GAP") else self.tau_remove


def fit_cell(per_lib, groups, tau, min_n):
    """per_lib: {lib: Counts}. groups: {lib: group name}. Returns (n, bad, missed, upper, ok, why)."""
    n = sum(c.n for c in per_lib.values())
    bad = sum(c.bad for c in per_lib.values())
    missed = sum(c.missed for c in per_lib.values())
    upper = clopper_pearson_upper(n, bad) if n > 0 else 1.0
    why = []
    if n < min_n:
        why.append(f"n={n}<min_n={min_n}")
    if upper > tau:
        why.append(f"upper={upper:.4f}>tau={tau}")
    by_group = {}
    for lib, c in per_lib.items():
        g = by_group.setdefault(groups.get(lib, lib), [0, 0])
        g[0] += c.n
        g[1] += c.bad
    if len(by_group) > 1:
        for g in sorted(by_group):
            rn = n - by_group[g][0]
            rb = bad - by_group[g][1]
            ru = clopper_pearson_upper(rn, rb) if rn > 0 else 1.0
            if ru > tau:
                why.append(f"without {g}: upper={ru:.4f}>tau")
    for g in sorted(by_group):
        gn, gb = by_group[g]
        if gn >= 20 and gb / gn > 2 * tau:
            why.append(f"{g}: bad share {gb}/{gn}>2*tau")
    return n, bad, missed, upper, not why, "; ".join(why)


# ---------------------------------------------------------------------------- labelling

GRAPH_CLASSES = ("TIP", "BULGE", "CON", "ISO")
JOIN_CLASSES = ("JOIN", "GAP")
MIN_OBJECT_BP = 50
MIN_FLANK_BP = 30


def read_objects(path):
    """obj_key -> (class, k, len_bp, seq_a, seq_b) from a dm_objects.tsv(.gz); '.' = none."""
    out = {}
    with open_text(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 6 or row[0] == "obj_key":
                continue
            out[row[0]] = (row[1], int(row[2]) if row[2].lstrip("-").isdigit() else 0,
                           int(row[3]) if row[3].lstrip("-").isdigit() else 0,
                           "" if row[4] == "." else row[4], "" if row[5] == "." else row[5])
    return out


def read_matrix_rows(path):
    """The matrix decisions of a ledger: (seq, obj_key, class, cell, nominal) in file order."""
    rows = []
    with open_text(path) as fh:
        header = None
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if header is None:
                header = {n: i for i, n in enumerate(row)}
                if "reason" not in header:
                    raise SystemExit(f"{path}: no `reason` column")
                continue
            if len(row) <= header["reason"]:
                continue
            cell, nominal, ident = parse_reason(row[header["reason"]])
            if cell is None:
                continue
            key = ident[1] if ident else (row[header["obj_key"]] if "obj_key" in header and len(row) > header["obj_key"] else ".")
            cls = ident[0] if ident and ident[0] else cell.split(".")[0]
            kv = dict(p.split("=", 1) for p in row[header["reason"]].split(";") if "=" in p and not p.startswith("f:"))
            cls = kv.get("class", cls)
            rows.append((row[header["seq"]], key, cls, cell, nominal))
    return rows


def write_queries(objects, keys, path):
    """FASTA of the sequences to align: >key (a graph object) or >key:A and >key:B (the flanks of a join)."""
    n = 0
    with open(path, "w") as fh:
        for key in sorted(keys):
            o = objects.get(key)
            if not o:
                continue
            cls, _, _, a, b = o
            if cls in GRAPH_CLASSES:
                if len(a) >= MIN_OBJECT_BP:
                    fh.write(f">{key}\n{a}\n")
                    n += 1
            elif cls in JOIN_CLASSES:
                if len(a) >= MIN_FLANK_BP and len(b) >= MIN_FLANK_BP:
                    fh.write(f">{key}:A\n{a}\n>{key}:B\n{b}\n")
                    n += 1
    return n


class Hit:
    __slots__ = ("qs", "qe", "strand", "t", "tlen", "ts", "te", "ident")

    def __init__(self, qs, qe, strand, t, tlen, ts, te, ident):
        self.qs, self.qe, self.strand, self.t, self.tlen, self.ts, self.te, self.ident = qs, qe, strand, t, tlen, ts, te, ident


def read_paf(path, min_identity):
    """query name -> [Hit] of the alignments with identity (matches / alignment length) >= min_identity."""
    hits = {}
    with open_text(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            try:
                alen = int(c[10])
                ident = int(c[9]) / alen if alen else 0.0
                h = Hit(int(c[2]), int(c[3]), c[4], c[5], int(c[6]), int(c[7]), int(c[8]), ident)
            except ValueError:
                continue
            if ident >= min_identity:
                hits.setdefault(c[0], []).append(h)
    return hits


def covered(hs, qlen):
    """Fraction of the query covered by the union of the hits' query intervals."""
    iv = sorted((h.qs, h.qe) for h in hs)
    tot, end = 0, 0
    for s, e in iv:
        s = max(s, end)
        if e > s:
            tot += e - s
            end = e
    return tot / qlen if qlen else 0.0


_RC = str.maketrans("ACGT", "TGCA")


def canon(s):
    r = s.translate(_RC)[::-1]
    return s if s <= r else r


def middle_kmer(seq, m):
    """The canonical middle m-mer of an object's sequence ('' when it has non-ACGT or is shorter than m)."""
    seq = seq.upper()
    if len(seq) < m or set(seq) - set("ACGT"):
        return ""
    i = (len(seq) - m) // 2
    return canon(seq[i:i + m])


def middle_kmer_parts(seq, k, m):
    """The canonical m-mers (m < k) inside the object's middle k-mer ([] when it has non-ACGT or is shorter than k).
    Every k-mer of a unitig is its own, so its middle k-mer holds the base that makes it the object it is (an arm's
    or a tip's differing base); a shorter middle m-mer need not, and one of the m-mers of the k-mer does."""
    seq = seq.upper()
    if len(seq) < k or set(seq) - set("ACGT"):
        return []
    i = (len(seq) - k) // 2
    w = seq[i:i + k]
    return [canon(w[j:j + m]) for j in range(k - m + 1)]


def count_kmers(path, queries, m):
    """Occurrences (both strands) of each canonical query m-mer in the sequences of a FASTA/FASTQ file
    (plain or gz). queries: set of canonical m-mers. Returns {m-mer: count}."""
    counts = dict.fromkeys(queries, 0)
    if not counts:
        return counts

    def seqs():
        with open_text(path) as fh:
            first = fh.readline()
            if not first:
                return
            if first.startswith("@"):
                yield fh.readline().strip()
                while True:
                    h = fh.readline()
                    if not h:
                        return
                    s = fh.readline().strip()
                    fh.readline()
                    fh.readline()
                    yield s
            else:
                cur = []
                for line in [first] + list(iter(fh.readline, "")):
                    if line.startswith(">"):
                        if cur:
                            yield "".join(cur)
                        cur = []
                    else:
                        cur.append(line.strip())
                if cur:
                    yield "".join(cur)

    for s in seqs():
        s = s.upper()
        n = len(s)
        if n < m:
            continue
        r = s.translate(_RC)[::-1]
        for i in range(n - m + 1):
            w = s[i:i + m]
            rw = r[n - m - i:n - i]
            c = w if w <= rw else rw
            if c in counts:
                counts[c] += 1
    return counts


def judge_object(count, mode, min_support):
    """'real', 'error' or None for a graph object from the exact count of its middle k-mer."""
    if count is None:
        return None
    if mode == "ref":
        if count == 0:
            return "error"                  # none of its own sequence is in the reference
        return "real" if count == 1 else None   # two or more loci: a repeat copy, not labelled
    if count >= min_support:
        return "real"
    return "error" if count == 0 else None


def collinear(ha, hb, max_gap, k, circular):
    """Some alignment of flank A and some of flank B on one target and strand, in order, close."""
    for a in ha:
        for b in hb:
            if a.t != b.t or a.strand != b.strand:
                continue
            gap = (b.ts - a.te) if a.strand == "+" else (a.ts - b.te)
            if -(k + 50) <= gap <= max_gap:
                return True
            if circular and a.strand == "+" and -(k + 50) <= (a.tlen - a.te) + b.ts <= max_gap:
                return True
            if circular and a.strand == "-" and -(k + 50) <= (a.ts + b.tlen - b.te) <= max_gap:
                return True
    return False


def judge_join(ha, hb, la, lb, mode, min_cover, min_support, max_gap, k, circular):
    """'supported', 'refuted' or None for a join from the hits of its two flanks (lengths la, lb); a
    flank counts as aligned where a hit covers at least min_cover of it."""
    ha = [h for h in ha if (h.qe - h.qs) >= min_cover * la]
    hb = [h for h in hb if (h.qe - h.qs) >= min_cover * lb]
    if not ha or not hb:
        return None
    if mode == "ref":
        if collinear(ha, hb, max_gap, k, circular):
            return "supported"
        return "refuted"
    # reads: reads (targets) that carry both flanks in order
    by_a = {}
    for h in ha:
        by_a.setdefault(h.t, []).append(h)
    both = 0
    for t, hs in by_a.items():
        hb_t = [h for h in hb if h.t == t]
        if hb_t and collinear(hs, hb_t, max_gap, k, False):
            both += 1
    if both >= min_support:
        return "supported"
    if len({h.t for h in ha}) >= min_support and len({h.t for h in hb}) >= min_support and both == 0:
        return "refuted"
    return None


def label_row(cls, nominal, verdict):
    """The label of one decision given the judgement of its object ('real'/'error'/'supported'/'refuted'/None)."""
    if verdict is None:
        return "."
    act = nominal in ACT_LABELS
    if cls in GRAPH_CLASSES:
        if act:
            return "bad" if verdict == "real" else "good"
        return "missed" if verdict == "error" else "good"
    if cls in JOIN_CLASSES:
        if act:
            return "good" if verdict == "supported" else "bad"
        return "missed" if verdict == "supported" else "good"
    return "."


def run_aligner(minimap2, preset, target, query, out, threads):
    import subprocess
    cmd = [minimap2, "-x", preset, "-c", "-t", str(threads), "--secondary=yes", "-N", "10", target, query]
    with open(out, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise SystemExit(f"{' '.join(cmd)}: exit {r.returncode}: {r.stderr.strip()[-300:]}")


def label_main(argv):
    ap = argparse.ArgumentParser(prog="dm_fit.py label", description="label the decisions of a matrix-audit ledger from "
                                 "alignments of the decided objects (see the module docstring)")
    ap.add_argument("ledger", help="decisions.tsv or decisions.tsv.gz written with TESSERACT_DM=audit")
    ap.add_argument("--objects", required=True, help="dm_objects.tsv(.gz) of the same run (TESSERACT_DM_OBJECTS=1)")
    ap.add_argument("--ref", help="reference FASTA (assembled, near-exact: identity >= --min-identity)")
    ap.add_argument("--reads", help="long reads (ONT) FASTQ/FASTA, plain or gz: support by depth")
    ap.add_argument("--paf-ref", help="PAF of the queries against the reference (skips minimap2)")
    ap.add_argument("--paf-reads", help="PAF of the queries against the reads (skips minimap2)")
    ap.add_argument("--queries", help="write the query FASTA here (default: next to -o)")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--lib", required=True, help="library name written in the labels file (the NAME of NAME=decisions.tsv)")
    ap.add_argument("--min-identity", type=float, default=0.98, help="reference alignments (default 0.98); reads use --min-identity-reads")
    ap.add_argument("--min-identity-reads", type=float, default=0.85)
    ap.add_argument("--min-cover", type=float, default=0.9)
    ap.add_argument("--min-support", type=int, default=3, help="reads that must support a statement (default 3)")
    ap.add_argument("--max-gap", type=int, default=5000, help="largest distance between two flanks of a supported join (default 5000)")
    ap.add_argument("--preset-ref", default="sr", help="minimap2 -x for the reference (default sr: short objects)")
    ap.add_argument("--preset-reads", default="map-ont", help="minimap2 -x for the reads (default map-ont)")
    ap.add_argument("--circular", action="store_true", help="a join may wrap around the end of a reference sequence")
    ap.add_argument("-o", "--out", required=True, help="lib<TAB>seq<TAB>label")
    a = ap.parse_args(argv)
    if not (a.ref or a.paf_ref or a.reads or a.paf_reads):
        raise SystemExit("error: give --ref and/or --reads (or the PAFs of the queries against them)")

    objects = read_objects(a.objects)
    rows = read_matrix_rows(a.ledger)
    keys = {key for _, key, cls, _, _ in rows if key not in (".", "") and cls in GRAPH_CLASSES + JOIN_CLASSES}
    qpath = a.queries or (a.out + ".queries.fa")
    nq = write_queries(objects, keys, qpath)
    print(f"{len(rows)} matrix decisions, {len(keys)} distinct objects, {nq} with a sequence to align", file=sys.stderr)

    sources = []   # (mode, paf path)
    for mode, target, paf, preset, ident in (("ref", a.ref, a.paf_ref, a.preset_ref, a.min_identity),
                                             ("reads", a.reads, a.paf_reads, a.preset_reads, a.min_identity_reads)):
        if paf:
            sources.append((mode, paf, ident))
        elif target:
            out = a.out + f".{mode}.paf"
            run_aligner(a.minimap2, preset, target, qpath, out, a.threads)
            sources.append((mode, out, ident))
    hits = {m: read_paf(p, ident) for m, p, ident in sources}
    # exact k-mer counts of the graph objects, against the reference and the reads, when the sequences are given
    kcount = {}   # mode -> {key: count}
    for mode, target in (("ref", a.ref), ("reads", a.reads)):
        if not target:
            continue
        mlen = {}   # key -> (the m-mers whose least count stands for the object, m)
        for key in keys:
            o = objects.get(key)
            if o and o[0] in GRAPH_CLASSES and len(o[3]) >= MIN_OBJECT_BP:
                kk = o[1] or 19
                m = kk if mode == "ref" else min(kk, 19)
                qs = [middle_kmer(o[3], m)] if m == kk else middle_kmer_parts(o[3], kk, m)
                if qs and all(qs):
                    mlen[key] = (qs, m)
        counts = {}
        for m in sorted({m for _, m in mlen.values()}):
            counts[m] = count_kmers(target, {q for qs, mm in mlen.values() if mm == m for q in qs}, m)
        kcount[mode] = {key: min(counts[m][q] for q in qs) for key, (qs, m) in mlen.items()}
    if any(o and o[0] in GRAPH_CLASSES for o in (objects.get(k) for k in keys)) and not kcount:
        print("warning: graph objects are labelled by exact k-mer membership; give --ref and/or --reads (a PAF "
              "cannot say whether a 1-edit arm is an error)", file=sys.stderr)

    verdict = {}   # key -> verdict
    for key in keys:
        o = objects.get(key)
        if not o:
            continue
        cls, k, length, sa, sb = o
        vs = []
        if cls in GRAPH_CLASSES:
            for mode in ("ref", "reads"):
                if mode in kcount:
                    vs.append(judge_object(kcount[mode].get(key), mode, a.min_support))
        for mode in ("ref", "reads"):
            if mode not in hits:
                continue
            h = hits[mode]
            if cls in GRAPH_CLASSES:
                continue
            else:
                if len(sa) < MIN_FLANK_BP or len(sb) < MIN_FLANK_BP:
                    continue
                vs.append(judge_join(h.get(key + ":A", []), h.get(key + ":B", []), len(sa), len(sb), mode, a.min_cover,
                                     a.min_support, a.max_gap, k, a.circular))
        vs = [v for v in vs if v]
        # two sources must agree; one source that says something while the other is silent is taken
        verdict[key] = vs[0] if vs and all(v == vs[0] for v in vs) else None

    counts = {}
    with open(a.out, "w") as fh:
        fh.write("lib\tseq\tlabel\n")
        for seq, key, cls, cell, nominal in rows:
            lab = label_row(cls, nominal, verdict.get(key))
            counts[lab] = counts.get(lab, 0) + 1
            fh.write(f"{a.lib}\t{seq}\t{lab}\n")
    print("labels: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())), file=sys.stderr)
    return 0


def fmt_upper(u):
    return "%.6g" % u


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "label":
        return label_main(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ledgers", nargs="+", help="[NAME=]PATH of a labelled decisions.tsv (NAME defaults to the directory name)")
    ap.add_argument("--base", required=True, help="matrix TSV whose predicates and priorities are kept (scripts/dm_default.tsv)")
    ap.add_argument("-o", "--out", required=True, help="the fitted matrix TSV")
    ap.add_argument("--summary", help="per-cell table: counts per library, bound, verdict of the fit")
    ap.add_argument("--labels", help="TSV  lib<TAB>seq<TAB>label for ledgers without a label column")
    ap.add_argument("--merge", action="append", default=[], help="comma list of library names counted as one group (repeatable)")
    ap.add_argument("--allow-sample", action="store_true", help="accept ledgers written with TESSERACT_DM_LEDGER=sample (biased)")
    ap.add_argument("--no-dedupe", action="store_true", help="count every ledger row as a trial (not recommended)")
    ap.add_argument("--strict", action="store_true", help="an unlabelled act row is not counted (the default; kept for old command lines)")
    ap.add_argument("--unlabelled-as-good", action="store_true", help="count an unlabelled act row as good (the 4.4 proxy; never the default)")
    ap.add_argument("--tau-remove", type=float)
    ap.add_argument("--tau-join", type=float)
    ap.add_argument("--min-n", type=int)
    a = ap.parse_args(argv)

    base = BaseMatrix(a.base)
    if a.tau_remove is not None:
        base.tau_remove = a.tau_remove
    if a.tau_join is not None:
        base.tau_join = a.tau_join
    if a.min_n is not None:
        base.min_n = a.min_n
    labels = read_labels(a.labels) if a.labels else {}
    groups = {}
    for spec in a.merge:
        names = [s.strip() for s in spec.split(",") if s.strip()]
        for nme in names:
            groups[nme] = "+".join(names)

    counts = {}
    total_read = total_lab = 0
    for spec in a.ledgers:
        if "=" in spec and not os.path.exists(spec):
            lib, path = spec.split("=", 1)
        else:
            path = spec
            lib = os.path.basename(os.path.dirname(os.path.abspath(path))) or "lib"
        r, l = read_ledger(lib, path, labels, not a.unlabelled_as_good, counts, a.allow_sample, not a.no_dedupe)
        total_read += r
        total_lab += l
        print(f"{lib}: {r} matrix decisions, {l} labelled", file=sys.stderr)

    if total_lab == 0 and not a.unlabelled_as_good:
        print("error: no row is labelled; nothing can be fitted (add a label column or --labels, or pass "
              "--unlabelled-as-good to count every act row as good)", file=sys.stderr)
        return 1

    known = {row[1] for row in base.rows}
    for cell in sorted(set(counts) - known):
        print(f"warning: cell {cell} is in the ledgers but not in the base matrix; skipped", file=sys.stderr)

    out_rows, summary = [], []
    for row in base.rows:
        cls, cell, label = row[0], row[1], row[3]
        status = row[4]
        per_lib = counts.get(cell)
        is_act = label in ACT_LABELS
        if per_lib and any(c.n or c.missed for c in per_lib.values()):
            n, bad, missed, upper, ok, why = fit_cell(per_lib, groups, base.tau(cls), base.min_n)
            if is_act:
                row[6], row[7], row[8] = str(n), str(bad), fmt_upper(upper) if n > 0 else "."
                if status != "fixed":
                    row[4] = "act" if ok else "audit"
            elif n == 0:
                pass
            libs = ";".join(f"{lb}:{c.n}/{c.bad}" for lb, c in sorted(per_lib.items()))
            summary.append([cell, cls, label, row[4], n, bad, missed, fmt_upper(upper) if n else ".", libs,
                            "pass" if (ok and is_act) else ("n/a" if not is_act else "fail"), why])
        else:
            summary.append([cell, cls, label, row[4], row[6], row[7], 0, row[8], "", "not observed", ""])
        out_rows.append(row)

    with open(a.out, "w") as fh:
        for line in base.head:
            if re.search(r"#(tau_remove|tau_join|min_n)=", line):
                continue
            fh.write(line + "\n")
        fh.write(f"#tau_remove={base.tau_remove:g}  #tau_join={base.tau_join:g}  #min_n={base.min_n}\n")
        fh.write(f"#fit: {total_read} matrix decisions from {len(a.ledgers)} ledger(s), {total_lab} labelled\n")
        fh.write(base.colhead + "\n")
        for row in out_rows:
            fh.write("\t".join(row[:10]) + "\n")

    if a.summary:
        with open(a.summary, "w") as fh:
            fh.write("cell\tclass\tverdict\tstatus\tn\tbad\tmissed\tupper\tper_library\tfit\twhy\n")
            for s in summary:
                fh.write("\t".join(str(x) for x in s) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
