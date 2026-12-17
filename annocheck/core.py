"""GFF3 and sequence primitives. All internal intervals are 1-based closed."""

from collections import defaultdict
from pathlib import Path
import csv, hashlib, json, re, sqlite3, gzip


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with open(path, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def readfile(p):
    return (gzip.open if str(p).endswith(".gz") else open)(
        p, "rt", encoding="utf-8-sig"
    )


def readref(path):
    d = {}
    with readfile(path) as f:
        for l in f:
            if l.startswith(">"):
                ch = l[1:].split()[0]
                require(ch not in d, "duplicate contig " + ch)
                d[ch] = []
            elif l.strip():
                d[ch].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


def save(path, obj):
    path.write_text(
        json.dumps(obj, ensure_ascii=False, separators=(",", ":")), encoding="utf8"
    )


def tsv(path, columns, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def fmt(e):
    return ",".join(f"{a}-{b}" for a, b in e)


def parse(s):
    require(re.fullmatch(r"\d+-\d+(,\d+-\d+)*", s), "invalid intervals " + s)
    return [list(map(int, p.split("-"))) for p in s.split(",")]


def size(e):
    return sum(b - a + 1 for a, b in e)


def chain(e):
    return tuple((b, c) for (_, b), (c, _) in zip(e, e[1:]))


def exons(lo, hi, j):
    return [[x, y] for x, y in zip([lo] + [b for a, b in j], [a for a, b in j] + [hi])]


def rc(x):
    return x.translate(str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN"))[::-1]


def seq(ref, t, e):
    x = "".join(ref[t["ch"]][a - 1 : b] for a, b in e)
    return x if t["s"] == "+" else rc(x)


code = dict(
    zip(
        [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)


def pep(x):
    return "".join(code.get(x[i : i + 3], "X") for i in range(0, len(x), 3))


def project(e, x, y):
    return [[max(a, x), min(b, y)] for a, b in e if b >= x and a <= y]


def longest(ref, t, e):
    x = seq(ref, t, e)
    best = (0, 0, 0)
    for f in range(3):
        start = None
        for i in range(f, len(x) - 2, 3):
            k = code.get(x[i : i + 3], "X")
            if k == "M" and start is None:
                start = i
            if k in "*X":
                if k == "*" and start is not None and i + 3 - start > best[0]:
                    best = (i + 3 - start, start, i + 3)
                start = None
    n, a, b = best
    if not n:
        return []
    if t["s"] == "-":
        a, b = len(x) - b, len(x) - a
    pos = 0
    out = []
    for l, r in e:
        u = max(l, l + a - pos)
        v = min(r, l + b - pos - 1)
        if u <= v:
            out.append([u, v])
        pos += r - l + 1
    return out


def phases(c, s):
    z = 1 if s == "+" else -1
    used = 0
    out = []
    for a, b in c[::z]:
        out.append(str(-used % 3))
        used += b - a + 1
    return out[::z]


def qc(ref, t, e, c):
    if t["s"] not in ("+", "-"):
        return "unstranded"
    if (
        not e
        or any(not 1 <= a <= b <= len(ref[t["ch"]]) for a, b in e)
        or any(a >= b for a, b in chain(e))
    ):
        return "exon_bounds"
    if not c:
        return "no_CDS"
    if c != project(e, c[0][0], c[-1][1]):
        return "CDS_exon_mismatch"
    x = seq(ref, t, c)
    p = pep(x)
    if (
        len(x) % 3
        or not p.startswith("M")
        or not p.endswith("*")
        or "*" in p[:-1]
        or "X" in p
    ):
        return "incomplete_ORF"
    if t.get("ph") is not None and t["ph"] != phases(c, t["s"]):
        return "phase"
    return "OK"


def attrs(x):
    return dict(a.split("=", 1) for a in x.strip(";").split(";") if "=" in a)


def gff(path, ref):
    lines = []
    ids = {}
    parents = []
    children = defaultdict(list)
    tx = {}
    genes = {}
    with readfile(path) as f:
        for line in f:
            l = line.rstrip("\r\n")
            require(
                l != "##FASTA",
                "supply sequences separately and remove embedded ##FASTA",
            )
            if not l or l.startswith("#"):
                if l and l != "###":
                    lines.append([None, l])
                continue
            x = l.split("\t")
            require(len(x) == 9, "expected nine columns: " + l[:80])
            ch, src, k, a, b, score, s, ph, att = x
            a = int(a)
            b = int(b)
            require(
                ch in ref and 1 <= a <= b <= len(ref[ch]),
                "reference or coordinates: " + l[:90],
            )
            d = attrs(att)
            i = d.get("ID")
            pa = d.get("Parent", "").split(",") if d.get("Parent") else []
            if i:
                require(
                    i not in ids or (k == "CDS" and ids[i][:3] == (k, ch, pa)),
                    "duplicate ID " + i,
                )
                ids[i] = (k, ch, pa, a, b, s)
            for p in pa:
                parents.append((p, ch, a, b, s, k))
                children[p].append((k, i, a, b, ph, pa))
            if k == "gene":
                require(i and not pa, "expected gene ID")
                genes[i] = x
            if k in ("mRNA", "transcript"):
                require(i and len(pa) == 1, "expected transcript with one parent")
                tx[i] = dict(id=i, g=pa[0], ch=ch, s=s)
            lines.append((i if k == "gene" else pa, l))
    for p, ch, a, b, s, k in parents:
        require(p in ids, "missing Parent " + p)
        pk, pc, _, x, y, ps = ids[p]
        require(
            pc == ch and x <= a <= b <= y and (s == ps or "." in (s, ps)),
            "Parent range/strand " + p,
        )
    owner = {}
    simple = set()
    for i, t in tx.items():
        g = t["g"]
        require(g in genes, "missing gene " + g)
        kid = children[i]
        cd = sorted((a, b, ph) for k, _, a, b, ph, _ in kid if k == "CDS")
        t.update(
            e=sorted([a, b] for k, _, a, b, _, _ in kid if k == "exon"),
            c=[[a, b] for a, b, _ in cd],
            ph=[ph for _, _, ph in cd],
        )
        if len(children[g]) == 1 and all(
            k
            in (
                "exon",
                "CDS",
                "five_prime_UTR",
                "three_prime_UTR",
                "UTR",
                "start_codon",
                "stop_codon",
            )
            and len(pa) == 1
            and not children.get(j)
            for k, j, _, _, _, pa in kid
        ):
            simple.add(i)
            owner[g] = i
            owner[i] = i
    require(tx, "no mRNA or transcript models")
    raw = [
        (
            owner.get(p if isinstance(p, str) else p[0] if p and len(p) == 1 else None),
            line,
        )
        for p, line in lines
    ]
    return tx, simple, raw, ids


def manual(path, ref):
    if not path:
        return {}
    if not str(path).lower().endswith((".gxfdb", ".sqlite", ".db")):
        return gff(path, ref)[0]
    out = {}
    groups = defaultdict(list)
    with sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True) as db:
        for ch, k, a, b, s, i, p in db.execute(
            "select chr,feature,start,end,strand,_ID,_Parent from GXF"
        ):
            if k in ("mRNA", "transcript"):
                require(i not in out, "duplicate manual transcript")
                out[i] = dict(id=i, ch=ch, s=s, g=p)
            if k in ("exon", "CDS"):
                groups[p, k].append([int(a), int(b)])
    for i, t in out.items():
        t.update(e=sorted(groups[i, "exon"]), c=sorted(groups[i, "CDS"]))
    require(out, "empty GXF")
    return out


def block(t, tag):
    i, g, e, c, s = [t[k] for k in ("id", "g", "e", "c", "s")]
    h = []

    def emit(k, a, b, ident, pa="", ph="."):
        attr = "ID=" + ident + (";Parent=" + pa if pa else "") + ";audit=" + tag
        h.append(
            "\t".join(map(str, [t["ch"], "Anno-check", k, a, b, ".", s, ph, attr]))
        )

    emit("gene", e[0][0], e[-1][1], g)
    emit("mRNA", e[0][0], e[-1][1], i, g)
    for q, (a, b) in enumerate(e, 1):
        emit("exon", a, b, f"{i}.exon.{q}", i)
        for side, x, y in [(0, a, min(b, c[0][0] - 1)), (1, max(a, c[-1][1] + 1), b)]:
            k = ["five_prime_UTR", "three_prime_UTR"][side ^ (s == "-")]
            if x <= y:
                emit(k, x, y, f"{i}.{k}.{q}", i)
    for q, ((a, b), ph) in enumerate(zip(c, phases(c, s)), 1):
        emit("CDS", a, b, f"{i}.CDS.{q}", i, ph)
    return "\n".join(h)
