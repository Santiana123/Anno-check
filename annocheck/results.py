"""Checks shared by the genome-wide review and its decision export."""

from collections import Counter
from .core import gff, qc, seq, pep, size, fmt, block, tsv, sha, save, require


def limits(t):
    return t["e"][0][0], t["e"][-1][1]


def overlap(a, b):
    return sum(max(0, min(y, v) - max(x, u) + 1) for x, y in a for u, v in b)


def signature(t):
    if t:
        return t["ch"], t["s"], t["e"], t["c"]


def change(o, f):
    if not o:
        return "新增"
    if not f:
        return "已移出"
    if o["s"] != f["s"]:
        return "链向变化"
    if o["c"] != f["c"]:
        return "CDS 调整"
    return "结构一致" if o["e"] == f["e"] else "UTR 调整"


def conflicts(tx):
    active = {}
    for i, t in sorted(tx.items(), key=lambda kv: (kv[1]["ch"], limits(kv[1]))):
        a, b = limits(t)
        active = {
            j: v for j, v in active.items() if v["ch"] == t["ch"] and limits(v)[1] >= a
        }
        for j, v in active.items():
            if v["s"] != t["s"] or v["g"] == t["g"]:
                continue
            n = overlap(t["e"], v["e"])
            if n:
                c = overlap(t["c"], v["c"])
                yield j, i, c, overlap(v["e"], t["c"]) - c, overlap(
                    v["c"], t["e"]
                ) - c, n
        active[i] = t


def write_models(out, ref, loaded, selected, base, prefix="review"):
    from .__main__ import duplicate_cds

    original, simple, raw, _ = loaded
    edited = {
        i for i in original if signature(original[i]) != signature(selected.get(i))
    }
    require(edited <= simple, "cannot replace a complex parent")
    path = out / (prefix + ".gff3")
    seen = set()
    with path.open("w", encoding="utf8", newline="\n") as stream:
        for i, line in raw:
            if i not in edited:
                print(line, file=stream)
            elif i in selected and i not in seen:
                print(block(selected[i], "recheck"), file=stream)
                seen.add(i)
        for i in sorted(selected.keys() - original.keys()):
            print(block(selected[i], "restore"), file=stream)
    tx = gff(path, ref)[0]
    require(
        tx.keys() == selected.keys()
        and all(signature(t) == signature(selected[i]) for i, t in tx.items()),
        "round-trip mismatch",
    )
    checks = []
    changes = []
    with (
        (out / (prefix + ".cds.fa")).open("w", encoding="utf8") as cf,
        (out / (prefix + ".pep.fa")).open("w", encoding="utf8") as pf,
    ):
        for i, t in tx.items():
            q = qc(ref, t, t["e"], t["c"])
            require(
                i in original and i not in edited or q == "OK" and size(t["c"]) >= 150,
                "invalid replacement " + i,
            )
            checks.append([i, q, size(t["c"]), t["s"], len(t["e"])])
            if q == "OK":
                x = seq(ref, t, t["c"])
                print(">" + i + "\n" + x, file=cf)
                print(">" + i + "\n" + pep(x)[:-1], file=pf)
    for i in sorted(base.keys() | tx.keys()):
        a, b = base.get(i), tx.get(i)
        if change(a, b) != "结构一致":
            changes.append(
                [
                    i,
                    change(a, b),
                    *[fmt((v or {}).get(k, [])) for v in (a, b) for k in ("e", "c")],
                ]
            )
    duplicates = list(duplicate_cds(tx, edited))
    pairs = list(conflicts(tx))
    tsv(
        out / "overlap.tsv",
        "id1 id2 CDS_CDS_bp UTR1_CDS2_bp CDS1_UTR2_bp exon_overlap_bp",
        pairs,
    )
    tsv(out / "qc.tsv", "id QC CDS_bp strand exons", checks)
    tsv(
        out / "vs.RefAnno.tsv", "id change ref_exons ref_CDS new_exons new_CDS", changes
    )
    tsv(out / "duplicate_cds.tsv", "chr strand CDS bp transcripts edited", duplicates)
    summary = dict(
        transcripts=len(tx),
        qc=Counter(r[1] for r in checks),
        below150=sum(r[2] < 150 for r in checks),
        changes=Counter(r[1] for r in changes),
        duplicates=len(duplicates),
        overlap_pairs=len(pairs),
        sha256=sha(path),
    )
    save(out / "summary.json", summary)
    print(summary, flush=True)
    return tx
