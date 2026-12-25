import argparse
import base64
import gzip
from collections import Counter
from .core import (
    Path,
    json,
    re,
    csv,
    hashlib,
    save,
    tsv,
    readfile,
    readref,
    gff,
    manual,
    require,
    fmt,
    size,
    seq,
    pep,
    phases,
    qc,
    longest,
    block,
    parse,
    sha,
)
from . import __version__
from .triage import route, write_queues


def resolve_overlaps(applied):
    def overlap(u, v):
        return (
            u["ch"] == v["ch"]
            and u["e"]
            and v["e"]
            and u["e"][0][0] <= v["e"][-1][1]
            and v["e"][0][0] <= u["e"][-1][1]
        )

    ordered = sorted(
        applied, key=lambda i: (applied[i][0]["ch"], applied[i][0]["e"][0][0])
    )
    for n, i in enumerate(ordered):
        t = applied[i][0]
        for m in range(n + 1, len(ordered)):
            j = ordered[m]
            u = applied[j][0]
            if not overlap(t, u):
                break
            require(
                not (t["s"] == u["s"] and t["c"] == u["c"]),
                "identical coding models " + i + " " + j,
            )
            for k in (i, j):
                if applied.get(k, (None, ""))[1] == "auto":
                    applied[k] = (applied[k][0], "conflict")


def preview(out, doc):
    """Run default overlap checks even for portable v1.0 audits."""
    items = doc["items"]
    applied = {
        r["id"]: (
            {**r["t"], "e": r["models"][0]["e"], "c": r["models"][0]["c"]},
            "auto",
        )
        for r in items
        if r["default"] == "auto"
    }
    resolve_overlaps(applied)
    actions = {r["id"]: r["default"] for r in items}
    for i, (_, d) in applied.items():
        if d == "conflict":
            actions[i] = "defer_overlap"
    groups = write_queues(out, doc, actions)
    save(
        out / "triage_summary.json",
        dict(
            run=doc["run"],
            pending=sum(groups.values()),
            pending_by_tier=groups,
            auto=sum(d == "auto" for d in actions.values()),
        ),
    )
    report(out, doc, actions)


def report(out, doc, actions=None):
    if actions is not None:
        display = []
        for r in doc["items"]:
            action = actions[r["id"]]
            tier, reason = route(r, doc["min_cds"], action)
            display.append(
                {
                    **r,
                    "tier": tier,
                    "routing": reason,
                    "default": "defer" if action == "defer_overlap" else action,
                }
            )
        doc = {**doc, "items": display}

    # Keep the index readable on large audits. Inflate a locus only when opened.
    if not doc.get("snapshot") and len(doc["items"]) > 500:

        def pack(r):
            body = json.dumps(
                [r["models"], r["tracks"]], ensure_ascii=False, separators=(",", ":")
            ).encode()
            head = [{k: m[k] for k in ("kind", "issues")} for m in r["models"][:1]]
            return {
                **r,
                "models": head,
                "tracks": None,
                "modelCount": len(r["models"]),
                "packed": base64.b64encode(
                    gzip.compress(body, compresslevel=2, mtime=0)
                ).decode("ascii"),
            }

        doc = {**doc, "items": [pack(r) for r in doc["items"]]}
    html = Path(__file__).with_name("review.html").read_text(encoding="utf8")
    text = json.dumps(doc, ensure_ascii=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    (out / "review.html").write_text(html.replace("/*DATA*/", text), encoding="utf8")


def duplicate_cds(final, applied):
    """Report exact coding-coordinate matches across genes, including unchanged neighbours."""
    groups = {}
    for i, t in final.items():
        if t["c"]:
            key = t["ch"], t["s"], tuple(map(tuple, t["c"]))
            groups.setdefault(key, []).append(i)
    for (ch, strand, coords), ids in groups.items():
        if len({final[i]["g"] for i in ids}) > 1:
            yield [
                ch,
                strand,
                fmt(coords),
                size(coords),
                ",".join(ids),
                ",".join(i for i in ids if i in applied),
            ]


def export(out, doc, ref, loaded, votes):
    tx, simple, raw, ids = loaded
    applied = {}
    outcomes = []
    pending = []
    choices = {}
    mapping = {r["id"]: r for r in doc["items"]}
    if votes:
        with readfile(votes) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                require(
                    row["run"] == doc["run"], "decision file belongs to another run"
                )
                i = row["id"]
                require(
                    i in mapping and i not in choices, "unknown/duplicate decision " + i
                )
                choices[i] = row
    for i, r in mapping.items():
        t = r["t"]
        v = choices.get(i, {})
        cmd = v.get("decision") or "default"
        require(
            cmd in ("default", "keep", "accept", "defer", "custom"), "invalid decision"
        )
        if cmd == "default":
            cmd = r["default"]
        if cmd == "auto":
            require(r["default"] == "auto", "unexpected auto approval")
        if cmd in ("accept", "custom", "auto"):
            require(
                not r["locked"] and (i not in tx or i in simple),
                "protected annotation " + i,
            )
            if cmd == "custom":
                e = parse(v["exons"])
                require(
                    r["lo"] <= e[0][0] <= e[-1][1] <= r["hi"],
                    "custom coordinates outside reviewed region",
                )
                require(
                    all(1 <= a <= b <= len(ref[t["ch"]]) for a, b in e),
                    "bad coordinates",
                )
                c = parse(v["CDS"]) if v.get("CDS") else longest(ref, t, e)
            else:
                j = int(v["option"]) if cmd == "accept" else 0
                require(0 <= j < len(r["models"]), "bad model number")
                e, c = [r["models"][j][x] for x in ("e", "c")]
            u = {**t, "e": e, "c": c, "ph": phases(c, t["s"])}
            require(
                qc(ref, u, e, c) == "OK" and size(c) >= doc["min_cds"],
                "invalid or short CDS " + i,
            )
            require(
                i in tx or (i not in ids and t["g"] not in ids), "novel ID collision"
            )
            applied[i] = (u, cmd)
        if cmd == "defer":
            pending.append(r)
        u = applied.get(i, (t,))[0]
        outcomes.append(
            [i, cmd, fmt(u["e"]), fmt(u["c"]), size(u["c"]), v.get("notes", "")]
        )

    resolve_overlaps(applied)
    conflicts = {i for i, (_, d) in applied.items() if d == "conflict"}
    for i, (u, d) in list(applied.items()):
        if d == "conflict":
            pending.append(mapping[i])
            del applied[i]
            for row in outcomes:
                if row[0] == i:
                    row[1:5] = [
                        "defer_overlap",
                        fmt(tx[i]["e"]),
                        fmt(tx[i]["c"]),
                        size(tx[i]["c"]),
                    ]
    temp = out / "validated.tmp"
    with temp.open("w", encoding="utf8", newline="\n") as f:
        if not any(l.startswith("##gff-version") for k, l in raw):
            print("##gff-version 3", file=f)
        done = set()
        for owner, line in raw:
            if owner in applied:
                if owner not in done:
                    print(block(*applied[owner]), file=f)
                done.add(owner)
            else:
                print(line, file=f)
        for i, (u, d) in applied.items():
            if i not in tx:
                print(block(u, d), file=f)
    final = gff(temp, ref)[0]
    require(set(final) == set(tx) | set(applied), "unexpected transcript set")
    checks = []
    with (
        (out / "coding.cds.fa").open("w", encoding="utf8") as cds,
        (out / "coding.pep.fa").open("w", encoding="utf8") as aa,
    ):
        for i, t in final.items():
            expected = applied[i][0] if i in applied else tx[i]
            require(
                all(t[k] == expected[k] for k in ("s", "ch", "g", "e", "c", "ph")),
                "structure mismatch " + i,
            )
            result = qc(ref, t, t["e"], t["c"])
            if result == "OK" and size(t["c"]) < doc["min_cds"]:
                result = "short"
            if i in applied:
                require(result == "OK", "post-write QC " + i)
            if result == "OK":
                x = seq(ref, t, t["c"])
                print(">" + i, x, sep="\n", file=cds)
                print(">" + i, pep(x)[:-1], sep="\n", file=aa)
            checks.append([i, result, size(t["c"])])
    duplicates = list(duplicate_cds(final, applied))
    tsv(out / "duplicate_cds.tsv", "chr strand CDS bp transcripts edited", duplicates)
    temp.replace(out / "final.gff3")
    tsv(out / "qc.tsv", "id QC bp", checks)
    tsv(out / "operations.tsv", "id action exons CDS bp notes", outcomes)
    tsv(
        out / "needs_review.tsv",
        "id chr reason",
        [
            [
                r["id"],
                r["t"]["ch"],
                (
                    "写出候选重叠"
                    if r["id"] in conflicts
                    else "|".join(
                        r["flags"] + (r["models"][0]["issues"] if r["models"] else [])
                    )
                    or "manual check"
                ),
            ]
            for r in pending
        ],
    )
    actions = {r[0]: r[1] for r in outcomes}
    groups = write_queues(out, doc, actions)
    require(sum(groups.values()) == len(pending), "inconsistent pending totals")
    status = dict(
        auto=sum(d == "auto" for d in actions.values()),
        pending_by_tier=groups,
        run=doc["run"],
        total_transcripts=len(final),
        duplicate_cds_groups=len(duplicates),
        applied=len(applied),
        protected=doc.get("protected", 0),
        pending=len(pending),
        qc=Counter(x[1] for x in checks),
        sha256=sha(out / "final.gff3"),
    )
    save(out / "summary.json", status)
    print(json.dumps(status, ensure_ascii=False))
    return actions


def run(opt, ref, loaded, analyzer=None):
    from .engine import analyze

    paths = {}
    data = []
    scan = []
    q = []
    edges = []
    for arg in opt.rna:
        k, sep, path = arg.partition("=")
        require(
            sep and re.fullmatch(r"[\w.-]+", k) and k not in paths and k != "FLNC",
            "use distinct --rna label=file.bam",
        )
        paths[k] = Path(path)
    opt.bams = list(paths.values())
    models, simple, _, _ = loaded
    edits = manual(opt.gsaman, ref)
    if edits:
        tsv(
            opt.out / "manual_comparison.tsv",
            "id status input_exons manual_exons input_CDS manual_CDS",
            [
                [
                    i,
                    (
                        "manual_only"
                        if i not in models
                        else "absent_manual" if i not in edits else "changed"
                    ),
                    *[
                        fmt(pool.get(i, {}).get(key, []))
                        for key in ("e", "c")
                        for pool in (models, edits)
                    ],
                ]
                for i in sorted(models.keys() | edits.keys())
                if any(
                    models.get(i, {}).get(k) != edits.get(i, {}).get(k)
                    for k in ("e", "c", "s", "ch")
                )
            ],
        )
    protected = set()
    if opt.protect:
        with readfile(opt.protect) as f:
            protected = {line.strip() for line in f if line.strip()}
        unknown = protected - models.keys()
        require(
            not unknown,
            "unknown transcript IDs in --protect: " + ", ".join(sorted(unknown)[:5]),
        )
    for t, r in (analyzer or analyze)(opt, ref, models, simple, edits):
        i = t["id"]
        if i in protected:
            scan.append([i, t["ch"], "protected_keep"])
            continue
        if not r or r.get("quiet"):
            scan.append([i, t["ch"], "keep" if not r else "no_RNA_keep"])
            continue
        ms = r["models"]
        auto = bool(
            ms and not ms[0]["issues"] and not r["flags"] and not opt.review_only
        )
        rec = dict(id=i, t=t, default="auto" if auto else "defer", **r)
        data.append(rec)
        scan.append([i, t["ch"], rec["default"]])
        for j, m in enumerate(ms):
            q.append(
                [
                    i,
                    j,
                    t["ch"],
                    m["kind"],
                    m["origin"],
                    fmt(m["e"]),
                    fmt(m["c"]),
                    m["bp"],
                    m["peak"],
                    m["breadth"],
                    m["full"],
                    m["span"],
                    m["left"],
                    m["right"],
                    "|".join(m["issues"]),
                ]
            )
            edges.extend([[i, j, *edge] for edge in m["edges"]])
    require(len({r["id"] for r in data}) == len(data), "duplicate candidate IDs")
    tsv(opt.out / "scan.tsv", "id chr status", scan)
    tsv(
        opt.out / "candidates.tsv",
        "id option chr type source exons CDS bp peak min_exon FLNC span left right flags",
        q,
    )
    tsv(
        opt.out / "junctions.tsv",
        "id option left_end right_start exact competitor " + " ".join(paths),
        edges,
    )
    del q, edges
    doc = dict(
        version=__version__,
        name=opt.name,
        ref=sha(opt.ref),
        gff=sha(opt.gff),
        min_cds=opt.min_cds,
        libs=["FLNC", *paths],
        items=data,
        protected=sum(row[2] == "protected_keep" for row in scan),
    )
    from .quality import write_quality

    write_quality(opt.out, doc)
    doc["run"] = hashlib.sha256(json.dumps(doc, sort_keys=True).encode()).hexdigest()[
        :20
    ]
    save(opt.out / "audit.json", doc)
    save(opt.out / "parameters.json", {k: str(v) for k, v in vars(opt).items()})
    actions = export(opt.out, doc, ref, loaded, None)
    report(opt.out, doc, actions)


def main():
    p = argparse.ArgumentParser(prog="anno-check")
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="cmd", required=True)
    a = commands.add_parser("run")
    b = commands.add_parser("apply")
    view = commands.add_parser(
        "view", help="rebuild a standalone review page without BAMs"
    )
    view.add_argument("--audit", type=Path, required=True)
    view.add_argument("--out", type=Path, required=True)
    for q in (a, b):
        for k in ("ref", "gff", "out"):
            q.add_argument("--" + k, type=Path, required=True)
    a.add_argument("--iso", type=Path, required=True)
    a.add_argument("--rna", action="append", required=True, metavar="TISSUE=BAM")
    a.add_argument("--gsaman", type=Path, help="GSAman GXF SQLite or exported GFF3")
    a.add_argument(
        "--protect",
        type=Path,
        help="preserve these existing transcript IDs, one per line",
    )
    a.add_argument("--name", default="Anno-check")
    a.add_argument(
        "--conservative",
        action="store_true",
        help="add joint-end, extension continuity and prior-chain safeguards",
    )
    a.add_argument("--region", help="contig:start-end")
    for key, v in dict(
        min_cds=150,
        flank=12000,
        delta=20,
        min_fl=4,
        split=10,
        mapq=20,
        depth=5,
        anchor=8,
        max_models=32,
        threads=1,
        chunk=500000,
    ).items():
        a.add_argument("--" + key.replace("_", "-"), type=int, default=v)
    for k in ("review-only", "novel", "flip-iso"):
        a.add_argument("--" + k, action="store_true")
    b.add_argument("--audit", type=Path, required=True)
    b.add_argument("--decisions", type=Path, required=True)
    recheck = commands.add_parser(
        "recheck", help="reassess every model against fixed RefAnno with coverage HTML"
    )
    settle = commands.add_parser(
        "settle", help="apply coverage-page decisions to a recheck audit"
    )
    for q in (recheck, settle):
        for k in ("ref", "gff", "out"):
            q.add_argument("--" + k, type=Path, required=True)
        q.add_argument("--draft", type=Path)
    recheck.add_argument("--iso", type=Path, required=True)
    recheck.add_argument("--rna", action="append", required=True, metavar="TISSUE=BAM")
    recheck.add_argument("--name", default="Anno-check")
    for k, v in dict(mapq=20, anchor=8, threads=1).items():
        recheck.add_argument("--" + k, type=int, default=v)
    recheck.add_argument("--flip-iso", action="store_true")
    settle.add_argument("--audit", type=Path, required=True)
    settle.add_argument("--decisions", type=Path, required=True)
    opt = p.parse_args()
    if opt.cmd == "run":
        require(
            all(v > 0 for k, v in vars(opt).items() if type(v) == int and k != "mapq")
            and 0 <= opt.mapq <= 255,
            "thresholds must be positive",
        )
        if opt.region:
            ch, ab = opt.region.rsplit(":", 1)
            opt.region = (ch, *parse(ab)[0])
    require(
        not opt.out.exists() or not any(opt.out.iterdir()),
        "use a new or empty output directory",
    )
    opt.out.mkdir(parents=True, exist_ok=True)
    if opt.cmd == "view":
        doc = json.loads(opt.audit.read_text(encoding="utf8"))
        check = dict(doc)
        key = check.pop("run")
        require(
            hashlib.sha256(json.dumps(check, sort_keys=True).encode()).hexdigest()[:20]
            == key,
            "audit data changed",
        )
        preview(opt.out, doc)
        return
    ref = readref(opt.ref)
    loaded = gff(opt.gff, ref)
    if opt.cmd in ("recheck", "settle"):
        from . import genome

        if opt.cmd == "recheck":
            require(
                0 <= opt.mapq <= 255 and opt.anchor > 0 and opt.threads > 0,
                "invalid BAM settings",
            )
            genome.run(opt, ref, loaded)
        else:
            genome.settle(opt, ref, loaded)
        return
    if opt.cmd == "run":
        run(opt, ref, loaded)
    else:
        doc = json.loads(opt.audit.read_text(encoding="utf8"))
        require(
            doc["ref"] == sha(opt.ref) and doc["gff"] == sha(opt.gff),
            "input changed since audit",
        )
        check = dict(doc)
        key = check.pop("run")
        require(
            hashlib.sha256(json.dumps(check, sort_keys=True).encode()).hexdigest()[:20]
            == key,
            "audit data changed",
        )
        export(opt.out, doc, ref, loaded, opt.decisions)


if __name__ == "__main__":
    main()
