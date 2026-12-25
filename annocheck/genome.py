"""Genome-wide second pass with an immutable reference and optional reviewed draft."""

from pathlib import Path
from collections import Counter
from contextlib import ExitStack
import csv, json, re, hashlib
from .core import gff, fmt, sha, qc, size, phases, save, tsv, require
from .results import conflicts, write_models, signature, change
from . import __version__


def levels(tx):
    return {
        (a, b) if a < b else (b, a): (c, d, e, n) if a < b else (c, e, d, n)
        for a, b, c, d, e, n in conflicts(tx)
    }


def scoreline(x):
    if x is None:
        return []
    return [
        x[k]
        for k in (
            "bp",
            "codingSplice",
            "splice",
            "cdsScore",
            "score",
            "span",
            "peak",
            "prec",
        )
    ]


def choose(T, A, result, prior, simple):
    final = A.copy()
    reports = {}
    linked = {}
    for pair in conflicts(A):
        for i in pair[:2]:
            linked.setdefault(i, []).append(pair)
    for i in sorted(set(T) | set(A)):
        if i not in A:
            b = prior[i]["base"]
            reports[i] = dict(
                queue="原稿已移出",
                reason="上次移出，保留基准证据供回查。",
                scores=[scoreline(b), [], []],
                ends=prior[i]["ends"],
            )
            continue
        rec = result[i]
        m = rec["top"]
        a = A[i]
        b = rec["base"]
        why = rec["reason"]
        queue = "保留"
        if rec["risk"] or any(v[2] or v[3] or v[4] for v in linked.get(i, ())):
            queue = "归属核对"
        if m:
            # Candidate 1 is the default for a single, evidence-supported
            # alternative. Keep locus conflicts, risk rescues and ambiguous
            # alternatives in the human queue.
            safe_candidate1 = bool(
                not rec["risk"]
                and not any(v[2] or v[3] or v[4] for v in linked.get(i, ()))
                and i in simple
                and rec.get("choices", 0) == 1
                and m["kind"] in ("同框延长", "双端核验", "端部剪接支持", "UTR 剪接修补")
                and m.get("peak", 0) >= 0.90
                and m.get("prec", 0) >= 0.85
                and m.get("cdsScore", 0) >= b.get("cdsScore", 0) - 0.5
            )
            queue = "自动调整" if rec["auto"] or safe_candidate1 else "备选"
            if not (rec["auto"] or safe_candidate1) and (
                m["kind"] in ("同向 UTR 避让", "原外显子重算", "原编码连接冲突")
                or rec["risk"]
                or m["kind"] == "UTR 剪接修补"
                and m["gain"] > 0.03
                or m["kind"] == "同框延长"
                and m["cdsScore"] > b["cdsScore"] + 1
            ):
                queue = "优先复核"
        if i not in simple:
            queue = "复杂模型"
            why += " · 多转录本或复杂子特征，仅供核对"
            m = None
        p = dict(a, e=m["e"], c=m["c"], ph=phases(m["c"], a["s"])) if m else None
        if queue == "自动调整":
            final[i] = p
        reports[i] = dict(
            queue=queue,
            reason=why,
            proposal=p,
            scores=[
                scoreline(prior[i]["base"]) if i in T else [],
                scoreline(b),
                scoreline(m),
            ],
            ends=rec["ends"],
        )
    # Two individually safe extensions can still meet. Revert both and keep both candidates.
    before = levels(A)
    while True:
        rollback = set()
        for pair, values in levels(final).items():
            if any(u > v for u, v in zip(values, before.get(pair, (0,) * 4))):
                rollback.update(i for i in pair if final[i] != A[i])
        if not rollback:
            break
        for i in rollback:
            final[i] = A[i]
            reports[i]["queue"] = "优先复核"
            reports[i]["reason"] += " · 联合应用产生新重叠，已回退"
    return final, reports


def bam_data(opt, ref, ch, files):
    import numpy as np
    from .engine import read_window, alignment

    n = len(ref[ch])
    for f in files:
        require(
            f.has_index() and ch in f.references and f.get_reference_length(ch) == n,
            "indexed alignment/reference mismatch " + ch,
        )
    cov, fl, sp = read_window(ref, ch, 1, n, files, opt)
    strands = np.zeros((2, n + 1), np.int32)
    for r in files[0].fetch(ch):
        if r.flag & 0xF04 or r.mapping_quality < opt.mapq:
            continue
        d = strands[int(r.is_reverse) ^ int(opt.flip_iso)]
        for a, b in alignment(r)[0]:
            d[a - 1] += 1
            d[b] -= 1
    np.cumsum(strands, axis=1, out=strands)
    return cov, fl, sp, strands[:, :n]


def run(opt, ref, baseline, source=None):
    from .recheck import assess
    from .coverage import rows, render
    import numpy as np

    out = opt.out
    loaded = gff(opt.draft, ref) if opt.draft else baseline
    T = baseline[0]
    A = loaded[0]
    reports = {}
    final = {}
    labels = []
    bam = []
    for arg in opt.rna:
        k, sep, p = arg.partition("=")
        require(
            sep and re.fullmatch(r"[\w.-]+", k) and k not in labels,
            "distinct RNA labels required",
        )
        labels.append(k)
        bam.append(p)
    for i, t in [*T.items(), *A.items()]:
        require(t["e"] and t["c"] and t["s"] in "+-", "expected coding exons for " + i)
        require(i not in T or T[i]["ch"] == t["ch"], "different contigs for " + i)

    def generate():
        with ExitStack() as stack:
            if source is None:
                import pysam

                files = [
                    stack.enter_context(
                        pysam.AlignmentFile(str(p), "rb", threads=opt.threads)
                    )
                    for p in [opt.iso, *bam]
                ]
            for ch in ref:
                orig = {i: t for i, t in T.items() if t["ch"] == ch}
                tx = {i: t for i, t in A.items() if t["ch"] == ch}
                if not orig and not tx:
                    continue
                if source:
                    cov, fl, sp, d, result, prior = source(ch, len(ref[ch]))
                else:
                    cov, fl, sp, d = bam_data(opt, ref, ch, files)
                    result = assess(ref, orig, tx, cov, fl, sp)
                    prior = (
                        assess(ref, orig, orig, cov, fl, sp) if opt.draft else result
                    )
                require(
                    np.array_equal(cov[0], d[0] + d[1]) and len(cov) == len(labels) + 1,
                    "track mismatch",
                )
                selected, info = choose(orig, tx, result, prior, loaded[1])
                final.update(selected)
                reports.update(info)
                yield from rows(orig, tx, selected, info, cov, sp, d)
                print(ch, Counter(t["queue"] for t in info.values()), flush=True)
                del cov, fl, sp, d

    doc = dict(
        version=__version__,
        ref=sha(opt.ref),
        gff=sha(opt.gff),
        draft=sha(opt.draft or opt.gff),
        reports=reports,
        labels=labels,
    )
    import tempfile

    with tempfile.TemporaryFile("w+", encoding="utf8") as tmp:
        for row in generate():
            tmp.write(json.dumps(row, ensure_ascii=False) + "\n")
        doc["run"] = key(doc)
        save(out / "recheck.json", doc)
        tmp.seek(0)
        render(
            out / "coverage.html",
            (json.loads(line) for line in tmp),
            labels,
            opt.name,
            doc["run"],
        )
    fields = "CDS_bp coding_splice splice CDS_score score FLNC_span CDS_peak exon_peak".split()
    tsv(
        out / "scores.tsv",
        "id group reason "
        + " ".join(p + k for p in ["ref_", "draft_", "candidate_"] for k in fields)
        + " left_before left_FLNC left_checked left_reads left_depth left_tissues right_before right_FLNC right_checked right_reads right_depth right_tissues",
        (
            [
                i,
                v["queue"],
                v["reason"],
                *[n for a in v["scores"] for n in (a or [""] * 8)],
                *v["ends"][0],
                *v["ends"][1],
            ]
            for i, v in reports.items()
        ),
    )
    tsv(
        out / "candidates.tsv",
        "id status reason exons CDS",
        (
            [
                i,
                v["queue"],
                v["reason"],
                fmt(v["proposal"]["e"]),
                fmt(v["proposal"]["c"]),
            ]
            for i, v in reports.items()
            if v.get("proposal")
        ),
    )
    write_models(out, ref, loaded, final, T)
    summary = json.loads((out / "summary.json").read_text(encoding="utf8"))
    old_levels = levels(A)
    summary.update(
        run=doc["run"],
        groups=Counter(v["queue"] for v in reports.values()),
        increased_overlap_pairs=sum(
            any(x > y for x, y in zip(v, old_levels.get(p, (0,) * 4)))
            for p, v in levels(final).items()
        ),
    )
    save(out / "summary.json", summary)


def key(doc):
    return hashlib.sha256(
        json.dumps(
            {k: v for k, v in doc.items() if k != "run"}, sort_keys=True
        ).encode()
    ).hexdigest()[:20]


def settle(opt, ref, baseline):
    """Apply only run-matched explicit decisions. Preserve unvoted and archived models."""
    doc = json.loads(opt.audit.read_text(encoding="utf8"))
    require(doc.get("run") == key(doc), "audit data changed")
    require(
        doc["ref"] == sha(opt.ref)
        and doc["gff"] == sha(opt.gff)
        and doc["draft"] == sha(opt.draft or opt.gff),
        "input changed since recheck",
    )
    loaded = gff(opt.draft, ref) if opt.draft else baseline
    T = baseline[0]
    A = loaded[0]
    selected = A.copy()
    reports = doc["reports"]
    for i, info in reports.items():
        if info["queue"] == "自动调整":
            require(i in A and info.get("proposal"), "missing automatic model")
            selected[i] = info["proposal"]
    reviewed = selected.copy()
    log = []
    seen = set()
    with opt.decisions.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(
            set(("run", "id", "change", "decision", "notes"))
            <= set(reader.fieldnames or []),
            "wrong decision table",
        )
        for row in reader:
            i = row["id"]
            require(
                row["run"] == doc["run"] and i in reports and i not in seen,
                "unknown, duplicate or mismatched decision " + i,
            )
            seen.add(i)
            require(
                row["change"] == change(T.get(i), reviewed.get(i)),
                "changed review model " + i,
            )
            d = row["decision"]
            if d == "采用候选":
                target = reports[i].get("proposal")
                require(
                    target is not None and reports[i]["queue"] != "自动调整",
                    "no candidate " + i,
                )
            elif d == "保留上轮":
                require(
                    i in A and reports[i]["queue"] == "自动调整",
                    "no previous model " + i,
                )
                target = A[i]
            elif d == "建议用 RefAnno":
                require(i in T, "no RefAnno model " + i)
                target = T[i]
            else:
                require(
                    d in ("确认复核稿", "已备注", "草稿", ""), "unknown decision " + d
                )
                target = reviewed.get(i)
            if target is None:
                selected.pop(i, None)
            else:
                selected[i] = target
            log.append([i, d, row.get("notes", "")])
    before = levels(A)
    new = [
        (a, b, *v)
        for (a, b), v in levels(selected).items()
        if any(x > y for x, y in zip(v, before.get((a, b), (0,) * 4)))
    ]
    tsv(
        opt.out / "new_overlap.tsv",
        "id1 id2 CDS_CDS_bp UTR1_CDS2_bp CDS1_UTR2_bp exon_overlap_bp",
        new,
    )
    require(not new, "decisions create increased overlaps, see new_overlap.tsv")
    write_models(opt.out, ref, loaded, selected, T, prefix="final")
    tsv(opt.out / "decisions.applied.tsv", "id decision notes", log)
