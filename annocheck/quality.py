"""Compare structures in the same locus using unbinned read depth."""

from .core import size, chain, tsv


def score(t, models, depth, lo, sp, split, minimum):
    import numpy as np

    # All models share the same coordinate universe, including skipped introns.
    base = dict(e=t["e"], c=t["c"], bp=size(t["c"]))
    pool = [base, *models]
    intervals = [p for m in pool for p in m["e"]]
    if not intervals:
        return {}
    a, b = min(x for x, y in intervals), max(y for x, y in intervals)
    assert lo <= a <= b < lo + depth.shape[1]
    d = depth[:, a - lo : b - lo + 1]
    union = np.zeros(b - a + 1, bool)
    old = union.copy()
    for x, y in intervals:
        union[x - a : y - a + 1] = True
    for x, y in t["e"]:
        old[x - a : y - a + 1] = True
    q90 = np.percentile(d[:, union], 90, axis=1)
    if old.any():
        q90 = np.maximum(q90, np.percentile(d[:, old], 90, axis=1))
    floors = np.array([1] + [3] * (len(d) - 1))
    cut = np.maximum(
        floors, np.ceil(q90 * np.array([0.15] + [0.10] * (len(d) - 1)))
    ).astype(int)
    signal = d >= cut[:, None]
    peaks = signal.sum(1)
    active = (peaks >= min(30, union.sum())) & (q90 >= floors)
    rna = int(active[1:].sum())
    w = np.zeros(len(d))
    if active[0]:
        w[0] = min(0.5, q90[0] / 10) if rna else 1
    if rna:
        w[1:] = active[1:] * (1 - w[0]) / rna

    def prefix(arr):
        return np.pad(np.cumsum(arr, axis=1, dtype=np.int32), ((0, 0), (1, 0)))

    sums = prefix(signal)
    extra = prefix(signal & ~old)

    def count(e, z):
        if not e:
            return np.zeros(len(w), int)
        x, y = np.asarray(e).T
        return (z[:, y - a + 1] - z[:, x - a]).sum(1)

    med = {}

    def flank(l, h):
        if (l, h) not in med:
            med[l, h] = np.median(d[:, l - a : h - a + 1], axis=1)
        return med[l, h]

    def measure(m):
        ex, cd = m["e"], m["c"]
        n = size(ex)
        if not n:
            return {}
        hit, code, add = count(ex, sums), count(cd, sums), count(ex, extra)
        added = sum(y - x + 1 - old[x - a : y - a + 1].sum() for x, y in ex)
        pairs = []
        for (l, x), (y, h) in zip(ex, ex[1:]):
            left, right = flank(max(l, x - 23), x), flank(y, min(y + 23, h))
            good = np.maximum(left, right) >= cut
            ww = w * good
            if ww.sum():
                pairs.append(
                    float(
                        ww
                        @ (
                            np.minimum(left, right)
                            / np.maximum(1, np.maximum(left, right))
                        )
                        / ww.sum()
                    )
                )
        joins = chain(ex)
        exact = [sum(sp.get((t["s"], x, y), ())) for x, y in joins]
        splice = (
            sum(min(1, num / split) for num in exact) / len(exact) if exact else None
        )
        continuity = sum(pairs) / len(pairs) if pairs else None
        precision = float(w @ hit / n)
        recall = float(w @ (hit / np.maximum(1, peaks)))
        f1 = float(w @ (2 * hit / (n + peaks)))
        coding = float(w @ code / max(1, m["bp"]))
        terms = [(0.55, f1), (0.30, coding)]
        if continuity is not None:
            terms.append((0.08, continuity))
        if splice is not None and rna:
            terms.append((0.07, splice))

        def rnd(x):
            return None if x is None else round(float(x), 5)

        return dict(
            length=n,
            cds=m["bp"],
            added=int(added),
            support=rnd(w @ add / added) if added else None,
            precision=rnd(precision),
            recall=rnd(recall),
            f1=rnd(f1),
            coding=rnd(coding),
            fraction=rnd(m["bp"] / n),
            continuity=rnd(continuity),
            weakest=rnd(min(pairs, default=None)),
            splice=rnd(splice),
            score=rnd(
                sum(k * v for k, v in terms) / sum(k for k, v in terms)
                if w.sum()
                else 0
            ),
            hits=hit.tolist(),
            coding_hits=code.tolist(),
            extra_hits=add.tolist(),
        )

    before = measure(base)
    for m in models:
        z = m["quality"] = measure(m)
        z["gain"] = round(z["score"] - before.get("score", 0), 5)
        z["credible"] = bool(
            m["bp"] >= minimum
            and rna
            and z["coding"] >= 0.85
            and z["precision"] >= 0.72
            and (not before or z["added"] < 20 or z["support"] >= 0.55)
            and not set(m["issues"]).intersection(
                {"弱剪接", "竞争剪接", "外显子低覆盖", "同框内部起始"}
            )
            and (
                m["span"] or (m["edges"] and all(e[2] >= split * 2 for e in m["edges"]))
            )
        )
    return dict(
        start=a,
        end=b,
        cut=cut.tolist(),
        peaks=peaks.tolist(),
        weights=w.round(6).tolist(),
        before=before,
    )


def rank(models, fit, minimum):
    """Use length only within an evidence band. Retain the original on ties."""
    old = fit.get("before", {})
    if not models:
        return ""
    ok = [m for m in models if m["quality"]["credible"]]
    if not ok:
        return "候选均未通过覆盖、剪接或长度检查"
    if old and old["cds"] >= minimum and old["coding"] >= 0.90:
        intact = [m for m in ok if m["bp"] >= old["cds"]]
        if not intact:
            return "原 CDS 峰内比例已达 90%，候选仅有更短读框"
        ok = intact
    best = max(m["quality"]["score"] for m in ok)
    similar = [m for m in ok if m["quality"]["score"] >= best - 0.01]
    winner = max(
        similar,
        key=lambda m: (
            m["bp"],
            m["quality"]["score"],
            m["quality"]["fraction"],
            m["span"],
        ),
    )
    models.insert(0, models.pop(models.index(winner)))
    q = winner["quality"]
    if old and old["cds"] >= minimum:
        if q["gain"] < -0.01 or (q["gain"] < 0.001 and q["cds"] <= old["cds"]):
            return "原模型得分更高或改善不足"
        if q["coding"] < old["coding"] - 0.03:
            return "候选 CDS 峰内比例下降"
    return ""


def write_quality(out, doc):
    def rows():
        for r in doc["items"]:
            fit = r.get("fit")
            if not fit:
                continue
            for opt, z in [
                ("original", fit["before"]),
                *[(i, m["quality"]) for i, m in enumerate(r["models"])],
            ]:
                if not z:
                    continue
                yield [
                    r["id"],
                    opt,
                    fit["start"],
                    fit["end"],
                    *[z.get(k, "") for k in fields],
                    *[
                        ",".join(map(str, v))
                        for v in (
                            fit["cut"],
                            fit["peaks"],
                            fit["weights"],
                            z["hits"],
                            z["coding_hits"],
                            z["extra_hits"],
                        )
                    ],
                ]

    fields = "length cds precision recall f1 coding fraction continuity weakest splice score gain added support credible".split()
    tsv(
        out / "quality.tsv",
        "id option start end "
        + " ".join(fields)
        + " cut peaks weights exon_hits cds_hits added_hits",
        rows(),
    )
    tsv(out / "libraries.tsv", "index library", enumerate(doc["libs"]))
