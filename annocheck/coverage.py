"""Offline review export. Bin sums are losslessly delta encoded per track."""

from pathlib import Path
from bisect import bisect_left, bisect_right
import json, gzip, base64, html
import numpy as np
from .results import change, limits
from .core import chain, require


def pack(data):
    n = min(1800, data.shape[1])
    bounds = np.arange(n + 1, dtype=np.int64) * data.shape[1] // n
    sums = np.add.reduceat(data, bounds[:-1], axis=1, dtype=np.int64)
    require(
        sums.min() >= 0 and sums.max() <= 2147483647, "invalid depth or bin overflow"
    )
    delta = np.diff(sums, axis=1, prepend=0)
    coded = ((delta << 1) ^ (delta >> 31)).astype("<u4").view(np.uint8).reshape(-1, 4).T
    size = 4 if coded[2:].any() else 2 if coded[1].any() else 1
    return base64.b64encode(
        gzip.compress(coded[:size].tobytes(), compresslevel=4, mtime=0)
    ).decode()


def links(tx):
    if not tx:
        return {}
    live = sorted(tx, key=lambda i: limits(tx[i]))
    starts = [limits(tx[i])[0] for i in live]
    ends = sorted((limits(t)[1], i) for i, t in tx.items())
    longest = max(b - a for a, b in map(limits, tx.values()))

    def find(i, t):
        a, b = limits(t)
        k = bisect_left(ends, (a, ""))
        l = bisect_right(starts, b)
        nb = []
        if k:
            nb.append(ends[k - 1][1])
        if l < len(live):
            nb.append(live[l])
        nb.extend(
            v
            for v in live[bisect_left(starts, a - longest) : l]
            if i != v and limits(tx[v])[1] >= a
        )
        return nb

    return find


def slim(t):
    return {k: t[k] for k in ("s", "ch", "e", "c")} if t else None


def rows(orig, draft, selected, reports, cov, sp, strands):
    find = links(selected)
    for i in sorted(
        set(orig) | set(draft), key=lambda i: (limits(draft.get(i) or orig[i]), i)
    ):
        o = orig.get(i)
        f = selected.get(i)
        v = draft.get(i)
        info = reports[i]
        p = info.get("proposal")
        models = [t for t in [o, v, f, p] if t]
        a = min(limits(t)[0] for t in models)
        b = max(limits(t)[1] for t in models)
        pad = min(3500, max(900, (b - a) // 3))
        lo = max(1, a - pad)
        hi = min(cov.shape[1], b + pad)
        data = np.vstack([strands[:, lo - 1 : hi], cov[1:, lo - 1 : hi]])
        keys = {(t["s"], x, y) for t in models for x, y in chain(t["e"])}
        j = [
            [*key, *sp.get(key, [0] * (len(cov) - 1))]
            for key in sorted(keys, key=lambda z: z[1:])
        ]
        yield dict(
            id=i,
            o=slim(o),
            f=slim(f),
            v=slim(v),
            candidate=slim(p),
            kind=change(o, f),
            lo=lo,
            hi=hi,
            act=info["queue"],
            note=info["reason"],
            nb=find(i, f or o) if find else [],
            j=j,
            p=pack(data),
            scores=info["scores"],
        )


def render(path, records, labels, name, run):
    template = Path(__file__).with_name("coverage.html").read_text("utf8")
    before, after = template.split("@@ROWS@@")
    with path.open("w", encoding="utf8") as f:
        f.write(before.replace("@@NAME@@", html.escape(name)))
        for k, r in enumerate(records):
            if k:
                f.write(",\n")
            f.write(
                json.dumps(r, ensure_ascii=False, separators=(",", ":")).replace(
                    "<", r"\u003c"
                )
            )
        f.write(
            after.replace(
                "@@LABELS@@",
                json.dumps(labels, ensure_ascii=False).replace("<", r"\u003c"),
            ).replace("@@RUN@@", run)
        )
