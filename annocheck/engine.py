"""Evidence collection and candidate evaluation for plant nuclear gene models."""

from collections import Counter
from .quality import score, rank
from .core import (
    defaultdict,
    require,
    rc,
    chain,
    fmt,
    size,
    seq,
    longest,
    qc,
    exons,
    project,
)
import math, re


def alignment(read):
    x = read.reference_start + 1
    blocks = []
    joins = []
    cig = read.cigartuples or []
    for i, (op, n) in enumerate(cig):
        if op in (0, 7, 8):
            blocks.append((x, x + n - 1))
        if op == 3:
            a, b = cig[i - 1] if i else (-1, 0)
            c, d = cig[i + 1] if i + 1 < len(cig) else (-1, 0)
            joins.append(
                (x - 1, x + n, min(b, d) if a in (0, 7, 8) and c in (0, 7, 8) else 0)
            )
        if op in (0, 2, 3, 7, 8):
            x += n
    return blocks, joins


def read_window(ref, ch, lo, hi, files, opt):
    import numpy as np

    cov = np.zeros((len(files), hi - lo + 2), dtype=np.int32)
    fl = defaultdict(Counter)
    sp = defaultdict(lambda: [0] * (len(files) - 1))
    for k, bam in enumerate(files):
        fragments = defaultdict(set)
        for r in bam.fetch(ch, lo - 1, hi):
            if r.flag & 0xF04 or r.mapping_quality < opt.mapq:
                continue
            blocks, js = alignment(r)
            if not blocks:
                continue
            for a, b in blocks:
                x = max(lo, a)
                y = min(hi, b)
                if x <= y:
                    cov[k, x - lo] += 1
                    cov[k, y - lo + 1] -= 1
            if k == 0:
                if any(z < opt.anchor for x, y, z in js):
                    continue
                s = "-" if r.is_reverse else "+"
                if opt.flip_iso:
                    s = "-+"[s == "-"]
                fl[s, tuple((x, y) for x, y, z in js)][blocks[0][0], blocks[-1][1]] += 1
            else:
                s = r.get_tag("XS") if r.has_tag("XS") else "."
                for x, y, z in js:
                    if z < opt.anchor or x < lo or y > hi:
                        continue
                    motif = ref[ch][x : x + 2] + ref[ch][y - 3 : y - 1]
                    direction = (
                        s
                        if s in ("+", "-")
                        else "+"
                        if motif in ("GTAG", "GCAG", "ATAC")
                        else "-"
                        if rc(motif) in ("GTAG", "GCAG", "ATAC")
                        else "."
                    )
                    if direction != ".":
                        fragments[direction, x, y].add(r.query_name)
        for q, names in fragments.items():
            sp[q][k - 1] = len(names)
    np.cumsum(cov, axis=1, dtype=np.int32, out=cov)
    return cov[:, :-1], fl, sp


def internal_start(t, exons, cds):
    """Recognize a strict, in-frame CDS suffix on the unchanged exon chain."""
    original = t["c"]
    if not original or not cds or exons != t["e"]:
        return False
    lost = size(original) - size(cds)
    if lost <= 0 or lost % 3:
        return False
    stop = (0, 0) if t["s"] == "-" else (-1, 1)
    return (
        original[stop[0]][stop[1]] == cds[stop[0]][stop[1]]
        and project(original, cds[0][0], cds[-1][1]) == cds
    )


def render_tracks(array, n=600):
    import numpy as np

    n = min(n, array.shape[1])
    bounds = np.linspace(0, array.shape[1], n + 1, dtype=int)
    a = np.add.reduceat(array, bounds[:-1], axis=1) / np.diff(bounds)
    return [
        [
            round(float(max(r)), 1),
            np.rint(100 * r / max(1, float(max(r)))).astype(int).tolist(),
        ]
        for r in a
    ]


def snap_ends(ex, original, delta):
    """Apply the same-chain deadband to all generated structures."""
    if not ex or not original or chain(ex) != chain(original):
        return ex
    result = [list(pair) for pair in ex]
    for k in (0, -1):
        if abs(result[k][k] - original[k][k]) < delta:
            result[k][k] = original[k][k]
    return result


def conservative_checks(t, m, ends, original_count, sp, depth, lo, minimum):
    """Veto only the top automatic proposal. Never promote a different isoform."""
    import numpy as np

    e = t["e"]
    ex = m["e"]
    s = t["s"]
    a, b = e[0][0], e[-1][1]
    l, h = ex[0][0], ex[-1][1]
    old = set(chain(e))
    new = set(chain(ex))
    both = sum(n for (x, y), n in ends.items() if x <= l and y >= h)
    m.update(both=both, original_chain=original_count)
    flags = []
    if (l < a and m["left"] < 3) or (h > b and m["right"] < 3):
        flags.append("外延不足三条长读")
    if l < a and h > b and not both:
        flags.append("双端没有同一分子")
    if max(a - l, h - b) > 1500:
        flags.append("外延超过1500bp")
    for x, y in ex:
        for u, v in [(x, min(y, a - 1)), (max(b + 1, x), y)]:
            if v >= u:
                z = depth[u - lo : v - lo + 1]
                if (
                    z.min() == 0
                    or np.mean(z >= minimum) < 0.9
                    or bytes(12) in (z >= minimum).tobytes()
                ):
                    flags.append("外延覆盖中断")
    if new != old:
        if not new & old or m["full"] < 2 * original_count:
            flags.append("新剪接整链优势不足")
        gone = old - new
        added = new - old

        def count(pair):
            return sum(sp.get((s, *pair), ()))

        if gone and (not added or max(map(count, gone)) >= min(map(count, added))):
            flags.append("原连接仍需核查")
    if m["kind"] == "CDS 延长" and (m["span"] < 5 or not both or new != old):
        flags.append("编码变化需另核")
    return list(dict.fromkeys(flags))


def analyze(opt, ref, models, simple, manuals):
    import pysam
    from contextlib import ExitStack

    batches = defaultdict(list)
    regions = {}
    neighbors = defaultdict(list)
    for t in models.values():
        if t["e"]:
            neighbors[t["ch"]].append((t["e"][0][0], t["e"][-1][1], t["id"]))
    for t in models.values():
        if not t["e"]:
            continue
        ch = t["ch"]
        a, b = t["e"][0][0], t["e"][-1][1]
        if opt.region and (
            ch != opt.region[0] or b < opt.region[1] or a > opt.region[2]
        ):
            continue
        batches[ch].append(t)
    for ch, seq0 in ref.items():
        if opt.region and ch != opt.region[0]:
            continue
        a, b = opt.region[1:] if opt.region else (1, len(seq0))
        require(1 <= a <= b <= len(seq0), "invalid region")
        for t in batches[ch]:
            a = min(a, t["e"][0][0])
            b = max(b, t["e"][-1][1])
        regions[ch] = (a, b)
    require(regions, "no matching reference")
    with ExitStack() as stack:
        files = [
            stack.enter_context(pysam.AlignmentFile(str(p), "rb", threads=opt.threads))
            for p in [opt.iso, *opt.bams]
        ]
        for f in files:
            require(f.has_index(), "index the BAM first")
            for ch in regions:
                require(
                    ch in f.references and f.get_reference_length(ch) == len(ref[ch]),
                    "BAM reference mismatch " + ch,
                )

        def window(ch, lo, hi):
            return read_window(ref, ch, lo, hi, files, opt)

        yield from evaluate(
            opt, ref, simple, manuals, models, batches, regions, neighbors, window
        )


def evaluate(opt, ref, simple, manuals, models, batches, regions, neighbors, window):
    """Evaluate batches using one coverage, chain and splice window at a time."""
    import numpy as np

    for ch, (start, end) in regions.items():
        print("Reading", ch, start, end, flush=True)
        for pos in range(start, end + 1, opt.chunk):
            stop = min(end, pos + opt.chunk - 1)
            batch = [t for t in batches[ch] if pos <= t["e"][0][0] <= stop]
            lo = max(1, pos - opt.flank)
            hi = min(
                len(ref[ch]),
                max([stop] + [t["e"][-1][1] for t in batch]) + opt.flank,
            )
            cov, fl, sp = window(ch, lo, hi)
            dp = cov[1:].sum(axis=0)
            rivals = defaultdict(list)
            for (strand, x, y), counts in sp.items():
                pair = (sum(counts), (x, y))
                rivals[strand, 0, x].append(pair)
                rivals[strand, 1, y].append(pair)

            def values(e):
                return np.concatenate([dp[a - lo : b - lo + 1] for a, b in e])

            def hit(i, a, b):
                return [k for l, h, k in neighbors[ch] if k != i and l <= b and h >= a]

            loci = defaultdict(list)
            novel = defaultdict(list)
            for (s, j), ends in fl.items():
                if not j:
                    continue
                for q in j:
                    loci[s, q].append(j)
                if sum(ends.values()) < opt.min_fl:
                    continue
                x, y = j[0][0], j[-1][1]
                if opt.novel and pos <= x <= stop and not hit(None, x, y):
                    novel[s, x].append(j)
            for (s, x), paths in novel.items():
                j = max(paths, key=lambda j: sum(fl[s, j].values()))
                name = (
                    "AC_"
                    + re.sub("[^A-Za-z0-9_.-]", "_", ch)
                    + "_"
                    + str(x)
                    + ("p" if s == "+" else "m")
                )
                if name in models:
                    continue
                batch.append(
                    dict(
                        id=name,
                        g=name + ".gene",
                        ch=ch,
                        s=s,
                        e=[],
                        c=[],
                        novel=paths,
                    )
                )
            for t in batch:
                i, s, e, c = [t[k] for k in ("id", "s", "e", "c")]
                new = not e
                if new:
                    p = t.pop("novel")
                    j0 = ()
                    a = min(j[0][0] for j in p)
                    b = max(j[-1][1] for j in p)
                else:
                    j0 = chain(e)
                    a = e[0][0]
                    b = e[-1][1]
                    p = {j0} if j0 else set()
                    for q in j0:
                        p.update(loci.get((s, q), ()))
                    if c:
                        for strand, j in fl:
                            if (
                                strand == s
                                and j
                                and a - opt.flank <= j[0][0] < j[-1][1] <= b + opt.flank
                                and max(a, j[0][0]) <= min(b, j[-1][1])
                            ):
                                p.add(j)
                low = max(lo, a - opt.flank)
                high = min(hi, b + opt.flank)
                before = qc(ref, t, e, c) if not new else "new"
                blocked = not new and (i not in simple or before != "OK")
                candidates = {}

                def put(ex, origin, known=None):
                    if known is None:
                        ex = snap_ends(ex, e, opt.delta)
                    if (
                        not ex
                        or len(candidates) >= opt.max_models
                        or fmt(ex) in candidates
                    ):
                        return
                    if (
                        ex[0][0] < low
                        or ex[-1][1] > high
                        or any(v < u for u, v in ex)
                        or any(x >= y for x, y in chain(ex))
                    ):
                        return
                    cd = longest(ref, t, ex) if known is None else known
                    if qc(ref, {**t, "ph": None}, ex, cd) != "OK":
                        return
                    candidates[fmt(ex)] = (ex, cd, origin)

                manual_flag = ""
                if i in manuals:
                    m = manuals[i]
                    if m["ch"] != ch or m["s"] != s:
                        manual_flag = "人工记录链向或染色体不同"
                    elif (m["e"], m["c"]) != (e, c):
                        put(m["e"], "GSAman", m["c"])
                        if not candidates:
                            manual_flag = "人工模型缺完整读框或超出窗口"

                def ends_for(j):
                    if j:
                        return fl.get((s, j), {})
                    if not c:
                        return {}
                    return {
                        k: n
                        for k, n in fl.get((s, ()), {}).items()
                        if low <= k[0] <= c[0][0] and c[-1][1] <= k[1] <= high
                    }

                ranked = sorted(
                    p or [()], key=lambda j: (-sum(ends_for(j).values()), j)
                )
                for j in ranked[: opt.max_models]:
                    z = ends_for(j)
                    n = sum(z.values())
                    if n < 1:
                        continue
                    need = min(n, max(2, math.ceil(n * 0.06)))
                    xy = []
                    for side in (0, 1):
                        vals = sorted(z, key=lambda ab: ab[side], reverse=bool(side))
                        count = 0
                        for ab in vals:
                            count += z[ab]
                            v = ab[side]
                            if (
                                count >= need
                                and low <= v <= high
                                and dp[v - lo] >= opt.depth
                            ):
                                xy.append(v)
                                break
                    if len(xy) < 2:
                        continue
                    l, h = xy
                    if not new and j == j0:
                        l, h = (
                            a if abs(l - a) < opt.delta else l,
                            b if abs(h - b) < opt.delta else h,
                        )
                    if not new and c and (l > c[0][0] or h < c[-1][1]):
                        continue
                    if j and (l > j[0][0] or h < j[-1][1]):
                        continue
                    put(exons(l, h, j), "Iso-Seq")
                localsp = [
                    (key, v)
                    for key, v in sp.items()
                    if key[0] == s
                    and low <= key[1] < key[2] <= high
                    and sum(v) >= opt.split
                ]
                if e and c and not blocked:
                    for x in list(candidates.values())[:3] + [(e, c, "input")]:
                        ex = x[0]
                        j = chain(ex)
                        for q in j:
                            if (
                                dp[q[0] + 1 - lo : q[1] - lo].size
                                and np.mean(dp[q[0] + 1 - lo : q[1] - lo] >= opt.depth)
                                > 0.9
                            ):
                                put(
                                    exons(
                                        ex[0][0],
                                        ex[-1][1],
                                        [k for k in j if k != q],
                                    ),
                                    "retention",
                                )
                        for (st, l, h), counts in sorted(
                            localsp, key=lambda v: -sum(v[1])
                        ):
                            if (
                                st != s
                                or sum(counts) < opt.split
                                or (l, h) in j
                                or not ex[0][0] + 7 <= l < h <= ex[-1][1] - 7
                            ):
                                continue
                            if not any(l == u or h == v for u, v in j) and not any(
                                u + 7 <= l < h <= v - 7 for u, v in ex
                            ):
                                continue
                            jj = sorted(
                                [k for k in j if k[1] + 7 <= l or k[0] >= h + 7]
                                + [(l, h)]
                            )
                            put(exons(ex[0][0], ex[-1][1], jj), "RNA-Seq")
                result = []
                if new and not candidates:
                    continue
                cutoff = max(
                    opt.depth,
                    math.ceil(
                        0.1
                        * float(
                            np.percentile(
                                values(e or next(iter(candidates.values()))[0]), 90
                            )
                        )
                    ),
                )
                for ex, cd, origin in candidates.values():
                    if ex == e and cd == c:
                        continue
                    j = chain(ex)
                    ends = ends_for(j)
                    n = sum(ends.values())
                    l, h = ex[0][0], ex[-1][1]
                    if new and hit(i, l, h):
                        continue
                    left = sum(v for (x, y), v in ends.items() if x <= l)
                    right = sum(v for (x, y), v in ends.items() if y >= h)
                    span = sum(
                        v
                        for (x, y), v in ends.items()
                        if x <= cd[0][0] and y >= cd[-1][1]
                    )
                    edges = []
                    weak = False
                    compete = False
                    for x, y in j:
                        vec = sp.get((s, x, y), [0] * (cov.shape[0] - 1))
                        num = sum(vec)
                        motif = seq(ref, t, [[x + 1, x + 2], [y - 2, y - 1]])
                        rival = max(
                            (
                                count
                                for count, other in rivals[s, 0, x] + rivals[s, 1, y]
                                if other != (x, y)
                            ),
                            default=0,
                        )
                        weak |= num < opt.split or motif not in (
                            "GTAG",
                            "GCAG",
                            "ATAC",
                        )
                        compete |= rival > num
                        edges.append([x, y, num, rival, *vec])
                    peak = float(np.mean(values(cd) >= cutoff))
                    breadth = min(float(np.mean(values([z]) >= opt.depth)) for z in ex)
                    kind = (
                        "新增候选"
                        if new
                        else "UTR 剪接"
                        if c == cd and j != j0
                        else "UTR 回缩"
                        if c == cd and (l > a or h < b)
                        else "UTR 延长"
                        if c == cd
                        else "CDS 延长"
                        if c
                        and seq(ref, t, cd).endswith(seq(ref, t, c))
                        and size(cd) > size(c)
                        else "读框变化"
                    )
                    issues = []
                    if not new and before == "OK" and internal_start(t, ex, cd):
                        issues.append("同框内部起始")
                    if (
                        not new
                        and kind == "CDS 延长"
                        and (
                            (s == "+" and cd[-1][1] != c[-1][1])
                            or (s == "-" and cd[0][0] != c[0][0])
                        )
                    ):
                        issues.append("终止位点改变")
                    if (
                        not new
                        and c
                        and kind == "CDS 延长"
                        and project(cd, c[0][0], c[-1][1]) != c
                    ):
                        issues.append("原 CDS 结构改变")
                    if (
                        not new
                        and l < a
                        and np.mean(dp[l - lo : a - lo] >= opt.depth) < 0.9
                        and j == j0
                    ):
                        issues.append("左端延伸覆盖不足")
                    if (
                        not new
                        and h > b
                        and np.mean(dp[b + 1 - lo : h + 1 - lo] >= opt.depth) < 0.9
                        and j == j0
                    ):
                        issues.append("右端延伸覆盖不足")
                    if not new and (l < a or h > b):
                        for left_edge, endpoint, support in (
                            (True, l, left),
                            (False, h, right),
                        ):
                            if (left_edge and l >= a) or (not left_edge and h <= b):
                                continue
                            if np.count_nonzero(cov[1:, endpoint - lo]) < min(
                                2, cov.shape[0] - 1
                            ):
                                issues.append("端点组织支持不足")
                            if support < max(2, math.ceil(0.06 * n)):
                                issues.append("外延长读不足")
                    if not new and (l > a or h < b) and kind != "UTR 回缩":
                        issues.append("边界回缩待核")
                    for bad, msg in [
                        (new, "新基因待核"),
                        (blocked, "原模型受保护"),
                        (kind in ("读框变化", "UTR 回缩"), "结构待核"),
                        (size(cd) < opt.min_cds, "短 CDS"),
                        (peak < 1, "CDS 峰外"),
                        (breadth < 0.9, "外显子低覆盖"),
                        (not j, "单外显子"),
                        (weak, "弱剪接"),
                        (compete, "竞争剪接"),
                        (
                            n < opt.min_fl or span < min(3, opt.min_fl),
                            "整链支持不足",
                        ),
                        (
                            min(left, right) < max(2, math.ceil(0.06 * n)),
                            "端点不足",
                        ),
                        (hit(i, l, h), "邻基因重叠"),
                        (origin == "GSAman", "人工记录"),
                        (manual_flag, manual_flag),
                    ]:
                        if bad:
                            issues.append(msg)
                    result.append(
                        dict(
                            e=ex,
                            c=cd,
                            kind=kind,
                            origin=origin,
                            issues=issues,
                            full=n,
                            span=span,
                            left=left,
                            right=right,
                            peak=round(peak, 5),
                            breadth=round(breadth, 5),
                            edges=edges,
                            bp=size(cd),
                        )
                    )
                result.sort(
                    key=lambda r: (
                        bool(r["issues"]),
                        len(r["issues"]),
                        -r["peak"],
                        -r["bp"],
                        -min((k[2] for k in r["edges"]), default=0),
                        -r["full"],
                    )
                )
                fit = (
                    score(t, result, cov, lo, sp, opt.split, opt.min_cds)
                    if result
                    else {}
                )
                veto = rank(result, fit, opt.min_cds)
                flags = [manual_flag] if manual_flag else []
                if veto:
                    flags.append(veto)
                if any(m["origin"] == "GSAman" for m in result):
                    flags.append("存在人工版本")
                if blocked:
                    flags.append("复杂层级或原始读框待核")
                if not new and size(c) < opt.min_cds:
                    flags.append("原 CDS 未达阈值")
                if not new and not np.any(values(e)):
                    flags.append("无短读覆盖，保留")
                if (
                    opt.conservative
                    and result
                    and not flags
                    and not result[0]["issues"]
                    and not new
                ):
                    flags.extend(
                        conservative_checks(
                            t,
                            result[0],
                            ends_for(chain(result[0]["e"])),
                            sum(ends_for(j0).values()),
                            sp,
                            dp,
                            lo,
                            opt.depth,
                        )
                    )
                if not result and not flags:
                    yield t, None
                    continue
                if not new and not result and flags == ["无短读覆盖，保留"]:
                    yield t, {"quiet": True}
                    continue
                l = max(
                    lo,
                    min(z[0][0] for z in [e] + [q["e"] for q in result] if z) - 150,
                )
                h = min(
                    hi,
                    max(z[-1][1] for z in [e] + [q["e"] for q in result] if z) + 150,
                )
                yield (
                    t,
                    dict(
                        models=result,
                        fit=fit,
                        veto=veto,
                        flags=flags,
                        locked=blocked,
                        lo=l,
                        hi=h,
                        cut=cutoff,
                        tracks=render_tracks(cov[:, l - lo : h - lo + 1]),
                        qc=before,
                    ),
                )
