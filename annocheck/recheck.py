"""Re-evaluate both transcript ends and coding evidence against a fixed reference."""

from collections import Counter, defaultdict
import copy, math

import numpy as np
from .core import chain, qc, size, longest, project, exons, seq
from .quality import score
from .results import overlap as inter, limits as span, conflicts, signature


def assess(ref, T, A, cov, fl, sp):
    """One chromosome, 1-based intervals. T is the fixed baseline, A the current draft."""
    conf = defaultdict(list)
    for i, j, n, a, b, h0 in conflicts(A):
        conf[i].append((j, n, a, b, h0))
        conf[j].append((i, n, b, a, h0))
    bins = defaultdict(set)
    for i, t in A.items():
        a, b = span(t)
        for k in range(a // 5000, b // 5000 + 1):
            bins[k].add(i)
    l = 1
    h = cov.shape[1]
    dp = cov[1:].sum(0, dtype=np.int64)
    S = {}
    for i, t in A.items():
        c = t["c"]
        reads = fl.get((t["s"], chain(t["e"])), {})
        S[i] = dict(
            span=sum(
                v for (x, y), v in reads.items() if x <= c[0][0] and y >= c[-1][1]
            ),
            depth=float(np.median(np.concatenate([dp[a - 1 : b] for a, b in c]))),
        )

    def scan(batch):
        pool = defaultdict(set)
        counts = Counter()
        for (s0, j), z in fl.items():
            for a, b in z:
                for n in range(a // 5000, b // 5000 + 1):
                    pool[s0, n].add(j)
        for (st, u, v), z in sp.items():
            counts[st, 0, u] += sum(z)
            counts[st, 1, v] += sum(z)

        def depth(e):
            return np.concatenate([dp[u - l : v - l + 1] for u, v in e])

        for i in batch:
            t = A[i]
            orig = T.get(i, t)
            e = t["e"]
            c = t["c"]
            s = t["s"]
            x, y = span(t)
            cx, cy = c[0][0], c[-1][1]
            j = chain(e)

            if orig["s"] != s:
                orig = t
            near = set().union(
                *(bins[k] for k in range((x - 6000) // 5000, (y + 6000) // 5000 + 1))
            ) - {i}
            B = [
                A[g]
                for g in sorted(near)
                if span(A[g])[0] <= y + 6000 and span(A[g])[1] >= x - 6000
            ]
            ov = any(span(u)[0] <= y and span(u)[1] >= x for u in B)
            cut = max(5, math.ceil(np.percentile(depth(orig["c"]), 90) * 0.1))

            def edge(p):
                u, v = p
                vec = sp.get((s, u, v), [0] * (len(cov) - 1))
                n = sum(vec)
                alt = max(counts[s, 0, u], counts[s, 1, v]) - n
                return [u, v, n, alt, *vec]

            def spanreads(E, C):
                z = fl.get((s, chain(E)), {})
                return {
                    (a, b): n
                    for (a, b), n in z.items()
                    if a <= C[0][0] and b >= C[-1][1]
                }

            def metric(E, C):
                L, H = E[0][0], E[-1][1]
                z = spanreads(E, C)
                span0 = sum(z.values())
                edges = [edge(p) for p in chain(E)]
                vals = []
                co = []
                for a, b, n, alt, *_ in edges:
                    v = min(1, n / 60) ** 0.5 * (
                        0.7 * n / max(n + alt, 1) + 0.3 * min(1, n / 100)
                    )
                    vals.append(v)
                    if (a, b) in chain(C):
                        co.append(v)

                def val(zz):
                    return 0.65 * np.mean(zz) + 0.35 * min(zz) if zz else None

                base = orig["c"]
                refbp = size(base)
                bp = size(C)
                shared = inter(base, C)
                lost = refbp - shared
                to_utr = inter(base, E) - shared
                cd = depth(C)
                hit = float(np.mean(cd >= cut))
                signal = float(np.mean(depth(E) >= cut))
                cc = val(co)
                ss = val(vals)
                iso = min(1, span0 / 5)
                # No bonus for simply shedding poorly covered coding bases. Evidence across the old span remains in the denominator.
                anchor = depth(base)
                mass = int((anchor >= cut).sum())
                matched = sum(
                    int((dp[max(a, u) - l : min(b, v) - l + 1] >= cut).sum())
                    for a, b in C
                    for u, v in base
                    if max(a, u) <= min(b, v)
                )
                recall = matched / mass if mass else shared / refbp
                valid = qc(ref, dict(orig, ph=None), orig["e"], base) == "OK"
                if not valid:
                    recall = 1.0
                cds = (
                    0.46 * (cc or 0)
                    + 0.23 * hit
                    + 0.17 * recall
                    + 0.09 * iso
                    + 0.05 * min(1, bp / refbp)
                ) / (1 if cc != None else 0.54)
                if valid:
                    cds *= 1 - 0.45 * (1 - shared / refbp) - 0.15 * to_utr / refbp
                utr = (
                    (int((depth(E) >= cut).sum()) - int((cd >= cut).sum()))
                    / (size(E) - bp)
                    if size(E) > bp
                    else None
                )
                exon = 0.6 * signal + 0.4 * (ss if ss != None else signal)
                total = (0.65 * cds + 0.23 * exon + 0.12 * (utr or 0)) / (
                    1 if utr != None else 0.88
                )
                # A well-supported in-frame CDS extension must not lose to the
                # unchanged model only because a few complete FLNC molecules
                # stop short. Keep splice and coverage as gates, then apply a
                # small CDS-length tie-break against the fixed RefAnno CDS.
                if bp > refbp and cc is not None and hit >= 0.95:
                    total = min(1.0, total + 0.10 * (bp / refbp - 1.0))
                return dict(
                    e=E,
                    c=C,
                    bp=bp,
                    full=span0,
                    span=span0,
                    left=sum(n for (a, b), n in z.items() if a <= L),
                    right=sum(n for (a, b), n in z.items() if b >= H),
                    both=sum(
                        n for (a, b), n in z.items() if a <= L + 20 and b >= H - 20
                    ),
                    edges=edges,
                    peak=round(hit, 4),
                    prec=round(signal, 4),
                    splice=None if ss == None else round(100 * ss, 2),
                    codingSplice=None if cc == None else round(100 * cc, 2),
                    cdsScore=round(100 * cds, 2),
                    score=round(100 * total, 2),
                    lost=lost,
                    utrLoss=to_utr,
                    recall=round(recall, 4),
                )

            b = metric(e, c)
            o = (
                metric(orig["e"], orig["c"])
                if i in T and signature(orig) != signature(t)
                else b
            )
            ok0 = qc(ref, orig, orig["e"], orig["c"]) == "OK"

            risk = ok0 and (
                b["lost"] >= 0.2 * size(orig["c"])
                or b["utrLoss"] >= 30
                or any(
                    inter([seg], e) == size([seg]) and not inter([seg], c)
                    for seg in orig["c"]
                )
            )
            # Full read chains spanning CDS. Alternative UTRs must preserve every coding base and junction.
            options = []
            explain = []
            steps = []

            def add(E, C, tag, detail, high=False):
                if (
                    E == e
                    and C == c
                    or any(m["e"] == E and m["c"] == C for m in options)
                ):
                    return
                if qc(ref, dict(t, ph=None), E, C) != "OK" or size(C) < 150:
                    return
                if any(
                    inter(E, u["e"]) > inter(e, u["e"])
                    or inter(C, u["c"]) > inter(c, u["c"])
                    or inter(E, u["c"]) > inter(e, u["c"])
                    or inter(C, u["e"]) > inter(c, u["e"])
                    for u in B
                ):
                    return
                q = metric(E, C)
                q.update(kind=tag, origin=tag, why=detail, issues=[], strong=bool(high))
                options.append(q)

            def along(bound, side, pos, lower, upper):
                sign = 1 if side else -1
                pos = max(lower, min(upper, pos))
                if (pos - bound) * sign < 1:
                    return bound
                a = np.arange(bound + sign, pos + sign, sign)
                D = dp[a - l]
                libs = (cov[1:, a - l] > 0).sum(0)
                # Stop at a sustained valley, even if a second peak appears farther away.
                peak = float(
                    np.percentile(dp[max(0, bound - l - 70) : bound - l + 71], 75)
                )
                low = D < max(3, 0.025 * peak)
                stop = (
                    np.flatnonzero(
                        np.convolve(low.astype(int), np.ones(15, dtype=int), "valid")
                        == 15
                    )
                    if len(a) >= 15
                    else []
                )
                last = min(
                    int(stop[0]) if len(stop) else len(a),
                    int(np.argmax(D == 0)) if np.any(D == 0) else len(a),
                )
                good = np.flatnonzero(
                    (D[:last] >= max(3, peak * 0.012)) & (libs[:last] >= 2)
                )
                if not len(good):
                    return bound
                idx = int(good[-1])
                if np.mean(D[: idx + 1] >= 4) < 0.88:
                    return bound
                return int(a[idx])

            def ends(E, z):
                F = copy.deepcopy(E)
                total = sum(z.values())
                need = max(2, math.ceil(total * 0.025))
                notes = []
                nums = []
                for side, bd in enumerate((E[0][0], E[-1][1])):
                    factor = side * 2 - 1
                    end = bd
                    n = 0
                    far = bd
                    for pair, num in sorted(
                        z.items(), key=lambda p: p[0][side], reverse=bool(side)
                    ):
                        n += num
                        if n >= need:
                            far = pair[side]
                            break
                    if (far - bd) * factor >= 10:
                        low = max(l, bd - 2500)
                        high = min(h, bd + 2500)
                        for u in B:
                            for a0, b0 in u["e"]:
                                if b0 < bd:
                                    low = max(low, b0 + 1)
                                elif a0 > bd:
                                    high = min(high, a0 - 1)
                                else:
                                    low = high = bd
                        end = along(bd, side, far, low, high)
                        if abs(end - bd) < 10:
                            end = bd
                    F[-side][side] = end
                    num = sum(v for p, v in z.items() if (p[side] - end) * factor >= 0)
                    nums.append(num)
                    notes.append(
                        [
                            bd,
                            far,
                            end,
                            num,
                            int(dp[end - l]),
                            int(np.count_nonzero(cov[1:, end - l])),
                        ]
                    )
                return F, notes, nums

            z = spanreads(e, c)
            new, steps, ns = ends(e, z)
            if new != e:
                add(
                    new,
                    c,
                    "双端核验",
                    "同链长读限定外缘，逐碱基回查 RNA 连续区。",
                    min(ns) >= 2
                    and b["span"] >= 5
                    and all(v[2] >= 60 and v[2] >= v[3] for v in b["edges"]),
                )
            # Rescue locally linked ends when an unrelated internal junction differs.
            if j:
                E = copy.deepcopy(new)
                here = []
                for side, bd in enumerate((x, y)):
                    act = 0 if side == 0 else -1
                    zlocal = Counter()
                    for aj in pool[s, bd // 5000]:
                        if not aj or aj[act] != j[act]:
                            continue
                        if len(j) > 1 and (aj[:2] if not side else aj[-2:]) != (
                            j[:2] if not side else j[-2:]
                        ):
                            continue
                        zlocal.update(fl[s, aj])
                    if sum(zlocal.values()) >= 3:
                        test, vals, _ = ends(e, zlocal)
                        pos = vals[side][2]
                        if (
                            (pos - E[act][side]) * (2 * side - 1) >= 20
                            and vals[side][3] >= 3
                            and edge(j[act])[2] >= 30
                        ):
                            E[act][side] = pos
                            here.append(str(vals[side][3]))
                if here:
                    add(
                        E,
                        c,
                        "端部剪接支持",
                        "末端连接一致的长读 "
                        + ",".join(here)
                        + " 条。仅作抽查，整链支持另列。",
                    )
            for alt in sorted(pool[s, cx // 5000]):
                if alt == j or not set(chain(c)).issubset(alt):
                    continue
                zz = {
                    (a1, b1): n
                    for (a1, b1), n in fl[s, alt].items()
                    if l <= a1 <= cx
                    and cy <= b1 <= h
                    and abs(a1 - x) <= 5000
                    and abs(b1 - y) <= 5000
                }
                if sum(zz.values()) < 3:
                    continue
                L = sorted(a1 for (a1, b1), n in zz.items() for _ in range(min(2, n)))[
                    1
                ]
                H = sorted(
                    (b1 for (a1, b1), n in zz.items() for _ in range(min(2, n))),
                    reverse=True,
                )[1]
                E = exons(L, H, alt)
                if project(E, cx, cy) != c or any(a > b1 for a, b1 in E):
                    continue
                added = [edge(p) for p in set(alt) - set(j)]
                lost = [edge(p) for p in set(j) - set(alt)]
                if not added or any(
                    n < 60 or n < other or sum(v > 0 for v in vs) < 2
                    for _, _, n, other, *vs in added
                ):
                    continue
                if any(w1[2] >= max(10, 0.2 * min(v[2] for v in added)) for w1 in lost):
                    continue
                if min(np.mean(dp[a - l : b1 - l + 1] >= 5) for a, b1 in E) < 0.75:
                    continue
                add(
                    E,
                    c,
                    "UTR 剪接修补",
                    "新增连接 RNA 片段 "
                    + ",".join(str(v[2]) for v in added)
                    + "，替换连接 "
                    + (",".join(str(v[2]) for v in lost) or "无")
                    + "。保留全部编码连接。",
                )

            if risk:
                add(
                    orig["e"],
                    orig["c"],
                    "回查原读框",
                    "部分原编码区丢失或转成 UTR，需核对原编码连接。",
                )
                rescued, _, _ = ends(orig["e"], spanreads(orig["e"], orig["c"]))
                add(
                    rescued,
                    orig["c"],
                    "原读框双端修补",
                    "以 RefAnno 编码区为锚，重新核对两端。",
                )
            # Require a dominant alternative at each lost coding junction.
            for alt in sorted(pool[s, cx // 5000]):
                if alt == j:
                    continue
                bad = [edge(p) for p in sorted(set(chain(c)) - set(alt))]
                added = [edge(p) for p in sorted(set(alt) - set(j))]
                if (
                    not bad
                    or not added
                    or not all(v[2] < 10 and v[3] >= 60 for v in bad)
                ):
                    continue
                if not all(
                    v[2] >= 60 and v[2] > 3 * v[3] and sum(k > 0 for k in v[4:]) >= 2
                    for v in added
                ):
                    continue
                z2 = Counter(
                    {
                        p: n
                        for p, n in fl[s, alt].items()
                        if abs(p[0] - x) <= 5000 and abs(p[1] - y) <= 5000
                    }
                )
                if z2.total() < 3:
                    continue
                L, H = z2.most_common(1)[0][0]
                E = exons(L, H, alt)
                if any(a > b1 for a, b1 in E):
                    continue
                C = longest(ref, t, E)
                if (
                    size(C) >= size(c)
                    and inter(C, c) > 0
                    and sum(spanreads(E, C).values()) >= 3
                    and np.mean(depth(C) >= cut) >= 0.95
                ):
                    add(
                        E,
                        C,
                        "原编码连接冲突",
                        "原编码连接弱，优势 RNA 连接和同链长读支持替换。",
                    )
            # Only cut a terminal UTR. A coding conflict requires a separate locus decision.
            for other, n, uc, cu, nex in conf[i]:
                if n or not uc:
                    continue
                u = A[other]
                cross = [
                    (max(a0, v), min(b0, q))
                    for a0, b0 in e
                    for v, q in u["c"]
                    if max(a0, v) <= min(b0, q)
                ]
                L = max([x] + [v + 1 for a0, v in cross if v < cx])
                H = min([y] + [a0 - 1 for a0, v in cross if a0 > cy])
                if L > cx or H < cy:
                    continue
                E = project(e, L, H)
                if not E:
                    continue
                direct = sum(
                    num
                    for (a0, b0), num in z.items()
                    if any(a0 <= a1 and b0 >= b1 for a1, b1 in cross)
                )
                strength = S.get(other, {})
                if (
                    not direct
                    and (strength.get("span", 0) > 0 or strength.get("depth", 0) >= 20)
                    and (b["span"] or S.get(i, {}).get("depth", 0) >= 10)
                ):
                    # prefer observed end over simply abutting the neighbour
                    if L > x and z:
                        inside = [a1 for a1, b1 in z if L <= a1 <= cx]
                        if inside:
                            L = min(inside)
                    if H < y and z:
                        inside = [b1 for a1, b1 in z if cy <= b1 <= H]
                        if inside:
                            H = max(inside)
                    E = project(e, L, H)
                    add(
                        E,
                        c,
                        "同向 UTR 避让",
                        "与 "
                        + other
                        + " 的 CDS 重叠 "
                        + str(uc)
                        + " bp，未见同剪接链长读覆盖整个冲突段。",
                    )
            for m in list(options):
                if m["c"] != c or m["kind"] == "同向 UTR 避让":
                    continue
                cd = longest(ref, t, m["e"])
                if (
                    size(cd) > size(c)
                    and inter(cd, c) == size(c)
                    and seq(ref, t, cd).endswith(seq(ref, t, c))
                    and np.mean(depth(cd) >= cut) >= 0.95
                ):
                    add(
                        m["e"], cd, "同框延长", "原蛋白序列完整保留，新增起始端待核查。"
                    )

            cd = longest(ref, t, e)
            if (
                size(cd) > size(c)
                and inter(cd, c) == size(c)
                and seq(ref, t, cd).endswith(seq(ref, t, c))
                and np.mean(depth(cd) >= cut) >= 0.95
            ):
                add(e, cd, "同框延长", "原外显子内恢复较长的同框 CDS。")
            if qc(ref, t, e, c) != "OK" and cd:
                add(e, cd, "原外显子重算", "原模型的读框或相位异常。")
            flags = conf[i]
            if options:
                fit = score(t, options, cov, l, sp, 10, 150)
                for m in options:
                    q = m["quality"]
                    m["gain"] = q["gain"]
                    m["strong"] = bool(
                        m["strong"]
                        and q["credible"]
                        and q["gain"] >= 0.005
                        and q["support"] >= 0.82
                        and m["peak"] >= 0.95
                        and m["prec"] >= 0.88
                        and min(m["left"], m["right"]) >= 2
                        and not ov
                        and min(m["left"], m["right"]) >= 0.025 * m["span"]
                        and max(x - m["e"][0][0], m["e"][-1][1] - y) <= 1800
                    )

            eligible = []
            for m in options:
                k = m["kind"]
                q = m["quality"]
                if k in (
                    "回查原读框",
                    "原读框双端修补",
                    "同向 UTR 避让",
                    "原外显子重算",
                ):
                    eligible.append(m)
                    continue
                if (
                    k == "同框延长"
                    and m["span"] >= 3
                    and m["cdsScore"] >= b["cdsScore"]
                    and m["peak"] >= 0.95
                ):
                    eligible.append(m)
                    continue
                if k == "原编码连接冲突" and m["cdsScore"] > b["cdsScore"]:
                    eligible.append(m)
                    continue
                if k not in ("双端核验", "端部剪接支持", "UTR 剪接修补"):
                    continue
                if (
                    m["gain"] >= 0.001
                    and (
                        q["credible"]
                        or (k == "端部剪接支持" and q["precision"] >= 0.85)
                    )
                    and m["peak"] >= 0.8
                    and min([v[2] for v in m["edges"]] or [100]) >= 15
                    and m["prec"] >= 0.72
                    and (q["support"] or 0) >= 0.6
                ):
                    eligible.append(m)
            eligible.sort(
                key=lambda m: (
                    m["kind"] == "原外显子重算",
                    m["kind"] == "同向 UTR 避让",
                    m["kind"] in ("回查原读框", "原读框双端修补"),
                    m["cdsScore"],
                    m["gain"],
                    m["bp"],
                ),
                reverse=True,
            )
            top = eligible[0] if eligible else None
            reason = []
            auto = False
            if risk:
                reason.append("回查原 CDS")
            if flags:
                for g, n, uc, cu, nex in flags:
                    reason.append(
                        f"{g} 同向外显子交叠 {nex} bp，CDS 交叠 {n} bp，UTR 与 CDS 交叠 {uc+cu} bp"
                    )
            if top:
                reason.append(top["kind"] + " · " + top["why"])
                auto = top["strong"] and not flags and len(eligible) == 1 and not risk
                if top["kind"] == "同向 UTR 避让":
                    auto = (
                        not risk
                        and not any(v[1] for v in flags)
                        and top["both"] >= 3
                        and top["gain"] >= 0.005
                        and top["peak"] >= 0.9
                        and not any(inter(top["e"], A[g]["c"]) for g, *_ in flags)
                        and all(a0[2] >= 30 for a0 in top["edges"])
                    )
            if i in T and T[i]["s"] != s:
                reason.append("与基准链向不同，核对分链长读")
            yield i, dict(
                base=b,
                original=o if i in T and T[i]["s"] == s else None,
                top=top,
                ends=steps,
                risk=risk,
                auto=bool(auto),
                reason=" · ".join(reason),
                choices=len(eligible),
            )

    return dict(scan(A))
