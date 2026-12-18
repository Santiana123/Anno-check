"""Review routing. Routing never grants permission to edit a model."""

from collections import Counter
from .core import tsv, require

LABELS = {
    "auto": "自动采纳",
    "priority": "优先人工复核",
    "sample": "低优先级抽查",
    "retain": "建议保留原状",
}
COLUMNS = "id chr tier action type source options bp peak min_exon FLNC span left right min_exact reason"
PENDING = {"defer", "defer_overlap"}


def route(r, minimum, action):
    m = r["models"][0] if r["models"] else None
    if action == "auto":
        return "auto", "满足自动写入条件"
    if action == "defer_overlap":
        return "priority", "写出时与其他候选相交"
    if r["locked"]:
        return "retain", "原模型受保护，需在源注释核查"
    if not m:
        return "retain", "缺少可选的完整结构"
    flags = set(r["flags"] + m["issues"])
    if any("人工" in k for k in flags):
        return "priority", "核对人工记录"
    if not flags:
        return "priority", "通过初筛，等待决定"
    if m["kind"] in ("读框变化", "CDS 延长", "UTR 剪接", "新增候选") and (
        m["bp"] >= minimum
        and m["peak"] == 1
        and m["breadth"] >= 0.9
        and m["span"] >= 1
        and m["edges"]
        and all(e[2] >= 10 and e[3] <= e[2] for e in m["edges"])
        and not flags.intersection({"弱剪接", "CDS 峰外", "外显子低覆盖"})
    ):
        return "priority", "结构变化有跨 CDS 长读和精确剪接支持"
    if "无短读覆盖，保留" in flags:
        return "retain", "缺少短读覆盖"
    if m["origin"] == "retention" and not m["span"]:
        return "retain", "内含子保留缺乏跨 CDS 整链"
    if all(v["bp"] < minimum for v in r["models"]):
        return "retain", "所有候选均低于 CDS 下限"
    if not m["span"] and flags.intersection({"弱剪接", "外显子低覆盖", "CDS 峰外"}):
        return "retain", "无跨 CDS 整链且短读证据不足"
    return "sample", "边界或其他证据待抽查"


def write_queues(out, doc, actions):
    """Tiers describe proposals. After voting, action records actual disposition."""
    rows = []
    pending = []
    counts = Counter()
    for r in doc["items"]:
        i = r["id"]
        action = actions[i]
        tier, reason = route(
            r, doc["min_cds"], action if action in PENDING else r["default"]
        )
        m = r["models"][0] if r["models"] else {}
        problems = list(dict.fromkeys(r["flags"] + m.get("issues", [])))
        message = "|".join([reason, *problems])
        row = [
            i,
            r["t"]["ch"],
            tier,
            action,
            m.get("kind", ""),
            m.get("origin", ""),
            len(r["models"]),
            *[
                m.get(k, "")
                for k in ("bp", "peak", "breadth", "full", "span", "left", "right")
            ],
            min((e[2] for e in m.get("edges", [])), default=""),
            message,
        ]
        rows.append(row)
        if action in PENDING:
            require(tier != "auto", "unresolved automatic decision")
            pending.append(row)
            counts[tier] += 1
    tsv(out / "triage.tsv", COLUMNS, rows)
    for tier in ("priority", "sample", "retain"):
        tsv(out / (tier + ".tsv"), COLUMNS, [row for row in pending if row[2] == tier])
    return {k: counts[k] for k in LABELS if k != "auto"}
