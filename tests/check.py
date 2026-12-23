"""Run with python tests/check.py from a source checkout."""

import json, subprocess, sys, tempfile, unittest
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from annocheck.triage import route
from annocheck.engine import internal_start, snap_ends, conservative_checks
from annocheck.__main__ import preview
from annocheck.core import rc, longest, phases, qc, gff, readref, size, tsv

py = sys.executable


class TestPlant(unittest.TestCase):
    def test_internal_start(self):
        e = [[1, 100], [201, 400]]
        t = dict(s="+", e=e, c=[[11, 100], [201, 380]])
        self.assertTrue(internal_start(t, e, [[201, 380]]))
        self.assertFalse(internal_start(t, e, [[202, 380]]))
        self.assertFalse(internal_start(t, e, [[201, 377]]))
        self.assertFalse(internal_start(t, [[201, 400]], [[201, 380]]))
        self.assertFalse(internal_start(t, e, t["c"]))
        t["s"] = "-"
        self.assertTrue(internal_start(t, e, [[11, 100], [201, 350]]))
        self.assertFalse(internal_start(t, e, [[201, 380]]))

    def test_unchanged_neighbor(self):
        from annocheck.__main__ import duplicate_cds

        a = dict(g="A", s="-", ch="C", c=[[10, 60], [100, 198]])
        tx = {"a": a, "b": dict(a, g="B"), "c": dict(a, g="C", s="+")}
        self.assertEqual(
            list(duplicate_cds(tx, {"b"})),
            [["C", "-", "10-60,100-198", 150, "a,b", "b"]],
        )
        tx["b"]["g"] = "A"
        self.assertEqual(list(duplicate_cds(tx, {})), [])

    def test_depth_fit(self):
        import numpy as np
        from annocheck.quality import score, rank

        # An intervening UTR region carries background in every library.
        t = dict(s="-", e=[[1, 100], [201, 300]], c=[[26, 100], [201, 275]])
        d = np.full((3, 300), 100)
        d[0] = 10
        d[:, 100:200] = 1
        m = dict(e=[[1, 300]], c=[[151, 300]], bp=150, issues=[], span=10, edges=[])
        fit = score(t, [m], d, 1, {("-", 100, 201): [19, 0]}, 10, 150)
        self.assertEqual(fit["weights"], [0.5, 0.25, 0.25])
        self.assertEqual(fit["before"]["continuity"], 1)
        self.assertEqual(fit["before"]["coding"], 1)
        self.assertEqual(m["quality"]["support"], 0)
        self.assertAlmostEqual(m["quality"]["precision"], 2 / 3, places=4)
        self.assertEqual(m["quality"]["recall"], 1)
        self.assertTrue(rank([m], fit, 150))
        d[0] = 0
        d[2] = 0
        d[1, 200:] = 25
        fit = score(t, [m], d, 1, {}, 10, 150)
        self.assertEqual(fit["weights"], [0, 1, 0])
        self.assertEqual(fit["before"]["continuity"], 0.25)
        d[0, :100] = 2
        fit = score(t, [m], d, 1, {}, 10, 150)
        self.assertEqual(fit["weights"], [0.2, 0.8, 0])
        fit = score(t, [m], d * 0, 1, {}, 10, 150)
        self.assertFalse(m["quality"]["credible"])
        self.assertEqual(fit["before"]["score"], 0)

    def test_cds_floor_and_ranking(self):
        import numpy as np
        from annocheck.quality import score, rank

        d = np.full((2, 210), 12)

        def model(n):
            return dict(e=[[1, 210]], c=[[1, n]], bp=n, span=3, issues=[], edges=[])

        t = dict(s="+", e=[], c=[])
        pool = [model(147), model(150), model(156)]
        fit = score(t, pool, d, 1, {}, 10, 150)
        self.assertEqual([m["quality"]["credible"] for m in pool], [False, True, True])
        self.assertFalse(rank(pool, fit, 150))
        self.assertEqual(pool[0]["bp"], 156)
        t.update(e=[[1, 180]], c=[[1, 168]])
        fit = score(t, pool, d, 1, {}, 10, 150)
        self.assertTrue(rank(pool, fit, 150))
        self.assertAlmostEqual(fit["before"]["recall"], 180 / 210, places=4)
        self.assertAlmostEqual(fit["before"]["fraction"], 168 / 180, places=4)
        self.assertEqual(pool[0]["quality"]["added"], 30)

    def test_policy(self):
        import numpy as np

        old = [[101, 300], [501, 600]]
        self.assertEqual(
            snap_ends([[90, 300], [501, 620]], old, 20), [[101, 300], [501, 620]]
        )
        self.assertEqual(
            snap_ends([[90, 301], [501, 610]], old, 20), [[90, 301], [501, 610]]
        )
        t = dict(e=old, s="+")
        m = dict(e=[[51, 300], [501, 700]], kind="UTR 延长", left=5, right=5)
        flags = conservative_checks(
            t, m, {(51, 600): 5, (101, 700): 5}, 1, {}, np.ones(700) * 10, 1, 5
        )
        self.assertEqual(flags, ["双端没有同一分子"])
        self.assertEqual(m["both"], 0)
        m.update(
            bp=180,
            peak=1,
            breadth=1,
            span=3,
            edges=[[300, 501, 15, 5]],
            origin="Iso-Seq",
            issues=["端点不足"],
        )
        r = dict(locked=False, models=[m], flags=[])
        self.assertEqual(route(r, 150, "defer")[0], "sample")
        m["kind"] = "CDS 延长"
        self.assertEqual(route(r, 150, "defer")[0], "priority")
        m["edges"][0][3] = 17
        self.assertEqual(route(r, 150, "defer")[0], "sample")
        r["locked"] = True
        self.assertEqual(route(r, 150, "defer")[0], "retain")

    def test_legacy_overlaps(self):
        doc = dict(items=[], min_cds=150, run="legacy")
        for i in (1, 2):
            doc["items"].append(
                dict(
                    id=str(i),
                    t=dict(ch="chr", s="+"),
                    flags=[],
                    locked=False,
                    default="auto",
                    models=[
                        dict(
                            e=[[1, 300]],
                            c=[[i, 240]],
                            kind="UTR 延长",
                            issues=[],
                            edges=[],
                        )
                    ],
                )
            )
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            preview(out, doc)
            info = json.loads((out / "triage_summary.json").read_text())
            self.assertEqual(info["pending_by_tier"]["priority"], 2)
            self.assertEqual(info["auto"], 0)
            self.assertEqual(doc["items"][0]["default"], "auto")

    def test_negative(self):
        t = {"s": "-", "ch": "X"}
        ref = {"X": rc("ATG" + "C" * 9 + "TAG")}
        self.assertEqual(longest(ref, t, [[1, 15]]), [[1, 15]])
        self.assertEqual(phases([[1, 8], [11, 17]], "-"), ["2", "0"])
        self.assertEqual(qc(ref, t, [[1, 15]], [[1, 7], [9, 15]]), "CDS_exon_mismatch")

    def test_workflow(self):
        with tempfile.TemporaryDirectory() as temp:
            subprocess.run([py, str(root / "tests/demo.py"), temp], check=True)
            d = Path(temp)

            def cli(cmd, out, *args, valid=True):
                p = subprocess.run(
                    [
                        py,
                        "-m",
                        "annocheck",
                        cmd,
                        "--ref",
                        "ref.fa",
                        "--gff",
                        "genes.gff3",
                        "--out",
                        out,
                        *args,
                    ],
                    cwd=d,
                    env={
                        **__import__("os").environ,
                        "PYTHONPATH": str(root)
                        + ":"
                        + __import__("os").environ.get("PYTHONPATH", ""),
                    },
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(p.returncode == 0, valid, p.stderr)

            cli(
                "run",
                "a",
                "--iso",
                "iso.bam",
                "--rna",
                "A=leaf.bam",
                "--rna",
                "B=flower.bam",
                "--novel",
            )
            doc = json.loads((d / "a/audit.json").read_text())
            items = doc["items"]
            self.assertEqual([t["models"][0]["bp"] for t in items], [399, 519, 399])
            self.assertEqual(items[0]["models"][0]["edges"][0][2], 36)
            self.assertEqual([r["default"] for r in items], ["auto", "auto", "defer"])

            summary = json.loads((d / "a/summary.json").read_text())
            self.assertEqual(
                summary["pending_by_tier"], dict(priority=1, sample=0, retain=0)
            )
            self.assertEqual(summary["auto"], 2)
            (d / "lock.txt").write_text("G1.t1\n")
            cli(
                "run",
                "strict",
                "--iso",
                "iso.bam",
                "--rna",
                "A=leaf.bam",
                "--rna",
                "B=flower.bam",
                "--conservative",
                "--protect",
                "lock.txt",
                "--review-only",
            )
            z = json.loads((d / "strict/summary.json").read_text())
            self.assertEqual((z["protected"], z["pending"], z["auto"]), (1, 1, 0))
            self.assertEqual(
                (d / "strict/final.gff3").read_bytes(), (d / "genes.gff3").read_bytes()
            )

            def apply(out, key, valid=True):
                tsv(
                    d / "votes.tsv",
                    "run id decision option exons CDS notes",
                    [
                        [key, "G1.t1", "keep", "", "", "", ""],
                        [key, "G2.t1", "custom", "", "3011-3400,3601-3990", "", ""],
                        [key, items[2]["id"], "accept", 0, "", "", ""],
                    ],
                )
                cli(
                    "apply",
                    out,
                    "--audit",
                    "a/audit.json",
                    "--decisions",
                    "votes.tsv",
                    valid=valid,
                )

            apply("b", doc["run"])
            tx = gff(d / "b/final.gff3", readref(d / "ref.fa"))[0]
            self.assertEqual(len(tx), 3)
            self.assertEqual(tx["G1.t1"]["e"][0][0], 101)
            self.assertEqual(size(tx["G2.t1"]["c"]), 519)
            self.assertEqual(
                json.loads((d / "b/summary.json").read_text())["pending"], 0
            )
            self.assertEqual(len((d / "b/priority.tsv").read_text().splitlines()), 1)
            apply("c", "wrong", False)
            with (d / "genes.gff3").open("a") as f:
                f.write("# edited\n")
            apply("d", doc["run"], False)


if __name__ == "__main__":
    unittest.main()
