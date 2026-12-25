"""Regression tests for fixed-baseline coverage rechecks and decision export."""

import base64, copy, gzip, json, subprocess, sys, tempfile, unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from annocheck.core import readref, gff, tsv, phases, qc
from annocheck.coverage import pack
from annocheck.genome import key, levels, choose
from annocheck.recheck import assess

ROOT = Path(__file__).resolve().parents[1]


class Recheck(unittest.TestCase):
    def test_codec(self):
        for count in (1, 4, 9):
            for length in (10, 1901, 5000):
                a = np.random.default_rng(1).integers(
                    0, 10000, size=(count, length), dtype=np.int32
                )
                encoded = np.frombuffer(
                    gzip.decompress(base64.b64decode(pack(a))), dtype=np.uint8
                )
                n = min(1800, length)
                N = n * count
                w = len(encoded) // N
                raw = encoded.reshape(w, N).astype(np.uint32)
                z = sum(raw[j] << (8 * j) for j in range(w))
                d = (z >> 1).astype(np.int64) ^ -(z & 1).astype(np.int64)
                got = d.reshape(count, n).cumsum(1)
                ix = np.arange(n + 1) * length // n
                np.testing.assert_array_equal(
                    got, np.add.reduceat(a, ix[:-1], axis=1, dtype=np.int64)
                )

    def test_overlap_order(self):
        a = dict(ch="x", s="+", g="a", e=[[200, 400]], c=[[250, 300]])
        b = dict(ch="x", s="+", g="b", e=[[100, 270]], c=[[120, 240]])
        first = levels({"A": a, "B": b})
        a = copy.deepcopy(a)
        a["e"][0][0] = 90
        second = levels({"A": a, "B": b})
        self.assertEqual(list(first), list(second))
        self.assertEqual(first["A", "B"][:3], (0, 41, 21))
        self.assertEqual(second["A", "B"][:3], (0, 121, 21))

    def test_cli_and_rescue(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)

            def cli(*args, ok=True):
                v = subprocess.run(
                    [sys.executable, "-m", "annocheck", *map(str, args)],
                    cwd=ROOT,
                    capture_output=True,
                    text=True,
                )
                if ok:
                    self.assertEqual(v.returncode, 0, v.stdout + v.stderr)
                else:
                    self.assertNotEqual(v.returncode, 0)
                return v

            subprocess.run([sys.executable, ROOT / "tests/demo.py", d], check=True)
            common = ["--ref", d / "ref.fa", "--gff", d / "genes.gff3"]
            cli(
                "recheck",
                *common,
                "--out",
                d / "audit",
                "--iso",
                d / "iso.bam",
                "--rna",
                f"leaf={d}/leaf.bam",
                "--rna",
                f"flower={d}/flower.bam",
            )
            doc = json.loads((d / "audit/recheck.json").read_text())
            self.assertEqual(doc["run"], key(doc))
            self.assertEqual(len(doc["reports"]), 2)
            for v in doc["reports"].values():
                self.assertEqual(len(v["ends"]), 2)
            tsv(d / "votes.tsv", "run id change decision notes", [])
            cli(
                "settle",
                *common,
                "--out",
                d / "final",
                "--audit",
                d / "audit/recheck.json",
                "--decisions",
                d / "votes.tsv",
            )
            self.assertEqual(
                (d / "audit/review.gff3").read_bytes(),
                (d / "final/final.gff3").read_bytes(),
            )
            i = "G1.t1"
            r = doc["reports"][i]
            self.assertTrue(r["proposal"])
            from annocheck.results import change

            ref = readref(d / "ref.fa")
            T = gff(d / "genes.gff3", ref)[0]
            V = gff(d / "audit/review.gff3", ref)[0]
            tsv(
                d / "votes.tsv",
                "run id change decision notes",
                [
                    [
                        doc["run"],
                        i,
                        change(T[i], V[i]),
                        "采用候选" if r["queue"] != "自动调整" else "确认复核稿",
                        "test",
                    ]
                ],
            )
            cli(
                "settle",
                *common,
                "--out",
                d / "chosen",
                "--audit",
                d / "audit/recheck.json",
                "--decisions",
                d / "votes.tsv",
            )
            self.assertEqual(
                gff(d / "chosen/final.gff3", ref)[0][i]["e"], r["proposal"]["e"]
            )
            tsv(
                d / "votes.tsv",
                "run id change decision notes",
                [["wrong", i, change(T[i], V[i]), "已备注", "test"]],
            )
            cli(
                "settle",
                *common,
                "--out",
                d / "bad",
                "--audit",
                d / "audit/recheck.json",
                "--decisions",
                d / "votes.tsv",
                ok=False,
            )
            # Every model is evaluated again, including a previously shortened coding model.
            A = copy.deepcopy(T)
            A[i]["c"] = [[391, 400], [601, 779]]
            A[i]["ph"] = phases(A[i]["c"], "+")
            cov = np.ones((3, len(ref["plant01"])), np.int32) * 50
            from collections import Counter

            fl = {("+", ((400, 601),)): Counter({(41, 990): 7})}
            sp = {("+", 400, 601): [100, 100], ("+", 3400, 3601): [100, 100]}
            result = assess(ref, T, A, cov, fl, sp)
            self.assertTrue(result[i]["risk"])
            self.assertIsNotNone(result[i]["top"])
            self.assertEqual(result[i]["top"]["c"], T[i]["c"])
            self.assertEqual(result[i]["top"]["peak"], 1)
            # No expression alone cannot remove any existing gene.
            empty = assess(ref, T, T, np.zeros_like(cov), {}, {})
            final, reports = choose(T, T, empty, empty, set(T))
            self.assertEqual(final, T)


if __name__ == "__main__":
    unittest.main()
