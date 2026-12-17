"""Run with python tests/check.py from a source checkout."""

import json, subprocess, sys, tempfile, unittest
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from annocheck.core import rc, longest, phases, qc, gff, readref, size, tsv

py = sys.executable


class TestPlant(unittest.TestCase):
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
            apply("c", "wrong", False)
            with (d / "genes.gff3").open("a") as f:
                f.write("# edited\n")
            apply("d", doc["run"], False)


if __name__ == "__main__":
    unittest.main()
