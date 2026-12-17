"""Make tiny synthetic, coordinate-sorted teaching inputs without external data."""

from pathlib import Path
import sys, pysam

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
dna = list("C" * 10000)
# Two genes and an unannotated transcript. CDS includes the stop.
models = [
    (101, 400, 601, 940, 181, 779),
    (3101, 3400, 3601, 3940, 3181, 3779),
    (6101, 6400, 6601, 6940, 6181, 6779),
]
rows = ["##gff-version 3"]
for no, (a, b, c, d, x, y) in enumerate(models, 1):
    dna[x - 1 : x + 2] = "ATG"
    dna[y - 3 : y] = "TAA"
    dna[b : b + 2] = "GT"
    dna[c - 3 : c - 1] = "AG"
    if no == 2:
        dna[x - 121 : x - 118] = "ATG"
    if no == 3:
        continue
    g = f"G{no}"
    t = g + ".t1"
    for k, l, h, p, i, z in [
        ("gene", a, d, "", g, "."),
        ("mRNA", a, d, g, t, "."),
        ("exon", a, b, t, t + ".e1", "."),
        ("exon", c, d, t, t + ".e2", "."),
        ("CDS", x, b, t, t + ".c", "0"),
        ("CDS", c, y, t, t + ".c", str(-(b - x + 1) % 3)),
    ]:
        rows.append(
            "\t".join(
                map(
                    str,
                    [
                        "plant01",
                        "demo",
                        k,
                        l,
                        h,
                        ".",
                        "+",
                        z,
                        "ID=" + i + (";Parent=" + p if p else ""),
                    ],
                )
            )
        )
(out / "ref.fa").write_text(">plant01\n" + "".join(dna) + "\n")
(out / "genes.gff3").write_text("\n".join(rows) + "\n")
for lib in ("iso", "leaf", "flower"):
    bam = str(out / (lib + ".bam"))
    with pysam.AlignmentFile(
        bam,
        "wb",
        header={
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "plant01", "LN": len(dna)}],
        },
    ) as f:
        for no, (a, b, c, d, x, y) in enumerate(models, 1):
            l = a - (60 if no == 1 else 90)
            h = d + 50

            def put(start, blocks, n):
                for j in range(n):
                    r = pysam.AlignedSegment()
                    r.query_name = f"{lib}_{no}_{start}_{j}"
                    r.reference_id = 0
                    r.reference_start = start - 1
                    r.mapping_quality = 60
                    r.cigartuples = blocks
                    r.set_tag("XS", "+", "A")
                    r.query_sequence = "".join(
                        dna[start - 1 : start - 1 + blocks[0][1]]
                    ) + (
                        "".join(dna[c - 1 : c - 1 + blocks[-1][1]])
                        if len(blocks) > 1
                        else ""
                    )
                    f.write(r)

            if lib == "iso":
                put(l, [(0, b - l + 1), (3, c - b - 1), (0, h - c + 1)], 7)
            else:
                for z in range(l, b - 59, 45):
                    put(z, [(0, min(130, b - z + 1))], 10)
                put(b - 59, [(0, 60), (3, c - b - 1), (0, 60)], 18)
                for z in range(c, h, 45):
                    put(z, [(0, min(130, h - z + 1))], 10)
    pysam.index(bam)
