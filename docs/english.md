> v1.4 adds `recheck` and `settle`, using the same packaged rules as the final SunUp review. Every current model is evaluated against the immutable original RefAnno. Pass a previously reviewed GFF3 with `--draft`. Open coverage.html for strand-separated FLNC, tissue RNA, permanent neighbours and visible splice/CDS/total scores. Total weights are CDS 65%, exon 23%, UTR 12%, with absent terms renormalized. RNA junction evidence leads structure selection. This is a local repair workflow, with explicit overlap triage and original-CDS checks, without automatic arbitrary gene reconstruction, strand flips or gene deletion. Existing overlaps can remain. See [the complete current method and commands](recheck.md). The sections below describe the legacy commands.

# Anno-check

A Linux command line and an optional Codex skill for plant gene model review. Use matching nuclear reference FASTA, GFF3, indexed coordinate-sorted RNA-seq BAMs and an oriented FLNC BAM. The review page works offline. Labels are in Chinese. Python 3.11+ is required.

~~~bash
git clone https://github.com/Santiana123/Anno-check.git
cd Anno-check
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
python tests/demo.py demo
anno-check run --ref demo/ref.fa --gff demo/genes.gff3 \
  --iso demo/iso.bam --rna leaf=demo/leaf.bam \
  --rna flower=demo/flower.bam --novel --out example
~~~

The synthetic example has two automatic changes and one new candidate requiring review. For your own data, replace paths. Use --gsaman with a GXF SQLite database or exported GFF3, --region contig:start-end for a trial, --review-only for explicit approval, and --flip-iso for reversed FLNC orientation. Review junction counts, whole-chain support, actual CDS spanning molecules and endpoint support separately.

Open example/review.html locally. 采用此方案 accepts a model, 保留原状 keeps the input, 待复核 defers, 导出复核表 exports a TSV. For custom exon edits use ascending genomic intervals on either strand, 1-based inclusive. Clear the CDS field for ORF prediction. Transfer the TSV back as decisions.tsv.

~~~bash
anno-check apply --ref demo/ref.fa --gff demo/genes.gff3 \
  --audit example/audit.json --decisions decisions.tsv --out curated
python install_skill.py
~~~

Use a separate output directory. Inspect final.gff3, operations.tsv, needs_review.tsv and qc.tsv. Original noncoding, short, complex or unsupported genes are preserved. Only complete passing models enter the coding FASTA files. New edits require at least 150 coding bases including stop by default. Rebuilt records use new child IDs and attributes. The current engine assumes standard nuclear genetic code, handles single-transcript edits and leaves complex models for external review. No accuracy claim is implied. Start with a small independently curated region.

## Upgrading from 1.0

Run `anno-check view --audit audit/audit.json --out rebuilt` to group an existing audit without BAMs. Import your original votes in the new HTML. Start with priority.tsv. The pending total includes priority, sample and retain. These mutually exclusive queues rank the first model only. A retain suggestion leaves the decision open. The full triage.tsv also shows automatic proposals. Use operations.tsv for the effective action after applying votes. The CLI can reapply the original votes to the same audit.

For a new run, `--protect ids.txt` freezes specified input transcript IDs (one per line, no header). `--conservative` adds extension continuity, same-molecule support for two extended ends, original splice-chain checks and stricter CDS extension checks. It can increase pending counts. The new same-chain delta check also covers locally reconstructed splice paths. Use a current browser supporting DecompressionStream to load large reports offline.

The skill installer copies the engine and instructions to your local Codex skills folder. In a new session invoke $anno-check with the paths of the input files or a completed audit directory. No model API key is needed by the CLI. Raw data and review artifacts stay local unless you share them.

## Comparing models in v1.2

Fresh runs add quality.tsv and libraries.tsv. Compare the original and all options over the same locus. Exon precision uses total exonic length. Local recall uses all peak bases across that interval, which can include neighbouring transcripts. Per-track F1, coding coverage, splice continuity and exact junction support contribute 55, 30, 8 and 7 parts to the score, renormalized for missing terms. The FLNC weight reaches 50% at P90 depth 5 when both modalities are active. Eligible tissues split the remainder. Check added bases separately to catch UTR inflation. Near the top score, prefer the longest eligible CDS. The default minimum is 150 bp including the stop. Quality scores are heuristics. Apply old votes to their matching audit and pass the resulting GFF3 as --draft to recheck. Do not freeze past decisions in recheck. The view command cannot recover base-level depth from old binned plots.

## Review in v1.3

RNA tracks share the visible vertical scale by default. Double-click to zoom, drag to pan, and hold Ctrl while scrolling up to zoom out or down to zoom in. The yellow guide remains at the last coordinate. Votes advance to the next untouched pending item by default. Switch this off to remain on the current locus.

New runs flag shorter in-frame CDS suffixes on unchanged exons when the original passes QC. These candidates require a decision even if coverage improves. [Two illustrated failure cases](review-cases.md) explain why an internal start and a crossing UTR were reconsidered. Cases use anonymized coordinates and project-specific historical scores.
