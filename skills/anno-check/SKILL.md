---
name: anno-check
description: "Audit plant nuclear gene annotations (GFF3, GSAman GxfDb, RNA-seq and aligned Iso-Seq FLNC), inspect UTR and splice evidence, compare complete ORFs, prepare offline HTML review, and apply curated decisions. 用于植物基因结构注释矫正、BAM 证据可视化及人工复核。"
---

# Anno-check

Use the user's language. Separate already accepted operations, proposals needing review, and unchanged models. Preserve the supplied reference and existing annotations.

## Current workflow, v1.4

Prefer recheck and settle for whole-genome re-evaluation. Read references/recheck.md for the exact command, scores, gates and limitations. Use the original RefAnno as --gff and the previous reviewed annotation as --draft. Do not freeze previously confirmed models. Preserve archived deletions unless the user explicitly restores them. Use raw RNA and aligned FLNC evidence together, keep tissues separate, and examine both ends. No expression does not authorize a deletion.

Open coverage.html and read scores.tsv alongside candidates.tsv. Review priority and ownership groups first, then alternatives. Report all group counts separately. The page shows the fixed original, current review and candidate or previous draft, with permanent neighbour genes and coverage. Select the displayed structure explicitly. Use settle with the matching audit, unchanged input hashes and exported run-matched TSV. Notes never imply adoption. A failed score does not prove the original is right. Complex parents remain unchanged by this exporter.

The score is a heuristic with CDS/exon/UTR weights 65/23/12. Exact coding splice has the largest CDS component. A supported original coding exon turning entirely into UTR triggers a rescue comparison. Neither a longer CDS nor same strand alone authorizes a merge. New overlaps from joint edits are rejected. The CLI is deterministic and does not train an AI model from reviewer notes automatically. The agent can interpret notes and improve code with tests under user authorization.

## Legacy audit compatibility

The guidance below applies to run/apply/view and their old audit.json schema. New recheck.json uses the current protocol above, which has no --protect option.

## Choose the starting point

- Report the four groups separately. Start with priority.tsv, then sample.tsv by evidence source and retain.tsv for original QC or weak candidates. Always state full pending and automatic counts separately. Read triage.tsv alongside operations.tsv. A retain suggestion is still pending. Never mark a group as accepted or rejected just to clear the queue.
- For v1.0 audits, use view with a fresh output directory and the existing audit.json. Preserve original votes and import them only for the same run. Rebuilding a page cannot apply new thresholds.
- For a run directory, inspect summary.json, qc.tsv, needs_review.tsv, candidates.tsv and junctions.tsv. Use review.html locally or rebuild it with the view command. No BAM is needed to interpret a completed audit. Read tabular evidence before making a recommendation.
- For raw input, identify the reference FASTA, matching GFF3, coordinate-sorted/indexed RNA BAMs grouped by tissue and a stranded aligned FLNC BAM. GSAman exports or a read-only GxfDb are optional. Confirm the FLNC orientation convention if uncertain. Never infer transcript direction from unstranded short-read flags. Keep tissues separate. See [the run and review protocol](references/workflow.md).
- For returned decisions, match the audit run ID and input hashes. Apply the chosen model or edited coordinates, preserving decisions about rejection or deferral. A complete review does not imply acceptance of every row. Do not substitute the longest model for a selected option.

## Using the bundled entry point

Invoke Python 3.11+ with the path to scripts/anno_check.py relative to this skill. The bundled copy runs on local or remote Linux. The standard-library view/apply routes work without pysam. For raw BAM runs use a Linux environment with numpy and pysam. A source checkout can use the installed anno-check command. When only a local review bundle is present, work from that bundle without starting a new alignment job.

## Adjudication

For v1.2 runs compare original and candidate rows in quality.tsv using the track order in libraries.tsv. Report exonic precision, within-window peak recall, added-region support, coding coverage, CDS fraction and junction continuity. Check low-weight tracks individually. Explain the local window and the possibility of unrelated peaks. A score is a ranking heuristic. If the group recommends retention, option 0 is only a comparison. Respect recorded choices even when a new ranking differs. Old audits need a new BAM run to add these metrics.

Compare RNA coverage continuity, competing junctions and tissue counts first. Use FLNC for complete chains, ends and long introns. Report the number actually spanning the CDS separately. Compare complete same-strand ORFs among plausible structures. Flag new overlaps, phase changes, ambiguous splice sites and any new ORF dependent on a single outlying molecule. Do not delete unsupported genes based on absent expression. Missing GSAman IDs do not authorize deletions.

Check duplicate_cds.tsv after run or apply. It covers exact same-strand CDS coordinates across genes including unedited neighbours. Keep source IDs and record a mapping for approved merges.

For ambiguous records give the gene, strand, coordinate of the disputed join, evidence counts, old and proposed CDS lengths and the remaining uncertainty. If asked to correct by hand, supply genomic exons in increasing order on either strand. Leave CDS blank for explicit longest-ORF recomputation or provide exact CDS subintervals. Check the new QC and distinguish preserved original anomalies from changed models. Do not publish sequencing data, identifiers or review files unless requested.

## Reviewing repeated failures in v1.3

For 同框内部起始, compare the unchanged exon chain and transcript-oriented stop. A shorter suffix can score higher simply by dropping weak positions. Report both lengths and compare the same junctions before changing a complete CDS. For a crossing UTR, view both neighbours together, check tissue-level boundaries and count full-chain FLNC separately from end support. Keep the same starting GFF3 for comparisons. See references/workflow.md.
