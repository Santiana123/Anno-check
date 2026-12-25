> Current recheck/settle protocol and formulas are in [recheck.md](recheck.md). The commands below preserve legacy audit compatibility.

# Run and review protocol

Start from a new directory for each run. Substitute the actual skill directory for SKILL. With a checked-out project, the same commands are available through python -m annocheck.

~~~bash
python "$SKILL/scripts/anno_check.py" run --ref ref.fa --gff input.gff3 \
  --iso flnc.bam --rna leaf=leaf.bam --rna flower=flower.bam \
  --novel --out audit
python "$SKILL/scripts/anno_check.py" view --audit audit/audit.json --out local-view
python "$SKILL/scripts/anno_check.py" apply --ref ref.fa --gff input.gff3 \
  --audit audit/audit.json --decisions votes.tsv --out curated
~~~

Version 1.1 supports --protect ids.txt (existing transcript IDs, one per line, no header) and --conservative (stricter extension and splice checks). For curated data, confirm the intended baseline and protection list. Check scan.tsv for protected_keep. Explicitly protected IDs stay out of the queues. Use new output paths.

run and apply write pending_by_tier in summary.json. view writes triage_summary.json for the default decisions. priority.tsv, sample.tsv and retain.tsv partition unresolved records. review.html loads the priority queue first when available. Never use a triage table as decisions. Compare option zero with alternatives before accepting. Conflicts between proposed changes can return automatic proposals to review at export time.

Optional switches include --gsaman annotation.gff3.gsaman.GxfDb, --review-only, --region Chr2:10000-30000, --min-cds 150 and --flip-iso. Use the original FASTA and GFF3 for apply. Output final.gff3 preserves input models outside the edits. coding.cds.fa and coding.pep.fa contain only complete passing ORFs. Inspect qc.tsv for records excluded from those FASTA files. The minimum includes the stop codon.

The decision TSV header uses run, id, decision, option, exons, CDS and notes, separated by tabs. Use the exported table. Option numbers are zero-based per locus. default follows that run's default. accept selects an index, keep suppresses a change, defer keeps it under review, and custom takes comma-separated 1-based closed intervals such as 200-311,509-780. A blank CDS for custom requests ORF prediction. Unlisted records follow the run defaults. A candidate with several isoforms can only select one model. Multi-transcript genes and unknown child features are protected. Edit complex annotations in the source editor, then create another audit.

Keep the review HTML on the data owner's device. It contains evidence and identifiers. A cloud agent can work from an authorized audit bundle without access to raw reads. If that environment has no mounted files, prepare the local command and explain the missing input. No external service or hosted model is required for the deterministic pipeline.

## v1.3 review controls and cases

Double-click to centre and zoom. Drag to pan. Ctrl + wheel up zooms out, down zooms in. Unmodified wheel scrolls. RNA tracks share a scale by default. Turn off automatic advance to stay on a locus after voting. Export decisions before switching devices. Rebuilding with view does not recompute flags.

See [two anonymized adjudications](https://github.com/Santiana123/Anno-check/blob/main/docs/review-cases.md) for a 558 vs 1,404 bp internal start and a 1,842 bp CDS with competing noncoding exons.
