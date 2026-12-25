# Changes
## 1.4.1

- Reused the SunUp-style final review interface for fixed-RefAnno recheck.
- Separated pending review from optional suggestions and historical records, with candidate 1 shown explicitly.
- Kept permanent neighbours, strand arrows, dual-end UTR checks, RNA-led splice evidence and score summaries in the coverage page.
- Added the AU9 final review log and changed documentation image links to raw GitHub URLs so images render from the repository page.


## 1.4.0

- Added fixed-RefAnno recheck and run-matched settle commands using the final SunUp review rules.
- Added dual-end UTR scans, supported original-CDS rescue, strong alternative coding-junction proposals and terminal UTR conflict avoidance.
- Added explicit coding-splice, CDS and total scores, whole-genome queues, joint-overlap rollback and QC exports.
- Added offline coverage with permanent neighbours, strand arrows, visible alternative selection and portable decision TSV.
- Added recheck regressions and retained legacy audit compatibility. Skill bundles the same source and template.
- Existing overlap ownership and complex rebuilding remain review tasks. Scores are heuristics, without independent accuracy calibration.
