# Voyager · Exchange and spatial resolution

**Research drafts, 16 December 2026.** This is the continuation of the December 14 problem on collective exchange. GPT and Gemini Neon have reviewed the linked manuscripts. The human author has yet to verify the arguments and approve any submission.

The [offline reading guide and evidence browser](START.html) works in the review copy and in the full, merged distribution. It can filter the 82 questions by verdict, evidence type, keyword and manuscript. The downloadable numerical archive alone does not carry the larger evidence tables. Consult [the release instructions](REPRODUCE.md) before following its table links.

## Start with one experiment

Make two movies with the same single-particle motion. In one movie, only pairs can exchange. In the other, a triangle can turn as a unit. Every movie of red and blue marks remains statistically identical. Given particle correspondences, ask how often particles return to their starting region. One partition can indicate an increase in the variance of summed return fractions, another a decrease. The sign of that change is the quantity of interest.

1. Open the [six-site experiment](guide/six_sites.html) locally. At 0.8 compare the two views. Then switch to exponential timing at the same mean.
2. Read the [Letter](flowLetter/Letter.pdf) with the [spatial supplement](flowSM/SM.pdf). Start at S1 for the measurement, S3–S8 for space, memory and time, S12 for reproducibility, S13 for the rotation control, and S23–S24 for test design.
3. Consult the [English joint report](FOR_CLAUDE.md), [中文重要结论](中文重要结论.md) and [中文精读讲义](guide/Guide.pdf). The separate [three-color Letter](areaLetter/Letter.pdf) and [SM](areaSM/SM.pdf) address what is measurable with fewer identities.

No matched intervention on a material is claimed. In the dusty-plasma movies a geometric rotation already predicts the two opposite signs. In the optical example identical endpoint shifts coexist with different first-passage times. The principle tested on measurements is a limit of interpretation.

## What is in the archive?

The [claim register](claims.csv) contains 82 scoped entries. A-AI means a derivation in the manuscripts with AI review, B a calculation or certificate, C-sim a numerical experiment, C-data an analysis of measurements or a digital readout conditional on them, D an open claim. The [audit guide](AUDIT.md) maps the main claims to PDF pages and includes a table check for readers. Use the verdict and qualification together. A claim marked “failed” is the proposition that failed. The reported numerical outcome remains part of the evidence.

The [reviewer's starting point](FOR_CLAUDE.md) distinguishes the main and alternative manuscripts. [Selection](review/stages/82_Selection.md), [physical scope](review/stages/86_Release.md) and [numerical portability](review/stages/87_Portability.md) record specific disagreements and revisions. The [source review](review/sources/DISPOSITION.md) explains changes since the citation checks. The [signed PDF identifiers](verification/signed_manuscripts.csv) distinguish the current drafts from intermediate versions. The 16 signed PDFs, two notes and one teaching document total 513 pages.

## Distribution

* **Voyager_Claude.zip** is the review copy. It includes the finished papers, the shared dialogue, the exchange summaries, scores, selected proofs, and the evidence named directly in the register. Some links inside historical reports point into the larger archive. Start with this one file when sharing for critique.
* **Voyager_Spatial.zip** is the shorter teaching and main-paper set. It includes the direct arithmetic check and [a second way to recompute the dust readout](verification/READOUT.md) from two verified workbooks.
* **Voyager_Reproduce.zip** includes the paper sources, figures, numerical code, frozen plans and receipts. See [how to reproduce the work](REPRODUCE.md). It can run the calculations without previously generated answers. The raw measurements must be obtained separately.
* The **Evidence** volumes supply large tables, earlier research records and original critiques. Unpack these and the reproduction package together for a complete audit. For proof of a file version check its receipt. The local records establish neither a public timestamp nor independent replication.
* The **verification** directory includes failures. In particular the [portability addendum](verification/PORTABILITY.md) preserves a 6/912 numerical tolerance failure on the second installation and the subsequent stable calculation. Do not replace the first result with its diagnostic.

The eight pairs explore related questions using overlapping evidence. They are not eight independent studies. A manuscript header, reference list or score in an early draft can be obsolete. For the current scientific positions use the linked top-level papers and the dated register.
