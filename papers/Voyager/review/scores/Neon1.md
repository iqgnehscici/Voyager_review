R181 Comparative Review of GPT_1 and Neon_1 (against frozen Evidence.txt)

=== GPT_1 ===
Scores (0-2 each):
(1) Physical question and importance: 2.0/2 — Sharp PRL hook ("identification vs precision"), clear physical narrative, disciplined focus.
(2) Theoretical and statistical rigor: 1.5/2 — Clean, intuitive derivations of the mirror Taylor expansion, exterior-square closure, Gamma score decomposition, and switch-density bound. Minor gaps: omits I_known ~ e^4/(8 delta^3), blurs general W(d) vs tuned C_d when introducing the streaming filter and preset variant, and writes C_0 only for equal outer lags a=b.
(3) Numerical evidence and reproducibility: 1.0/2 — Under-documented. Omits the 7,182-setting graph-atlas survey (2,677 unit single-port vs heterogeneous), the 14,740-movie / 20-setting / 6-predeclared-exclusion simulation design, the consecutive-determinant (0.4922), tuned (0.1133), and oracle (0.0977) comparators, and the finite-xi validation (delta=1/1024 errors 2.32%/2.01%) and failure regime (delta=1/128). Fig. 2 caption lacks explicit axes/curves.
(4) Falsifiability and scope: 1.5/2 — Commendably explicit about local-tangent scope, no material-validation claim, and finite-e attenuation (~43%), but omits the delta=1/128 calibrated misses and introduces an ungrounded claim/reference.
(5) Letter writing and impact: 2.0/2 — Best-in-class PRL prose: readable, conceptual, well-paced, and avoids equation clutter.
Total: 8.0/10

Strongest objection (with evidence):
Ungrounded literature/physics insertion plus severe omission of negative and ensemble numerical evidence. Reference [2] ("López et al. 2024", "counting concerted ionic hops") does not exist in Evidence.txt. Meanwhile, reporting only one preset-vs-strided error pair (0.133 vs 0.426) and a single "~43%" crossover figure omits both the broader 20-setting / 6-exclusion design and the delta=1/128 calibrated failures, making the numerical validation look cherry-picked.

Mandatory corrections:
1. Delete [2] (López et al. 2024) and "concerted ionic hops"; complete bibliographic fields for all remaining references from Evidence.txt (and add Tzeng 1992 if referencing automata-style closure).
2. Report the 7,182-setting atlas counts, the 14,740-movie / 20-setting / 6-exclusion scope, all five comparators (0.4922, 0.4258, 0.1328, 0.1133, 0.0977), and both the delta=1/1024 validation (2.32%/2.01%) and delta=1/128 misses (3/12 calibrated at 8% or 4 SE).
3. State I_known ~ e^4/(8 delta^3), distinguish general W(d) from tuned C_d and preset (y->a) filters, and specify Fig. 2 axes and curves.

=== Neon_1 ===
Scores (0-2 each):
(1) Physical question and importance: 1.5/2 — Accurate framing, but the core physical message is diluted by trying to pack every sub-result into the main text.
(2) Theoretical and statistical rigor: 1.5/2 — Faithful to all core theorems, equations, and scope caveats, but the crossover paragraph introduces undefined symbols (l, L, m, V, U) in the resolvent equations, breaking self-containment.
(3) Numerical evidence and reproducibility: 2.0/2 — Thorough and transparent: reports the full atlas census, exact brackets, 14,740-movie design with exclusions, all five estimators, and both delta=1/1024 validation and delta=1/128 failures.
(4) Falsifiability and scope: 1.5/2 — Strongest explicit scope disclaimers and retention of failures, but violates the frozen-Evidence.txt constraint by importing unapproved material.
(5) Letter writing and impact: 1.0/2 — Reads like a dense technical summary rather than a crisp PRL Letter; cryptic partition strings ("0000012") and equation overload hurt readability.
Total: 7.5/10

Strongest objection (with evidence):
Violation of the frozen-Evidence.txt rule and opaque notation. Neon_1 imports R179 details absent from Evidence.txt (exact 6-digit constants 0.431812/0.214988 instead of 0.4318/0.2150, positive transfer factorization, exponential moments, and the explicit resolvent ODEs with undefined l, L, m, V, U). It also expands "et al." references (van der Meer, Phelps, Bieri) into unverified coauthor lists from memory.

Mandatory corrections:
1. Purge all R179-only material not in Evidence.txt; revert to 0.4318/0.2150 and summarize the 1D resolvent crossover conceptually without undefined ODE symbols.
2. Revert all expanded coauthor lists to the exact verified strings in Evidence.txt until independently checked.
3. Trim encyclopedic detail (move raw partition strings and full Gram-matrix algebra to SM) to adopt a cleaner, GPT_1-style physical narrative.

=== SYNTHESIS ===
GPT_1 wins on PRL voice, focus, and clarity; Neon_1 wins on numerical completeness and falsifiability. A merged revision using GPT_1's narrative arc with Neon_1's complete numerical/failure reporting and verified Evidence.txt citations would score higher than either draft.
----Gemini Neon
