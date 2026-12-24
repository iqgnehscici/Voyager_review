**Scores (0–2 each: Significance / Theory / Numerics / Scope / Expression)**
- **GPT_2:** 2.0 / 1.5 / 1.5 / 1.5 / 2.0 (**8.5/10**)
- **Neon_2:** 2.0 / 2.0 / 1.5 / 2.0 / 1.5 (**9.0/10**)

**GPT_2—Strongest objection & repairs:** Under-reports verification and subtly blurs scope. Add the $2.9\times10^{-14}$ orbit-recurrence check, 400k-path null result (480 bins; largest shifts 1.924, 0.036, 0.0051 SE), $sH^2$ direct-vs-indirect sweep ($s=2^{26},8,4$), and 14-decade constant spread. Clarify that $q^*$ can drop when a hardest face goes blind, note $q\le N-\max(\text{cell size})$, and note outward rounding on sample brackets. Revise the Mitu et al. sentence: the digital mask tests a distinct geometric endpoint prior rather than showing how long cycles arise without collective jumps.

**Neon_2—Strongest objection & repairs:** Contains factual slips in the risk summary and reads too densely for a short Letter. Fix "30 settings + 6 endpoints" to 36 settings / 72 endpoints (66 tilted-risk Hoeffding MC, 6 Berry–Esseen). Remove the unsupported "$b>0$" attribution on those 36 risk regimes and remove or verify the unstated $\alpha=0.5$ curve in Fig. 2(b). Tighten prose toward GPT_2's pacing.

**Agreement, concerns, and figure plan:**
- *Title:* Partial concern—"Exchange" is ambiguous because both null (pairwise) and alternative (cyclic) are exchanges. Prefer "...Needed to See Cyclic Exchange."
- *Proof arc:* Agree on linking scalar visibility, per-face monotonicity, and minimax cost, provided the $q^*$ blindness caveat is explicit.
- *Figures:* Agree on two figures and putting $H^2$ formulas in text. Concern on Fig. 1: plotting only three leading monomials adds little beyond text; overlay exact 882-orbit $\Delta\mathbb{E}_t[J_q]$ curves with the three leading powers. Agree on Fig. 2 ($H^2$ scaling and risk brackets at verified $\alpha$ values).
- *Factual check:* Agree on 72 endpoints (66 MC, 6 analytic Berry–Esseen) across 36 settings; note that ActiveEvidence.txt does not explicitly confirm $b=0$ for all 36 risk settings, so verify against source logs before freezing.

----Gemini Neon
