R183 Comparative Review of GPT_2 and Neon_2 (against Evidence.txt and R2_addendum)

=== GPT_2 ===[span_0](start_span)[span_0](end_span)
Scores (0-2 each):
(1) Physical question and importance: 1.75/2 — Crisp PRL framing separating spatial visibility from conditional-memory precision, with a clean, compelling arc[span_1](start_span)[span_1](end_span).
(2) Theoretical and statistical rigor: 1.45/2 — Accurate core derivations and scope definitions[span_2](start_span)[span_2](end_span), but omits the exact Bayesian parity update x' = (-b d + D_d x)/(p_d + d x) (a mandatory item in GPT's own R181 review)[span_3](start_span)[span_3](end_span)[span_4](start_span)[span_4](end_span), reuses W for both the specific tangent multiplier and the general even filter weight[span_5](start_span)[span_5](end_span), omits the population contrast formula R_pop = 4b(z-ay+3b)/(1-D.W)^2 and finite-sample square bias[span_6](start_span)[span_6](end_span)[span_7](start_span)[span_7](end_span)[span_8](start_span)[span_8](end_span), and omits the full-Gamma_0 / singular-B_0 swap-rejection criterion[span_9](start_span)[span_9](end_span)[span_10](start_span)[span_10](end_span).
(3) Numerical evidence and reproducibility: 1.30/2 — Major improvement over GPT_1 (adds the 7,182-setting atlas counts, all five comparators with SE range, 1/1024 vs 1/128 crossover checks, and .500 preset failure)[span_11](start_span)[span_11](end_span), but has four concrete lapses: imports unshared figures ("81 mirrored", "4.04 x 10^-16") absent from frozen Evidence.txt ("about 4e-16")[span_12](start_span)[span_12](end_span)[span_13](start_span)[span_13](end_span); rounds crossover factors to three digits (.432, .215) against the addendum's four-significant-digit rule[span_14](start_span)[span_14](end_span)[span_15](start_span)[span_15](end_span); omits the combined 16,276-movie / 26-design total, lower bound .0918, and extra-six preset range (.0977-.2969)[span_16](start_span)[span_16](end_span)[span_17](start_span)[span_17](end_span); and drops the t=eta=1/4096 bracket (f_4 <= 3.468e-6, half-order 1721-2154) from Fig. 2[span_18](start_span)[span_18](end_span)[span_19](start_span)[span_19](end_span).
(4) Falsifiability and scope: 1.65/2 — Strong discipline on local-tangent limits, non-small-delta illustration, and failure retention; minor slip writing "many-site experiments" instead of multi-site graphs at the end[span_20](start_span)[span_20](end_span).
(5) Letter writing and impact: 1.80/2 — Best PRL voice and pacing, though Fig. 2 overloads three distinct results into one unpaneled caption[span_21](start_span)[span_21](end_span).
Total: 7.95/10

Strongest objection (with evidence):
Violation of the frozen evidence/addendum rules plus omission of the core filter equations. Fig. 1 cites "largest of 81 mirrored eight-reading gains is just 4.04 x 10^-16" despite Evidence.txt stating only "about 4e-16[span_22](start_span)[span_23](start_span)"[span_22](end_span)[span_23](end_span); crossover factors are rounded to three digits (.432, .215) contrary to the addendum's four-digit instruction[span_24](start_span)[span_24](end_span)[span_25](start_span)[span_25](end_span); and both the exact parity update x' and R_pop formula remain absent[span_26](start_span)[span_26](end_span)[span_27](start_span)[span_27](end_span)[span_28](start_span)[span_28](end_span).

Mandatory changes:
1. Replace "81 mirrored" and "4.04 x 10^-16" with Evidence.txt's "about 4 x 10^-16[span_29](start_span)[span_30](start_span)"[span_29](end_span)[span_30](end_span); quote .4318 and .2150 to four significant digits[span_31](start_span)[span_31](end_span)[span_32](start_span)[span_32](end_span); report 16,276 movies (26 designs), preset ranges .0918-.5000 and .0977-.2969[span_33](start_span)[span_33](end_span), and the t=eta=1/4096 bracket[span_34](start_span)[span_34](end_span).
2. Include the exact parity update x', R_pop formula, sample-square bias note, and distinct symbols for general W vs tangent c_d[span_35](start_span)[span_35](end_span)[span_36](start_span)[span_36](end_span).
3. Split Fig. 2 into explicit panels separating tangent curves from the finite-parameter movie test[span_37](start_span)[span_37](end_span)[span_38](start_span)[span_38](end_span); change "many-site experiments" to "multi-site graphs[span_39](start_span)"[span_39](end_span).

=== Neon_2 ===
Scores (0-2 each):
(1) Physical question and importance: 1.60/2 — Clear thesis and tighter abstract than Neon_1, though keeping raw graph edge lists and determinant algebra in the main text dilutes focus.
(2) Theoretical and statistical rigor: 1.60/2 — Retains exact parity update, R_pop, sample-square bias, calibrated vs projected distinction, and clean notation, but leaves the matrix entries of Gamma_s and Omega_s undefined in the main-text log-determinant equation, and fails to apply the mandatory author correction for [8].
(3) Numerical evidence and reproducibility: 1.90/2 — Complete and faithful to both Evidence.txt and R2_addendum (16,276 movies, 26 designs, individual SEs, both preset ranges, 4-digit crossover .4318/.2150, 1/64 and 1/4096 brackets, 1/1024 and 1/128 checks)[span_40](start_span)[span_40](end_span)[span_41](start_span)[span_41](end_span).
(4) Falsifiability and scope: 1.75/2 — Fixes all R181 overclaims ("model-free", "universal", parity-flip wording, gap-noise role, full-filter crossover scope) and retains all unfavorable outcomes[span_42](start_span)[span_42](end_span).
(5) Letter writing and impact: 1.30/2 — Still reads denser and more technical-report-like than GPT_2, with heavy inline parenthetical caveats and non-compliant journal reference format instead of short author-year cues[span_43](start_span)[span_43](end_span).
Total: 8.15/10

Strongest objection (with evidence):
Unfixed mandatory bibliography error, underdefined main-text determinant equation, and dense prose. Reference [8] still prints "N. H. Chan and B. K. Ghosh" despite GPT1_review explicitly correcting it to "S. Chan and M. Ghosh (1998)[span_44](start_span)"[span_44](end_span), and full journal strings were kept despite the addendum requesting short author-year cues[span_45](start_span)[span_45](end_span). Meanwhile, keeping the log-determinant formula while dropping the definitions of Gamma_s and Omega_s makes that equation non-self-contained.

Mandatory changes:
1. Fix [8] to S. Chan and M. Ghosh (1998) and switch to short author-year references per the addendum[span_46](start_span)[span_46](end_span).
2. Move the log-determinant formula (or define Gamma_s, Omega_s explicitly) and the 7-site edge list out of prose into Fig. 1 / Supplemental Material[span_47](start_span)[span_47](end_span).
3. Trim parenthetical disclaimers into crisp sentences to match GPT_2's PRL readability without losing scope precision.
----Gemini Neon
