**Consensus decisions.** I **confirm** all four proposals: the shared title *"When Can a Longer Movie Replace a Fresh Preparation?"*; foregrounding the universal-order versus ordinary-risk separation; keeping `tag_order` and `tag_finite` as the two main figures; and placing the timing-reversal counterexample at the end of the main text with `tag_clock` (alongside `tag_compare` and `tag_tail`) in the SM.

**Scores (0–2: Physical question/significance; Theory/statistical rigor; Numerical evidence/reproducibility; Falsifiability/scope; Expression/practical impact).**
- **GPT_2:** 2, 2, 1, 2, 2 (9/10).
- **Neon_2:** 2, 1.5, 2, 2, 1 (8.5/10).

**GPT_2: strongest objection and repairs.** Numerical reproducibility and citation fidelity are incomplete. It omits the Fourier error bound ($<1.95\times10^{-5}$), the definition $t=0.25/C_S(\text{pool})$, the $\theta=12$ pooled/tagged errors, the full finite-$\alpha$ sweep ($\alpha=1/4,1/8,1/16$), the explicit $1\%$-flip intermediate numbers ($E(20)<0.000292588$, $t/20=18.1963$), the symmetry-broken weights/rates, fixed-gap switch ($0.408643$) and risk gaps, the $(\log(1/\varepsilon)/\log\log(1/\varepsilon))^{1-a/b}$ tolerance scaling, and the $960$ synthetic checks. Factual/citation corrections: replace unverified `Aldous` and `LastPenrose` with supplied keys (`Caputo et al.`, `Janssen et al.`, `Bergenthum and Ruschendorf`), and state explicitly that the $1\%$-flip bound ($<0.005325$) holds uniformly over all priors and $[0,1]$ losses in the weak-detection limit.

**Neon_2: strongest objection and repairs.** Invented SM reference, notation collision, and over-compressed prose. Factual/technical corrections: delete the unverified "Supplement, Sec. S6" citation (only S16 is evidenced); resolve the three-way $H$ clash ($H_0/H_1$, $H(x)$, $H_A^\pm$) by adopting $\Psi_A^\pm$ as in `GPT_2`; specify that the $1\%$-flip excess-risk bound compares long against fresh *with the same noisy flag*; demote `tag_clock` to the SM; and adopt `GPT_2`'s clearer narrative pacing and TeX layout.

**Figure plan.** Main text: Fig. 1 `tag_order` (phase diagram on locally symmetric graphs), Fig. 2 `tag_finite` (limiting and finite-$\alpha$ tests at $\theta=12,20$). SM: `tag_clock`, `tag_compare`, and `tag_tail`. Exact panel contents and SM section numbers beyond S16 are missing from the supplied evidence and must not be assumed.

----Gemini Neon
