# Independent citation audit

16 December 2026 · Rung 1 · Three references verified against primary full texts

The sole manuscript input was `next_prose_and_bib.txt`. For each key I searched the exact title, author and topic with year, and topic alone. I checked the cited editions against arXiv or the American Physical Society. Decisions cover the attribution and mathematical statement visible in each excerpt. Neither excerpt includes the adjacent manuscript display needed to compare formulas term by term.

| Key and citation site | Decision | Authentic records and full texts | Evidence level and finding | Problems and specific remedies |
|---|---|---|---|---|
| `BernEmp` · `flowSM/ports.tex` L67 | VERIFIED | Andreas Maurer and Massimiliano Pontil, [arXiv:0907.3740](https://arxiv.org/abs/0907.3740) (2009). [Theorem 1](https://arxiv.org/pdf/0907.3740#page=1) and [Theorem 4](https://arxiv.org/pdf/0907.3740#page=2). | Full text. Theorem 4 bounds the population mean minus the sample mean for i.i.d. observations in $[0,1]$. Its pairwise variance estimator equals the unbiased sample variance. The title, authors, year, identifier and theorem number match. | Keep. The excerpt establishes a width-eight enclosing interval given the stated bounds on $U$. Independence between arms alone does not establish independence across release indices. Specify that the paired differences are i.i.d. across indices for each fixed direction if this is how the releases were generated. Check the omitted display against the rescaling below. |
| `TothRoof` · `flowSM/closure.tex` L100 | VERIFIED | Géza Tóth and Dénes Petz, [Phys. Rev. A **87**, 032324 (2013)](https://doi.org/10.1103/PhysRevA.87.032324). [Theorem 2 and Conjecture 1](https://journals.aps.org/pra/pdf/10.1103/PhysRevA.87.032324#page=2). | Full text. Theorem 2 establishes the result for a rank-two state and an observable with vanishing diagonal in the state eigenbasis. Conjecture 1 gives the factor of four for arbitrary rank and observable. The title, authors, journal, year, volume, article number and DOI match. | Keep the attribution of the proposal to Tóth and Petz. “Conjectured” would identify its status more precisely. The [publisher’s correction](https://journals.aps.org/pra/pdf/10.1103/PhysRevA.87.039912) concerns typographical errors in Section V and the Appendix. The cited conjecture appears in Section I. |
| `YuRoof` · `flowSM/closure.tex` L100 | VERIFIED | Sixia Yu, [arXiv:1302.5311](https://arxiv.org/abs/1302.5311) (quant-ph, 2013). [Equations (1)–(10)](https://arxiv.org/pdf/1302.5311#page=1) and [equations (11)–(12) and proof](https://arxiv.org/pdf/1302.5311#page=2). | Full text. Equations (1) and (4) identify the minimum ensemble-averaged variance with $F_\rho(H)/4$ for a unitary orbit. Equations (5)–(12) construct an attaining ensemble on the support of $\rho$. The title, author, year, identifier and subject match. | Keep the proof attribution and factor of one quarter. Yu uses both $F$ and $I=F/4$ for Fisher information. For real symmetric inputs, $Y_H$ in Eq. (6) is real symmetric, so one can choose an orthogonal diagonalizer in Eqs. (7)–(8). This specialization follows directly from the construction. |

## Check for the omitted Bernstein display

For a fixed direction, take $n_s \ge 2$, $0<\delta<1$ and $D_i\in[-4,4]$. Applying [Theorem 4](https://arxiv.org/pdf/0907.3740#page=2) to $(D_i+4)/8$ gives the following upper bound on $\mathbb E D-\bar D$ with probability at least $1-\delta$, where $V$ is the unbiased sample variance of the unscaled differences.

$$
r=\sqrt{\frac{2V\log(2/\delta)}{n_s}}+
\frac{56\log(2/\delta)}{3(n_s-1)}.
$$

For a lower confidence bound on $\mathbb E D$, apply the same theorem to $(4-D_i)/8$ to obtain $\bar D-r$. Reusing endpoints across directions allows dependence between directional estimates. A simultaneous claim would require a joint error argument, such as a union bound with per-direction error budgets. The supplied passage stops before the radius and makes no simultaneous coverage claim.
