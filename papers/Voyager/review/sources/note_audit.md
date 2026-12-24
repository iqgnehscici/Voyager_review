# Independent citation audit of the notes

16 December 2026 · Five keys at six citation sites · **5 VERIFIED** · No suspended entries

The only manuscript input was [the supplied prose and bibliography](note_prose_and_bib.txt). Each work was searched by full title, author with keywords and year, and topic keywords alone. I checked the three DOIs against Crossref, the two preprint identifiers against arXiv, and all six attributions against primary full text. The verdicts cover the citations. I independently recomputed the comparison with Table 1 from the supplied alternation conditions. The other path simulations, graph constructions and manuscript proofs were outside this check.

| Key and site | Decision | Authentic records and evidence level | Findings and recommended action |
|---|---|---|---|
| `Krav` · `binary.tex` L19 | VERIFIED | [E. Kravchenko, arXiv:2405.04375 (2024)](https://arxiv.org/abs/2405.04375) · [Full text, pp. 6–7](https://arxiv.org/pdf/2405.04375#page=6) | Corollary 2.3 and the argument between Propositions 2.4 and 2.5 impose a relation of the form X₁ + X₂ = aX + (2 − a)p. Conditioning on the Bernoulli outcome restricts the pair to two lines. Keep the comparison to the support argument. The manuscript takes responsibility for the different coefficients and rare-event case. |
| `AmeurK` · `compatibility.tex` L17 | VERIFIED | [Y. Ameur, Ark. Mat. 41 (2003), 203–231](https://doi.org/10.1007/BF02390812) · [Full text, Theorem 2.2, p. 205](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/7810-11512_2006_Article_BF02390812.pdf#page=3) and [Lemma 3.1, p. 207](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/7810-11512_2006_Article_BF02390812.pdf#page=5) | For regular Hilbert couples, domination in the K-order yields a contraction on both endpoint spaces sending the specified input vector to the output vector. Theorem 2.2 uses K. Lemma 3.1 proves equivalence with the quadratic K₂-order, and Eq. (3.2) supplies the spectral formula. Keep and optionally cite “Theorem 2.2 and Lemma 3.1” to make the quadratic formulation explicit. |
| `EBM` · `compatibility.tex` L17 | VERIFIED | [D. Aharonov, A. Chailloux, M. Ganz, I. Kerenidis and L. Magnin, arXiv:1402.7166 (2014)](https://arxiv.org/abs/1402.7166) · [Full text, Definition 6](https://arxiv.org/pdf/1402.7166#page=14), [§§3.2–3.5](https://arxiv.org/pdf/1402.7166#page=22) and [Lemma 31](https://arxiv.org/pdf/1402.7166#page=26) | Definition 6 uses two ordered positive semidefinite matrices and a common vector. Lemma 19 identifies the dual cone via operator monotonicity. Lemma 31 gives exact matrix expressibility under strict validity. Theorem 4 allows an arbitrarily small final-point shift for general valid games. Keep the contextual citation. Definition 6 and Lemma 19 are useful additional pointers. |
| `BBL` · `contact.tex` L39 | VERIFIED | [J. Borcea, P. Brändén and T. M. Liggett, J. Amer. Math. Soc. 22 (2009), 521–567](https://doi.org/10.1090/S0894-0347-08-00618-8) · [Full text, §5](https://www.ams.org/journals/jams/2009-22-02/S0894-0347-08-00618-8/S0894-0347-08-00618-8.pdf#page=32) | Proposition 5.1 preserves the strongly Rayleigh property during finite symmetric exclusion. Theorem 4.9 gives negative association. The recording step follows by replacing the port variable in the generating polynomial by 1 and multiplying by that variable, which preserves stability by Proposition 3.1(2) and closure under multiplication by a monomial. This justifies the special-case attribution. Keep 2009, the issue year. The online article appeared in 2008. |
| `CarpenterRV` · `scalar.tex` L65 and `laboratory.tex` L29 | VERIFIED | [A. J. Carpenter, A. Ruttan and R. S. Varga, Rational Approximation and Interpolation, LNM 1105 (1984), 383–411](https://link.springer.com/chapter/10.1007/BFb0072427) · [Full scan, Eq. (1.1), p. 383](https://www.math.kent.edu/~varga/pub/paper_148.pdf#page=1) and [Table 1, p. 387](https://www.math.kent.edu/~varga/pub/paper_148.pdf#page=5) · Independent numerical check | The chapter defines the uniform rational error on the positive half-line with numerator and denominator degree bounds. The n = 1 row gives the 40-significant-digit value below. Both the scalar identification and the reported numerical comparison are supported. Keep both citations. For reproducibility, cite “Table 1, n = 1, p. 387.” |

## Numerical check of the Table 1 comparison

The [original scan, Table 1, row n = 1](https://www.math.kent.edu/~varga/pub/paper_148.pdf#page=5) gives `6.683104216185046347061162382711514726145 × 10⁻²`. The notation “(−02)” denotes the exponent. I read the printed row directly.

Let \(E=C_0/2\) and \(r(x)=1-kx/(x+s)+E\). Alternating errors at zero and infinity give \(k=1+2E\). Using stationarity at the two interior contacts and their error signs gives

\[
x_*=1-s,\qquad
s=\frac{a^2e^{-a}}{1-(1+a)e^{-a}},\qquad
k=(1-e^{-a})(1+s/a),\qquad
ks=e^{s-1}.
\]

Bisection on \(2.93\le a\le2.94\) at 80 and 120 decimal digits gave the same first 64 decimal places of \(E\). The contacts reproduce \(a_*=2.9338629314542486\ldots\) and \(s_*=0.5789994857980907\ldots\). The independently calculated error was \(E=0.06683104216185046347061162382711514726145291233514\ldots\). Its absolute difference from the printed value was **\(2.9123351445919\ldots\times10^{-42}<3\times10^{-42}\)**. This checks the reported agreement with a rounded table value.
