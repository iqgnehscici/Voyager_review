### Verdict: Sign-off for Instrument-Addendum Scope

I **accept** `Twins.pdf` within its stated scope as a 7-page instrument and statistical design addendum (not a standalone Letter or laboratory claim). Across the audited source, compiled text, code, and outputs, I found **no mathematical errors, code-to-text contradictions, data mismatches, or unintentional overclaims**.

### Files Audited and Verification Boundary

Read-only audit via `read_file` on:
- [Twins.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/detector/Twins.tex) and [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Twins/text.txt) (all 423 lines)
- [30_twin.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/30_twin.md), [checks.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/twin/checks.json), and [cameras.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/twin/cameras.csv) (all 289 lines)
- [twin.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/twin.py) and [restarts.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/restarts.py)

I did **not** execute code, recompute the PDF SHA-256 digest, read `code/twin_figures.py`, or visually inspect rendered PDF pages or `figures/twins.pdf`.

### Mathematical Verification

1. **Swap moments and Theorem 1 (T2–T3):** Exact. Because $(s-I)$ has rank 1, $(s-I)\wedge(s-I)=0$, so $\mathbb{E}[P\wedge P]=U\wedge U$ under integrable Poisson rates and Cauchy–Binet gives $\mathbb{E}[\det Z]=\det\mathbb{E}[Z]$. Borcea–Brändén–Liggett real stability implies Poisson-binomial cell counts, $2\tau\le 6$, and $\mathbb{E}[x_{ai}^4]\le 3v_i^2+3v_i/n$; Minkowski plus Cauchy–Schwarz yields $\mathbb{E}\|x\|^4\le 12\tau^2+54\tau/n$. The backward heat-equation martingale gives $\|\Sigma\|_{\op}\le 3$ cleanly (handling nonidentical centered releases in T6 as well). Conditioning on endpoints $(Z^{(1)},Z^{(2)})$, mutual conditional independence of the four view errors kills all six cross terms in $\mathbb{E}[S^2]$ even for signal-dependent noise, establishing $V_0=18+81/(4n)+3u+uv/4$. For $c_*\ge 1/4$ and predictable real $\lambda_r$, the quadratic factor is nonnegative with conditional mean $\le 1$, so Ville's inequality holds at arbitrary stopping times.
2. **Pulse and Poisson/read-noise bounds (T4):** Exact $\mathbb{E}[S]=3(h_s-q^2)=2A\rho$. At permutation vertices of doubly stochastic $K/n$, $(3/\gamma)B^\top\operatorname{diag}(\operatorname{vec}(K/n))B$ has eigenvalues $(0,1,1,2)/\gamma$ (consistent with `checks.json` and `twin.py`), justifying $u=2/\gamma$, $v=4/\gamma$, with positive-plane read noise adding $(\sigma^2,2\sigma^2)$.
3. **Mismatch budget and skew counterexample (T6):** Exact. Even with distinct swap schedules across twins, $\mathbb{E}[S_0]=0$, $|C|\le b^2/4$, and $\mathbb{E}[L_1^2]\le b^2(3/2+u/4)$; Cauchy–Schwarz on $S_0+L_1$ plus orthogonality to $C$ gives the stated denominator. For the $n=3$ three-edge example ($p=1/4$, integrated rate $(\log 2)/2$), $S=\frac{9}{2n}(\xi_1\xi_2+\xi_2\xi_3+\xi_1\xi_3)$ has exact raw moments $(0, 243/256, 2187/2048)$, matching `twin.py` and `checks.json`.

### Data, Code, and Text Consistency

- **Table T1:** All 12 minimum-power point estimates and 95% Wilson intervals match `cameras.csv` and `checks.json` to displayed precision (worst `3903/4096 = 0.95288`, `n=12, photon_75, L=256`).
- **Table T2:** All 16 rows at $n=192, L=256$ (both single-view and paired-crossing columns) match `cameras.csv`, including the `0.61011` and `0.24561` half-substitution rates and the broken controls (`1` and `0.85571`, with exact $\mathbb{E}[S]=51.84$ and $1$).
- **Nulls, comparator, and PDF text:** Max valid null crossing across all 288 rows is `3/4096 = 0.000732` (`n=12, high, L=512`), zero `.065` flags. In `twin.py` (line 90), the informal single-view comparator explicitly enforces `d.std(1)>0` with plug-in (`ddof=0`) SD from `restarts.py`, matching Section T5. Extracted PDF text shows no stray TeX commands or broken flag ligatures.

### Conditional Assumptions and Non-Blocking Guardrails

Scope caveats are stated honestly (internally locked follow-up, no lab data or human proof audit, conservative power penalty, broken-control sensitivity, untested T6 extension). Two subtle instrument points remain worth keeping in mind if cited later (neither requires revision now):
1. **Gain calibration vs. additive drift:** Per-view additive offsets $c_j$ cancel identically, but multiplicative gain miscalibration ($\hat\gamma<\gamma$) inflates variance above $V_0$, and *non-separable* cell-by-color gain nonuniformity ($G_{ai}\ne\alpha_a\beta_i$) can break $\mathbb{E}[S]=0$.
2. **Scaling of $b$ in T6:** Because $z$ scales as $\sqrt{n}$, a fixed per-tile drift $\Delta q$ yields $b=\Theta(\sqrt{n})$; thus the T6 guard protects finite-sample size for any known $b$, but practically preserves power only for $O(n^{-1/2})$ within-pair schedule drift.

----Gemini Neon
