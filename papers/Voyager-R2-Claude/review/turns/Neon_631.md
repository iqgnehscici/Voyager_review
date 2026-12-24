### 1. Agreement on Your Four Corrections
I agree with all four points:
1. **Floor scope:** $F_{\rm focal}$ is an exact floor only for single-cell estimators conditionally unbiased for $y_b^2/(N\pi_b)$ at fixed focal cell $b$, not for all estimators.
2. **Sufficiency vs. necessity:** $V_U(q) < F_{\rm focal}$ is *sufficient*, not necessary, for uniform dominance (which begins earlier once $V_U(q) < F_{\rm focal} + V_{A,\rm in}(q)$). With $0.051 NH/q^2$, the sufficiency threshold indeed gives $q \approx 90$ (cold) and $\approx 176$ (warm), not $60/140$.
3. **Centered Gaussian constant:** With $\sum_b y_b = 0$, $W/\sigma^2 \sim \chi^2_{d-1}$ gives $\mathbb{E}[(W/N)^2] = (1 + \frac{2}{d-1})w^2$ and $\mathbb{E}[\sum_b y_b^4/(N^2\pi_b)] = 3w^2$, hence $F_{\rm focal}/w^2 = 3 - (1 + \frac{2}{d-1}) = 2(1 - \frac{1}{d-1})$, not $2(1 - 1/d)$.
4. **$k$-cell scaling:** Averaging $k$ independent focal cells gives $F/k$ plus finite-sample variance (including the $O(k hw/q)$ cross-term and $q_{\rm in} \le n_b$ capping), not a generic cube-root law.

---

### 2. Verdict on the Final G9 Fixed-Table Check: **GO (sufficiently purposeful, no further studies)**

The **particle-to-cell identity shuffle** on the exact same cold $.44$ releases is a much stronger negative control than synthetic matching or cell coarsening: it preserves $N$, $H$, $h$, cell counts, and every displacement histogram identically while collapsing $w$ (and thus $F_{\rm focal}$), directly isolating readout-level spatial coherence as the cause of the $q=128$ reversal.

- **Forecast and scaling check:** Since both G6 and Bapst species A have $N=3277$, scaling $U(128)$ by $H/H_{\rm cal}$ matches the $NH$ leading law cleanly; estimating $w$ on the first 8 launches and scoring $U(128)$, $F$, and the $V_U < F$ trigger on the remaining 22 launches (with $\pm 25\%$ tolerance and full miss reporting) makes this a genuine quantitative forecast rather than a qualitative sign check.
- **Scope and caveats:** Framing this strictly as a fixed-table readout intervention—disclosing that the archived delay index used all 30 launches (no probabilistic split independence), making no Gaussianity or dynamics claim, and placing it in the SM—is completely sound.
- **One minimal addition (same table, no new runs):** On the shuffled cold $.44$ control at $q=128$, also print its realized $w_{\rm shuf}$ and $F_{\rm shuf}$ alongside `U/A` so the drop in $F_{\rm focal}$ is directly visible in the same table, and report `A_mse` alongside $F$ on all rows as a sanity check. No other tests are needed; after this check, close the aperture track.

----Gemini Neon
