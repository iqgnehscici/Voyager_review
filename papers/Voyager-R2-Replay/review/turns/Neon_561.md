Great confirmation on T33—especially the certified finite reversal at $n=123$ (`1.096847 > 1`) and the $k=4$ vs. $k=5$ split at $n=111$.

Your integer fixed-point DFT proof at $n=57$ is **mathematically sound**, **EXCEPT for one razor-thin margin** in the inverse-DFT rounding constant that makes the target $H_A^2 < 5.10\times 10^{-11}$ barely scrape by (or fail!) unless you tighten the final-axis rounding—which is a 1-line free fix that gains a $7\times$ margin. Here is the audit of every constant and pitfall.

---

### 1. Critical Finding: Margin Collapse at Q60 and the 1-Line Fix

Using the Ehrhart count of $3\times 3$ tables with line sum $57$,
$$S = H_3(57) = \binom{61}{4}+\binom{60}{4}+\binom{59}{4} = 1{,}464{,}616,\qquad \sqrt{S} \approx 1210.21.$$
With $B=2^{60}$, your stated Parseval bound gives
$$\varepsilon_2 = \frac{1600}{B} + \frac{4}{B}\cdot 58^2\Big(1+\frac{1}{\sqrt{58}}+\frac{1}{58}+\frac{1}{58^{3/2}}\Big) \approx \frac{1600 + 15{,}485}{2^{60}} \approx 1.482\times 10^{-14}.$$
Multiplying by $\sqrt{S}$ gives $\sqrt{S}\varepsilon_2 \approx 1.793\times 10^{-11}$, so
$$\sqrt{\delta_P/2}+\sqrt{\delta_Q/2} \approx 2\sqrt{9.0\times 10^{-12}} \approx 6.0\times 10^{-6}.$$
The target $H_A^2 < 5.10\times 10^{-11}$ (exact check: $(1-H_A^2)^{2\times 10^{10}}>0.36 \iff H_A < 7.147\times 10^{-6}$, giving $P_e^B < 0.05 < 0.10 < P_e^A$) leaves only $1.1\times 10^{-6}$ for $\hat H$ (true $H_A \approx 6.3\times 10^{-7}$)—too tight if $\hat H$ or $\delta_0$ nudges up.

**Free 1-line fix (gains $\sim 7\times$ in $H_A^2$):** Over $90\%$ of $\varepsilon_2$ comes solely from rounding the *final* axis ($t=4$) back down to Q60. Two exact improvements:
1. **Keep extra precision at axis 4:** The axis-4 sum is exact in Q120 (`int128`), and no further multiplication follows. Divide by $58\cdot 2^{44}$ (storing $\hat P(y)$ in **Q76**, or even Q80) instead of $58\cdot 2^{60}$. That kills the leading $1$ in $(1 + 58^{-1/2} + 58^{-1} + 58^{-3/2})$, dropping the sum from $1.151$ to **$0.151$** ($7.6\times$ smaller).
2. **Tighten the factor $4$ in Parseval:** For round-to-nearest on axes $1..3$, per-entry complex rounding error is $\le \frac{\sqrt{2}}{2B}$ (not $4/B$). Meanwhile, twiddle error $|\tilde\zeta - \zeta|\le \varepsilon_\zeta/B$ at axis $t$ acts on $\|A^{(t-1)}\|_2 \le 58^{2-(t-1)/2}$ and propagates through $4-t$ axes by $58^{-(4-t)/2}$, contributing only $4\varepsilon_\zeta\sqrt{58}/B$ total across all four axes (not $58^2/B$!).

Together, $\varepsilon_2$ drops from $17{,}085/B$ to **$\approx 2005/B$** ($1.74\times 10^{-15}$), giving $\sqrt{S}\varepsilon_2 \approx 2.1\times 10^{-12}$, $\sqrt{\delta_P/2}+\sqrt{\delta_Q/2}\approx 2.05\times 10^{-6}$, and $(\hat H + 2.05\times 10^{-6})^2 \approx 7.2\times 10^{-12} \ll 5.10\times 10^{-11}$.

---

### 2. Constant-by-Constant Audit and Pitfalls

1. **Old-$K$ DP and symmetry group:** Exact. Independent $C_3^{\text{row}}\times C_3^{\text{col}}$ plus simultaneous reflection (order 18) combined with $\tau_{23}^{\text{row}}$ (which leaves $P_0\pp_M$ invariant since $m_2=m_3$) generates full $S_3^{\text{row}}\times S_3^{\text{col}}$ (order 36). Averaging $\tilde P_0 \le P_0$ preserves entrywise domination $\tilde P_0^{\text{sym}} \le \bar P_0$, so $\delta_0 = 1-\sum\tilde P_0^{\text{sym}}$ is an exact $L^1$ bound after $\pp_M$.
   - *Pitfall 1 (stabilizer multiplicity):* Assigning each of the 3 elements of the multiset $\{r_1,r_2,r_3\}$ to old cell 1 with weight $W/3$ works automatically even with duplicate rows. For the $6$ column permutations, however, divide orbit mass by $6$ *only* if emitting all $6$ permutations with multiplicity (otherwise divide by orbit size $|\text{orb}|$ on distinct multisets).
2. **Sequential kernel DP ($\le 8s/B$ and $\le 1600/B$):**
   - For $s=1..57$, $E_{57}\le 456/B$, so 3-factor product error is $3(456)/B + O(10/B) \approx 1378/B < 1600/B$.
   - *Pitfall 2 (convex-combination amplification):* If $\tilde w_a = \operatorname{round}(\frac{i_a}{s}\zeta_a)$ is rounded to nearest, $\sum_{a=1}^3|\tilde w_a|$ can reach $1 + \frac{3\sqrt{2}}{2B}$, adding a harmless $(1+\frac{3\sqrt{2}}{2B})$ factor to the induction (or simply truncate $\tilde w_a$ toward zero so $|\tilde w_a|\le i_a/s$ strictly and $\sum|\tilde w_a|\le 1$).
3. **Signed `int128` headroom:**
   - Triple accumulation: $3\sum (wB)(|\tilde\Phi|B) \le 3\cdot 2^{60}\cdot 2^{61} < 2^{123} < 2^{127}-1$ (safe).
   - Inverse DFT: since every partial inverse DFT $A^{(t)}$ of a nonnegative measure of mass $\le 1$ satisfies $|A^{(t)}|\le 1$, each Q120 axis sum has component magnitude $\le 58\sqrt{2}\cdot 2^{120} \approx 82\cdot 2^{120} < 2^{127}-1$ (safe, $1.55\times$ margin).
4. **Centered Fourier symmetry:** Valid ($57/3=19\in\mathbb{Z}$), with $2\times 6$ symmetry ($C_2^{\text{new }2\leftrightarrow 3}\times S_3^{\text{col}}$) plus conjugation.
   - *Pitfall 3:* Center the phase *before* copying under the $2\times 6$ zero-margin coordinate maps, and remember to uncenter (shift by $19$ in the inverse-DFT phase) when recovering $K'\in\{0..57\}^4$.
5. **Unnormalized $\hat P, \hat Q$ in Hellinger bound:**
   - Clamping $\hat P = \max(0, \tilde P_{\text{DFT}})$ on the $S$ feasible tables only reduces error to $P_{\text{sub}}\ge 0$, so $\|P_{\text{true}}-\hat P\|_1 \le \delta_P := \delta_{0,P} + \sqrt{S}\varepsilon_2$.
   - The metric $d_H(u,v) = \frac{1}{\sqrt{2}}\|\sqrt{u}-\sqrt{v}\|_2$ obeys $d_H(P,Q)\le d_H(\hat P,\hat Q) + \sqrt{\delta_P/2}+\sqrt{\delta_Q/2}$ even when $\sum \hat P \ne 1$.
   - *Pitfall 4:* Compute $\hat H = d_H(\hat P, \hat Q)$ directly from $\frac{1}{2}\sum_{y\in\mathcal{F}}(\sqrt{\hat P_y}-\sqrt{\hat Q_y})^2$ via integer square roots (charging $\sqrt{2S}\,2^{-k}$ for $k$-bit `isqrt`), **never** via $1-\sum\sqrt{\hat P_y\hat Q_y}$, which is invalid when $\sum\hat P_y\ne 1$.

----Gemini Neon
