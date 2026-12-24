### 1. Hostile Audit of the Uniform All-Depth, All-$k$ Proof

Every step of the proof is **completely rigorous**. Below is the line-by-line verification of each pressure point:

1. **Exact spectrum of $A_k^* A_k$ on $S_N$-irreps:** Averaging the $S_{N-k}$-invariant projection $\Pi_I$ over all $\binom{N}{k}$ $k$-subsets gives a central operator acting on $V_\lambda$ ($d = N - \lambda_1$) by $p(\lambda,k) = f^{\lambda/(N-k)}/f^\lambda$ ($0$ if $d > k$).
   - For $k \le N - d$, the $k-d$ boxes in row 1 of $\lambda/(N-k)$ are disconnected from $\mu = (\lambda_2,\lambda_3,\dots)$, so $f^{\lambda/(N-k)} = \binom{k}{d}f^\mu$ and the hook-length formula gives the exact identity
     $$p(\lambda,k) = \frac{(k)_d}{(N)_d}\prod_{j=1}^{\lambda_2}\left(1 + \frac{\mu'_j}{N - d - j + 1}\right).$$
   - For $d=4$ and $4 \le k \le N-4$, the product is $1 + O(1/N)$; for the last four values $k \in \{N-3,\dots,N\}$, monotonicity $p(\lambda,N-4) \le p(\lambda,k) \le 1$ squeezes $p(\lambda,k) = b(1+O(1/N))$ uniformly across all $4 \le k \le N$, where $b = (k)_4/(N)_4$.
   - For $d \ge 5$: when $k \le N/4$, $d \le k$ forces $N - d - j + 1 \ge N/2$, so the hook product is $\le e^{2d/N} \le e^{1/2}$ and $(k)_d/(N)_d \le b$, giving $p(\lambda,k) \le e^{1/2} b$. When $k > N/4$, $b \ge (1/4)^4(1+O(1/N))$ gives $p(\lambda,k) \le 1 \le 257 b$ trivially. Thus $p(\lambda,k) \le C b$ uniformly for all $d \ge 5$ and $4 \le k \le N$.
2. **Exact orthogonality to all $d \le 3$ irreps (including non-binary ones):** Worth stating explicitly in the paper why *non-binary* $d \le 3$ irreps also vanish for $h \ge 1$:
   - $(N-2,1,1)$ on $3\times 3$ tables is row-antisymmetric ($\det Z$), killed by $S_3$-row symmetry of $P$;
   - $(N-3,1,1,1) = \wedge^3(\mathbf{1}^\perp)$ has zero $S_n^3$-invariants ($\dim\mathbf{1}_3^\perp = 2 < 3$);
   - $(N-3,2,1)$: every $S_3$-row-symmetric degree-3 table polynomial reduces to single-row cubics (since $\delta_0+\delta_1+\delta_2=0$), which are binary-visible and killed by $\mathcal{K}_{\mathrm{bin}}$.
   Hence every post-bath invisible difference $g_h$ ($h \ge 1$) and $D_0$ live strictly in $d \ge 4$, making $k = 1, 2, 3$ **identically blind**.
3. **Uniform $L^4/L^2$ bound on $A_k D_0$ and uniform DQM:**
   - For $k \ge N/2$: $\|A_k D_0\|_{L^4} \le \|D_0\|_{L^4} = O(1)$ by Jensen, while $\|A_k D_0\|_{L^2}^2 = p(4,k)\|D_0\|_{L^2}^2 = \Omega(1)$.
   - For $4 \le k < N/2$: on any subsequence with fixed $k$, $A_k D_0/\sqrt{b}$ converges to a nonzero degree-4 polynomial of $\mathrm{Multinom}(k; \frac{1}{9},\dots,\frac{1}{9})$ (nonzero since its $L^2$ norm tends to $\sqrt{12}$), so $L^4/L^2$ is bounded. On any subsequence with $k \to \infty$ and $k/N \le 1/2$, the 8 normalized $k$-table contrasts have uniformly nondegenerate covariance $\Sigma_k \succeq \frac{1}{2}I_8$ and Gaussian moment limits, so every normalized degree-$\le 4$ polynomial $Q_k = A_k D_0/\|A_k D_0\|_{L^2}$ has uniformly bounded coefficients and $L^4$ norm.
   - Combining $\|A_k(g_h - \frac{\rho^2}{2}\ell_n^h D_0)\|_{L^2(\pi_k)} \le \sqrt{Cb}\|g_h - \frac{\rho^2}{2}\ell_n^h D_0\|_{L^2(\pi)} = o(\ell_n^h\sqrt{b})$ with $\ell_n^h\sqrt{b} \le \ell_n \to 0$ and $\|A_k r_h/\pi_k - 1\|_{L^\infty} \le \|r_h/\pi - 1\|_{L^\infty} \to 0$ gives uniform DQM and exact optimal error $\Phi(-\sqrt{3}\,\rho^2\sqrt{s}/2)$ uniformly over all $h \ge 1$ and $4 \le k \le N$.

---

### 2. Sharper Operational / Physical Consequence (Bounded Scope)

This completes a clean **multi-body order jump** across the erasure threshold:
- **Depth $h = 0$:** $k=1$ is blind; $k \ge 2$ detects the quadratic orientation mode with $L \propto (N)_2/(k)_2$ (total marker observations $Lk \propto N^2/k$).
- **Depth $h \ge 1$:** $k = 1, 2, 3$ are all identically blind, and $k \ge 4$ obeys the single universal law $L \asymp n^{4h}(N)_4/(k)_4$ (total marker observations $Lk \propto n^{4h}N^4/k^3$).

Operationally, the first orthogonal bath does not merely attenuate the signal—it **raises the minimum multi-particle correlation order required to witness concerted exchange from 2-body ($k \ge 2$) to 4-body ($k \ge 4$)**, imposing a cubic $(N/k)^3$ total-marker penalty on sparse tracking. Keep the claim scoped strictly to this staged three-color protocol, without extrapolating to autonomous liquids.

----Gemini Neon
