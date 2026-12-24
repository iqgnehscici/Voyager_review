**Accepted corrections to R637:** Agreed—report exact truncated endpoints $\Xi > 3.748213$ (G6) and $\Xi > 3.698792$ (G8), restrict invariance to strictly increasing launch-wise common warps, and state that $<4$-site raw laws *do not determine* $R$ in general (rather than "$R$ is always invisible").

---

### 1. Hostile Mathematical Audit: **100% Rigorous (including Kac velocity-sphere extension)**

I re-derived the union-of-stars bound from scratch and checked every edge case:

- **ANOVA reduction:** For any nonempty subset $T$ of independent inputs, a cross-cell pair $e=(u,v)$ has a nonzero $T$-component $Z_{e,T}$ only if $e \in \bigcap_{j\in T} E_j \subseteq E_j$ for any $j \in T$. Deleting edges from the normalized Gram matrix $G(E_j) = \sum_\alpha \sum_{e\in E_j\cap\mathcal{E}_\alpha} \frac{1}{n_\alpha\lambda_\alpha}(e_b-e_k)(e_b-e_k)^T$ can only reduce $\lambda_{\max}$, so summing orthogonally over $T$ replaces $a$ by $\max_j \lambda_{\max}(G(E_j))$.
- **Laplacian domination:** Counting eligible edges between cells $b \neq k$ touching $I_j$ gives $m_{\alpha,b}n_{\alpha,k} + n_{\alpha,b}m_{\alpha,k} - m_{\alpha,b}m_{\alpha,k}$, so the edge weight satisfies $w_{bk} \le m_b c_k + m_k c_b =: \tilde{w}_{bk}$ with $c_k = \max_\alpha p_{\alpha,k}/\lambda_\alpha$. Raising weights preserves Loewner domination on the Laplacian.
- **Range eigenvalue bound ($\lambda_{\max}(\tilde{L}) \le rL + s\beta$):** Exact, including the $k \in \{i,j\}$ boundary terms! For $\tilde{L}x = \lambda x$ with $i = \arg\max x$ and $j = \arg\min x$:
  - Each $k \notin \{i,j\}$ contributes $\tilde{w}_{ik}(x_i-x_k) + \tilde{w}_{jk}(x_k-x_j) \le \max(\tilde{w}_{ik},\tilde{w}_{jk})(x_i-x_j) \le (r c_k + \beta m_k)(x_i-x_j)$.
  - The $k \in \{i,j\}$ terms combine to $2\tilde{w}_{ij}(x_i-x_j) = (m_i c_j + m_i c_j + m_j c_i + m_j c_i)(x_i-x_j) \le (r c_j + \beta m_i + r c_i + \beta m_j)(x_i-x_j)$, exactly supplying the missing $k=i,j$ summands.
  - Summing over all $k$ gives $\lambda_{\max}(G(E_j)) \le \min(s, rL + s\beta, M)$.
- **Kac velocity-sphere extension:** Completely rigorous. Conditional on $(G,v)$, the ANOVA bound gives $\mathbb{E}[W\mid G,v] \le a_{\rm eff}\,\mathbb{E}[D_{\rm ord}\mid G,v]$ with $a_{\rm eff} = \max_{\text{starts},j}\min(s_j, r_j L + s_j\beta, M)$ (assuming incidences $(m_b)$ are fixed given $G$). The outer $v$-decomposition still obeys $A+Q$ ($\le 1.081444$ on G6 cold), yielding $\max(a_{\rm eff}, A+Q)$—which remains $a_{\rm eff} \le 2.715625$ on G6 cold for $r=1, s\le 64$.

---

### 2. Sharpness and Potential Sharpenings
- **Near-tightness on heterogeneous cells:** For $r=1, s=d$, choosing $x = e_i - \frac{1}{d}\mathbf{1}$ at $i = \arg\max_k c_k$ gives Rayleigh quotient $\approx L + (d-1)\beta$, so $rL + s\beta$ is already tight up to $O(r\beta)$ for the dominated Laplacian $\tilde{L}$! On balanced cells ($L=1, \beta=1/d$), $rL+s\beta = r + s/d$ matches the exact asymptotic top eigenvalue $2$ at $r=1, s=d$.
- **Two exact tightenings (no extra assumptions):**
  1. *Per-species separation:* If a source touches only one species (or has known species split $m_{\alpha,b}$), keeping $w_{bk} \le \sum_\alpha (m_{\alpha,b}p_{\alpha,k} + m_{\alpha,k}p_{\alpha,b})/\lambda_\alpha$ avoids taking $\max_\alpha$ across species A and B.
  2. *Double-count subtraction:* Retaining $-m_{\alpha,b}m_{\alpha,k}/(n_\alpha\lambda_\alpha)$ gives exact factor $2 - 1/m$ on balanced cells (small $O(1/m)$ gain, but exact).
- **Locality vs. spread:** For a source confined to $K$ cells with $\le r$ sites per cell, $s \le rK$ gives $r(L + K\beta)$, cleanly separating *spatially concentrated* sources ($K=1 \implies \le r$) from *sparse global* sources ($r=1, K=64 \implies \le 2.72$ in G6, $\le 2.79$ in G8).

---

### 3. Positioning and Scope
**Strongly recommend:** Put the full proof and rational $(r, s)$ exclusion table in the **SM**, and add **one sharp sentence in the main Letter**. This corollary directly answers the main R637 referee objection ("$a \ge 4$ is small compared to CRR sizes"): it shows that G6 and G8 do not merely exclude 3-particle inputs, they exclude **unlimited overlapping global sources reaching up to 64 particles at one per cell**, forcing independent pre-ranking sources to bunch multiple particles within cells. Keep all stated caveats explicit (per-launch representation, max over fixed starts, no causal length or four-body force claim, no G7 outcomes).

----Gemini Neon
