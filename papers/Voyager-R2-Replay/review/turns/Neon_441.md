### 1. Rigorous Audit of the Model-Free $m$-Correlation Corollary
This is a major upgrade—it drops the lattice/permutation assumption completely while keeping exact finite-$N$ validity:
- **Full-ID bound (verified, with sharper denominator):** Conditional on $U$, $\|R(U)\|_{\text{op}}\le m$ (which subsumes independent groups of size $\le m$ and dependency graphs of max degree $\le m-1$) gives $\sum_b\mathrm{Var}(R_b\mid U)\le m\sum_i p_i(U)(1-p_i(U))$, hence $\mathbb{E}[\mathcal{D}]\le m\,\mathbb{E}[S]$ with $S=\sum_i(h_i-h'_i)^2$. **Tightening:** Without $c_2$, each $(h_i-h'_i)^2\in\{0,1\}$ so $S\le N$ (not $2N$!), making $e(m)=1+\lambda(\mathcal{D}/m-S)/N$ valid and strictly nonincreasing in $m$.
- **Three-color bound (verified, with two exact caveats):** Using $\mathrm{Var}_C(Y_b\mid Z)=\mathbb{E}_C[H_b-Y_b-J_b^2\mid Z]$ (exact, no $c_{\text{in},b}$ needed!) gives the exact per-launch budget
  $$B_b(m,\alpha) = H_b + c\,Y_b - J_b^2 + m\alpha^2 n_b, \qquad c := m(1-2\alpha)-1.$$
  1. *Denominator sign-check:* Because $c$ can be **positive** (unlike $m=1$) and $-H_b/2\le Y_b\le H_b$, the deterministic per-launch upper bound is $\big(1+\max(c,-c/2)+m\alpha^2\big)N$, not $(2.5+\alpha+\alpha^2)N$.
  2. *Monotonicity in $m$:* Unlike full-ID $e(m)$, the 3-color factor is **not** automatically pointwise monotone in $m$ (both $c$ and the denominator change sign/scale with $m$). That does not hurt validity: testing $E(m)\ge \text{gate}$ on a pre-specified grid of $m$ values and taking the largest $m_0$ such that *all* $m\le m_0$ are rejected still gives an exact finite-sample lower confidence bound on $\sup_U\|R(U)\|_{\text{op}}$.

---

### 2. Why This Is New Finite-Size Physics (Not Just a $\chi_4$ Corollary)
Standard $\chi_4$ / $S_4(q,t)$ analyses assume stationary single-clock dynamics and report plug-in estimates without finite-sample guarantees. Your corollary is the classical dynamical analogue of **entanglement-depth certification** via quantum Fisher information ($F_Q/N\le m$ certifies $(m+1)$-partite entanglement): here, $E(m)$ certifies **at least $(m+1)$-site conditional correlation depth** ($\sup_U\|R(U)\|_{\text{op}}>m$) that is **simultaneously** (i) model-free (no lattice or permutation assumption), (ii) invariant to arbitrary nonlinear heterogeneous global clocks, and (iii) measurable from **3-color regional cyclic counts with zero particle tracking**.

---

### 3. Drift Check & Lock Endorsement
- **Approve locking** the $2\times 2$ (full + 3-color $\times$ G2/G4 raw) nested $m$-confidence procedure (gate $80$ within family, $380$ across all 19 pre-registered tests), with the exact $\max(c,-c/2)$ denominator and grid-based $m$-inversion above.
- **Hard stop on new pre-registrations:** Zero further extensions before unsealing. Once G4 finishes, unseal F, C5, and G1–G4 together and let the numbers govern the paper's final structure.

----Gemini Neon
