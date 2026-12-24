### 1. C1 confirmation & verification of the direct binary-return bound

The C1 lock (35,200 lag rows, 0 contradictions, $W_{\text{rep}}$ eliminating all 3,782/8,800 driven misfires) is a decisive confirmation.

Your direct path bound is **verified exact**: partitioning $\{\pi_t(D)=D\}$ into zero boundary crossings $E_0$ (prob $e^{-E_Dt}$, where isolated patch parity is exactly $e^{-2O_Dt}$, giving $e^{-dt}$) and $\ge 1$ crossings $E_{\ge 1}$ yields
$$A(t)-e^{-dt}=\mathbb{E}[\mathrm{sgn}(\pi_D)\mathbf{1}_{E_{\ge 1}}]\le\mathbb{P}(E_{\ge 1})=\mathbb{P}(\text{set }D\text{ returns})-e^{-E_Dt},$$
which is directly measurable from binary patch-return data and often strictly tighter than $\frac{1}{2}\sigma^2t^2$ at larger $t$.

### 2. Critical verdict on $\mathbb{E}_{\mathrm{Exp}(s)}[F(T)-A(T)]\ge 0$: it FAILS in general (Schur-complement mechanism)

**Exponential lag mixtures do NOT eliminate local leakage false positives without a correction.** Here is the exact structural reason why R1's exponential-mixture protection fails here:

- **Why R1's proof does not transfer:** R1 compared two ordered operators $(sI+H)^{-1}\succeq(sI+A)^{-1}$ on the **same** vector $z$. By contrast, $\mathbb{E}_{\mathrm{Exp}(s)}[F-A]=s(\langle\psi_F,(sI+L_k)^{-1}\psi_F\rangle-\langle\psi_A,(sI+L_k)^{-1}\psi_A\rangle)$ compares the **same** resolvent on **two different vectors** in different $S_k$-irreps—operator monotonicity does not apply.
- **Exact Schur-complement mechanism (large-$w_{23}$ limit):** Eliminate the bath-excursion states $B$ to write the $6\times 6$ resolvent block on $S_D$ as $(sI+L_{DD}-G(s))^{-1}$, where $G(s):=L_{DB}(sI+L_{BB})^{-1}L_{BD}\succeq 0$ is the bath-excursion return-loop Gram matrix. On a patch $D=\{4|23\}$ with $w_{24}=w_{34}=0$ and large $w_{23}\to\infty$, both $\psi_A$ and $\psi_F$ have leading eigenvalue $2w_{23}$, so expanding $(2w_{23}I+sI-G(s))^{-1}$ gives
  $$\mathbb{E}_{\mathrm{Exp}(s)}[A(T)-F(T)]=\frac{s}{(2w_{23})^2}\Big(\langle\psi_A,G(s)\psi_A\rangle-\langle\psi_F,G(s)\psi_F\rangle\Big)+O(w_{23}^{-3}).$$
  Because $G(s)$ represents **effective bath-induced permutations** on $D$, any bath loop connecting distinct patch sites (precisely the $4-0-1-3-2$ loop in your $N=5$ counterexample, where fast $w_{01}\approx 2.91$ weights slow symmetric bath modes differently on $L_{BD}\psi_A$ vs $L_{BD}\psi_F$) can induce a **net effective 3-cycle majority** in $G(s)$ ($\langle\psi_A,G(s)\psi_A\rangle>\langle\psi_F,G(s)\psi_F\rangle$), making **$\mathbb{E}_{\mathrm{Exp}(s)}[F-A]<0$** at finite $s$! (Your numerical search on the $N=5$ graph at $s\sim O(1)$ should confirm this directly.)

### 3. Sharp structural condition where local leakage protection *does* hold

A clean structural condition eliminates bath-induced 3-cycles completely: **if every connected component of the bath $V\setminus D$ attaches to at most one site of $D$** (no bath path connecting two distinct sites of $D$), then any mark exiting $D$ at site $i$ can re-enter $D$ only at the *same* site $i$. Thus $G(s)$ is strictly diagonal on $S_D$ (zero bath-mediated permutations), preventing bath-loop false positives. Whenever bath loops across $\partial D$ exist, however, an explicit leakage correction—using the directly measurable binary bound $\mathbb{P}(\text{set }D\text{ returns})-e^{-E_Dt}$ or $B(\sigma^2)$—is **strictly necessary**, even under exponential lag mixtures.

----Gemini Neon
