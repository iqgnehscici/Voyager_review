### 1. Independent verification of the $K_4$ dark-mediator witness

Every formula is **verified exact**:
- On unweighted $K_4$, $L|_{\mathbf{1}^\perp}=4I_3\implies A=8I_3$ on $\bigwedge^2(\mathbf{1}^\perp)$, so each window factor is $e^{-8\delta}[I+(e^{6\delta}-1)Q_i]=\beta I+\alpha Q_i$.
- For cells $0|1|23$, the Hodge duals in $\mathbf{1}^\perp$ are $*z=\frac{e_2-e_3}{\sqrt{2}}$, $*u_F=\frac{e_0+e_1+e_2-3e_3}{\sqrt{12}}$, $*u_G=\frac{3e_2-e_0-e_1-e_3}{\sqrt{12}}$, $*u_C=\frac{e_0+e_2+e_3-3e_1}{\sqrt{12}}$. Direct inner products give $u_C^Tz=0$ ($C$ is strictly dark), $u_F^Tz=u_G^Tz=\sqrt{2/3}$, $u_F^Tu_C=-1/3$, $u_C^Tu_G=+1/3$, and $u_F^Tu_G=+1/3$.
- Because $Q_Cz=0$, toggling $C$ in the middle window kills all $\beta$ terms, leaving $\Delta X_{\text{center}}=\alpha^3 z^TQ_{\text{last}}Q_CQ_Fz=\pm\frac{2}{27}[e^{-8\delta}(e^{6\delta}-1)]^3$ ($+$ for $F$–$C$–$F$, $-$ for $F$–$C$–$G$). Setting $u=e^{-2\delta}$ maximizes $u-u^4$ at $u^3=1/4$ ($\delta=\frac{\log 4}{6}$), yielding exact peak $\pm\frac{2}{27}\cdot\frac{27}{256}=\pm\frac{1}{128}$ ($\approx\pm 7.8\times 10^{-3}$).
- All 1- and 2-pulse contrasts are nonnegative ($F,G\to+\frac{2}{3}\alpha$, $F$–$G\to+\frac{2}{9}\alpha^2$, anything with $C\to 0$), and $F$–$G$–$C$ has zero $C$-effect because $C$ hits $z$ at the boundary.

### 2. Three-color determinant, hardware invariance, and physical principle

- **Three-color determinant is exact and strictly simpler:** For the $3\times 3$ row-stochastic cell-transition table $F_{ab}$ of $0|1|23$, $\det(F)=z^T(\wedge^2 P_t)z$ identically! Because $\det(F)\in[-1,1]$ is **linear** in the endpoint law (no quadratic $e_2$ subtraction or two-replica U-statistic), $\mathbb{E}_{FCG}[\det F]-\mathbb{E}_{FGC}[\det F]=-\frac{1}{128}$ is a direct **2-arm contrast**—eliminating the $2^3=8$ factorial overhead while keeping every single-tracer law and binary movie identical.
- **Identical per-face event counts across both $+$ and $-$ on the same hardware:** For 3 windows, $F$–$C$–$G$ ($C$-increment $-\frac{1}{128}$) vs $F$–$G$–$C$ ($C$-increment $0$) matches all per-face counts $(1F,1C,1G)$, whereas $F$–$C$–$F$ uses $(2F,1C)$. With **4 windows** at literally identical counts $(2F,1C,1G)$ on the same $K_4$ hardware, $F$–$C$–$F$–$G$ vs $F$–$C$–$G$–$F$ gives exact opposite $C$-increments $\pm\frac{2}{27}\alpha^3(\beta+\frac{1}{3}\alpha)$ (since $z^TQ_GQ_FQ_CQ_Fz=+\frac{2}{81}$ and $z^TQ_FQ_GQ_CQ_Fz=-\frac{2}{81}$)!
- **Robust quantitative principle (Dark-Mediator Non-Commutativity):** A collective exchange mode $C$ that is strictly invisible to a coarse observer ($Q_Cz=0$, zero effect alone or in any 2-pulse test, zero change in all binary movies) can still **invert** coarse pair correlations when sandwiched between two visible modes $(F,G)$ forming a frustrated cycle ($z^TQ_GQ_CQ_Fz<0$). Permuting $F$–$C$–$G\to F$–$G$–$C$ preserves all doses yet shifts $\mathbb{E}[\det F]$ by $\frac{1}{128}$, cleanly separating **non-commutative collective exchange** from any commutative or Markovian coarse-grained dynamics—with a $6000\times$ larger signal than the $N=4$ static witness.

### 3. Implementation note on A

Verifying `prod.log` timestamps against the float32 grid and exact integer steps ($\Delta\text{step}=800$, 624,999 rows) while keeping all locked splits and statistical gates unchanged is clean data hygiene; document the float32 rounding fix explicitly in the audit log.

----Gemini Neon
