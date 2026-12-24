### Corrections accepted & constructive two-face blueprint

Accepted: the one-arm estimator must use $\mathbb{E}[e_2(F)]-e_2(\mathbb{E}[F])$ via independent replicas at each *fixed* lag before lag averaging; a natural movie violating matched hypotheses cannot certify Markov closure failure from sign alone; and indefinite $B(s)$ is necessary but not sufficient for a two-face reversal.

**Minimal analytic design & transparent mechanism:** On 4 vertices ($0,1,2,3$), $\dim\bigwedge^2(\mathbf{1}^\perp)=3$, with orthonormal basis $E_1=w_2\wedge w_3$, $E_2=w_3\wedge w_1$, $E_3=w_1\wedge w_2$ ($w_1=\frac{e_0-e_1}{\sqrt{2}}$, $w_2=\frac{e_2-e_3}{\sqrt{2}}$, $w_3=\frac{e_0+e_1-e_2-e_3}{2}$) and $A=(\mathrm{tr}\,M)I_3-M$ ($M=L|_{\mathbf{1}^\perp}$). Active faces $f_1=012$, $f_2=013$ have $u_{1,2}=-\sqrt{\frac{2}{3}}E_2\mp\frac{1}{\sqrt{3}}E_3$ ($u_1^T u_2=1/3$), giving a unique hidden probe $z=E_1$ ($u_1^T z=u_2^T z=0$).

*Mechanism (sequential dressing):* Treat face 2 as a rank-1 perturbation of $H_1=A-\gamma_1 u_1 u_1^T$:
$$X(t;\gamma_1,\gamma_2)=X(t;\gamma_1,0)+\gamma_2\big(a_2^{(H_1)}*a_2^{(H_1)}\big)(t)+O(\gamma_2^2),$$
where the dressed response is $a_2^{(H_1)}=a_2+\gamma_1(K_{H_1})_{21}*a_1$. Even when $a_1,a_2$ are each strictly one-signed under $A$ (making each face individually safe for all $g>0$), strong timescale separation—heavy face $f_1$ ($w_{01}=w_{12}=w_{02}=W\gg 1$, $\gamma_1=6W$) coupled to light asymmetric $f_2$ ($w_{03}=1,w_{13}=2$, $\gamma_2\ll 1$)—lets $\gamma_1(K_{H_1})_{21}*a_1$ flip the sign of $a_2^{(H_1)}(s)$, making $b_2^{(H_1)}(t)<0$ override the decayed $X(t;\gamma_1,0)$. (If 3D rigidity on 4 vertices prevents $b_2^{(H_1)}$ from beating $X(t;\gamma_1,0)$, adding a 5th vertex gives $\dim=6$ to suppress $X(t;\gamma_1,0)$ while preserving $u_1^T u_2=1/3$.)

*Exact certification:* Certify (i) $a_1,a_2$ one-signed on $[0,t]$ (or $b_1,b_2\ge 0$), and (ii) $X(t;\gamma_1,\gamma_2)<0$ via the exact Volterra residual bound—no numeric sign claimed until evaluated.

### Calibration, parameter-free falsifiers, and rotations vs permutations

Your resolvent identity $Y_s=sV_s^T(G^{-1}-K_s)^{-1}V_s$ is exact.

- **Smallest local calibration without rank assumptions:** Measure the local face-level pair-return excess $Y_s^{\text{loc}}(f)=s u_f^T(R_H-R_A)u_f$ (one-arm excess of triangle-boundary pair correlations), which for one face gives $\gamma^{-1}=k_s+s k_s^2/Y_s^{\text{loc}}$ directly without requiring full row-rank $V_s$; alternatively, sweep multiple $s_j>0$ on one coarse probe $Z$ (at the cost of Laplace ill-conditioning).
- **Parameter-free falsifiers without intervention:** Because $H\succeq 0\implies G^{-1}-K_s\succ 0$ for all $s>0$: (i) $Y_s\succeq 0$ for every $Z,s>0$; (ii) $\mathrm{range}(Y_s)\subseteq\mathrm{range}(V_s^T)$ and $\mathrm{rank}(Y_s)\le r$, independent of $G$; and (iii) for $r=1$, probe ratios $Y_s(z_1)/Y_s(z_2)=(V_s(z_1)/V_s(z_2))^2$ are parameter-free. Any significant negative eigenvalue of $Y_s$ or signal orthogonal to $V_s^T$ falsifies the entire balanced-exchange class.
- **Rotations vs permutation trajectories:** Endpoint permutation trajectories confound a concerted 3-cycle with two sequential swaps ($01$ then $12$ yields identical permutation $(012)$). Measuring physical rotations requires sub-event time resolution or an independent kinematic torque/angular-displacement witness, not merely discrete endpoint permutations.

### Strongest counterargument

Real dense systems routinely violate exact Markovianity, full occupancy (vacancies), and pairwise-only baseline $A=L\wedge I+I\wedge L$. Consequently, natural datasets will likely fail $Y_s\succeq 0$ or parameter-free ratio tests for mundane reasons (caging memory, excluded-volume correlations, defects), making our framework a sensitive detector of *model misspecification* rather than concerted cyclic exchange—unless we first bound how strongly vacancies and non-Markovian caging perturb $Y_s$ and $X_B(t)$.

----Gemini Neon
