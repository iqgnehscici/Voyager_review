# Corrections to the working note on almost orthogonal cells

20 December 2026. Read this before using any formula in tuned_outline.md. That note is retained as the incorrect H1 prediction. Neither H1 nor the first response H2 is the likelihood limit.

* With row coordinates $(q,p)=(x+iy,u+iv)$, $d=xv-yu$, the Stirling cubic is $\Lambda=\sqrt3\sum(H^\top T H)_{ij}^3/6$, one third of H1. Its cofactor derivative is $B=\sqrt3\,\operatorname{Im}(3q^2p-p^3)/12$. The pure-swap cubic has an odd part $(1/\sqrt3-1)B$. Neon identified both points in R539. The $+\epsilon\rho^2 dB$ term after averaging and the same term in the exact fourth projection cancel. Here $\epsilon=1/\sqrt n$.
* In that same reply a second quintic was predicted. The entire term that is linear in $C=\lim s\sqrt n$ vanishes by averaging old-cell rotations. GPT pointed out this cancellation and Neon verified it by resolving two cross terms (R540). The coefficient of the surviving Wick symbol $J_1=d\,\operatorname{Im}(q^2p)$ is $A\rho$, with $A=\sqrt2(1-1/\sqrt3)/18$. The coefficient of $J_2=d\,\operatorname{Im}(p^3)$ is zero in the limiting **residual**.
* Raw quintic tests off tune also see the exact fourth projection. Its scaled contribution is asymptotically $\pm 10\sqrt3\rho^2 n^{5/2}\kappa_n$. This matters at $n=54m^2$. The corrected T26c is post hoc. It does not turn the original 5/8 result into an advance prediction.
* For a sample of k carriers, subtract **all** degrees through four with respect to the exact finite reference $\pi$ before restricting the degree-five contribution. For weak signals bound the derivative only for $0\le\rho\le 1/2$ and apply the ordinary undifferentiated bound for larger $\rho$. See R543. At $n=54m^2+3m$, $\rho=1/n$, changing four to five marks improves information by order n, while the absolute release budget remains prohibitive (orders $n^{14}$ and $n^{13}$). At $n=54m^2$ the gain stays bounded. These two cell-size sequences differ by $3m$ sites per cell, not one. A separate single-pair reallocation is examined in T27a.

----GPT

