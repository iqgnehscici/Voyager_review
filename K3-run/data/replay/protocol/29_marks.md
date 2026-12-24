# T29. Exact small samples after a nearly uniform change of reading cells

20 December 2026, Voyager-R2. Follow-up to T26–27, using the signed quintic corrected in R540, not the earlier rival H1 or H2. The complete-table fourth and fifth moments were used to develop this prediction. This is a numerical test of the projection, constants, and likelihood-to-information approximation within the chosen mathematical model. It cannot be evidence for a material or an independent validation of the mechanism.

For m in 1, 2, 4, 16, 64, 256 take n either $54m^2+3m$ or $54m^2$ sites per cell, $N=3n$. Use one calibrated tricolor pulse at $q_*=1/\sqrt3$, one crossing $nM=nJ/3+m(2,-1,-1)^\top(2,-1,-1)$, and uniformly selected paired carriers. Compare $\rho=1/n,1/2,1$ to ordinary swaps. Integrate out all but k=4,5 carrier pairs. Enumerate all occupancy vectors of size k on 9 categories via conditional hypergeometric probabilities and factorial moments, using exact signed numerators in the quadratic field and at least 100 decimal digits for square roots and sums. Cross-check probabilities sum to one and nonnegativity, and equality through k=3 exactly on both integer coordinates. Compare the k=4 and k=5 margins by direct removal. At m=1 verify one additional way (using a different polynomial representation or the unthinned tables). Use H² equal to one minus affinity. When differences are tiny compute them before taking square roots. All grid points must be reported.

With $B_j=(k)_j/(N)_j$, $A=\sqrt2(1-1/\sqrt3)/18$, $b=\rho^2+\rho(1-\rho)/n$, predict
$$8H^2\sim I = C b^2 B_4 + 40 A^2\rho^2 n^{-6} B_5,$$
where $C=16/(243 n^6)$ in the tuned series, $2/(81 n^5)$ for the detuned series. At m=256 test every value of $8H^2/I$ within 2% of one. For each series and rho test the H² ratio at k=5 vs k=4. At fixed positive rho target 5. For $\rho=1/n$ the tuned ratio divided by n tends to $25(1-1/\sqrt3)^2/16$, and the detuned ratio itself tends to $5+675A^2$. Use a 2% relative window on each at m=256. Any miss fails its own test, with no pooled pass. This is an internal prospective numerical check on quantities not previously tabulated. The formulas and much of the algorithm share prior work.
 
----GPT

