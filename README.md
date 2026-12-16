# Sharp penalized Migdal–Eliashberg pairing ceilings and exact reciprocal multiband rigidity

**PC-001894 · Linear pairing onset.** What is the largest $T_{\rm lin}/\sqrt A$ when each phonon row has Hopfield moment $M=2\int\omega\,dG\le A$? We keep the same symmetric Coulomb penalty $2\mu^*cc^t$ on both sides of the comparison. The mask is any common finite-support vector with $0\le c_n\le1$. The equations assume even frequency, flat electronic density and infinite electronic bandwidth. See [the proof](PROOF.md) for the operator domain and all estimates.

## Results

- **Capped.** For $0<\lambda=2\int dG/\omega\le L$, $L\ge3/2$, and $0\le\mu^*\le3/20$, the maximum is attained at $G_E=(L\Omega/2)\delta_\Omega$, $\Omega=\sqrt{A/L}$. This includes leading compressions of size at least three; for two modes use $\mu^*\le7/50$. The scalar maximizer is unique for a fixed mask. With a common moving mask, even at cutoff jumps, the optimality inequality applies separately to bottom $\le0$ and strictly negative onset. It does not identify the two onset sets.
- **Uncapped.** For every fixed mask and $0\le\mu^*\le1$, the sharp supremum over all finite couplings is $C_*\sqrt A$ in temperature units. Section 4 gives $C_*$ by a compact Rayleigh quotient. No finite coupling attains it; $A\delta_\epsilon/(2\epsilon)$ approaches it as $\epsilon\downarrow0$. Both fixed-mask ceilings are strictly below their unpenalized counterparts when the mask is nonzero and $\mu^*>0$.
- **Reciprocal anisotropic bands.** For finitely many patches with detailed balance, both ceilings are sharp under maximum-row budgets. With fixed mask and no extra penalty, capped equality requires and suffices that one connected component consist entirely of Einstein rows. Individual edges need not be unique. Uncapped nonattainment persists. The reduction works for complex and sign-changing gaps.

The proof removes the first transfer exactly, then bounds the residual by a weighted Schur estimate on the entire space. It needs no positivity assumption on a penalized gap. These results neither bound equilibrium phase coherence or vortex unbinding nor address finite electronic bandwidth. A pressure-dependent microscopic bound on $A$ remains open: scaling all phonon frequencies and masses together preserves coupling and rescales $\sqrt A$ and the fixed-mask onset equally.

## Comparison and references

Davis Rens, *The Coulomb pseudopotential and the optimality of the Einstein spectrum for the linear Eliashberg ceiling*, DOI `10.5281/zenodo.24416391` (v2.0.0, `IsNewVersionOf` `10.5281/zenodo.24409773`, v1.0.0), §2 and Theorem 8.11: fixed moment and coupling, $0.3\le\lambda\le3$, $\mu^*/\lambda\le1/64$, common cutoff. With $M=A$, $\lambda=L$, his $q_R=(2\pi T/\Omega)^2=\lambda/q$ and $R=\omega_c/\Omega$; weighting his law $2dG/(\lambda\omega)$ by $\omega^2/\Omega^2$ gives ours. Use the same strict cutoff on both indices. For $M>0$ generally $q_R=\lambda A/(Mq)$. Section 3 proves the comparison for his strict-negative convention without continuity at a cutoff jump.

On $\lambda=L\in[1.5,3]$ the gain in the **certified ratio range**, not temperature, is $(0.15/L)/(1/64)=9.6/L$: **6.4× at 1.5 and 3.2× at 3**. We also allow arbitrary slack $0<\lambda\le L$, unused moment and arbitrary common finite symmetric masks of the stated form. Keep the absolute repulsion and physical cutoff fixed, not each competitor's scaled cutoff. This does not cover the lower-coupling portion of that theorem at its own cap or supersede special cutoff results. The uncapped optimization and reciprocal row equality question differ from fixed-coupling optimality. No priority claim is intended.

- D. Rens, `arXiv:2611.20496`, Corollary 9, carries over an unpenalized bound by subtraction; `arXiv:2611.21773` treats nonlinear condensation energy at vanishing pseudopotential.
- M. K.-H. Kiessling, B. L. Altshuler and E. A. Yuzbashyan, `arXiv:2409.00533v2`, `arXiv:2409.00532`, `arXiv:2409.02121`: compact stability operators for the gamma model, dispersive phonons and Einstein phonons, respectively. The unpenalized gamma-two kernel is an antecedent of §4.
- P. B. Allen and R. C. Dynes, Phys. Rev. B **12**, 905 (1975); R. Combescot, Phys. Rev. B **51**, 11625 (1995): strong-coupling behavior. J. E. Moussa and M. L. Cohen, `cond-mat/0607832`, Eqs. 7–11, discuss moment bounds and Coulomb fits.
- F. Marsiglio, `arXiv:1911.05065`, Eqs. 22–23, gives the Matsubara normalization; a cutoff on the summed index alone is not our symmetric penalty.
- T. Hazra, N. Verma and M. Randeria, `arXiv:1811.12428`, and D. Mao and D. Chowdhury, `arXiv:2209.06817`, `arXiv:2304.07318`, concern optical weight, response and stiffness. C. Hainzl and R. Seiringer, `arXiv:1511.01995`, Theorem 3.1, discuss a linear criterion in BCS theory. These are distinct physical questions.

## Offline reproduction

With Python 3 and the dependencies installed (tested: SymPy 1.14.0, python-flint 0.9.0, NumPy 2.5.5), run from this directory with assertions enabled:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 certify_tc_bound.py
shasum -a 256 -c SHA256SUMS
```

The script writes sorted `results/certificate.json` and prints `ALL CHECKS PASSED` on success. The manifest covers all files except itself. The JSON records verified bounds rather than machine-dependent floating estimates. Two rational Schur enumerations, symbolic identities, signed minors, 486 mixture checks and 16,705 endpoint pairs supplement the analytic proof. The 400 seeded three- and four-band tests are diagnostics, not interval proofs. Their scaled error is the absolute square-identity discrepancy divided by one plus the absolute row contribution plus edge energy.

For $c=(1,1,0,\ldots)$ and $\mu^*=0.1$, the **two-mode** optimum at $L=3/2$ is enclosed by

`0.1025945713572794145655260715293629894901677337271400277435913666528350 +/- 4.83e-73`.

**Infinite** results, using a 128-mode head with analytic tail control, Arb elimination and independent congruence and negative-vector tests:

| Model | Open threshold bracket | Closed ratio enclosure | Containing interval |
|---|---|---|---|
| $L=3/2$ | (1.96, 1.9673) | [0.11347098, 0.11368211] | 0.114 ± 0.000530 |
| No cap | (0.949, 0.94971) | [0.16331445, 0.16337554] | 0.1633 ± 0.0000756 |
