# Prevalent Power Savings in the Weyl Remainder on Closed Negatively Curved Manifolds

**Qian Peng and Peiwei Wu**  
December 29, 2026 · [Paper](main.pdf) · [LaTeX source](main.tex) · [Companion calculations](verify.py) · [Zenodo archive for all releases](https://doi.org/10.5281/zenodo.25726365)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

## Sharp counts

Let $M$ be a closed manifold of dimension $d\ge 2$ and $g$ a metric of strictly negative sectional curvature. We count the frequencies of $\sqrt{-\Delta_g}$ with multiplicity, including zero and the full jump at the cutoff. The remainder is

$$
R_g(u)=\#\{l:\mu_l(g)\le u\}-(2\pi)^{-d}\omega_d\,\mathrm{vol}_g(M)\,u^d.
$$

| Result | Quantifiers | Conclusion |
| --- | --- | --- |
| Theorems 1 and F | Every finite integer $k\ge k_0(d)$, prevalent in $C^k$ | $R_g(u)=O_g(u^{d-1-\delta_k})$ for every real $u\ge2$ with $\delta_k=10^{-18}/k$. The exponent is independent of the metric and its curvature pinching. |
| Theorem 2 | For each prescribed $H\ge1$ with $\log H(u)=o(\log u)$, prevalent in $C^\infty$ | $R_g(u)=O_{g,H}(u^{d-1}/H(u))$ for every sufficiently large real $u$. The law and exceptional set can depend on $H$. |
| Theorem 3 | Every prescribed smooth metric | The unit-band trace formula (1.7) has absolute error $O_g(\Lambda^{-10})$ up to time $T=\Lambda^\tau$ for small positive $\tau$, also after one frequency derivative. A power saving with some positive exponent is equivalent to the one-sided signed bound (1.8) for separated loop pairs. |

A compactly supported random tensor $F$ witnesses a Borel exceptional set $E$. For each fixed tensor $g_0$ and $c>0$, the probability that $g_0+cF$ belongs to $E$ is zero. One draw works across the frequency bands. The constant and first good band in Theorem F may depend on the geometry. The threshold $k_0(d)$ is existential.

## Relation to earlier work

[Full Ruelle entropy and prevalent quantum unique ergodicity in negative curvature](https://doi.org/10.5281/zenodo.25721601) used localized length variation and comparison of two trajectories. [Prevalent Super-Logarithmic Weyl Remainder Bounds in Negative Curvature](https://doi.org/10.5281/zenodo.25722528) developed four-ray matching, deletion of repeated intervals, conditioning on a row of perturbations, the fourth moment and jump recovery. Its stated smooth gain is $\exp((\log u)^{1/4})$. Section 1.3 explains how changing scales in that proof gives Theorem 2.

Sections 3–4 retain a growing number of transport terms to control the total wave equation error before averaging. Section 5 measures both propagation and weight decay by transverse expansion, which gives a uniform exponent in Section 7. Section 6 keeps the two base points independent in the signed pair criterion. Polynomial time describes the propagation horizon. The sum can contain exponentially many terms.

## Limits of termwise averaging

- **Theorem O, Section 9.** For $T=\Lambda^\tau$ and any fixed accuracy exponent $A>0$, an exponentially weighted collection of based loops in a narrow reference ring has pairwise length differences at most $\Lambda^{-A}$ throughout a compact smooth family of fixed size. The collection may change with the band and accuracy. Proposition 9 gives a time-integrated exponential lower bound when the modulus is taken after averaging each separated quadruple, even as the rings move.
- **Theorem J, Section 10.** At inverse-power resolution the phase Jacobian has subpolynomial effective rank for bounded smooth directions and rank $O((\log\Lambda)^d)$ for directions uniformly bounded on a fixed complex tube. These bounds hold for polynomial-sized matrices and for the full list of distinct labels with the natural row weights. Selected unweighted loops in a single ring exhibit large submatrices. The analytic lower and upper powers of the logarithm differ.

Different classes of loops can still cancel. A power saving for prevalent smooth metrics and a proof of (1.8) for every prescribed smooth metric remain open.

## Reproduction

Run from the directory containing the paper.

~~~sh
tectonic main.tex
python3 -I -B -W error verify.py
~~~

The script uses the Python standard library. It raises an exception on failure. Eleven groups of exact calculations cover the following steps.

| Sections | Finite checks |
| --- | --- |
| 2–4 | A two-dimensional Schur step, flat recurrence, radial identities, hyperbolic three-space example and forcing exponents |
| 5–7 | Incidence and time-scale inequalities, directed target choices through six sources, signed-pair arithmetic, integration by parts through order 24, coefficient growth and probability margins |
| 8–10 | Taylor record bounds, shell inclusion, a quadratic neighbor recursion, capped divided differences, stopping and pruning with finite budgets, product counts, a degree-eight Gaussian moment model, determinant selection, rank exponents and two-mass cancellation |

The script does not compute spectra or geodesic sums. The complex continuation, wave estimates, geometric counting, asymptotic approximation and prevalence statements rely on the proofs in the paper.
