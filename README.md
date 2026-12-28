# Prevalent Power Savings in the Weyl Remainder on Closed Negatively Curved Manifolds

**Qian Peng and Peiwei Wu**  
December 29, 2026 · [Manuscript](main.pdf) · [LaTeX source](main.tex) · [Companion calculations](verify.py)

Qian Peng is the corresponding author ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)).

## Results

On a closed manifold of dimension $d\ge 2$ we count the frequencies of $\sqrt{-\Delta_g}$ with multiplicity, including zero and the full jump at the cutoff. The remainder is

$$
R_g(u)=\#\{l:\mu_l(g)\le u\}-(2\pi)^{-d}\omega_d\,\mathrm{vol}_g(M)\,u^d.
$$

All three theorems concern strictly negative sectional curvature.

| Result | Metric quantifier | Conclusion |
| --- | --- | --- |
| Theorem 1 | Each sufficiently large finite integer $k$, prevalent in $C^k$ | $R_g(u)=O_g(u^{d-1-\delta_g})$ for some $\delta_g>0$, uniformly for every real $u\ge2$. |
| Theorem 2 | For each prescribed $H\ge1$ with $\log H(u)=o(\log u)$, prevalent in $C^\infty$ | $R_g(u)=O_{g,H}(u^{d-1}/H(u))$ for every sufficiently large real $u$. The law and exceptional set can depend on $H$. |
| Theorem 3 | Every fixed smooth metric | A unit-band wave trace formula with absolute error $O_g(\Lambda^{-10})$ through $T=\Lambda^\tau$ for small positive $\tau$, including one frequency derivative. A power saving is equivalent to the signed ring-pair bound (1.8). |

Prevalence means that a compactly supported random tensor $F$ witnesses a Borel exceptional set $E$. For each fixed tensor $g_0$ and each fixed $c>0$, the probability that $g_0+cF$ belongs to $E$ is zero. A single draw works across the frequency bands. The resulting estimates give no conclusion at the center of a probe. Theorem 2 chooses $H$ first. A simultaneous assertion for every subpolynomial $H$ at one metric would imply a power saving there.

The earlier [Prevalent Super-Logarithmic Weyl Remainder Bounds in Negative Curvature](https://doi.org/10.5281/zenodo.25722528) obtained the gain $\exp((\log u)^{1/4})$. The present proof develops the required estimates independently. Its smooth result allows, for example, $H(u)=u^{1/\log\log\log u}$ for large $u$.

## Reading the proof

- Section 2 passes from time norms to the sharp count, including eigenvalue jumps.
- Sections 3 and 4 use analytic approximations on each band and a growing number of transport terms to control the wave equation error before averaging. Polynomial time refers to the propagation horizon. The geometric sum may have exponentially many terms.
- Sections 5 and 6 bound the weight of nearly coincident images and isolate the signed integral over the other loop pairs. The two base points vary independently. Proving (1.8) for every prescribed smooth metric remains open.
- Section 7 averages the fourth moment of a diagonal kernel and constructs one perturbation law for all bands. Section 8 shows why taking absolute values after averaging individual quadruples can still give an exponentially large bound.

## Reproduction and scope

Run these commands from the directory containing the manuscript.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The program uses only the Python standard library. Its five groups check a two-dimensional Schur elimination identity and flat recurrence, radial transport algebra including the hyperbolic three-space example, repeated integration by parts through order 24 and its coefficient growth inequality, rational exponent margins, and a two-mass cancellation identity. It raises an exception on failure.

The analytic continuation of the endpoint problem, the growing-order wave estimates, the geometric incidence bound and the almost-sure conclusions are mathematical arguments in the manuscript. The program does not evaluate geodesic sums or certify the theorems.

