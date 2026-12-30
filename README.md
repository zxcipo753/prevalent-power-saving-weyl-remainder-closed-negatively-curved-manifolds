# Prevalent Power Savings in the Weyl Remainder on Closed Negatively Curved Manifolds

**Qian Peng and Peiwei Wu**  
December 29, 2026 · [Manuscript source](main.tex) · [Companion calculations](verify.py) · [Published editions on Zenodo](https://doi.org/10.5281/zenodo.25726365)

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

This expanded source treats the two-point spectral function, scalar perturbations and higher moments. The Zenodo link identifies the archive of published editions. The new estimates below refer to the source in this directory.

## Sharp counts and spectral projectors

Let $M$ be closed of dimension $d\ge2$ and let $g$ have strictly negative sectional curvature. The count uses the frequencies of $\sqrt{-\Delta_g}$ with multiplicity, including zero and the entire jump at the cutoff. Put

$$
R_g(u)=\#\{l:\mu_l\le u\}-(2\pi)^{-d}\omega_d\,\mathrm{vol}_g(M)\,u^d .
$$

| Result | Metrics | Bound |
| --- | --- | --- |
| Theorem 1 | Prevalent in each finite $C^k$ with integer $k\ge k_0(d)$ | $R_g(u)=O_g(u^{d-1}/K(u))$ with $K(u)=u^{10^{-8}/k}$ for every real $u\ge2$. The exponent requires no common curvature pinching. |
| Theorem 2 | Prevalent in $C^\infty$ for each prescribed $H\ge1$ with $\log H(u)=o(\log u)$ | $K=H$ in the same estimate for every sufficiently large real $u$. The law and exceptional set may depend on $H$. |
| Theorem K | The same sets of metrics | The same error applies uniformly to the sharp spectral projector kernel after subtraction of the local Euclidean ball integral. Spatial derivatives of total order $j$ cost a factor $u^j$, for every fixed $j$ in the smooth case and for $k\ge k_0(d,j)$ in finite regularity. |
| Theorem F | Each of the two regularity regimes | One scalar law works for every fixed positive definite tensor direction and for logarithmic conformal factors in each fixed conformal class, restricted to negative curvature. |
| Theorem 3 | Every prescribed smooth negatively curved metric | The unit-band trace formula (1.7) has absolute error $O_g(\Lambda^{-10})$ through polynomial time for small exponents, also after one frequency derivative. A power saving for the count with some positive exponent is equivalent to the one-sided signed estimate (1.8). Section 6 gives an equivalent test using the unnormalized integral norm of the positive part at some fixed finite exponent. |

In Theorem K the local term is

$$
\frac{\chi_0(r)}{(2\pi)^d}\int_{|\xi|\le u}e^{ir\xi_1}\,d\xi,\qquad r=d_g(x,y),
$$

where the smooth cutoff equals one near zero and is supported below the injectivity radius. The estimate includes all pairs of points and all spectral jumps. Integrating on the diagonal recovers the count.

For each fixed translate and positive scale, a single compactly supported random tensor works on all bands. The probability-one event can depend on those fixed data. Section 7 gives a common set for every exponent strictly below $1/(39\,813\,120k)$ in finite regularity and a common smooth law for any prescribed countable family of subpower gains. Neither argument gives a fixed positive power in the smooth topology.

## How the proof works

Sections 2–4 use a short-time expansion, elliptic comparison of smoothed kernels and a growing number of transport terms. The boundary value problem for a geodesic stays well conditioned on restriction to a prefix. Section 5 measures propagation and loss of weight in the same transverse expansion parameter. In Section 7 high moments cover the two endpoints, time and frequency. The net is taken on the exact kernel, whose continuity survives changes in the list of contributing rays.

[The earlier Weyl estimate](https://doi.org/10.5281/zenodo.25722528) used weighted four-ray matching, deletion of repeated intervals and averaging one row of perturbations for the sharp count. Its stated smooth gain is $\exp((\log u)^{1/4})$. [The entropy paper](https://doi.org/10.5281/zenodo.25721601) treats localized length variation and logarithmic conformal factors. [Orbital counting](https://doi.org/10.5281/zenodo.25724585) uses high moments for unweighted open arcs. [Critical spectral clusters](https://doi.org/10.5281/zenodo.25729019) treats directional estimates for shrinking-window operator norms. Section 1 explains the roles of these related arguments.

## Limits of termwise averaging

- **Theorem O and Proposition 9.** At polynomial times, groups of based loops agree in length to any prescribed inverse power throughout a compact smooth family. The integrated lower bound survives moving rings and grouping by length records. At a single base point the mixed terms must cancel an exponentially large contribution. The signed criterion for the trace uses two independently integrated base points.
- **Theorem J.** At inverse-power resolution the phase Jacobian has subpolynomial effective rank for bounded smooth directions and rank $O((\log\Lambda)^d)$ for directions uniformly bounded on a fixed complex tube. The full distinct list requires natural row weights and polynomially many columns. The examples giving large least singular values use selected unweighted loops. Chebyshev tests and maximal determinant selection give a lower bound for width-one Gaussian columns.

## Companion calculations

Run the following command in this directory.

~~~sh
python3 -I -B -W error verify.py
~~~

The program uses the Python standard library. Its twelve groups check finite polynomial identities, rational exponent margins and small combinatorial models. They include integration by parts through order 24, all directed target choices on up to six sources, a quadratic neighbor iteration, stopping and product counts, a degree-eight Gaussian moment model, column selection and sampled Chebyshev inequalities. The script does not compute spectra or establish the geometric, analytic or probabilistic theorems.

The manuscript uses a single LaTeX source with an internal bibliography.
