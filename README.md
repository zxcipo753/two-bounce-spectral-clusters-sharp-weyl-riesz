# Two-bounce spectral clusters and sharp Riesz remainders in Weyl's law

Peiwei Wu and Qian Peng  
December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Results

Write $k_j^2$ for the Laplace eigenvalues, with multiplicities and any zero modes. At frequency $k$ the normalized energy mean of order $\gamma>0$ is $\sum_j(1-k_j^2/k^2)_+^\gamma$. Order zero counts $k_j\le k$. The paper uses the heat expansion through index $1+\lceil\gamma\rceil$ to define the error $\mathcal E_\gamma(k)$.

* **Theorem 1** shows that the two-term little-oh counting law is equivalent to $\mathcal E_\gamma(k)=o(k^{d-1-\gamma})$ at any fixed order $\gamma\ge0$. For each integer $r\ge2$ it guarantees an expansion through $k^{d-r}$ exactly for orders $\gamma\ge r-1$. The third term begins at order one.
* **Theorem 2** constructs one smooth strictly convex table in each dimension $d\ge2$ in each of Euclidean and hyperbolic space. The two-term law holds, and regular periodic orbits are at most countable modulo time translation. No positive power saving holds at any Riesz order, even for the dyadic averages of the positive and negative parts separately. The same table works for Dirichlet and Neumann conditions.
* **Theorem 3** gives $\mathcal E_\gamma(k)=O_\gamma(k^{d-1-\gamma}/(\log k)^{1+\gamma})$ under nonpositive sectional curvature and a positive semidefinite second fundamental form for the inward normal. This includes weakly dispersing walls.
* **Corollary 4** allows algebraic tables when the proposed power saving is specified in advance. The degree and the table may depend on that saving. The separate residual-set assertion in Section 4.5 assumes the planar density assertion cited there.
* **Theorem 5** allows the metric to vary. Given any positive function tending to zero, one smooth positively curved metric on the sphere defeats that rate at every order, also on its reflecting hemisphere. The metric depends on the function.

The examples in fixed Euclidean and hyperbolic metrics leave open a logarithmic bound for general smooth strictly convex containers. The dispersing estimate makes no claim of optimality.

## Reading the proofs

Section 2 identifies the coefficients, interpolates between integer orders and recovers the count by finite differences. Sections 3 and 4 synchronize the packet returns and project them onto short spectral intervals. Section 4.3 uses the combined mass of those intervals to detect oscillations of both signs. Section 4.6 applies the argument near the equator of a perturbed sphere.

Sections 5–7 prove the dispersing estimate. Section 5.4 extends the rays past the observation endpoints. Lemma 6.2 treats the union of the incident and reflected boundary supports, including points where only one cutoff is in transition. Section 7 uses the zero of the Riesz weight at each spectral edge and the corresponding reciprocal moment of the observation time.

## Reproduction

Run the following in this directory with Python 3.8 or later and Tectonic installed.

~~~sh
OMP_NUM_THREADS=1 python3 -B verify.py
tectonic -X compile main.tex
~~~

The verifier needs only the Python standard library and requires assertions to be enabled. The bibliography is included in the source. Tectonic may fetch TeX packages on a first build.

## What the checks establish

* At Euclidean chord length one and cosine $3/5$, the planar wall coefficients are $-1/375$ and $-706/421875$. The calculation checks conjugacy through map degree five.
* With two transverse coordinates the verifier checks a rational 35-point evaluation matrix. The coboundary rank is 32 and adding three wall coefficients raises it to 35 in both geometries. The hyperbolic calculation uses axial height in the hyperboloid model.
* Further samples test linearized flights, invariant averages, a Jacobi jump, factorial angle truncations, complex graph multipliers, beta integrals, cutoff edges, endpoint extensions and exponent balances.
* Finite tests check energy differences at atoms, their integrated masses on overlapping intervals, polynomial edge zeros, higher reciprocal moments, the margins of the dyadic bands and the sphere's angular substitution.

All existence, propagation, convergence, measure-zero and spectral estimates are proved analytically. The script computes no spectrum and solves no wave equation.
