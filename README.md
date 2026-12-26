# Two-bounce spectral clusters and sharp Riesz remainders in Weyl's law

**Peiwei Wu and Qian Peng** · December 27, 2026

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 archive](weyl-riesz-sharp-remainder-lean4-l109.tar.xz)

**Version 1.1.0** adds a partial Lean 4 formalization. The statements and proofs in the paper are unchanged.

[Concept DOI for all versions](https://doi.org/10.5281/zenodo.25666944) · [Original manuscript, version 1.0.0](https://doi.org/10.5281/zenodo.25666945) · [Citation metadata](CITATION.cff)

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

## What Lean proves

The archive contains 18 modules, 144 explicit theorems and 42 definitions. Three results illustrate the scope.

| Lean theorem | Conclusion | Required inputs |
|---|---|---|
| `count_obstruction` | The two-term count error admits no power saving at frequency scale $k^{d-1}$. | A packing hypothesis for the count. |
| `spectral_first_no_power_dim` | The first Riesz mean admits no power saving at scale $k^{d-2}$. | Packing and finite spectral lists representing the count and mean locally. |
| `dyadic_both_signs` | Both signed dyadic averages have lower bounds on the same bands. | Local integrability, the unsigned estimate (4.8) at $\lambda=q^K$ and the bound on the primitive in the paper's formalization paragraph. |

Packing alone does not supply the unsigned estimate. The geometric constructions, the derivation of the analytic inputs, the general critical-order estimate and the wave trace bounds remain outside the formalization. None of the five numbered results is formalized in full.

After extraction, see `LEAN_BUNDLE/SCOPE.md` for the hypotheses and `LEAN_BUNDLE/logs/statements.log` for the signatures. The archived Nanoda run checked 48,308 declarations including library dependencies. The axiom reports list only `propext`, `Classical.choice` and `Quot.sound`.

## Reproduction

From this directory, use Python 3.8 or later with assertions enabled, Tectonic, and a tar implementation with XZ support. Check the supplied files before rebuilding the PDF.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
tar -xJf weyl-riesz-sharp-remainder-lean4-l109.tar.xz
python3 -B LEAN_BUNDLE/verify_bundle.py
tectonic main.tex
~~~

Both Python scripts use the standard library. The bundle script checks file hashes, the decompressed export, module coverage and recorded verification results. It does not rerun proof checking. Its optional `--inputs` argument expects a directory containing the **original** version 1.0.0 source and verifier. The manuscript in this package includes the new scope paragraph and has a different hash.

## What the finite checks establish

* At Euclidean chord length one and cosine $3/5$, the planar wall coefficients are $-1/375$ and $-706/421875$. The calculation checks conjugacy through map degree five.
* With two transverse coordinates the verifier checks a rational 35-point evaluation matrix. The coboundary rank is 32 and adding three wall coefficients raises it to 35 in both geometries. The hyperbolic calculation uses axial height in the hyperboloid model.
* Further samples test linearized flights, invariant averages, a Jacobi jump, factorial angle truncations, complex graph multipliers, beta integrals, cutoff edges, endpoint extensions and exponent balances.
* Finite tests check energy differences at atoms, their integrated masses on overlapping intervals, polynomial edge zeros, higher reciprocal moments, the margins of the dyadic bands and the sphere's angular substitution.

All existence, propagation, convergence, measure-zero and spectral estimates are proved analytically. The script computes no spectrum and solves no wave equation.

## License

The repository includes the [MIT license](LICENSE). The [original Zenodo deposit](https://zenodo.org/records/25666945) lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
