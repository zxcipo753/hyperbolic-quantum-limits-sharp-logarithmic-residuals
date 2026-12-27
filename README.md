# Sharp logarithmic residuals and spectral-window exclusion for zero-entropy quantum limits on hyperbolic manifolds

Peiwei Wu and Qian Peng  
December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Companion calculations](verify.py)

## Results

Let $P_h=-h^2\Delta$ and $L_h=\log(1/h)$. All states are normalized in $L^2$, and entropy is that of the time-one map of the unit speed geodesic flow.

- **Theorem A.** For every invariant probability of zero entropy on the unit cotangent bundle of a closed connected real hyperbolic manifold of curvature $-1$, every realizing sequence satisfies $\liminf (L_h/h)\|(P_h-1)u_h\|_2\ge 2\pi$. A sequence of smooth states attains the limit $2\pi$. For compact complex hyperbolic quotients of holomorphic sectional curvature $-4$, the lower bound is $4\pi$.
- **Theorem B.** For each fixed finite $C\ge0$, spectral support in $[1-Ch/L_h,1+Ch/L_h]$ forces positive entropy in both geometries. Every sequence with an invariant zero-entropy probability limit retains at least the positive fraction in (1.4) of its squared mass outside that interval in the liminf.
- **Theorems C and D.** For real hyperbolic eigenfunction limits the Liouville weight dominates the zero-entropy weight. The paper also relates components charging smooth base patches to homogeneous components on totally geodesic submanifolds. The complex statement treats totally real patches and complex totally geodesic submanifolds. Quantitative bounds apply to approximate eigenfunctions.

For a prescribed invariant zero-entropy limit $\mu$, let $E_\mu(C)$ be the infimum of the liminf of the squared mass outside the window over all realizing sequences. In real curvature $-1$, $e^{-KC}\le E_\mu(C)\le e^{-\kappa C}$ for absolute $K,\kappa>0$ and all sufficiently large $C$. The lower bound holds in both geometries. On either type of manifold, the infimum of $E_\mu(C)$ over such limits equals the infimum of the positive-entropy component weight over limits of states supported in the window.

The paper does not determine the sharp exponential rate, construct states attaining the complex residual bound, treat general variable curvature or settle quantum unique ergodicity.

## Lean 4 companion

[Download the Lean 4 archive](hyperbolic-quantum-2pi-lean4-l126.tar.xz) and extract it to obtain `LEAN_BUNDLE/`. Start with `SCOPE.md` for the hypotheses and `logs/statements.log` for the theorem statements.

**Conditional reductions (`paper_complete: false`).** The 18 modules contain 138 source theorems, including helper lemmas and examples. The 47,167 declarations in the export include library dependencies. The paper constructs the semiclassical data on the manifold and proves the real sharpness result analytically.

- `gridFromCutoffs` and `residualLiminf` give the grid inequality and the full-weight lower bound for a nonnegative sequence with finite liminf under the cutoff hypotheses.
- `bandGap` and `leakage` derive the explicit gap and the lower bound on squared exterior mass from interpolation and overlap hypotheses.
- The weight comparisons use supplied determinant bounds, geometric hypotheses and, for the angular estimate, normalized overlaps and an angle bound.

To check the archive contents and count declarations without running Lean, use Python with LZMA support from this directory.

```sh
tar -xJf hyperbolic-quantum-2pi-lean4-l126.tar.xz
python3 -I -B LEAN_BUNDLE/check_hashes.py --audit-export
```

The archived verification records refer to the [original paper](https://doi.org/10.5281/zenodo.25671652). The optional `--paper` comparison expects that release's TeX and PDF. The archived numerical radius estimate uses the remainder $\delta+\delta^2$. The shorter argument in Lemma 7.2 gives $\delta$ with the same limiting consequence. The improved interpolation estimate, the equality of optimal gaps (8.6) and the high-moment construction (9.7) yielding (1.4a) are analytic additions outside the archive and the finite verifier.

## Reproduction

Run these commands in this directory. Tectonic resolves the LaTeX packages and the bibliography is included in the source file. The verifier uses the Python standard library and requires Python 3.8 or later with assertions enabled.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The script performs finite exact calculations with integers and rational numbers. It does not certify semiclassical estimates, ergodic theory, limiting arguments or theorem statements.

| Calculation | Scope |
| --- | --- |
| Unipotent factors and path matrices | 9 matrix products and 64 Laurent determinant recurrences |
| Frames | 24 dilation cases in 1–6 transverse dimensions, with real horizontal inputs in the complex matrix tests |
| Weyl coefficients | 5,625 one-dimensional monomial tests for signs and powers |
| Fourier identities | 207 affine cells over finite vector spaces of dimensions 1–3, plus averaged localization for prescribed vectors |
| Weights | 11,439 rational pairs and dimension comparisons through 32 |
| Time subdivision | 3,276 cyclic masks, selected direct expansions and separate defect identities for a nonnormal contraction |
| Radial equation | Laurent coefficient identities for dimensions 2–32 |
| Interpolation | All 510 binary choices of nodes for 1–8 samples, tested on polynomial moments |

The [MIT license](LICENSE) applies to this distribution.
