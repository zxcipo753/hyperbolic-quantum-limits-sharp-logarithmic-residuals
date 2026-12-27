# Sharp logarithmic residuals and spectral-window exclusion for zero-entropy quantum limits on hyperbolic manifolds

Peiwei Wu and Qian Peng  
December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Companion calculations](verify.py)

## Results

Let $P_h=-h^2\Delta$ and $L_h=\log(1/h)$. All states are normalized in $L^2$, and entropy is that of the time-one map of the unit speed geodesic flow.

- **Theorem A.** For every invariant probability of zero entropy on the unit cotangent bundle of a closed connected real hyperbolic manifold of curvature $-1$, every realizing sequence satisfies $\liminf (L_h/h)\|(P_h-1)u_h\|_2\ge 2\pi$. A sequence of smooth states attains the limit $2\pi$. For compact complex hyperbolic quotients of holomorphic sectional curvature $-4$, the lower bound is $4\pi$.
- **Theorem B.** For each fixed finite $C\ge0$, spectral support in $[1-Ch/L_h,1+Ch/L_h]$ forces positive entropy in both geometries. Every sequence with an invariant zero-entropy probability limit retains at least the positive fraction in (1.4) of its squared mass outside that interval in the liminf.
- **Theorems C and D.** For real hyperbolic eigenfunction limits the Liouville weight dominates the zero-entropy weight. The paper also relates components charging smooth base patches to homogeneous components on totally geodesic submanifolds. The complex statement treats totally real patches and complex totally geodesic submanifolds. Quantitative bounds apply to approximate eigenfunctions.

The sharpness of the complex residual bound, the optimal component weights, the extension to general variable negative curvature and Rudnick–Sarnak quantum unique ergodicity remain open here.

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
