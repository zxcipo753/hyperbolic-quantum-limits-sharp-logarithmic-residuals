#!/usr/bin/env python3
"""Finite exact checks for the companion manuscript. No eigenfunction or analytic theorem is tested."""
import os
os.environ["OMP_NUM_THREADS"] = "1"

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Assertions are required. Run without -O.")


def transpose(A):
    return [list(row) for row in zip(*A)]


def mm(A, B):
    assert len(A[0]) == len(B)
    cols = transpose(B)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]


def diag(vals):
    return [[v if i == j else 0 for j in range(len(vals))] for i, v in enumerate(vals)]


def block(B, C):
    return [x + y for x, y in zip(B, C)]


def plus(x, y):
    return [a+b for a, b in zip(x, y)]


def scale(s, x):
    return [s*a for a in x]


def lorentz(b):
    J = diag([0] + [1]*b + [0])
    J[0][-1] = J[-1][0] = -1
    return J


def upper(v):
    N = diag([1]*(len(v)+2))
    N[0][1:-1] = v
    for i, x in enumerate(v, 1):
        N[i][-1] = x
    N[0][-1] = sum(x*x for x in v)/Q(2)
    return N


def complex_upper(v, t):
    # Realification of a complex horospherical matrix, v real, center i*t.
    A = upper(v)
    B = diag([0]*len(A))
    B[0][-1] = t
    return block(A, [[-x for x in row] for row in B]) + block(B, A)


def group_and_path_tests():
    # The Mautner matrix identity used for the full real horosphere.
    def upper2(t):
        return [[1, t], [0, 1]]
    def lower2(t):
        return transpose(upper2(t))
    for d, s in product([Q(1), Q(11, 5), Q(3, 7)], [Q(1, 3), Q(-5, 2), Q(2, 13)]):
        assert mm(upper2((d-1)/s), mm(lower2(s), upper2((1/d-1)/s))) == [[d, 0], [s, 1/d]]
    # Characteristic determinants for the unweighted path. For the
    # matrix with off-diagonals 1/2 this tests the doubled variable.
    # At X = t + t^-1 the nth determinant is sum_{i=0}^n t^(n-2i).
    prev, curr = {}, {0: 1}
    for n in range(1, 65):
        nxt = {}
        for j, a in curr.items():
            for power in (j-1, j+1):
                nxt[power] = nxt.get(power, 0)+a
        for j, a in prev.items():
            nxt[j] = nxt.get(j, 0)-a
        assert nxt == {n-2*i: 1 for i in range(n+1)}
        prev, curr = curr, nxt
    return 9, 64


def frame_tests():
    checks = 0
    for b in range(1, 7):
        v = [Q((-1)**j*(j+3), j+1) for j in range(b)]
        w = [Q(2-j, j+2) for j in range(b)]
        J = lorentz(b)
        I = diag([1]*(b+2))
        U, S = transpose(upper(v)), upper(w)
        assert mm(upper(v), S) == upper(plus(v, w))
        assert mm(U, transpose(upper(w))) == transpose(upper(plus(v, w)))
        for N in (U, S):
            assert mm(transpose(N), mm(J, N)) == J
        Z = diag([0]*(b+2))
        JJ = block(J, Z) + block(Z, J)
        t = Q(5, 3)
        C = complex_upper([0]*b, t)
        D = complex_upper(v, -2*t)
        assert mm(C, D) == mm(D, C) == complex_upper(v, -t)
        for N in (C, transpose(C), D):
            assert mm(transpose(N), mm(JJ, N)) == JJ
        for s in [Q(2), Q(7, 4), Q(11, 5), Q(4, 9)]:
            A = diag([s]+[1]*b+[1/s])
            B = diag([1/s]+[1]*b+[s])
            assert mm(B, A) == I
            assert mm(B, mm(S, A)) == upper(scale(1/s, w))
            assert mm(B, mm(U, A)) == transpose(upper(scale(s, v)))
            aa, bb = block(A, Z)+block(Z, A), block(B, Z)+block(Z, B)
            assert mm(bb, mm(C, aa)) == complex_upper([0]*b, t/s**2)
            assert mm(bb, mm(transpose(C), aa)) == transpose(complex_upper([0]*b, t*s**2))
            checks += 1
        # Basepoint (1/2,0,1), reference velocity (1/2,0,-1).
        # Differentiate lower and upper at zero by symmetric differences.
        for j, k in product(range(b), repeat=2):
            e, f = I[j+1][1:-1], I[k+1][1:-1]
            pairs = []
            for y in [Q(1), Q(-1)]:
                r = [[Q(1, 2)]]+[[0]]*b+[[y]]
                def diff(x, lo):
                    A, B = upper(x), upper(scale(-1, x))
                    if lo:
                        A, B = transpose(A), transpose(B)
                    return [(a[0]-b0[0])/Q(2) for a, b0 in
                            zip(mm(A, r)[1:-1], mm(B, r)[1:-1])]
                pairs.append((diff(e, True), diff(f, False)))
            (xu, xs), (vu, vs) = pairs
            assert xu == vu and xs == scale(-1, vs)
            assert sum(a*d-b1*c for a, b1, c, d in zip(xu, vu, xs, vs)) == -int(j == k)
    return checks


def fall(a, k):
    return factorial(a)//factorial(a-k) if 0 <= k <= a else 0


def moyal(j, p, a):
    # Coefficient before (h/(2i))**j / j! for monomials x**p0 xi**p1 etc.
    return sum((-1)**i * comb(j, i) * fall(p[1], j-i) * fall(p[0], i)
               * fall(a[0], j-i) * fall(a[1], i) for i in range(j+1))


def commutator_tests():
    n = 0
    for p in product(range(5), repeat=2):
        for a in product(range(5), repeat=2):
            for j in range(9):
                x, y = moyal(j, p, a), moyal(j, a, p)
                assert x == (-1)**j*y
                if j == 1:
                    assert Q(x-y, 2) == p[1]*a[0]-p[0]*a[1]
                elif x != y:
                    # h**j times h**(-j/2) for the rough symbol, divided by h.
                    assert Q(j, 2)-1 >= Q(1, 2)
                n += 1
    return n


def fourier_checks():
    # Exact unnormalized DFT on F_3^b. For zeta^3=1, 1+zeta+zeta^2=0,
    # |a+b*zeta|^2=a^2-a*b+b^2. All input data here are integers.
    cases = 0
    for b in range(1, 4):
        G = list(product(range(3), repeat=b))
        n = len(G)
        dot = {(x, y): sum(i*j for i, j in zip(x, y)) % 3 for x in G for y in G}
        axis = [x for x in G if any(x) and next(i for i in x if i) == 1]
        subspaces = {frozenset([G[0]])}
        for d in axis:
            subspaces.add(frozenset(x for x in G if dot[x, d] == 0))
            if b >= 2:
                subspaces.add(frozenset(tuple(t*i % 3 for i in d) for t in range(3)))

        def shift(x, y, sign=1):
            return tuple((i+sign*j) % 3 for i, j in zip(x, y))

        def power(v):
            ans = {}
            for k in G:
                t = [0, 0, 0]
                for x, val in v.items():
                    t[(-dot[x, k]) % 3] += val
                a, c = t[0]-t[2], t[1]-t[2]
                ans[k] = a*a-a*c+c*c
            assert sum(ans.values()) == n*sum(i*i for i in v.values())
            return ans

        f = {x: (7*j*j+5*j+2) % 23-11 for j, x in enumerate(G)}
        beta = {x: ((j+1)**3+4*j) % 19-9 for j, x in enumerate(G)}
        for V in subspaces:
            W = [y for y in G if all(dot[x, y] == 0 for x in V)]
            assert len(V)*len(W) == n
            cosets = {frozenset(shift(c, x) for x in V) for c in G}
            for cell in cosets:
                v = {x: f[x] for x in cell}
                P = power(v)
                value = sum(beta[k]*P[k] for k in G)
                for s in W:
                    assert all(P[k] == P[shift(k, s)] for k in G)
                    assert sum(beta[shift(k, s)]*P[k] for k in G) == value
                cases += 1

        # Discrete counterpart of the averaged localization identity in Section 4.
        m = {x: 1+(3*j+j*j) % 7 for j, x in enumerate(G)}
        P, M = power(f), power(m)
        loc = [power({x: f[x]*m[shift(x, w, -1)] for x in G}) for w in G]
        for k in G:
            assert n*sum(l[k] for l in loc) == sum(M[t]*P[shift(k, t, -1)] for t in G)
    return cases


def mass_checks():
    n = 0
    for dim in range(2, 33):
        for k in range(1, dim):
            r = dim-k
            assert (r+1 > k) == (2*k <= dim)
            if 2*k <= dim:
                p = Q(dim-1, 2*(dim-k))
                assert p*(k-1)+(1-p)*(dim-1) == Q(dim-1, 2)
                assert Q(1, 2) <= p < 1 and (p == Q(1, 2)) == (k == 1)
    assert Q(4-1, 2*(4-2)) == Q(3, 4)
    for den in range(1, 32):
        for i, j in product(range(den+1), repeat=2):
            p, q = Q(i, den), Q(j, den)
            # Matrix on Y has diagonal q,p and cross total p.
            determinant = q*p-p*p
            assert (determinant >= 0) == (p <= q)
            if determinant >= 0 and p+q <= 1:
                assert 2*p <= 1
            n += 1
    return n


def grid_tests():
    # A is diagonal on Z/(2N). W shifts by one. Each pair of opposite
    # positions contains at most one selected entry. Then A W^N A=0.
    cases = 0
    for N in range(2, 8):
        M = 2*N
        for choices in product(range(3), repeat=N):
            a = [int(c == 1) for c in choices] + [int(c == 2) for c in choices]
            assert all(a[i]*a[(i+N) % M] == 0 for i in range(M))
            # Some gates are proper contractions rather than projections.
            a = [Q(t, 1+int(j % 3 == 2)) for j, t in enumerate(a)]
            def V(v):
                return [a[j]*v[(j-1) % M]*a[(j-1) % M] for j in range(M)]
            u = [1+i % 5 for i in range(M)]
            if cases % 47 == 0 or N <= 3:
                # Independently expand the conjugate gates.
                for l in range(1, N+1):
                    u = V(u)
                    for j in range(M):
                        k = (j-l) % M
                        val = (1+k % 5)*a[k]*a[j]
                        for i in range(1, l):
                            val *= a[(k+i) % M]**2
                        assert u[j] == val
                assert not any(u)
            # Each basis vector travels N consecutive edges or is killed.
            edges = [int(bool(a[j] and a[(j+1) % M])) for j in range(M)]
            assert all(0 in (edges+edges)[i:i+N] for i in range(M))
            cases += 1
    # A separate non-normal contraction with nonzero V^N tests both
    # remainder terms. Compute defect inner products without square roots.
    B = [[Q(1, 3), Q(1, 4)], [Q(-1, 5), Q(2, 7)]]
    assert sum(x*x for row in B for x in row) < 1
    def inner(v, w):
        return sum(a*b for a, b in zip(v, w))
    def apply(v):
        return [inner(row, v) for row in B]
    def defect(v, w):
        return inner(v, w)-inner(apply(v), apply(w))
    v = [[Q(3, 5), Q(4, 5)]]
    for _ in range(17):
        v.append(apply(v[-1]))
    for N in range(2, 17):
        assert sum(defect(x, x) for x in v[:N]) == 1-inner(v[N], v[N])
        assert (sum(defect(v[i+1], v[i]) for i in range(N))
                == inner(v[1], v[0])-inner(v[N+1], v[N]))
    return cases


def interpolation_tests():
    # Multiplying the nodes by 2m does not change the weights at zero.
    count = 0
    for m in range(1, 9):
        for bits in product(range(2), repeat=m):
            nodes = [i+1+2*m*bits[i] for i in range(m)]
            assert len(set(nodes)) == m and min(nodes) >= 1 and max(nodes) <= 3*m
            weights, node_product = [], 1
            for x in nodes:
                node_product *= -x
                num, den = 1, 1
                for y in nodes:
                    if x != y:
                        num *= -y
                        den *= x-y
                weights.append(Q(num, den))
            assert max(map(abs, weights)) <= (3*m)**(m-1)
            for k in range(m+1):
                error = int(k == 0)-sum(w*x**k for w, x in zip(weights, nodes))
                assert error == (node_product if k == m else 0)
            count += 1
    return count


def radial_tests():
    # Work in the Laurent polynomial ring Q[p,p^-1] with p=tanh(r).
    # D p^j = j(p^(j-1)-p^(j+1)). No evaluation at r=0.
    def mon(i, c=1):
        return {i: Q(c)} if c else {}
    def add(*terms):
        s = {}
        for term in terms:
            for i, a in term.items():
                s[i] = s.get(i, 0)+a
        return {i: a for i, a in s.items() if a}
    def mul(a, b):
        return add(*(mon(i+j, x*y) for i, x in a.items() for j, y in b.items()))
    def derivative(a):
        return add(*(add(mon(j-1, j*x), mon(j+1, -j*x)) for j, x in a.items()))
    p = mon(1)
    dp = derivative(p)
    for n in range(2, 33):
        b = add(p, mon(-1, n-2))
        ell = mon(-1, -Q(n-1, 2))  # A'/A
        assert add(ell, ell, b, mul(dp, mon(-1))) == {}
        assert add(mul(add(ell, ell, b), p), dp) == {}
        potential = mul(add(derivative(ell), mul(ell, ell), mul(b, ell)), mon(-2))
        assert potential == add(mon(-4, Q((n-1)*(5-n), 4)), mon(-2, -(n-1)))
        # Product rule with F=F((y+alpha*L)/L), D y=1/p.
        yprime = mon(-1)
        transport = add(derivative(yprime), mul(add(ell, ell, b), yprime))
        assert transport == add(mon(-2, -2), mon(0, 2))
        assert mul(p, yprime) == mon(0)
        assert mul(yprime, yprime) == mon(-2)
    return 31


if __name__ == "__main__":
    print("Mautner cases and path determinants:", group_and_path_tests())
    print("Frame and dilation cases:", frame_tests())
    print("Weyl jet coefficients:", commutator_tests())
    print("Affine Fourier cases:", fourier_checks())
    print("Rational mass pairs:", mass_checks())
    print("Time-grid masks:", grid_tests())
    print("Radial dimensions:", radial_tests())
    print("Interpolation node sets:", interpolation_tests())
    print("Finite checks passed. The analytic proof is outside their scope.")
