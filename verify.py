#!/usr/bin/env python3
"""Exact companion checks. No packages, local data, optimization solver or network.

The inequalities below are tested on a stated grid using exponents. The
general arguments are in the paper. These finite checks are independent of its proofs.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, factorial
from operator import xor
from functools import reduce


def sx(xs):
    return reduce(xor, xs, 0)


def pc(x):
    return bin(x).count("1")


def ceil_log(n):
    assert n >= 1
    return (n - 1).bit_length()


def check_parameters():
    d, C, K, a = 100, 4096, 1 << 16, F(1, 1 << 40)
    # e < 3. Degree and harmonic estimates independent of all sizes.
    assert 3**3 * (d*3) * F(103, 100)**99 * 3 < 2**26
    assert F(2, 1-3*F(1, 64)) < 3
    assert (1+F(1, d))**d >= 2
    assert 11*a*K < F(1, d) and 20*a < 1
    assert F(1, 2048)*8 + 1 < F(101, 100)
    assert F(26, 100)+F(32, 2048) < F(3, 10)
    assert 1*2048+C+1 <= K and 64*a*8 < F(9, 10)
    count = 0
    for A in (16, 17, 33, 64, 127, 1024):
        q, H, b0 = (1 << 80)*A, 1000*A, 256*A
        M0, beta = 4*H+10, a/(d*q)
        assert F(H+2, q-1) <= a/8
        assert (a-beta)*q > M0+1
        assert 2+F(2*(d+16), q) <= 4
        assert (256*K+16)*beta < 3*a/4
        assert H+2+F(H+2, q-1) < M0
        assert 1/F(128) > a and 8*a/d < F(1, 16)
        assert C+2048+16*q <= 20*q
        # Exponent envelope for epsilon = 6/A.
        assert (A+3)*(1-F(6, A)) < A-2
        lengths = (q**4-1, q**4, q**4+1, 2**1024, 2**1024+1)
        for L, factor in product(lengths, (1, 2, 13)):
            m = factor*ceil_log(L)
            growth = 1 << m
            p, logB, deg = L*m, A*L*m, d*growth**2
            assert growth >= L and logB == (A*L)*m
            u0, ell, h = L//(4*q), L//(64*C), (1 << 24)*A*m
            dl = ceil_log(2*deg)
            assert dl <= 3*m and L//(8*q) >= F(L, 16*q)
            # Logarithmic bounds on the two tree counts in the sparse-lift lemma.
            assert ceil_log(12*2*d*L)*20 <= L
            assert ceil_log(12*2*deg*L)*2 <= p
            assert ceil_log(8*2*d)*40 < C
            assert 4*ceil_log(8*2*deg) < m*C
            # x = ln(B/j) >= 1/2, ln(growth) <= m.
            assert 2*(1+m+growth)+1+growth+F(deg, 500) < F(deg, 2)
            # t-1 = ceil(log_q L) and J upper envelope.
            powq, t = 1, 1
            while powq < L:
                powq *= q
                t += 1
            assert L <= powq < q*L
            assert 1+(t-1)*(L+ceil_log(1+q*d)) <= 2*p
            assert 2*A*p >= (A+3)*p
            # Iterate the per-level diameter bound, then pad with leaves.
            diam = H*L
            for _ in range(t-1):
                diam = q*diam + H*L + 2*q
            assert q*diam+L+2 <= (2*H+5)*q*q*L*L
            assert ceil_log(32*ell)+(A-2)*p <= logB-p
            assert ell >= F(L, 1 << 19)
            assert (A+2)*p + dl*ell + p - h*ell < -p
            assert 1+F(logB, 2)+(3*F(L, 2048)+1)*dl < logB-p
            assert 1+L+(F(L, 2048)+1)*dl <= logB-p
            assert (64*a*L+7)*dl <= logB-p
            assert (64*a*L+7)*8 <= F(9*L, 10)
            # Hidden-row thinning and the union over all functions.
            assert F(L, 8) <= q*u0 <= F(L, 4)
            assert F(7, 16)*(1-F(u0*b0, deg)) >= F(3, 8)
            assert dl*(u0+1) <= F(logB, 6)
            assert (dl+h)*(u0+1) <= F(p, 4)
            # 2D_* B^(-1/3) <= 2^(-3p/4), 2e < 8.
            assert dl-F(logB, 3) <= -F(3*p, 4)
            assert 3-F(3*p, 4) <= -F(p, 2)
            assert 2*b0 + 4*A*p - F(p*b0, 8) + 1 < -A*p
            assert F(1, 4)+2*F(1, 32) < F(3, 8)
            assert F(7)*(1+F(L, 16)) < L  # d < 2**7
            count += 1
    print("Lift, rank, hidden-row and descent inequalities:", count, "parameter points")


def check_aspect():
    # Set P0 to a power of two, storing log2(k) rather than k.
    # Probe the floor transitions on both sides of the aspect threshold.
    from math import isqrt
    for A, b in product((16, 33, 1024), (512, 1103)):
        q = (1 << 80)*A
        C = (2000*A+5)*q*q
        budget = 1 << b
        logk = (A+3)*budget
        largest = budget//(2*b)
        for t in (0, q**3, largest-1, largest, largest+1):
            for offset in (-1, 0, 1):
                R = max(1, C*t*t+offset)
                L = min(isqrt(R//C), largest)
                if not L:
                    assert R < C
                    continue
                m = budget//L
                p = L*m
                assert C*L*L <= R and (L == largest or R < C*(L+1)**2)
                assert m >= ceil_log(L) and budget-L < p <= budget
                assert (A+3)*p <= logk and (A-2)*p > (1-F(6, A))*logk
    print("Aspect and rank budgets at both floor transitions: OK")


def check_exposure():
    # Conditional completions of an arbitrary partial permutation on s
    # hidden rows. Recurrence checks factorial ratios without generating
    # the permutations. The geometric mean decreases to (s!)^(1/s).
    for s in (1, 2, 3, 7, 13, 43, 100):
        fall = 1
        for i in range(s+1):
            if i:
                fall *= s-i+1
            assert fall * factorial(s-i) == factorial(s)
            assert 3**i * fall >= s**i
    # A path parity identity on a graph with repeated hidden steps.
    # Each column is the two endpoints of one edge over F_2.
    edges = [(0, 1), (1, 2), (2, 3), (1, 4), (4, 2), (3, 5)]
    col = [(1 << u) ^ (1 << v) for u, v in edges]
    shifts = [9, 14, 1, 19, 31, 6]
    marks = [7, 5, 11, 2, 24, 18]
    walks = [(0, 1, 1, 3, 4, 2), (0, 1, 4, 3, 1, 1, 1, 2, 5),
             (0, 1, 1, 1, 2, 5)]
    parity = set()
    for walk in walks:
        v, label = 0, 27
        inc = []
        for j, i in enumerate(walk):
            u1, u2 = edges[i]
            assert v in (u1, u2)
            v ^= u1 ^ u2
            inc.append(marks[i] if j % 2 == 0 else 0)
            label ^= shifts[i] ^ inc[-1]
        assert sx(col[i] for i in walk) == 1 ^ (1 << v)
        odd = walk.count(1) % 2
        parity.add(odd)
        recovered = 27 ^ label ^ sx(inc) ^ sx(shifts[i] for i in walk if i != 1)
        assert recovered == (shifts[1] if odd else 0)
        if not odd:
            assert sx(col[i] for i in walk if i != 1) == 1 ^ (1 << v)
    assert parity == {0, 1}
    print("Conditional completion counts and even/odd hidden traversals: OK")


def check_signed_gram():
    # Explicit inconsistent cubic Tseitin system on the Petersen graph.
    # A vertex of Petersen gives an equation in its three incident bits.
    vertices = list(combinations(range(5), 2))
    edges = [(i, j) for i, j in combinations(range(10), 2)
             if set(vertices[i]).isdisjoint(vertices[j])]
    assert len(edges) == 15
    equations = [sum(1 << i for i, e in enumerate(edges) if v in e) for v in range(10)]
    assert all(pc(z) == 3 for z in equations)
    assert sx(equations) == 0   # product of left sides is +1
    rhs = [-1] + [1]*9        # product of right sides is -1
    # Min-side witnesses in this example. For cut boundary <=4 the
    # smaller side has <=2 vertices, verified here as a finite identity.
    signs = {}
    for mask in range(1 << 10):
        if pc(mask) > 5:
            continue
        col = sx(equations[i] for i in range(10) if mask >> i & 1)
        if pc(col) <= 4:
            assert pc(mask) <= 2 and col not in signs
            signs[col] = -1 if mask & 1 else 1
    assert signs[0] == 1
    assert all(signs[z] == r for z, r in zip(equations, rhs))
    idx = [sum(1 << i for i in s)
           for d in range(3) for s in combinations(range(15), d)]
    # Factor the complete degree-four matrix, including the zero entries.
    owner, phase = {}, {}
    for x in idx:
        if x in owner:
            continue
        for y in idx:
            if x ^ y in signs:
                assert y not in owner
                owner[y], phase[y] = x, signs[x ^ y]
    for x, y in product(idx, repeat=2):
        assert signs.get(x ^ y, 0) == (owner[x] == owner[y])*phase[x]*phase[y]
    for eq, r in zip(equations, rhs):
        for j in [0] + [1 << i for i in range(15)]:
            assert signs.get(eq ^ j, 0) == r * signs.get(j, 0)
    print("Inconsistent parity fixture:", len(idx), "Gram indices,", len(set(owner.values())),
          "signed rank-one blocks, all entries checked")
    check_local_rules(equations, rhs, signs, owner, phase)


def check_local_rules(equations, rhs, signs, owner, phase):
    # Petersen: a label is the pair of first bits of a completed triple.
    # Compare local assignment laws against the Gram congruence, including
    # overlaps. The source has degree four, the output degree two.
    def bits(mask):
        return [1 << i for i in range(15) if mask >> i & 1]

    def atoms(mask):
        xs = [sum(s) for k in range(pc(mask)+1) for s in combinations(bits(mask), k)]
        return [x for x in xs if all((-1)**pc(x & t) == signs[t] for t in xs if t in signs)]

    sites = [bits(e)[:2] for e in equations]
    for e, b in zip(equations, rhs):
        xs = atoms(e)
        assert len(xs) == 4 and all((-1)**pc(x) == b for x in xs)

    roots = {}
    for i, (a, b) in enumerate(sites):
        for label in (0, a, b, a+b):
            # Four times the indicator in the input character basis.
            vec = {}
            for t in (0, a, b, a+b):
                j = owner[t]
                vec[j] = vec.get(j, 0) + (-1)**pc(label & t)*phase[t]
            roots[i, label] = vec
    for i, j in product(range(len(sites)), repeat=2):
        a, b = sum(sites[i]), sum(sites[j])
        xs = atoms(a | b)
        assert xs
        for u, v in product((0, *sites[i], a), (0, *sites[j], b)):
            g, h = roots[i, u], roots[j, v]
            dot = sum(z*h.get(t, 0) for t, z in g.items())
            count = sum((x & a) == u and (x & b) == v for x in xs)
            assert F(count, len(xs)) == F(dot, 16)
    print("Two-bit rules on Petersen: all", len(roots)**2, "pulled-back Gram entries")


def check_matrix_slices():
    # Index a binary 3-by-3 matrix by its three successive columns.
    def columns(x):
        return [(x >> k) & 7 for k in (0, 3, 6)]

    def span(vectors):
        s = {0}
        for v in vectors:
            s.update([w ^ v for w in s])
        return s

    def rows(x):
        return [sum(((v >> i) & 1) << j for j, v in enumerate(columns(x))) for i in range(3)]

    matrices = range(512)
    left = [span(columns(x)) for x in matrices]
    right = [span(rows(x)) for x in matrices]
    rank = [ceil_log(len(u)) for u in left]
    assert [rank.count(i) for i in range(4)] == [1, 49, 294, 168]
    assert all(len(right[x]) == 1 << rank[x] for x in matrices)
    # Rank-one convolution, including zero steps. Compare Fourier
    # multipliers before and after restricting either sampling direction.
    for a, b in ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2)):
        steps = [sum(i << (3*k) for k in range(3) if j >> k & 1)
                 for i in range(0, 8, 1 << a) for j in range(0, 8, 1 << b)]
        mask = sum((7 >> a << a) << (3*k) for k in range(b, 3))
        for x in matrices:
            total = sum((-1)**pc(x & step) for step in steps)
            assert total * (1 << rank[x & mask]) == len(steps)

    # Quotient by initial coordinate subspaces. Check the three filters
    # on every frequency, including ranks other than the requested d.
    for d in (1, 2, 3):
        for a, b in product(range(d+1), repeat=2):
            if not a+b:
                continue
            rmask = sum((7 >> a << a) << k for k in (0, 3, 6))
            cmask = 512 - (1 << (3*b))
            for x in matrices:
                wanted = (rank[x] == d and set(range(1 << a)) <= left[x]
                          and set(range(1 << b)) <= right[x])
                u = d-max(a, b)
                low = rank[x & rmask & cmask] <= u
                if low:
                    assert rank[x] <= u+a+b <= 2*d
                    assert max(a+u, b+u) == d
                filters = (rank[x], rank[x & rmask], rank[x & cmask]) == (d, d-a, d-b)
                assert wanted == (low and filters)

    shared = split = 0
    for d in range(4):
        layer = [x for x in matrices if rank[x] == d]
        for x, y in product(layer, repeat=2):
            z = x ^ y
            r, c = left[x] & left[y], right[x] & right[y]
            a, b = ceil_log(len(r)), ceil_log(len(c))
            assert rank[z] >= 2*d-a-b
            if (r & left[z]) != {0} or (c & right[z]) != {0}:
                shared += 1
                continue
            assert a == b and rank[z] == 2*(d-a)
            # Recover the common block by projecting columns along U_z.
            proj = {u ^ v: u for u in r for v in left[z]}
            block = sum(proj[v] << (3*i) for i, v in enumerate(columns(x)))
            assert left[block] == r and right[block] == c
            for t in (x ^ block, y ^ block):
                assert left[t] <= left[z] and right[t] <= right[z]
                assert rank[t]+rank[block] == d
            split += 1
    assert (shared, split) == (86562, 30500) and shared+split == 117062
    print("Binary 3-by-3 matrices:", shared, "shared-direction pairs,", split, "block splits")


def check_collision():
    # Projected unit vectors with two coordinates and two possible answers.
    # Entries on a common coordinate may prescribe different answers.
    vectors = set()
    for a, b in ((0, 1), (1, 0), (F(3, 5), F(4, 5)), (F(4, 5), F(3, 5)),
                 (F(5, 13), F(12, 13))):
        for i, j in product((0, 1), repeat=2):
            v = [F(0)]*4
            v[i], v[2+j] = F(a), F(b)
            vectors.add(tuple(v))
    assert len(vectors) == 16
    for x, y in product(vectors, repeat=2):
        dist = sum((a-b)**2 for a, b in zip(x, y))
        mean = sum(((a+b)/2)**2 for a, b in zip(x, y))
        assert dist/2 == 2*(1-mean)
        p, q = [[a*a for a in v] for v in (x, y)]
        tv = sum(abs(a-b) for a, b in zip(p, q))/2
        joint = sum(min(a, b) for a, b in zip(p, q))
        union = sum(max(sum(p[i:i+2]), sum(q[i:i+2])) for i in (0, 2))
        assert joint == 1-tv and 1 <= union <= 1+tv
        assert 1-joint/union <= 2*tv and tv**2 <= dist
    print("Projection-game collision and shared trials:", len(vectors)**2, "pairs")


def check_block():
    # F_4 with w^2=w+1. Verify the quadratic identity by bilinearity
    # on the binary basis, and the trace criterion on scalar basis vectors.
    def mul(x, y):
        t = (x if y & 1 else 0) ^ ((x << 1) if y & 2 else 0)
        return t ^ (7 if t & 4 else 0)

    def times(t, x):
        return tuple(mul(t, v) for v in x)

    def dot(x, y):
        return sx(mul(c, d) for c, d in zip(x, y))

    def add(x, y):
        return tuple(i ^ j for i, j in zip(x, y))

    def quad(v):
        x, y, z = v
        return (mul(y, z), mul(x, z), mul(x, y))

    def tr(u):
        return u ^ mul(u, u)

    vectors = list(product(range(4), repeat=3))
    nonzero = vectors[1:]
    basis = [times(t, e) for t in (1, 2) for e in ((1,0,0),(0,1,0),(0,0,1))]
    lines = {min(times(t, z) for t in (1,2,3)) for z in nonzero}
    assert len(lines) == 21
    for v in lines:
        plane = [u for u in vectors if dot(u, v) == 0]
        assert len(plane) == 16
        for x in basis:
            for t in (1, 2):
                w = times(t, v)
                assert dot(v, add(quad(add(x, w)), add(quad(x), quad(w)))) == 0
        # Nonzero updates leaving the output unchanged at x=0.
        fixed = sum(w == (0,0,0) and t != 0 for t in range(4) for w in plane)
        assert F(fixed, len(plane)*4-1) == F(1, 21)
    for z in nonzero:
        c = mul(mul(z[0], z[1]), z[2])
        for g in vectors:
            vanish = all(tr(dot(g, times(t, z)) ^ dot(z, quad(times(t, z)))) == 0
                         for t in (1, 2))
            assert vanish == (dot(g, z) == mul(c, c))
    # Harmonic potential drops and a symbolic upper bound on extinction.
    H = F(0)
    for r in range(1, 300):
        previous, H = H, H + F(1, r)
        assert (H-previous)*3*r == 3
    theta = F(1, 21)
    depth = int(H/(8*theta))
    assert depth*4*theta <= H/2 and depth*theta >= H/8-1
    print("Quadratic block, trace criterion and harmonic drops: OK")


def check_table_and_cut():
    # Restored-key compatibility on the affine plane a+b+c=1:
    # the third coefficient must also change the intercept.
    for m0, slope in product(range(8), repeat=2):
        for x, y in product((0, 1), repeat=2):
            z = x ^ y ^ 1
            by_projection = m0 ^ (slope if z else 0)
            by_key = (m0 ^ slope) ^ (slope if x else 0) ^ (slope if y else 0)
            assert by_projection == by_key
    # Chart density, padded-slope chi-square identity and equality
    # eigenvalue for one four-column frequency of restricted rank two.
    for ell, m in ((2, 3), (5, 23), (12, 53)):
        nr = ((1 << ell)-1)*((1 << m)-1)
        assert 2*nr == ((1 << ell)-1)*((1 << (m+1))-2)
    columns = [3, 5, 6, 8]
    assert F(sum(all(not (pc(a & c) % 2) for c in columns)
                 for a in range(8)), 8) == F(1, 4)
    for n in (8, 16, 32):
        # Product of (1+beta^2*(M-1)) for a maximally biased local law.
        beta, M, k = F(1, n*n), 4, n**3
        density = [1 + beta*(M-1)] + [1-beta]*(M-1)
        assert sum(x*x for x in density)/M == 1+beta**2*(M-1)
        # (1+x)^k <= 1/(1-kx) when 0 <= kx < 1.
        assert (1+beta**2*(M-1))**k <= 1/(1-k*beta**2*(M-1))

    # A nonconstant cut on each cloud. Compute the noise law once by
    # bit refresh and independently by its Walsh multiplier.
    signs = [(1 if pc(x) >= 2 else -1) for x in range(8)]
    hat = [F(sum(signs[x]*(-1)**pc(x & m) for x in range(8)), 8) for m in range(8)]
    assert sum(x*x for x in hat) == 1
    s = F(1, 19)
    kernel = lambda x, y: (s/2)**pc(x ^ y) * (1-s/2)**(3-pc(x ^ y))
    assert sum(kernel(0, y) for y in range(8)) == 1
    ns = sum(kernel(x, y) for x in range(8) for y in range(8)
             if signs[x] != signs[y])/8
    assert ns == sum((1-(1-s)**pc(m))*hat[m]**2 for m in range(8))/2
    assert F(sum(signs[x] != signs[x ^ 7] for x in range(8)), 8) <= 1-hat[0]**2
    # Evaluate a permutation test on all three dictator coordinates.
    pi = (2, 0, 1)
    for i, j in product(range(3), repeat=2):
        noise, cross = F(), F()
        for x in range(8):
            image = sum(((x >> r) & 1) << pi[r] for r in range(3))
            assert ((x ^ 7) >> i & 1) != (x >> i & 1)
            for y in range(8):
                if (x >> i & 1) != (y >> i & 1):
                    noise += kernel(x, y)/8
            if (x >> i & 1) != (image >> j & 1):
                cross += F(1, 8)
        assert noise == s/2 and cross == F(int(pi[i] != j), 2)
        error = F(sum((int(a == i)-int(pi[a] == j))**2 for a in range(3)), 2)
        assert 2*(noise + cross) == s + error
    assert F(7, 8)-F(1, 8) == F(3, 4)
    assert F(3, 4)/4 >= F(1, 8)
    assert F(1, 2)+F(1, 4) < 1
    print("Affine pullback, rank test, padding, antipodes and noise: OK")


def check_cube_energy():
    """All sign functions on three bits, with a fixed rational refresh rate."""
    s = F(1, 5)
    masks = range(8)
    chars = [[(-1)**pc(x & a) for a in masks] for x in masks]
    kernel = [(s/2)**pc(h) * (1-s/2)**(3-pc(h)) for h in masks]
    for f in product((-1, 1), repeat=8):
        hat = [F(sum(f[x]*chars[x][a] for x in masks), 8) for a in masks]
        noise = sum(kernel[h] for x in masks for h in masks if f[x] != f[x ^ h])/8
        assert sum((1-(1-s)**pc(a))*hat[a]**2 for a in masks) == 2*noise
        assert sum(hat[a]**2 for a in masks if a) == 1-hat[0]**2
        for d in (1, 2, 3):
            keep = [a for a in masks if pc(a) <= d]
            tail = sum(hat[a]**2 for a in masks if a not in keep)
            grad = sum(pc(a)*hat[a]**2 for a in keep)
            assert s*(grad+d*tail) <= 4*noise
            influences = [sum(hat[a]**2 for a in keep if a >> i & 1) for i in range(3)]
            assert sum(influences) == grad
            # Direct moments of the truncated Walsh polynomial on the cube.
            values = [sum(hat[a]*chars[x][a] for a in keep) for x in masks]
            assert sum((values[x]-f[x])**2 for x in masks)/8 == tail
            assert sum(z**4 for z in values)/8 <= 9**d*(1-tail)**2
    print("Cube energy, low-degree influences and fourth moments: 256 functions")


def check_affine_keys():
    # Each F_2^2-valued affine table on x+y+z=c has a unique reduced
    # nonconstant singleton description, or requires the full equation.
    counts = [0, 0, 0]
    for c, intercept, a, b in product(range(2), range(4), range(4), range(4)):
        answers = [(x, y, x ^ y ^ c) for x, y in product(range(2), repeat=2)]
        values = [intercept ^ (a*x) ^ (b*y) for x, y, _ in answers]
        candidates = []
        for j in range(3):
            bit_values = [{z for z, u in zip(values, answers) if u[j] == t} for t in (0, 1)]
            if all(len(row) == 1 for row in bit_values):
                lo, hi = [next(iter(row)) for row in bit_values]
                if lo != hi:
                    candidates.append((j, lo, lo ^ hi))
        if a == b == 0:
            assert not candidates and len(set(values)) == 1
            counts[0] += 1
        elif a == b or not a or not b:
            j = 2 if a == b else (0 if a else 1)
            v = a or b
            bias = intercept ^ (v*c if j == 2 else 0)
            assert candidates == [(j, bias, v)]
            assert values == [bias ^ (v*u[j]) for u in answers]
            counts[1] += 1
        else:
            assert not candidates and len(set(values)) > 1
            counts[2] += 1
    assert counts == [8, 72, 48]
    print("Reduced table keys: 8 constant, 72 singleton and 48 full tables")


def check_scalar_error():
    # K is bit zero of V = F_2^3. With probability 1/4 flip bit one.
    # Evaluate the folded rule, including the singleton case, on all inputs.
    def read(v):
        return (v & 1) ^ ((v >> 1) & (v >> 2) & 1)

    def restored(table, c, bits):
        b, p, q = table
        x, y, z = bits
        if p == q:
            b ^= p*c
            value = p*z
        else:
            value = (p*x) ^ (q*y)
        return read((b & ~1) ^ value) ^ (b & 1)

    chi = F(sum(read(v) != read(v ^ 2) for v in range(8)), 8*4)
    rows = list(product((0, 1), repeat=3))
    for c in (0, 1):
        prob = {}
        for bits in rows:
            errors = 0
            for table in product(range(8), repeat=3):
                source = restored(table, c, bits)
                for row in rows:
                    other = tuple(v ^ (2*t) for v, t in zip(table, row))
                    errors += source != restored(other, c, bits)
            # The update occurs with probability 1/4 and the oriented
            # comparison with probability 1/2. Equality never fails.
            prob[bits] = F(errors, 8**3 * len(rows) * 4 * 2)
        valid = [x for x in rows if sx(x) == c]
        assert all(prob[x] == chi/4 for x in valid)
        # Use the same equation twice with independent tests and a
        # multiplier depending on the very bits read by those tests.
        rho = 1-(1-chi/4)**2
        for mask in range(8):
            def term(x):
                return (-1)**sum(b for i, b in enumerate(x) if (mask >> i) & 1)
            assert sum(term(x)*(1-(1-prob[x])**2) for x in valid) == (
                rho*sum(term(x) for x in valid))
    for k, j, h in product((1, 8, 27), (1, 3, 11), (1, 2, 19)):
        assert 3*k*j+2*k*j*(2*h-2) <= 2*(2*k*j*h)
    print("Conditional test error, repeated equations and overlapping multipliers: OK")


def check_cut_ceiling():
    # Central atom of a sum of 2j unbiased signs.  Check the induction
    # factor as well as the resulting upper bound for each j.
    atom = F(1)
    for j in range(1, 513):
        ratio = F(2*j-1, 2*j)
        assert ratio**2 <= F(j, j+1)
        atom *= ratio
        assert atom**2 <= F(1, j+1)

    # The Walsh multipliers lower-bound the antipodal form coefficient
    # by coefficient, including its zero coefficients in even degree.
    for s in (F(1, 19), F(1, 2), F(1, 2**40)):
        for d in range(65):
            assert 1-(1-s)**d >= s*(d % 2)

    # At a tie the first-coordinate decision can change after relabeling.
    # Away from ties every permutation must preserve the output.
    bits = 6
    mask = (1 << bits)-1

    def majority(x):
        total = 2*pc(x)-bits
        return (x & 1) if total == 0 else int(total > 0)

    ties = disagreements = 0
    for x in range(mask+1):
        y = ((x << 1) & mask) | (x >> (bits-1))
        assert majority(x) != majority(x ^ mask)
        ties += 2*pc(x) == bits
        if majority(x) != majority(y):
            assert 2*pc(x) == bits
            disagreements += 1
    assert 0 < disagreements <= ties
    print("Majority ties, central atoms and noise lower bound: OK")


def check_cubic():
    # Round a scaled capacity in either parity class, including endpoint ties.
    for den in (1, 7, 13):
        for num in range(12*den, 80*den+1):
            x = F(num, den)
            for parity in (0, 1):
                t = ceil(7*x/6)
                t += (parity-t) % 2
                assert t % 2 == parity and t-2 < 7*x/6 <= t <= 4*x/3
    # Two copies of K4 with one edge subdivided at a port. This checks
    # the cut accounting on a small block, not existence at large sizes.
    core = [e for e in combinations(range(4), 2) if e != (0, 1)]
    block = core + [(0, 4), (1, 4)]
    cap = block + [(i+5, j+5) for i, j in block] + [(4, 9)]
    dem = list(enumerate((9, 6, 7, 8, 5)))
    assert not set(cap) & set(dem)
    assert len(set(cap)) == 15
    for i in range(10):
        assert sum(i in e for e in cap) == 3
        assert sum(i in e for e in dem) == 1
    for x in product((0, 1), repeat=10):
        def cost(edges):
            return sum(x[i] != x[j] for i, j in edges)
        changed = 0
        votes = []
        for offset in (0, 5):
            y = x[offset:offset+5]
            vote = int(sum(y[:4]) > 2)
            votes.append(vote)
            b = sum(z != vote for z in y)
            internal = cost([(i+offset, j+offset) for i, j in block])
            assert internal >= int(y[4] != vote)+F(b, 4)
            changed += b
        diff = int(votes[0] != votes[1])
        assert cost(cap) >= diff+F(changed, 4)
        assert cost(dem) <= 5*diff+changed
        if not changed:
            assert cost(cap) == diff and cost(dem) == 5*diff
    # For integer edge lengths, half-open semicircles with starts
    # spaced half a unit apart give the exact separation probabilities.
    for lengths in product(range(3), repeat=5):
        total = sum(lengths)
        if not total:
            continue
        pos = [sum(lengths[:i]) for i in range(5)]
        for a, b in combinations(pos, 2):
            crossings = sum((((2*a-t) % (2*total)) < total) !=
                            (((2*b-t) % (2*total)) < total)
                            for t in range(2*total))
            assert crossings == 4*min(b-a, total-b+a)
    print("Parity rounding, cubic blocks, perfect matching and cycle cuts: OK")


def check_descent():
    # Check the stop charge using abstract nonnegative layers with the
    # child bound min(x_i,x_{i+1}), including both single end segments.
    xs = (F(1,3), F(1,4), F(3,5), F(1,10), F(1,2))
    for layers in (xs, xs + xs, tuple(reversed(xs)), (F(1),)*7):
        ends = list(zip(layers, layers[1:]))
        lhs = sum(min(x, y) for x, y in ends)
        rhs = sum(x+y for x, y in ends[1:-1])
        assert lhs <= rhs
    # A nonhomogeneous stopped process with disjoint history weights.
    d, reach, exp, lost = 100, F(1), F(), F()
    for t in range(1, 23):
        e = F(1, 5+t) if t < 22 else F(1)
        l = min(1-e, t*e/2)
        assert l <= d*e
        exp += reach*e
        lost += reach*l
        reach *= 1-e-l
        assert reach+exp+lost == 1 and lost <= d*exp
    assert reach == 0 and exp >= F(1, d+1)
    print("Endpoint and stopping charges: OK")


def check_localization():
    for x, y in product((-1, 1), repeat=2):
        sep = F(1-x*y, 2)
        assert sep == F(x-y, 2)**2 and 1-sep == F(x+y, 2)**2
    for s in (F(1, 19), F(1, 512), F(3, 2**20)):
        for order in (1, 2, 7, 100):
            copies = max(1, ceil(24*(order-1)/s))
            assert F(order-1, copies) <= s/24
    # (1/2 + 1/sqrt(24))^2 < 1/2, by squaring positive terms.
    assert F(1, 24) < (F(1, 4)-F(1, 24))**2
    for a, b in product(range(4), repeat=2):
        plus = sum((int(a == i)+int(b == i))**2 for i in range(4))
        assert F(plus, 2) == 2-int(a != b)
    # Here r is the root degree (one below the output order).
    # Compress (sum T_i)/m to supports of cardinality at most r.
    # Orthogonal tensor basis with constant as basis vector zero.
    # T = [[1, 3], [3, 9]]/10 has eigenvalues 0, 1.
    # LDL on the claimed operator majorant is over the rationals.
    m, r = 10, 2
    assert F(r, m) == F(1,5)
    idx = [x for x in range(1 << m) if pc(x) <= r]
    mu = F(1, 10)
    # (sqrt(mu)+sqrt(r/m))^2 <= 3/5 since sqrt(2) <= 3/2.
    assert mu + F(r, m) + 2*mu*F(3,2) == F(3,5)
    top = F(3,5)
    def gap(x, y):
        if x == y:
            return top - F(m-pc(x)+9*pc(x), 10*m)
        if pc(x ^ y) == 1:
            return -F(3, 10*m)
        return F(0)
    a = [[gap(x,y) for y in idx] for x in idx]
    for j in range(len(idx)):
        pivot = a[j][j]
        assert pivot > 0
        for i in range(j+1, len(idx)):
            if not a[i][j]:
                continue
            c = a[i][j] / pivot
            for k in range(j+1, len(idx)):
                a[i][k] -= c*a[j][k]
    print("Tensor localization: positive rational pivots on", len(idx), "basis vectors")


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    check_parameters()
    check_aspect()
    check_exposure()
    check_signed_gram()
    check_block()
    check_table_and_cut()
    check_affine_keys()
    check_scalar_error()
    check_matrix_slices()
    check_collision()
    check_cube_energy()
    check_cut_ceiling()
    check_cubic()
    check_descent()
    check_localization()
    print("PASS. Exact finite checks only. General results require the analytic proof.")


if __name__ == "__main__":
    main()

