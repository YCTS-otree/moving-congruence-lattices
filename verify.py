"""Exact finite examples for moving congruence lattices. Python 3.10+ stdlib.

Run: python -I -S -B verify.py
For a=1, V[j][i] is the coefficient of z**j in channel i, 0 <= j < B.
For general a,b, A[j] is the b-by-a coefficient matrix.
Compare two shifted degree algorithms, a convex hull and its support
function, and two algorithms for finite sup-norm successive minima.
Also test both ends of a shifted matrix and its reversal.
No check here establishes a limit or a rate of convergence.
"""
from fractions import Fraction as F
from functools import cache, cmp_to_key
from itertools import combinations, product
from math import gcd, lcm


def rank(rows):
    """Rank over Q by fraction-free elimination, also on empty arrays."""
    pivots = {}
    for row in rows:
        row = list(row)
        for j, a in enumerate(row):
            if not a:
                continue
            if j not in pivots:
                pivots[j] = row
                break
            prev = pivots[j]
            b = prev[j]
            row[j:] = [b * x - a * y for x, y in zip(row[j:], prev[j:])]
    return len(pivots)


def hilbert_degrees(V, t):
    """Read off second differences from the full coefficient matrix."""
    N = len(V[0]) + 1
    degrees = []
    dim = 0
    # z**t times each coordinate vector is admissible at degree <= t+1.
    for d in range(t + 2):
        unknowns = [(i, j) for i in range(N) for j in range(d + int(i != 0))]
        rows = []
        for s in range(t):
            row = []
            for i, j in unknowns:
                if not i:
                    row.append(int(j == s))
                else:
                    row.append(-V[s-j][i-1] if j <= s else 0)
            rows.append(row)
        new = len(unknowns) - rank(rows)
        # The same dimension via the truncated block Hankel matrix.
        blocks = [[a for j in range(d+1) for a in V[i+j]] for i in range(t-d)]
        assert new == (N-1)*(d+1) + max(0, d-t) - rank(blocks)
        assert len(degrees) <= new - dim <= N
        degrees.extend([d] * (new - dim - len(degrees)))
        dim = new
    assert len(degrees) == N and sum(degrees) == t+1
    return tuple(degrees)


def polynomial_rank(V, t, d):
    """Eliminate a0 first. Intersect an explicit basis with the high rows.

    The free a_i, i>0, are packed in blocks of length d+1. Multiplication
    by V determines a0 up to z**t.
    """
    k = len(V[0])
    size = k * (d+1)
    basis = []
    for i in range(k):
        for j in range(d+1):
            tail = [0] * size
            tail[i*(d+1)+j] = 1
            conv = [0] * t
            for s, block in enumerate(V[:max(0, t-j)]):
                conv[s+j] = block[i]
            basis.append(tail + conv)
    # deg(a0)<d requires [z**s]sum(V_i a_i)=0 for d<=s<t.
    for s in range(d, t):
        col = size+s
        pivot = next((v for v in basis if v[col]), None)
        if pivot is not None:
            basis = [[pivot[col]*x - v[col]*y for x, y in zip(v, pivot)]
                     for v in basis if v is not pivot]
    # Every nonzero minor has degree at most (k+1)d. More than that
    # many distinct evaluations must see the generic rank over Q(z).
    best = 0
    for z in range((k+1)*d+1):
        powers = [z**j for j in range(d+1)]
        rows = []
        for v in basis:
            a0 = sum(v[size+j]*powers[j] for j in range(min(t, d)))
            rows.append([a0] + [sum(v[i*(d+1)+j]*powers[j] for j in range(d+1))
                                for i in range(k)])
        for j in range(t, d):
            rows.append([powers[j]] + [0]*k)
        best = max(best, rank(rows))
        if best == k+1:
            break
    return best


def profile(V):
    assert V and V[0] and all(len(v) == len(V[0]) for v in V)
    ans = []
    for t in range(len(V)+1):
        mu = hilbert_degrees(V, t)
        direct = []
        for d in range(t+2):
            r = polynomial_rank(V, t, d)
            assert r >= len(direct)
            direct.extend([d] * (r-len(direct)))
            if r == len(V[0])+1:
                break
        assert tuple(direct) == mu, (V, t, mu, direct)
        ans.append(mu)
    return tuple(ans)


def slope(mu, p, q):
    """Minimize the log formula without floats. c counts the first c rows."""
    assert p > q >= 2 and gcd(p, q) == 1
    B, N = len(mu)-1, len(mu[0])
    best = None
    for t, row in enumerate(mu):
        for c in range(N):
            d = N-c
            a, b = sum(row[:c]), d*B-t
            z = p**a * q**b
            if best is None or z**best[1] < best[0]**d:
                best = z, d
                result = ((F(a, d), F(b, d)), (t, c))
    return result


def centered(r, modulus):
    return (r + modulus//2) % modulus - modulus//2


def height(V, p, q, m):
    """Minimum over D>0, using shortest centered representatives for Z."""
    P, Q = p**m, q**m
    mod = Q**len(V)
    inv = pow(P, -1, mod)
    residues = [-inv * sum(a * pow(Q*inv, j, mod) for j, a in enumerate(col)) % mod
                for col in zip(*V)]
    # D=mod, Z=0 works. No larger D can improve the current incumbent.
    best = (mod, mod, (0,)*len(residues))
    D = 1
    while D < best[0]:
        Z = tuple(centered(D*r, mod) for r in residues)
        H = max(D, *map(abs, Z))
        if H < best[0]:
            best = H, D, Z
        D += 1
    return best


def verify_height(V, p, q, m, witness):
    """Check witness and exclude smaller boxes after clearing denominators."""
    H, D, Z = witness
    assert len(Z) == len(V[0]) and D > 0 and max(D, *map(abs, Z)) == H
    P, Q = p**m, q**m
    B = len(V)
    mod, lhs = Q**B, P**B
    target = [sum(a*Q**j * P**(B-1-j) for j, a in enumerate(col))
              for col in zip(*V)]
    assert all((lhs*z + D*b) % mod == 0 for z, b in zip(Z, target))
    hits = {lhs*z % mod for z in range(1-H, H)}
    for d in range(1, H):
        assert any((-d*b) % mod not in hits for b in target)


@cache
def sign(a, b, p, q):
    """Sign of a + b*log(q)/log(p), by integer comparisons."""
    left = p**max(a, 0) * q**max(b, 0)
    right = p**max(-a, 0) * q**max(-b, 0)
    return (left > right) - (left < right)


@cache
def polygon(mu, ranks, p, q):
    """Check a lower hull against the direct support function on every piece.

    Encode (a+b*beta)/L by the integer pair (a,b). Since p,q>1 are
    coprime, beta is irrational. Here L clears all possible denominators.
    """
    N, B = len(mu[0]), len(mu)-1
    L = lcm(*range(1, N+1))
    zero = (0, 0)

    def cmp(u, v):
        return sign(u[0]-v[0], u[1]-v[1], p, q)

    key = cmp_to_key(cmp)

    def chord(u, v):
        d = v[0]-u[0]
        return tuple((y-x)*(L//d) for x, y in zip(u[1], v[1]))

    # Cost ordinates here are *unscaled*, before forming the chords.
    hull = [(0, zero)]
    for d in range(1, N+1):
        cost = min(((sum(row[:N-d]), d*B-t) for t, row in enumerate(mu)), key=key)
        point = (d, cost)
        while len(hull) >= 2 and cmp(chord(*hull[-2:]), chord(hull[-1], point)) >= 0:
            hull.pop()
        hull.append(point)
    z = []
    for u, v in zip(hull, hull[1:]):
        a, b = chord(u, v)
        z.extend([(-a, L*B-b)]*(v[0]-u[0]))
    assert len(z) == N and cmp(z[-1], zero) >= 0
    assert all(cmp(x, y) >= 0 for x, y in zip(z, z[1:]))
    assert (sum(a for a, b in z), sum(b for a, b in z)) == (0, L*B)
    assert sum(s != zero for s in z) == 1+ranks[B]
    for t, row in enumerate(mu):
        assert sum(v > 0 for v in row) == 1+ranks[t]
    # Strict z_1<1 only needs beta*t < 1+r_t. The stronger hypothesis
    # beta*t <= r_t tested below also suffices.
    small = all(q**t < p**(1+r) for t, r in enumerate(ranks))
    if all(q**t <= p**r for t, r in enumerate(ranks)):
        assert small
    assert (cmp(z[0], (L, 0)) < 0) == small
    # On [j,j+1] each raw t-term is a+b*beta-r*s. Include all pairwise
    # intersections with each other and with the indispensable zero line.
    knots = set(z)
    for j in range(B+1):
        lo, hi = (L*j, 0), (L*(j+1), 0)
        knots.update([lo, hi])
        lines = [(0, 0, 0)]
        for t, row in enumerate(mu):
            lines.append((-sum(v for v in row if v <= j), t, sum(v > j for v in row)))
        for (a, b, r), (c, d, u) in combinations(lines, 2):
            if r != u:
                scale = L//(r-u)
                s = ((a-c)*scale, (b-d)*scale)
                if cmp(s, lo) >= 0 and cmp(s, hi) <= 0:
                    knots.add(s)
    for s in knots:
        positive = [(a-s[0], b-s[1]) for a, b in z if cmp((a, b), s) > 0]
        lhs = sum(x for x, y in positive), sum(y for x, y in positive)
        terms = []
        for t, row in enumerate(mu):
            costs = [min(s, (L*v, 0), key=key) for v in row]
            terms.append((-sum(x for x, y in costs), L*t-sum(y for x, y in costs)))
        rhs = max([zero]+terms, key=key)
        assert lhs == rhs, (p, q, mu, s, z, lhs, rhs)
        if small:
            projected = [(-(1+r)*s[0], L*t-(1+r)*s[1]) for t, r in enumerate(ranks)]
            assert lhs == max([zero]+projected, key=key)
        if s == (L*(B+1), 0):
            # Beyond this endpoint all terms are constant. Without the
            # zero line, the maximum of the t-terms there would be -1.
            assert max(terms, key=key) == (-L, 0) and lhs == zero
    return tuple((F(x, L), F(y, L)) for x, y in z)


def successive(A, p, q, m, brute=False):
    """Finite sup-norm minima for rectangular data A[j][row][column].

    D may be zero. Every minimum is at most R since R times every
    coordinate unit is available. For fixed D, choose a centered Z.
    At each height where a solution exists, the centered vector and
    its feasible single-coordinate alternatives span all solutions
    there: subtract the centered vector to isolate each change.
    """
    P, Q, B = p**m, q**m, len(A)
    a, b = len(A[0][0]), len(A[0])
    R = Q**B
    box = range(-R, R+1)

    def dot(row, d):
        return sum(x*y for x, y in zip(row, d))

    if brute:
        # Clear P**(B-1) and check the entire box.
        target = [[sum(A[j][i][l]*Q**j*P**(B-1-j) for j in range(B))
                   for l in range(a)] for i in range(b)]
        vectors = [v for v in product(box, repeat=a+b)
                   if all((P**B*z+dot(row, v[:a])) % R == 0
                          for row, z in zip(target, v[a:]))]
    else:
        inv = pow(P, -1, R)
        coeff = [[sum(A[j][i][l]*pow(Q*inv, j, R) for j in range(B))
                  for l in range(a)] for i in range(b)]
        vectors = []
        for d in product(box, repeat=a):
            z = tuple(centered(-inv*dot(row, d), R) for row in coeff)
            vectors.append(d+z)
            for i, x in enumerate(z):
                alt = x-R if x > 0 else x+R
                vectors.append(d+z[:i]+(alt,)+z[i+1:])
    basis, ans = [], []
    for h, v in sorted((max(map(abs, v)), v) for v in vectors):
        if rank(basis+[v]) > len(basis):
            basis.append(v)
            ans.append(h)
            if len(basis) == a+b:
                break
    assert len(ans) == a+b
    return tuple(ans)


def shift_errors(M, h):
    """Greedy pivot sums at both ends for two-by-two polynomial matrices.

    M[row][column] lists coefficients in increasing powers of z.
    Subtract ell*(ell-1) + ell*t with t the order or degree of det M.
    """
    L = max(len(f) for row in M for f in row)-1
    ell = h-L
    assert ell > 0
    rows = []
    for i in range(ell):
        for row in M:
            coeff = [0]*(2*h)
            for j, f in enumerate(row):
                for k, a in enumerate(f):
                    coeff[2*(i+k)+j] = a
            rows.append(coeff)
    det = [0]*(2*L+1)
    for j in range(2):
        for a, x in enumerate(M[0][j]):
            for b, y in enumerate(M[1][1-j]):
                det[a+b] += (-1)**j*x*y
    support = [j for j, c in enumerate(det) if c]

    def error(order, t):
        kept, total = [], 0
        for j in order:
            col = [row[j] for row in rows]
            if rank(kept+[col]) > len(kept):
                kept.append(col)
                total += j//2
        assert len(kept) == 2*ell
        return total-ell*(ell-1)-ell*t

    return error(range(2*h), min(support)), error(reversed(range(2*h)), max(support))


def unit(B, k):
    return tuple(tuple(int(i == j) for i in range(k)) for j in range(B))


def pulse(B, j):
    return tuple((int(i == j),) for i in range(B))


def main():
    if not __debug__:
        raise RuntimeError("Certificates require assertions. Do not use -O.")
    # All binary data with B,k <= 4 and B*k <= 8. Add zero and
    # identity examples for larger shapes and one signed example.
    cases = set()
    for B in range(1, 5):
        for k in range(1, 5):
            if B*k <= 8:
                for bits in product(range(2), repeat=B*k):
                    cases.add(tuple(bits[i:i+k] for i in range(0, B*k, k)))
            cases.add(((0,)*k,)*B)
            if k >= B:
                cases.add(unit(B, k))
    mixed = ((1, 0), (0, 1), (1, 0), (0, 0))
    signed = ((1, -1), (2, 0), (-1, 2), (0, 1))
    cases.add(signed)
    slopes = {}
    full = zero = singles = orders = 0
    bases = [(3, 2), (5, 2), (9, 8)]
    for V in sorted(cases):
        B, k = len(V), len(V[0])
        mu = profile(V)
        orders += B+1
        ranks = tuple(rank(V[:t]) for t in range(B+1))
        shape = ranks[-1]
        full += int(shape == B)
        zero += int(shape == 0)
        single = k == 1 and sum(v[0] for v in V) == 1
        singles += int(single)
        if single:
            j = V.index((1,))
            for t in range(B+1):
                first = min(j+1, max(0, t-j))
                assert mu[t] == (first, t+1-first)
        for p, q in bases:
            (a, b), _ = slope(mu, p, q)
            slopes[V, p, q] = (a, b)
            z = polygon(mu, ranks, p, q)
            assert z[0] == (-a, B-b)
            if shape == B:
                assert z == ((0, F(B, B+1)),)*(B+1) + ((0, 0),)*(k-B)
                assert (a, b) == (0, F(B*B, B+1))
            if not shape:
                assert z == ((0, B),) + ((0, 0),)*k
                assert (a, b) == (0, 0)
            if single:
                # exp(2*slope) = min(q**B, q**(2*(B-j)), p**(2*(j+1))).
                assert (2*a).denominator == (2*b).denominator == 1
                assert (p**int(2*a) * q**int(2*b) ==
                        min(q**B, q**(2*(B-j)), p**(2*(j+1))))
    assert slopes[mixed, 9, 8] == slopes[signed, 9, 8] == (F(1, 2), 2)
    assert slopes[mixed, 3, 2] == (0, F(8, 3))
    assert (len(cases), orders, full, zero, singles) == (722, 2764, 287, 16, 10)
    print("Arrays, truncations, full row rank, zero arrays, scalar pulses:",
          len(cases), orders, full, zero, singles)

    # The compressed rank formula can fail beyond s=1. For this scalar
    # pulse at s=2, 4*beta-3>0, yet all rank-only terms are nonpositive.
    pulse4 = profile(pulse(4, 0))
    assert polygon(pulse4, (0, 1, 1, 1, 1), 9, 8) == ((-1, 4), (1, 0))
    assert 8**4 > 9**3
    assert all(8**t <= 9**(2*(1+int(t > 0))) for t in range(5))
    print("Hull/support cases, distinct profile/base pairs:",
          len(cases)*len(bases), polygon.cache_info().currsize)
    # Seven cases with one D coordinate, then two with a=2, b=3.
    finite = [(((0,),)*2, 1), (unit(1, 1), 3), (unit(2, 2), 1),
              (pulse(4, 0), 1), (mixed, 1), (signed, 1), (unit(3, 3), 1)]
    spectra = []
    for V, m in finite:
        A = tuple(tuple((x,) for x in row) for row in V)
        minima = successive(A, 3, 2, m)
        assert minima == successive(A, 3, 2, m, brute=True)
        assert minima[0] == height(V, 3, 2, m)[0]
        spectra.append(minima)
    assert spectra == [(1, 4), (2, 3), (2, 2, 2), (3, 4), (4, 6, 6), (4, 5, 6), (4, 4, 4, 4)]
    print("Finite minima for one D coordinate, (p,q)=(3,2):", spectra)
    # [[1,0],[0,z],[0,0]] and [[1,z],[z,1],[1,-1]].
    rectangular = [
        (((1, 0), (0, 0), (0, 0)), ((0, 0), (0, 1), (0, 0))),
        (((1, 0), (0, 1), (1, -1)), ((0, 1), (1, 0), (0, 0))),
    ]
    spectra = []
    for A in rectangular:
        minima = successive(A, 3, 2, 1)
        assert minima == successive(A, 3, 2, 1, brute=True)
        spectra.append(minima)
    assert spectra == [(1, 2, 2, 2, 4), (1, 2, 2, 2, 2)]
    print("Finite minima for (a,b,B,p,q,m)=(2,3,2,3,2,1):", spectra)

    # For V=1, B=4, m=1, a vector independent of (9,-1) has
    # |D+9Z| >= 4096. The pair (406,410) gives the second minimum.
    A = (((1,),),) + (((0,),),)*3
    example = successive(A, 9, 8, 1)
    assert 406+9*410 == 8**4 > 10*409
    assert example == (9, 410)
    print("V=1, (B,p,q,m)=(4,9,8,1), finite minima:", example)

    # M=[[1,z],[z,z+z^2]], det M=z, and its reversal z^2 M(1/z).
    M = (((1,), (0, 1)), ((0, 1), (0, 1, 1)))
    rev = tuple(tuple((f+(0,)*(3-len(f)))[::-1] for f in row) for row in M)
    for h in range(3, 11):
        assert shift_errors(M, h) == (0, 2)
        assert shift_errors(rev, h) == (-2, 0)
    print("Low/high pivot errors for h=3..10: M (0,2), reversal (-2,0)")

    # Each reference height below is an exact finite value.
    tests = [
        (((0, 0),)*4, 3, 2, (1, 1, 1, 1, 1)),
        (unit(1, 1), 3, 2, (1, 1, 2, 1, 5)),
        (unit(2, 2), 3, 2, (2, 4, 8, 16, 64)),
        (unit(3, 3), 3, 2, (4, 16, 64, 256, 1440)),
        (unit(4, 4), 3, 2, (8, 64, 512, 4096, 34453)),
        (pulse(4, 0), 3, 2, (3, 9, 27, 81, 243)),
        (pulse(4, 1), 3, 2, (2, 13, 56, 80, 333)),
        (pulse(4, 2), 3, 2, (4, 16, 64, 256, 1024)),
        (pulse(4, 3), 3, 2, (2, 4, 8, 16, 32)),
        (((1, 1),)*4, 3, 2, (1, 5, 19, 65, 211)),
        (mixed, 9, 8, (136, 25408)),
        (signed, 9, 8, (116, 20626)),
    ]
    count = 0
    print("V | p,q | coefficients of log p, log q in first slope | heights from m=1")
    for V, p, q, expected in tests:
        for m, value in enumerate(expected, 1):
            cert = height(V, p, q, m)
            assert cert[0] == value, (V, p, q, m, cert)
            verify_height(V, p, q, m, cert)
            count += 1
        a, b = slopes[V, p, q]
        print(f"{V} | {p},{q} | {a},{b} | {expected}")
    assert count == 54
    print("Exact finite heights:", count)
    print("Finite checks only. No assertion about convergence or its speed.")


if __name__ == "__main__":
    main()
