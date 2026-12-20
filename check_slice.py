"""Finite algebra checks for the slice variational argument, in exact arithmetic."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod

from check import E, T, cross, lin, mm, mul, mv, rotation


def fock():
    # In the polynomial representation, the annihilators differentiate
    # and the creators multiply. Check the normal order on 2-variable
    # monomials of bounded degree without a cutoff on intermediate powers.
    def fall(n, k):
        return comb(n, k)*factorial(k)

    def ff(ns, ks):
        return prod(fall(n, k) for n, k in zip(ns, ks))

    count = 0
    for p, q, n in product(product(range(5), repeat=2), repeat=3):
        direct = ff([i+j for i, j in zip(n, q)], p) - ff(n, p)
        via_derivatives = 0
        for a in product(*(range(min(i, j)+1) for i, j in zip(p, q))):
            if a == (0, 0):
                continue
            weight = Q(ff(p, a)*ff(q, a), prod(map(factorial, a)))
            via_derivatives += weight*ff(n, [i-j for i, j in zip(p, a)])
        assert direct == via_derivatives
        count += 1
    print("E4 exact two-variable commutator coefficients:", count)


def paths(p):
    def step(x, i):
        return x[:i] + (x[i]+1,) + x[i+1:]

    sites = list(product(range(1, 4), repeat=p))
    through = defaultdict(list)
    local = defaultdict(set)
    counts = defaultdict(int)
    for x in sites:
        prefix = []
        z = (0,)*p
        for i, a in enumerate(x):
            for _ in range(a):
                prefix.append((z, i))
                z = step(z, i)
        square = [(x, 1), (step(x, 1), 0), (step(x, 0), 1), (x, 0)]
        assert not set(prefix).intersection(square)
        assert z == x
        for k in range(1, 4):
            counts[k] += comb(len(prefix), k)
            for S in combinations(prefix, k):
                through[frozenset(S)].append(prefix[:prefix.index(S[-1])+1])
            for S in combinations(prefix+square, k):
                if set(S).intersection(square):
                    local[frozenset(S)].add(x)
    for S, prefixes in through.items():
        assert all(t == prefixes[0] for t in prefixes)
    for S, group in local.items():
        assert len(group) <= 2*len(S)
    for k in range(1, 4):
        assert sum(len(v) for S, v in through.items() if len(S) == k) == counts[k]
    print(f"E6 spatial dimension {p}: {len(through)} tree sets, {len(local)} local sets")


def hessian():
    V = [rotation(tuple(Q((j+1)*n - 5, 7+j) for j in range(3))) for n in (2, 3, -1, 1)]
    W = V[:2] + [T(A) for A in V[2:]]
    Qp = mul(*W)
    for a in E:
        # Compute the true second derivative of each forward/reverse step.
        X = cross(a)
        X2 = mm(X, X)
        for y in product((-1, 0, 2), repeat=4):
            dW = [mm(X, V[i]) if i < 2 else T(mm(X, V[i])) for i in range(4)]
            ddW = [mm(X2, V[i]) if i < 2 else T(mm(X2, V[i])) for i in range(4)]
            direct = [(y[i]**2, mul(*W[:i], ddW[i], *W[i+1:])) for i in range(4)]
            for i, j in combinations(range(4), 2):
                direct.append((2*y[i]*y[j], mul(*W[:i], dW[i], *W[i+1:j], dW[j], *W[j+1:])))
            axes = [cross(mv(mul(*W[:i+int(i>=2)]), a)) for i in range(4)]
            c = y[:2] + tuple(-t for t in y[2:])
            A = lin(*zip(c, axes))
            terms = [(1, mm(A, A))]
            for i, j in combinations(range(4), 2):
                terms += [(c[i]*c[j], mm(axes[i], axes[j])), (-c[i]*c[j], mm(axes[j], axes[i]))]
            assert lin(*direct) == mm(lin(*terms), Qp)
    print("E9 signed second variations:", 3*3**4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    fock()
    paths(2)
    paths(3)
    hessian()
