"""Finite algebra checks for the SO(3) paper, using only Python's standard library."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import exp, cos, pi, sinh, acosh

E = tuple(tuple(Q(i == j) for j in range(3)) for i in range(3))
basis = E


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def times(t, x):
    return tuple(t * a for a in x)


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def T(A):
    return tuple(zip(*A))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def mm(A, B):
    return tuple(tuple(dot(row, col) for col in T(B)) for row in A)


def mul(*args):
    C = E
    for A in args:
        C = mm(C, A)
    return C


def lin(*terms):
    return tuple(
        tuple(sum(t * A[i][j] for t, A in terms) for j in range(3)) for i in range(3)
    )


def cross(a):
    x, y, z = a
    return ((0, -z, y), (z, 0, -x), (-y, x, 0))


def phi(A):
    return tuple((A[i][j] - A[j][i]) / Q(2) for i, j in ((2, 1), (0, 2), (1, 0)))


def rotation(z):
    # Cayley coordinates in R^3.
    C = cross(z)
    s = 2 / (1 + dot(z, z))
    A = lin((1, E), (s, C), (s, mm(C, C)))
    assert mm(A, T(A)) == E
    return A


def endpoint():
    V = [rotation(tuple(Q(n*i-3, 5) for i in (2, 3, 5))) for n in (1, 3, -2, -1)]
    W = (V[0], V[1], T(V[2]), T(V[3]))
    coeff = {}
    total = (0, 0, 0)
    for i, j in permutations(range(3), 2):
        C = phi(tuple(tuple(Q(a==i and b==j) for b in range(3)) for a in range(3)))
        for k, l, m in product(range(3), repeat=3):
            key = ((i,k), (k,l), (m,l), (j,m))
            assert key not in coeff
            coeff[key] = C
            total = plus(total, times(V[0][i][k] * V[1][k][l] * V[2][m][l] * V[3][j][m], C))
    assert total == phi(mul(*W))
    c2 = sum(dot(c,c) for c in coeff.values())
    assert c2 == Q(81,2)
    # Second moments via the orientation-preserving signed permutation group.
    group = []
    for perm in permutations(range(3)):
        inv = sum(perm[i] > perm[j] for i, j in combinations(range(3), 2))
        for x,y in product((-1,1),repeat=2):
            z = (-1)**inv * x*y
            group.append(tuple(times(s, E[k]) for s,k in zip((x,y,z),perm)))
    assert len(group) == 24
    for i,j,k,l in product(range(3), repeat=4):
        assert sum(A[i][j]*A[k][l] for A in group) == 8*(i==k and j==l)
    q = sum(dot(phi(A),phi(A)) for A in group) / len(group)
    assert q == Q(1,2)
    print("endpoint entries, sum squares, Haar moment, prefactor",len(coeff), c2, q, q*q/c2)
    return V, W


def variations(V, W):
    whole = mul(*W)
    for a in E:
        for h in range(4):
            C = cross(a)
            dV = mm(C,V[h])
            dW = list(W)
            dW[h] = dV if h < 2 else T(dV)
            dQ = mul(*dW)
            eps = 1 if h < 2 else -1
            u = mv(mul(*W[:h+int(h>=2)]),a)
            assert dQ == lin((eps,mm(cross(u),whole)))
            assert -tr(dQ) == 2*eps*dot(u,phi(whole))
            assert 2*dot(a,phi(dQ)) == eps*(tr(whole)*dot(a,u)-dot(a,mv(whole,u)))
            assert dot(a, phi(lin((1,mm(C,whole)),(-1,mm(whole,C))))) == 0
    print("all 12 signed prefix derivatives, scores and same-color projections exact")


def asymptotics():
    # Small-field examples for (11a) with nonzero tree-frame rotations.
    vectors = ((1,2,-3),(-2,1,0),(4,-2,1),(-1,3,2))
    a = tuple(Q(x,3) for x in (2,1,2))
    assert dot(a,a) == 1
    C = cross(a)
    rates = (1,0,-1,0)
    for k in (5,7,9,11):
        delta = Q(1,2**k)
        V = [rotation(times(delta,z)) for z in vectors]
        W = V[:2] + [T(A) for A in V[2:]]
        Qp = mul(*W)
        F = times(1/delta,phi(Qp))
        maximum = [0,0]
        for h in range(4):
            dW = []
            for i in range(4):
                s = 1 if i<2 else -1
                l,r = rates[i], rates[(i+1)%4]
                if i<2:
                    l += int(h==i)
                else:
                    r += int(h==i)
                dW.append(lin((delta*l,mm(C,W[i])),(-delta*r,mm(W[i],C))))

            def diff(prefix):
                return lin(*[(1,mul(*W[:i],dW[i],*W[i+1:prefix])) for i in range(prefix)])

            dF = times(1/delta,phi(diff(4)))
            maximum[0] = max(maximum[0],abs(dot(a,dF)-(1 if h<2 else -1))/delta**2)
            for e in range(4):
                m = e+int(e>=2)
                u = mv(mul(*W[:m]),a)
                du = mv(diff(m),a)
                dsig = dot(du,F) + dot(plus(u,times(-1,a)),dF)
                maximum[1] = max(maximum[1],abs(dsig)/delta**2)
        if k==5:
            ref = maximum
        if k==11:
            assert all(Q(1,2)<u/v<2 for u,v in zip(maximum,ref))
        print(f"delta=2^-{k} projected derivative and score errors divided by delta^2", *(f"{float(v):.7f}" for v in maximum))


def spectrum():
    # Positive time-integrated spatial kernel. Midpoint quadrature in d=3.
    m = 240
    omega = [2-2*cos(pi*(i+.5)/m) for i in range(m)]
    out = {n:0. for n in (1,2,4,8,16)}
    for x,y in product(omega,repeat=2):
        u = acosh(1+(x+y)/2)
        for n in out:
            out[n] += (x+y)*exp(-n*u)/(2*sinh(u)*m*m)
    assert all(v>0 for v in out.values())
    print("d=3 values n^3 K(n) for n=1,2,4,8,16",*(f"{v*n**3:.7f}" for n,v in out.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    variations(*endpoint())
    asymptotics()
    spectrum()
