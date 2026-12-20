"""Exact independent checks of changes of frame in Appendix C and exponents in C and D."""

from fractions import Fraction as Q
from itertools import product
from check import E, T, cross, dot, lin, mul, mv, phi, plus, rotation, times


def path_checks():
    # H_i and H_z are original transports. R is the new transport i->z.
    # All three path segments may contain an edge h, in either orientation.
    def sample(n):
        return rotation(tuple(Q(n * n - 3 * j, n + 9 + j) for j in range(3)))

    H_i, H_z, R, R1, U = (sample(n) for n in (1, 3, 5, 4, 7))
    P = mul(H_i, R, T(H_z))
    for a in E:
        left = mul(T(R), cross(mv(T(H_i), a)), R, U)
        b = mv(T(P), a)
        right = mul(T(H_z), cross(b), H_z, U)
        assert left == right
        assert mv(H_z, mv(T(R), mv(T(H_i), a))) == b
        assert sum(dot(mv(H_i, c), a) ** 2 for c in E) == 1
    P1 = mul(H_i, R1, T(sample(6)))
    V = mul(H_z, U, T(sample(6)))
    assert mul(P, V, T(P1)) == mul(H_i, R, U, T(R1), T(H_i))

    # An edge h on a path contributes [u]x on the left after multiplication
    # by the corresponding signed prefix. Test all 3^3 incidence patterns.
    def segment(first, last, eps, dU):
        if eps == 0:
            X = mul(first, last)
            dX = lin((0, E))
        else:
            X = mul(first, U if eps > 0 else T(U), last)
            dX = mul(first, dU if eps > 0 else T(dU), last)
        return X, dX

    for a in E:
        dU = mul(cross(a), U)
        for i, j, k in product((-1, 0, 1), repeat=3):
            X, dX = segment(H_i, R1, i, dU)
            Y, dY = segment(R, H_i, j, dU)
            Z, dZ = segment(H_z, R1, k, dU)
            Qp = mul(X, Y, T(Z))
            dQ = lin((1, mul(dX, Y, T(Z))), (1, mul(X, dY, T(Z))),
                      (1, mul(X, Y, T(dZ))))
            t = phi(mul(dQ, T(Qp)))
            assert dQ == mul(cross(t), Qp)
            # The base transport acts by a commutator on an attached face.
            B = mul(Qp, V, T(Qp))
            dB = lin((1, mul(dQ, V, T(Qp))), (1, mul(Qp, V, T(dQ))))
            assert phi(dB) == mv(cross(t), phi(B))
            assert dot(t, phi(dB)) == 0
    print("C4-C7: 3 color directions, adjacent endpoints, 81 signed path derivatives exact")


def second_order():
    # At identity the quadratic skew coefficient for two factors is half
    # the cross product. Its first variation in the same color vanishes.
    n = 0
    for a in E:
        for x, y in product(E + ((2, 1, -3),), repeat=2):
            assert phi(mul(cross(x), cross(y))) == times(Q(1, 2), mv(cross(x), y))
            for u, v in product((-1, 0, 1), repeat=2):
                D = lin((u, mul(cross(a), cross(y))), (v, mul(cross(x), cross(a))))
                assert dot(a, phi(D)) == 0
                n += 1
    print(f"B6-B7, C9: {n} quadratic variations with zero projection")


def exponents():
    for d in (3, 4, 5, 8, 16):
        # In C2 we may take delta <= R^{-d/2}. The root estimate uses
        # the scale restriction delta*s^{(d+2)/2} <= 1.
        h = Q(d, 2)
        beta = Q(1)
        for alpha, target in [(Q(1, 5), Q(7, 10)), (Q(3, 10), Q(11, 20)),
                              (Q(1, 3), Q(1, 2))]:
            assert alpha * (d + 2) / 2 <= h
            costs = (Q(1, 2), 1 - alpha*h, 1 - h + alpha*Q(3, 2),
                     1 - h + beta + alpha, 2 - h)
            assert max(costs) <= target
            beta = target
    print("C2: 3 link estimates checked at d=3,4,5,8,16")
    for beta, alpha, target in [(Q(1), Q(1, 5), Q(7, 10)), (Q(18, 25), Q(3, 10), Q(11, 20)),
                                (Q(14, 25), Q(2, 5), Q(23, 50))]:
        costs = (1 - 3*alpha/2, 2*alpha - Q(1, 2), beta + alpha - Q(1, 2),
                 beta - Q(1, 2))
        assert max(costs) == target
        print("D3-D4: beta, alpha, maximum", beta, alpha, max(costs))
    assert Q(1, 2) - target == Q(1, 25)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    path_checks()
    second_order()
    exponents()
