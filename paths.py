"""Check the moment translation on an exact ten-stage example at three radii."""
from fractions import Fraction as Q
from math import perm


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def apply(A, b):
    return [dot(row, b) for row in A]


def times(x, y):
    return [a*b for a, b in zip(x, y)]


def paths(P, i=10, mass=Q(1), seen=()):
    if sum(P[i]) < 1:
        yield seen, mass*(1-sum(P[i]))
    for j, w in enumerate(P[i]):
        if w:
            yield from paths(P, j, mass*w, seen+(j,))


def example():
    # Stages 0..9 and output 10. Construct B from the Euler probabilities.
    P = [[Q(0)]*11 for _ in range(11)]
    for i in range(1, 10):
        P[i][i-1] = Q(2, 5) if i == 5 else Q(1)
    P[10][4], P[10][9] = Q(9, 25), Q(3, 5)
    B = []
    for i, row in enumerate(P):
        B.append([row[j]/6+sum(row[k]*B[k][j] for k in range(i)) for j in range(11)])
    A = [row[:10] for row in B[:10]]
    b = B[10][:10]
    c = list(map(sum, A))
    u, y = apply(A, c), times(c, c)
    assert [dot(b, z) for z in ([1]*10, c, y, u, times(c, y), times(c, u),
                                apply(A, y), apply(A, u))] == [Q(1, k) for k in (1,2,3,6,4,8,12,24)]
    for r in [Q(6), Q(3), Q(7, 11)]:
        # Independently solve (I+rB) P_r = rB by forward substitution.
        T = []
        for i, a in enumerate(B):
            T.append([r*(a[j]-sum(a[k]*T[k][j] for k in range(i))) for j in range(11)])
            assert min(T[i]) >= 0 and sum(T[i]) <= 1
        walks = list(paths(T))
        for j in range(5):
            assert sum(perm(len(p), j)*q for p, q in walks) == r**j
        total = higher = lower = 0
        for i in range(10):
            events = [(len(p)-1-p.index(i), p.index(i), q) for p, q in walks if i in p]
            s = sum(q for x, y, q in events)
            m = sum(q*x for x, y, q in events)/s
            v = sum(q*(x-m)**2 for x, y, q in events)
            assert m == r*c[i] and s == r*b[i]
            total += v
            lower += m*v
            higher += sum(q*y*(x-m)**2 for x, y, q in events)
        assert (total, higher, lower) == (r*r/2, r**3/6, r**3/3)
        print('r =', r, 'walks =', len(walks), 'variance totals:', total, higher, lower)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("enable assertions")
    example()
