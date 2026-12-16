"""Independent exact spot checks of the inequalities and negative controls."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
import gzip
import json
import random
import verify as ck

rng = random.Random(17004)
r = Q(ck.R, 1000)


def check_vertices():
    # Direct elimination on the binomial basis, columns indexed by deficits.
    found = set()
    for S in combinations(range(18), 5):
        A = [[Q(comb(17-i, j)) for i in S]+[r**j/factorial(j)] for j in range(5)]
        for j in range(5):
            q = A[j][j]
            A[j] = [x/q for x in A[j]]
            for i in range(5):
                if i != j:
                    A[i] = [x-A[i][j]*y for x, y in zip(A[i], A[j])]
        if min(row[-1] for row in A) < 0:
            continue
        p = [Q(0)]*18
        for i, row in zip(S, A):
            p[i] = row[-1]
        found.add(tuple(p))
    other = set(tuple(Q(x, sum(row)) for x in row) for row in ck.vertices())
    assert other == found and min(p[0] for p in found) > 0
    print('binomial solves:', comb(18, 5), 'distinct vertices:', len(found))
    return sorted(found)


def synthetic(p, pivot):
    # Every nonempty omitted block covers the pivot, so a path conditioned
    # on any one visit can have deficits on at most one (fixed) side.
    for k, mass in enumerate(p):
        start = rng.randint(max(0, pivot-k+1), min(pivot, 17-k)) if k else 0
        if mass:
            yield set(range(start, start+k)), mass


def separated():
    # Product law on two regions, no assumption of RK order.
    def options(start, length):
        q = [rng.randint(1, 9) for _ in range(length)]
        q.append(120)
        for k in range(length+1):
            mid = start+length//2
            a = rng.randint(max(start, mid-k+1), min(mid, start+length-k)) if k else start
            yield set(range(a, a+k)), Q(q[k-1], sum(q))
    for (A, p), (B, q) in product(options(0, 7), options(8, 9)):
        yield A | B, p*q


def law(paths, env):
    x = defaultdict(Q)
    blocks = defaultdict(list)
    for missing, mass in paths:
        x[len(missing)] += mass
        walk = sorted(set(range(17))-missing)
        for j, i in enumerate(walk):
            d = i-j
            e = len(missing)-d
            x[i, d, e] += mass
            blocks[i, e].append((d, mass))
            if not e and d:
                x['T', i] += mass

    for (i, e), sample in blocks.items():
        S = sum(p for d, p in sample)
        mean = sum(p*d for d, p in sample)/S
        # Pairwise variance instead of a moment subtraction.
        v = sum(p*q*(d-t)**2 for (d, p), (t, q) in combinations(sample, 2))/S
        x['v', i, e] = v
        x['w', i, e] = mean*v
        for d in range(i+1):
            assert x[0]*x[i, d, e] == x[i, d, 0]*x[i, 0, e]

    check_order = env is not None
    if not check_order:
        def bound(f):
            z = 1000*sum(x[k]*f(k) for k in range(1, 17))/x[0]
            return -(-z//1)
        env = ([1000]+[bound(lambda j: j == k) for k in range(1, 17)],
               bound(lambda j: max(j-7, 0)), bound(lambda j: max(7-j, 0)), None)
    assert env[1] < 7000
    f = [1000*x['T', j]/x[0] for j in range(17)]
    lo = [q//1 for q in f]
    hi = [-(-q//1) for q in f]
    assert f == sorted(f)
    rows = ck.constraints(env, lo, hi)[0 if check_order else 5:-3]
    for t, b, eq in rows:
        y = sum(x[j]*c for j, c in t)
        assert (y == b if eq else y <= b), (t, b, y)
    return len(rows)


def bad_proofs():
    with gzip.open(ck.FILE, "rt") as raw:
        r0, tree = json.load(raw)
    i, t, left, right = tree
    leaf = tree
    while len(leaf) > 1:
        leaf = leaf[2]
    rows = ck.constraints(ck.envelope(), [0]*17, ck.envelope()[-1])
    j = next(j for j, (_, _, eq) in enumerate(rows) if not eq)
    for data in ([r0-1, tree], [r0, [i, t, left]], [r0, [i, 0, left, right]],
                 [r0, [i, t, [[]], right]], [r0, [[[j, -1]]]],
                 [r0, [[[False, 1]]]], [r0, [[[-1, 1]]]],
                 [r0, [[[j, 0.1]]]], [r0, leaf]):
        try:
            ck.replay(data)
        except ValueError:
            pass
        else:
            raise AssertionError("bad proof admitted")
    print("rejected nine mutations including a leaf transplanted to the root")


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("enable assertions")
    points = check_vertices()
    envelope = ck.envelope()
    n = sum(law(synthetic(p, j % 17), envelope) for j, p in enumerate(points))
    m = sum(law(separated(), None) for _ in range(24))
    print("single-block rows:", n, "two-region rows:", m)
    bad_proofs()
