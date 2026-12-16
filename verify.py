"""Pure integer certificate checker for PC-90013, contribution (b).

See proof.md. Deficit flows and f-bounds follow Asagiri #1065.
This checker reconstructs rows from scratch, using ordinary raw
moments for the length vertices and a separate set of row indices.
"""
from itertools import combinations
from math import prod, perm
from pathlib import Path
import gzip
import json

R = 11875
M = 1000
FILE = Path(__file__).with_name("proof.json.gz")


def need(ok):
    if not ok:
        raise ValueError("invalid proof")


def vertices():
    # M^4 times E[K^j], from factorial moments.
    a, b, c, d, e = [M**(4-j) * R**j for j in range(5)]
    raw = [a, b, b+c, b+3*c+d, b+7*c+6*d+e]
    for lengths in combinations(range(18), 5):
        nums = []
        for k in lengths:
            coeff = [1]
            denom = 1
            for t in lengths:
                if t != k:
                    denom *= k-t
                    coeff = [u-t*v for u, v in zip([0]+coeff, coeff+[0])]
            num = sum(x*y for x, y in zip(coeff, raw))
            if num*denom < 0:
                break
            nums.append((num, denom))
        else:
            common = prod(abs(q) for p, q in nums)
            weights = [0]*18
            for k, (p, q) in zip(lengths, nums):
                weights[17-k] = p*(common//q)
            need(weights[0] > 0)
            yield weights


def envelope():
    vs = list(vertices())
    need(vs)

    def cap(fun):
        return max((M*sum(p[k]*fun(k) for k in range(1, 17))+p[0]-1)//p[0]
                   for p in vs)

    upper = [cap(lambda k: k <= i) for i in range(17)]
    ceilings = [M]+[cap(lambda k: k == i) for i in range(1, 17)]
    plus, minus = [cap(lambda k: max(s*(k-7), 0)) for s in (1, -1)]
    need(plus < 7*M)
    return ceilings, plus, minus, upper

# Column labels 0..17 are p_k; the rest are symbolic.
def V(i, e):
    return 'v', i, e


def W(i, e):
    return 'w', i, e


def F(i, d):
    return i, d, 0


def Z(i, d, e):
    return i, d, e


def box(j):
    if type(j) is int:
        return 1
    return {'v': 256, 'w': 4096}.get(j[0], 1)


def constraints(env, low, high):
    caps, plus, minus, _ = env
    rows = []

    def le(terms):
        rows.append((terms, 0, False))

    def eq(terms, rhs=0):
        rows.append((terms, rhs, True))

    for j in range(5):
        eq([(k, M**j*perm(17-k, j)) for k in range(18)], R**j)
    for x in range(17):
        for k in range(17-x):
            eq([(Z(x+d, d, k-d), 1) for d in range(k+1)]+[(k, -1)])

    for i in range(17):
        T = ('T', i)
        L, U = low[i], high[i]
        l = max(0, M*(7*L-minus)//(M+L))
        h = min(i*M, (M*(7*U+plus)+M+U-1)//(M+U))
        eq([(F(i, d), 1) for d in range(1, i+1)]+[(T, -1)])
        if i:
            for d in range(1, i):
                le([(F(i-1, d), 1), (F(i, d), -1)])
        if i > 1:
            inc = [(V(i-1, 0), M*M), (V(i, 0), -M*M)]
            for d in range(1, i+1):
                q = max(0, l-d*M, d*M-h)**2
                inc.append((F(i, d), q))
                if d < i:
                    inc.append((F(i-1, d), -q))
            le(inc)

        for e in range(17-i):
            g = Z(i, 0, e)
            C = caps[e]
            ds = range(1, i+1)

            def pos(fun):
                return [(Z(i, d, e), fun(d)) for d in ds]

            if i and e:
                le([(g, 1), (Z(i-1, 0, e), -1)])
            le([(g, -U)]+pos(lambda d: M))
            le([(g, L)]+pos(lambda d: -M))
            if e:
                le([(g, -M*L), (T, -M*C), (0, C*L)]+pos(lambda d: M*M))
                le([(g, M*U), (T, M*C), (0, -C*U)]+pos(lambda d: -M*M))
            if not i:
                continue

            v, w = V(i, e), W(i, e)
            if e:
                le([(v, M), (V(i, 0), -C)])
                for d in ds:
                    le([(Z(i, d, e), M), (F(i, d), -C)])
            le([(g, l)]+pos(lambda d: l-d*M))
            le([(g, -h)]+pos(lambda d: d*M-h))
            le([(v, -M*M), (g, l*h)]+pos(lambda d: (d*M-l)*(d*M-h)))
            for t in range(min(2*i, 12)+1):
                le([(v, 4), (g, -t*t)]+pos(lambda d: -(2*d-t)**2))
            for q in (0, 49):
                def coeff(d):
                    return M*(M*q+(d*d-q)*(M+(L if d*d >= q else U)))
                le([(g, q*L*U), (v, -(M+L)*(M+U))]+pos(coeff))

            le([(w, M), (v, -h)])
            if e == 0:
                for t in range(13):
                    def tangent(d):
                        end = h if d >= 7 else l
                        return -d*(4*(d-7)*end+4*M*(7-t)*d+M*t*t)
                    le([(w, 4*M), (v, 4*M*(7-t))]+pos(tangent))

            # Support functions of the mixed moment, for every e.
            slopes = (-6, -3, 0, 2, 4, 5) if e else (0, 2, 3, 4, 5, 6, 7)
            for k in slopes:
                def quadratic(d):
                    t = min(2*h, max(2*l, M*(k+d)))
                    return -d*(t-2*M*k)*(2*M*d-t)
                le([(w, 4*M*M), (v, -4*M*M*k)]+pos(quadratic))

    pairs = [(i, e) for i in range(1, 17) for e in range(17-i)]
    eq([(V(i, e), 2*M**2) for i, e in pairs], R**2)
    eq([(V(i, e), (16-i-e)*6*M**3) for i, e in pairs], R**3)
    eq([(V(i, e), i*3*M**3) for i, e in pairs]
       +[(W(i, e), -3*M**3) for i, e in pairs], R**3)
    return rows


def margin(rows, witness):
    residual = {}
    total = 0
    need(type(witness) is list)
    for idx, m in witness:
        need(type(idx) is int and 0 <= idx < len(rows) and type(m) is int)
        terms, rhs, is_eq = rows[idx]
        need(is_eq or m >= 0)
        for j, c in terms:
            residual[j] = residual.get(j, 0)+m*c
        total += m*rhs
    return sum(box(j)*min(c, 0) for j, c in residual.items())-total


def replay(payload):
    r, tree = payload
    need(type(r) is int and r == R)
    env = envelope()
    stats = dict(leaves=0, depth=0, terms=0)

    def visit(node, a, b, depth):
        need(type(node) is list and len(node) in (1, 4))
        if len(node) == 1:
            delta = margin(constraints(env, a, b), node[0])
            need(delta > 0)
            stats['leaves'] += 1
            stats['depth'] = max(stats['depth'], depth)
            stats['terms'] += len(node[0])
            return
        i, t, small, large = node
        need(type(i) is int and type(t) is int and 0 <= i <= 16 and a[i] < t < b[i])
        visit(small, a, [min(t, x) for x in b[:i+1]]+b[i+1:], depth+1)
        visit(large, a[:i]+[max(t, x) for x in a[i:]], b, depth+1)

    visit(tree, [0]*17, env[-1], 0)
    return stats


if __name__ == "__main__":
    with gzip.open(FILE, "rt", encoding="ascii") as f:
        summary = replay(json.load(f))
    print(json.dumps(dict(summary, valid=True, problem_id="PC-90013",
                          strict_upper=f"{R//M}.{R%M:03d}"), sort_keys=True))
