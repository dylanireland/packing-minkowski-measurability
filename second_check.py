#!/usr/bin/env python3
"""Second program for the paper "Packing constants and Minkowski measurability on the line".

    python3 second_check.py

Python 3.8 or later, no packages. It shares no code with verify.py and looks at other things: Lemma 3.1 on random trees,
the volumes of the neighborhoods of the two Cantor sets, the alternating sets of Section 4.3, the formula for monotone
sets, the riffle for d = 1/3, the function f of Theorem 1.4, and a partition for d = 2/3 that is made in another way.
The random trees and one count of gaps are done with whole numbers and fractions. The rest is in double precision, so
it is a test and not a proof. The last line is CONFIRMED, or the program stops with an error.
"""
import cmath
import math
import random
from bisect import bisect_right
from fractions import Fraction

LOG = [0.0] + [math.log(n) for n in range(1, 200001)]


def zeta(s, a=1.0):
    """The sum of (m + a)^(-s) over m >= 0, by the Euler-Maclaurin formula."""
    total = 0
    while a < 30:
        total += a ** -s
        a += 1
    return total + a ** (1 - s) / (s - 1) + a ** -s / 2 + s * a ** (-s - 1) / 12 - s * (s + 1) * (s + 2) * a ** (-s - 3) / 720


def f(z):
    """f(z) = sum of n^(z-1)/(n+1), for Re z < 1."""
    z = complex(z)
    M = 80 + int(abs(z.imag))
    total = sum(cmath.exp((z - 1) * LOG[n]) / (n + 1) for n in range(1, M))
    for i in range(10):                              # 1/(n+1) = 1/n - 1/n^2 + 1/n^3 - ...
        s = 2 + i - z
        term = cmath.exp(-s * LOG[M])
        rest = M * term / (s - 1) + term / 2
        term *= s / M
        for q, number in ((1, 12), (3, -720), (5, 30240), (7, -1209600)):
            rest += term / number
            term *= (s + q) * (s + q + 1) / M ** 2
        total += rest if i % 2 == 0 else -rest
    return total


def A(d):
    return f(d).real


# ---- Lemma 3.1 on random trees

def random_trees(rng, how_many, depth):
    tests = 0
    for _ in range(how_many):
        nodes, row = [], [(0, 10 ** 40)]
        for g in range(depth + 1):
            nodes += [y - x for x, y in row]
            if g == depth:
                break
            below = []
            for x, y in row:                         # the gap is at least as long as the longer child
                c = y - x
                longer = rng.randrange(c // 50, 49 * c // 100)
                shorter = rng.randrange(1 + longer // 50, min(longer, c - 2 * longer) + 1)
                if rng.random() < 0.5:
                    longer, shorter = shorter, longer
                below += [(x, x + longer), (y - shorter, y)]
            row = below
        points = [p for piece in row for p in piece]
        top = max(y - x for x, y in row)             # the longest interval of the last generation
        choices = [c for c in nodes if c > top] + [int(top * (10 ** 40 / top) ** rng.random()) + 1 for _ in range(30)]
        for eps in rng.sample(choices, 30):
            best, chain = [], 0                      # best[i]: longest chain that ends at one of the first i+1 points
            for p in points:
                k = bisect_right(points, p - eps)
                chain = max(chain, 1 + (best[k - 1] if k else 0))
                best.append(chain)
            cover, limit = 0, 10 ** 41               # intervals (y - eps, y] that cover the union, from the right
            for x, y in reversed(row):
                while x <= limit:
                    cover, limit = cover + 1, min(y, limit) - eps
            assert chain == 1 + sum(c >= eps for c in nodes) == cover, 'Lemma 3.1'
            tests += 1
    print('Lemma 3.1: %d packing numbers of %d random Cantor sets' % (tests, how_many))


# ---- the two Cantor sets: gaps and neighborhoods

def count_gaps(j, k, x):
    """Exact number of gaps >= x of the first set inside interval j of generation k."""
    if Fraction(1, j ** 3) < x:
        return 0
    a, b = j + 2 ** k, j + 2 ** (k + 1)
    gap = Fraction(1, j ** 3) - Fraction(1, a ** 3) - Fraction(1, b ** 3)
    return (gap >= x) + count_gaps(a, k + 1, x) + count_gaps(b, k + 1, x)


def neighborhoods():
    for odd in (5, 7):
        for m in range(6):
            j, k = odd * 2 ** m, 2 + m
            x = Fraction(1, j ** 3) - Fraction(1, (j + 2 ** k) ** 3) - Fraction(1, (j + 2 ** (k + 1)) ** 3)
            assert count_gaps(1, 0, x) == j, 'J(x)'
    # the gap of interval 2^k (1 + t), times 8^k, in both sets, and the length of the whole set
    first = lambda t: (1 + t) ** -3 - (2 + t) ** -3 - (3 + t) ** -3
    second = lambda t: zeta(3, 1 + t) - (zeta(3, 1 + t / 2) + zeta(3, 1.5 + t / 2)) / 8
    limits = []
    for name, gap, whole in (('first', first, 1.0), ('second', second, zeta(3))):
        gaps = [gap(i / 2 ** k) * 8.0 ** -k for k in range(15) for i in range(2 ** k)]
        if name == 'second':
            assert max(abs(g * n ** 3 - 1) for n, g in enumerate(gaps, 1)) < 1e-10, 'gaps 1/j^3'
        gaps.sort(reverse=True)
        minus, big = [-g for g in gaps], 2.0 ** 100
        sums = [0]
        for g in gaps:
            sums.append(sums[-1] + int(g * big))
        for m in (9, 11, 13):
            line = []
            for i in range(200):                     # m(B_r) = 2r + sum of min(l_j, 2r) with 2r = y
                y = 8.0 ** -(m + i / 200)
                J = bisect_right(minus, -y)
                line.append((y / 2) ** (-2 / 3) * (y + (int(whole * big) - sums[J]) / big + y * J))
            print('%s set: r^(-2/3) m(B_r) between %.4f and %.4f for 8^-%d >= 2r > 8^-%d' % (name, min(line), max(line), m, m + 1))
        limits.append((min(line), max(line)))
    assert limits[0][1] > 1.01 * limits[0][0], 'the first set is not Minkowski measurable'
    content = 1.5 * 2 ** (2 / 3)
    assert all(abs(v / content - 1) < 0.001 for v in limits[1]), 'the second set is Minkowski measurable'
    print('second set: Minkowski content %.4f' % content)


# ---- sets whose gaps come in a sequence

def packing(gaps, eps, rest, longest):
    """Bounds for the packing number: greedy runs, then further gaps of total length `rest`, each at most `longest`."""
    runs, total = 0, 0.0
    for g in gaps:
        total += g
        if total >= eps:
            runs, total = runs + 1, 0.0
    return 1 + runs + math.floor(rest / (eps + longest)), 2 + runs + math.floor(rest / eps)


def kappa(d, beta, M=20000):
    s, total = 1 + beta, 0.0
    for m in range(M):
        u, v, w = (m * s) ** d, (m * s + beta) ** d, ((m + 1) * s) ** d
        total += 2 * (v - u) / (2 * m + 1) + (w - v) / (m + 1)
    return total + d * s ** d * (M - 0.5) ** (d - 1) / (1 - d)


def alternating():
    X, J = 3000.5, 180000
    for d, beta in ((0.3, 0.1), (0.5, 0.1), (0.5, 0.4), (0.7, 0.2)):
        gaps = (g for j in range(1, J + 1) for g in (j ** (-1 / d), beta * j ** (-1 / d)))
        low, high = packing(gaps, X ** (-1 / d), (1 + beta) * zeta(1 / d, J + 1), (J + 1) ** (-1 / d))
        k = kappa(d, beta)
        print('alternating gaps, d = %.1f, beta = %.1f: N eps^d between %.4f and %.4f, kappa = %.4f, (1 + beta^d) A_d = %.4f' % (
            d, beta, low / X, high / X, k, (1 + beta ** d) * A(d)))
        assert 0.998 * low / X < k < 1.002 * high / X and high < 1.01 * low, 'kappa'
    for d in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9):
        assert abs(kappa(d, 0) / A(d) - 1) < 1e-4
        for beta in (0.01, 0.1, 0.5):
            assert kappa(d, beta) < (1 + beta ** d) * kappa(d, 0) - 0.001, 'Lemma 4.3'


def monotone():
    """Proposition 4.1 for l_j = j^(-1/d) (1 + b cos(w log j)): the packing number and the sum over J(eps/k)/(k(k+1))."""
    n, X = 200000, 2000.5
    for d, b, w in ((0.5, 0.1, 3.0), (0.4, 0.2, 2.0), (0.3, 0.1, 4.0)):
        l = [math.exp(-LOG[j] / d) * (1 + b * math.cos(w * LOG[j])) for j in range(1, n + 1)]
        assert all(x >= y for x, y in zip(l, l[1:]))
        minus, eps, rest = [-x for x in l], X ** (-1 / d), zeta(1 / d, n + 1)
        low, high = packing(l, eps, (1 - b) * rest, l[-1])[0], packing(l, eps, (1 + b) * rest, l[-1])[1]
        total, k = 0.0, 1
        while eps / k > l[-1] and k < 400000:
            total += bisect_right(minus, -eps / k) / (k * (k + 1))
            k += 1
        left, right = total + bisect_right(minus, -eps / k) / k, total + (1 + b) ** d * X * (k - 1) ** (d - 1) / (1 - d)
        print('monotone, oscillating, d = %.1f: N eps^d between %.4f and %.4f, formula between %.4f and %.4f, sup and inf of l_j j^(1/d): %.1f, %.1f' % (
            d, low / X, high / X, left / X, right / X, 1 + b, 1 - b))
        assert left < high + 0.003 * X and low < right + 0.003 * X, 'Proposition 4.1'
        assert right - left < 0.02 * X and high - low < 0.02 * X


def riffle():
    """d = 1/3, T_n = 2^(n(n+1)), eps = a_(2 T_3) = 1/8192^3, counted from the right end of the first 2^20 gaps."""
    plain = list(range(1, 2 ** 20 + 1))
    order = plain[:]
    for T in (4, 64, 4096):
        order[T:3 * T] = [j for i in range(1, T + 1) for j in (T + i, 2 * T + i)]
    assert sorted(order) == plain
    m = 8192
    drop = sum((min(k ** (1 / 3), 1.5) - (k - 1) ** (1 / 3)) / k for k in (2, 3, 4))    # integral of 1/ceil(y^3) from 1 to 3/2
    for name, seq, limit in (('in decreasing order', plain, A(1 / 3)), ('riffled', order, A(1 / 3) - drop)):
        low, high = packing((float(j) ** -3 for j in reversed(seq)), float(m) ** -3 * (1 - 1e-12), 0.5 / 2.0 ** 40, 2.0 ** -60)
        print('riffle, d = 1/3, eps = 1/8192^3, gaps %s: N eps^d = %.4f, limit %.4f' % (name, low / m, limit))
        assert abs(low / m - limit) < 0.003 and high <= low + 2, 'riffle'


# ---- the function f

def function_f():
    for d in (0.0, 0.05, 0.1):                       # the inequality in the proof of Proposition 5.2
        bound = 31 / 72 - 4 ** d / 20 - 3 ** d / 12 - 5 ** (d - 1) / (1 - d)
        worst = min(f(d + 0.05j * i).real for i in range(4001))
        print('Re f(%.2f + iw) >= %.4f for w = 0, 0.05, ..., 200, the bound in the paper is %.4f' % (d, worst, bound))
        assert worst > bound > 0.019, 'Proposition 5.2'
    n = 200000
    factor = list(range(n + 1))
    for p in range(2, 448):
        if factor[p] == p:
            for q in range(p * p, n + 1, p):
                factor[q] = min(factor[q], p)
    sign = [0, 1] + [0] * (n - 1)                    # Liouville's function
    for q in range(2, n + 1):
        sign[q] = -sign[q // factor[q]]
    u = lambda x: zeta(4 - 2 * x) / zeta(2 - x) - sum(sign[q] * math.exp((x - 2) * LOG[q]) / (q + 1) for q in range(1, n + 1))
    a, b = 0.6, 0.8
    assert abs(u(0) - 0.2627) < 1e-4 and u(a) > 0 > u(b)
    for _ in range(12):
        c = (a + b) / 2
        a, b = (c, b) if u(c) > 0 else (a, c)
    print('u(0) = 0.2627, u has a zero at %.4f' % ((a + b) / 2))
    center, turns, steps = 0.9376923462 + 7563.5882370089j, 0.0, 48
    values = [f(center + 0.01 * cmath.exp(2j * math.pi * i / steps)) for i in range(steps)]
    for v, w in zip(values, values[1:] + values[:1]):
        assert abs(cmath.phase(w / v)) < 0.5
        turns += cmath.phase(w / v) / (2 * math.pi)
    print('f has %.6f zeros within 0.01 of 0.93769 + 7563.58824 i, and there |f| = %.1e' % (turns, abs(f(center))))
    assert abs(turns - 1) < 1e-6 and abs(f(center)) < 1e-9


# ---- a partition for d = 2/3

def partition(X=1500.5, w=0.002):
    """l_j = j^(-3/2), lengths in units of eps. Fill one set after the other: first the largest free length, then the largest
    ones that fit, at the end the smallest one that is enough. The lengths below w fill further sets."""
    u, j = [], int(X) + 1
    while (X / j) ** 1.5 >= w:
        u.append((X / j) ** 1.5)
        j += 1
    minus, n = [-x for x in u], len(u)
    after, before = list(range(n + 2)), list(range(n + 2))    # next free place to the right and to the left (shifted by 1)

    def find(link, i):
        while link[i] != i:
            link[i] = link[link[i]]
            i = link[i]
        return i

    def take(i):
        after[i], before[i + 1] = i + 1, i
        return u[i]

    sets, i = int(X), 0
    while True:
        i = find(after, i)
        if i >= n:
            break
        need = 1 - take(i)
        while need > 0:
            k = bisect_right(minus, -need)           # u[k-1] >= need > u[k]
            enough, fits = find(before, k) - 1, find(after, k)
            if enough >= 0 and (u[enough] - need < 0.01 or fits >= n):
                need -= take(enough)
            elif fits < n:
                need -= take(fits)
            else:
                break
        if need <= 0:
            sets += 1
    sets += math.floor(zeta(1.5, j) * X ** 1.5 / (1 + w))
    bound = int(X) + zeta(1.5, int(X) + 1) * X ** 1.5
    print('partition, d = 2/3: %.4f <= N eps^d <= %.4f, limit 1/(1-d) = 3, A_d = %.4f' % (sets / X, bound / X, A(2 / 3)))
    assert 2.94 * X < sets <= bound < 3.01 * X, 'partition'


def main():
    random_trees(random.Random(2026), 60, 7)
    neighborhoods()
    alternating()
    monotone()
    riffle()
    function_f()
    partition()
    print('CONFIRMED')


if __name__ == '__main__':
    main()
