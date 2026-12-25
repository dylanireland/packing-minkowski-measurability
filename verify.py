#!/usr/bin/env python3
"""Checks for the paper "Packing constants and Minkowski measurability on the line".

    python3 verify.py

Python 3.8 or later, no packages. The sets are built from their rules, and packing numbers are found by the greedy
choice: take the first point, then again and again the first point at distance at least eps from the last one. All
decisions are made with whole numbers and fractions. Decimal numbers are only printed. The lemmas on weight functions in
Section 6 are tested with random functions, so this part is a test and not a proof. The last line is CONFIRMED,
or the program stops with an error.
"""
import random
from fractions import Fraction
from math import gcd


def children(j):
    """The children of j are j + 2^k and j + 2^(k+1), where 2^k <= j < 2^(k+1)."""
    p = 1 << (j.bit_length() - 1)
    return j + p, j + 2 * p


def check_numbering(top):
    """top is a power of 2: every number from 2 to 2*top - 1 is a child of exactly one of the numbers 1, ..., top - 1."""
    assert sorted(c for j in range(1, top) for c in children(j)) == list(range(2, 2 * top)), 'numbering'
    for j in range(1, 32):    # the descendants of 2^k + i are the numbers q 2^k + i, q = 1, 2, 3, ...
        p, family, new = 1 << (j.bit_length() - 1), [], [j]
        while new:
            family += new
            new = [c for n in new for c in children(n) if c < 64 * p]
        assert sorted(family) == [q * p + j - p for q in range(1, 64)], 'descendants'


def generation(length, depth):
    """The intervals of generation `depth` from left to right, as pairs (left end, right end). Interval 1 begins at 0,
    and the two children of an interval lie at its two ends. The condition (3.1) is checked on the way."""
    row = [(1, 0)]
    for _ in range(depth):
        below = []
        for j, x in row:
            a, b = children(j)
            assert length[j] - length[a] - length[b] >= max(length[a], length[b]), 'condition (3.1)'
            below += [(a, x), (b, x + length[j] - length[b])]
        row = below
    return [(x, x + length[j]) for j, x in row]


def at_least(intervals, eps, error=0):
    """So many ends of the intervals have distances >= eps. The ends belong to the Cantor set."""
    count, last = 1, intervals[0][0]
    for interval in intervals:
        for x in interval:
            if x - last >= eps + 2 * error:
                count, last = count + 1, x
    return count


def at_most(intervals, delta, error=0):
    """The union of the intervals, which contains the Cantor set, has no more points than this with distances > delta."""
    count, last, step = 1, intervals[0][0], delta - 2 * error
    for x, y in intervals:
        while y > last + step:
            count, last = count + 1, max(x, last + step)
    return count


def first_set(depth):
    """Intervals of length 1/j^3: N(A, eps) = 1 + floor(eps^(-1/3)) for 8^-depth < eps <= 1, in whole numbers."""
    top, unit = 1 << depth, 1
    for n in range(2, 2 * top):
        unit = unit * n // gcd(unit, n)
    unit **= 3                                       # a common multiple of all j^3
    length = [0] + [unit // j ** 3 for j in range(1, 2 * top)]
    row = generation(length, depth)
    for j in range(1, top):                          # 1/(j+1)^3 < eps <= 1/j^3
        assert at_least(row, length[j]) == j + 1 == at_most(row, length[j + 1]), ('first set', j)
    print('first set: N(A, eps) = 1 + floor(eps^(-1/3)) for all eps from 1 down to 8^-%d' % depth)


def first_gaps(top):
    """The j-th largest gap of the first set for j = 5 * 2^m and j = 7 * 2^m."""
    def gap(j):
        a, b = children(j)
        return Fraction(1, j ** 3) - Fraction(1, a ** 3) - Fraction(1, b ** 3)

    ordered = sorted((gap(j) for j in range(1, top)), reverse=True)
    rows = []
    for odd, value in ((5, 1 - Fraction(5, 9) ** 3 - Fraction(5, 13) ** 3), (7, 1 - Fraction(7, 11) ** 3 - Fraction(7, 15) ** 3)):
        j = odd
        while 2 * j <= top:
            l = ordered[j - 1]
            assert l > Fraction(1, top ** 3)         # so no gap of an interval with a number >= top is as long as l
            assert l == gap(j) and l * j ** 3 == value, ('gaps of the first set', j)
            rows.append(j)
            j *= 2
        print('first set: l_j j^3 = %s = %.6f for j = %d, %d, ..., %d' % (value, value, odd, 2 * odd, j // 2))


def second_set(depth, terms=2000):
    """Gaps of length 1/j^3. The interval j = 2^k + i has the length c_j, the sum of 1/(q 2^k + i)^3 over q >= 1."""
    top, unit = 1 << depth, 10 ** 45
    length, worst = [0] * (2 * top), 0
    for i in range(top):                             # generation `depth`: a partial sum and two bounds for the rest
        n = [q * top + i for q in range(1, terms + 2)]
        partial = sum(unit // m ** 3 for m in n[:-1])
        low = unit // (2 * top * n[-1] ** 2) + unit // (2 * n[-1] ** 3)
        high = 2 * unit // (top * (2 * n[-1] - top) ** 2)
        assert low <= high + 2
        length[top + i] = partial + low
        worst = max(worst, high - low + terms + 3)
    for j in range(top - 1, 0, -1):
        a, b = children(j)
        length[j] = unit // j ** 3 + length[a] + length[b]
    error = (2 * depth + 1) * (top * worst + 2 * top)    # for every length and every end of an interval
    row = generation(length, depth)
    nearly = lambda x, sign: x + sign * (x // 10 ** 6)
    print('second set: zeta(3) = c_1 = %.12f' % (length[1] / unit))
    print('second set:      j    c_j           N(A\', c_j)   N(A\', c_j) c_j^(1/3)')
    for j in range(1, top):
        assert length[j] > length[j + 1] + error, 'the lengths decrease'
        eps, delta = nearly(length[j], -1), nearly(length[j + 1], 1)
        assert at_least(row, eps, error) == j + 1 == at_most(row, delta, error), ('second set', j)
        if j >= top // 4 and j & (j - 1) == 0 or j >= top // 4 and (j + 1) & j == 0:
            print('          %8d    %.6e  %8d      %.6f' % (j, length[j] / unit, j + 1, (j + 1) * (length[j] / unit) ** (1 / 3)))
    z = Fraction(length[1], unit)
    assert abs(z - Fraction('1.202056903159594')) < Fraction(1, 10 ** 14)
    small, large = z, 8 * (z - 1)                    # the third powers of the lower and the upper limit
    for k in range(1, depth):
        first, last = Fraction(length[2 ** k], unit), Fraction(length[2 ** (k + 1) - 1], unit)
        assert abs(8 ** k * first - small) < Fraction(1, 10 ** 9)
        assert 0 < 8 ** k * last - (z - 1) < Fraction(1, 2 ** k)
        assert last > Fraction(134, 100) * Fraction(length[2 ** (k + 1)], unit)    # here N(A', eps) = 2^(k+1) is constant
    print('second set: lower limit zeta(3)^(1/3) = %.6f, upper limit 2 (zeta(3) - 1)^(1/3) = %.6f' % (
        float(small) ** (1 / 3), float(large) ** (1 / 3)))


def riffled(top):
    """The numbers 1, 2, 3, ..., top, but T+1, ..., 3T in the order T+1, 2T+1, T+2, 2T+2, ..., 2T, 3T for T = 4, 64, 4096, ..."""
    j, n = 1, 1
    while j <= top:
        T = 2 ** (n * (n + 1))
        if j == T + 1:
            for i in range(1, T + 1):
                yield T + i
                yield 2 * T + i
            j, n = 3 * T + 1, n + 1
        else:
            yield j
            j += 1


UNIT = 1 << 160


def runs(order, m, top):
    """Bounds for the packing number with eps = 1/m^2, m a power of 2, if the gaps have the lengths 1/j^2 in the given order and
    the gaps with j > top come last. A run is a set of consecutive gaps of total length >= eps."""
    eps = UNIT // m ** 2
    assert eps * m ** 2 == UNIT
    count = total = terms = 0
    for j in order:
        total += UNIT // j ** 2                      # the true sum is less than total + terms
        terms += 1
        if total >= eps:
            count, total, terms = count + 1, 0, 0
        else:
            assert total + terms <= eps, 'not decided'
    return count + 1, count + 2 + m ** 2 // top      # 1/(top+1)^2 + 1/(top+2)^2 + ... < 1/top


def riffle():
    """d = 1/2: the gaps 1/j^2 in decreasing order and riffled."""
    top = 2 ** 20
    print('riffle, d = 1/2, eps = 1/m^2:   m    N/m in decreasing order    N/m riffled')
    for n in (1, 2, 3):
        for m, kind in ((2 ** (n * (n + 1) + 1), '2 T_n'), (2 ** ((n + 1) ** 2), 'between')):
            mono, riff = runs(range(1, top + 1), m, top), runs(riffled(top), m, top)
            print('      %-8s %20d    %.5f to %.5f         %.5f to %.5f' % ((kind, m) + tuple(x / m for x in mono + riff)))
            if n == 3 and kind == '2 T_n':
                assert mono[0] > 1.85 * m and riff[1] < 1.63 * m, 'riffle'
            if n >= 2 and kind == 'between':
                assert riff[0] > 1.79 * m, 'riffle'
    assert sorted(riffled(12288)) == list(range(1, 12289))


def partition(p, X, k, q):
    """l_j = 1/j^p, eps = 1/X^p, d = 1/p. The partition of the proof of Theorem 1.6 with K = 2^k q cells, in whole numbers."""
    K = 2 ** k * q
    cells = [[] for _ in range(K)]                   # cell i: the j with i/K <= l_j/eps < (i+1)/K
    j = X + 1
    while K * X ** p >= j ** p:
        cells[K * X ** p // j ** p].append(j)
        j += 1
    sets = [[j] for j in range(1, X + 1)]
    for t in range(k):
        half, pairs = K >> (t + 1), []
        for i in range(1, half):
            while cells[i] and cells[2 * half - i]:
                pairs.append((cells[i].pop(), cells[2 * half - i].pop()))
        while len(cells[half]) >= 2:
            pairs.append((cells[half].pop(), cells[half].pop()))
        for r in range(0, len(pairs) - 2 ** t + 1, 2 ** t):
            sets.append([j for pair in pairs[r:r + 2 ** t] for j in pair])
    used = set()
    for s in sets:
        assert len(s) == 1 or sum(K * X ** p // j ** p for j in s) >= K, 'a set is too small'
        assert used.isdisjoint(s), 'an index is used twice'
        used.update(s)
    bound = Fraction(p, p - 1)                       # X + X^p (1/(X+1)^p + 1/(X+2)^p + ...) < X p/(p-1)
    print('partition: d = 1/%d, X = %d: %.5f <= N/X <= %.5f = 1/(1-d)' % (p, X, len(sets) / X, bound))
    assert Fraction(98, 100) * bound < Fraction(len(sets), X) < bound, 'partition'


def random_weight(rng, n):
    """A random weight function as in Section 6.3 at the points i/n, i = 0, ..., 2n, as whole numbers W[i]; the value is
    W[i]/W[n]. It is the least price of a collection of pieces with total length at least i/n, cut off at the price for 1."""
    pieces = [(1, rng.randint(1, 40))] + [(rng.randint(1, n), rng.randint(1, 60)) for _ in range(rng.randint(1, 5))]
    price = [0]
    for i in range(1, 2 * n + 1):
        price.append(min(cost + price[max(i - size, 0)] for size, cost in pieces))
    return [min(c, price[n]) for c in price]


def grouping(lengths, need):
    """The largest number of disjoint sets of the lengths with sums >= need, by trying all of them."""
    size = 1 << len(lengths)
    total, best = [0] * size, [0] * size
    for mask in range(1, size):
        low = mask & -mask
        rest = part = mask ^ low
        total[mask] = total[rest] + lengths[low.bit_length() - 1]
        best[mask] = best[rest]
        while True:                                  # the set `low + part` and the best sets from the others
            if total[low | part] >= need:
                best[mask] = max(best[mask], 1 + best[rest ^ part])
            if part == 0:
                break
            part = (part - 1) & rest
    return best[-1]


Z = 10 ** 30


def power(x, p, q):
    """The integer part of Z x^(p/q) for a fraction x with 0 < x <= 1."""
    n = x.numerator ** p * Z ** q // x.denominator ** p
    low, high = 0, Z
    while low < high:
        mid = (low + high + 1) // 2
        if mid ** q <= n:
            low = mid
        else:
            high = mid - 1
    return low


def weight_functions(rng, how_many):
    """Lemmas 6.2, 6.4 and 6.5 for random weight functions with rational values. Between two points i/n the function is linear.
    There the right side of Lemma 6.4 is convex for x < 1, so it is enough to look at the points i/n."""
    below = groups = 0
    for number in range(how_many):
        n = rng.randint(2, 30)
        W = random_weight(rng, n)
        one = W[n]
        assert W[0] == 0 < one and all(x <= y for x, y in zip(W, W[1:])) and W[-1] == one
        assert all(W[i + j] <= W[i] + W[j] for i in range(n + 1) for j in range(i, n + 1)), 'subadditive'
        if number % 10 == 0:                         # Lemma 6.2 with eps = 1 and r = need/n
            lengths, need = [rng.randint(1, n + 2) for _ in range(7)], rng.randint(1, n)
            groups += 1
            assert sum(min(W[l], W[need]) for l in lengths) >= W[need] * grouping(lengths, need), 'Lemma 6.2'
        slope, i = min((Fraction(W[i] * n, one * i), i) for i in range(1, n + 1))
        assert Fraction(1, 2) <= slope <= 1
        assert all(Fraction(W[j], one) >= slope * min(Fraction(j, n), 1) for j in range(2 * n + 1)), 'Lemma 6.4'
        if slope == 1:
            continue
        below += 1
        t = Fraction(i, n)
        s, other = 1 / slope - t, Fraction(W[n - i], one)
        assert 1 - t < s < 1 and other >= 1 - slope * t > 0, 'Lemma 6.4'
        for j in range(2 * n + 1):
            x, w = Fraction(j, n), Fraction(W[j], one)
            right = (1 - slope * t) * min(w, other) / other + slope * max(min(x, 1) - s, 0) + (1 - slope) * (x >= 1)
            assert w >= right, 'Lemma 6.4'
        for p, q in ((1, 4), (1, 3), (1, 2), (2, 3), (3, 4)):    # d = p/q, with bounds for the roots on the safe side
            d = Fraction(p, q)
            delta = slope * (1 - Fraction(power(s, q - p, q) + 1, Z)) + (1 - slope) * (1 - d)
            assert (1 - slope) * (1 - d) <= delta <= 1, 'Lemma 6.5'
            assert (1 - slope * t) * Fraction(Z, power(1 - t, p, q) + 1) >= 1 - delta, 'Lemma 6.5'
    print('weight functions: Lemma 6.2 for %d and Lemmas 6.4 and 6.5 for %d of %d random functions' % (groups, below, how_many))
    assert below > how_many // 2


def main():
    check_numbering(1 << 12)
    print('numbering: every number >= 2 is a child exactly once (checked up to 8191)')
    first_set(9)
    first_gaps(1 << 14)
    second_set(9)
    riffle()
    partition(2, 20000, 12, 1)
    partition(3, 20000, 12, 1)
    weight_functions(random.Random(2026), 2000)
    print('CONFIRMED')


if __name__ == '__main__':
    main()
