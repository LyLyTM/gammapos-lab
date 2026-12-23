"""Exact combinatorics of gamma-positivity of inverse descent
polynomials with fixed peaks.

Reconstruction (abstract only) of the setting of Ge--Lin,
"Combinatorics of gamma-positivity of inverse descent polynomials
with fixed peaks" (arXiv:2612.33330): for permutations w of [n],

  ides(w) = #{i in [n-1] : pos(i) > pos(i+1)}   (inverse descents)
  pk(w)   = #{i in 2..n-1 : w_{i-1} < w_i > w_{i+1}}  (peaks)

and the polynomial P_{n,k}(x) = sum_{w : pk(w)=k} x^{ides(w)}.
The Gessel--Zhuang conjecture (proved with group actions, plus two
refinements, in the paper) says these polynomials are gamma-positive:
after trimming the zero coefficients at both ends the result is
palindromic of some degree d and expands as
sum_i gamma_i x^i (1+x)^{d-2i} with every gamma_i >= 0.

Everything here is exact integer / Fraction arithmetic, standard
library only.  Census enumeration is over all n! permutations, so
n <= 10 is the practical range.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from math import comb, factorial


# ---------------------------------------------------------------- stats

def positions(w):
    """pos[v] = index of value v in w (values are 1..n)."""
    pos = [0] * (len(w) + 1)
    for i, v in enumerate(w):
        pos[v] = i
    return pos


def inverse(w):
    pos = positions(w)
    return tuple(pos[i] + 1 for i in range(1, len(w) + 1))


def ides(w):
    pos = positions(w)
    return sum(1 for i in range(1, len(w)) if pos[i] > pos[i + 1])


def des(w):
    return sum(1 for i in range(len(w) - 1) if w[i] > w[i + 1])


def peak_set(w):
    return tuple(i + 1 for i in range(1, len(w) - 1)
                 if w[i - 1] < w[i] > w[i + 1])


def valley_set(w):
    return tuple(i + 1 for i in range(1, len(w) - 1)
                 if w[i - 1] > w[i] < w[i + 1])


def left_peak_set(w):
    """Peaks with the convention w_0 = 0 (position 1 may be a peak)."""
    n = len(w)
    return tuple(i + 1 for i in range(n - 1)
                 if (w[i - 1] if i > 0 else 0) < w[i] > w[i + 1])


def right_peak_set(w):
    """Peaks with the convention w_{n+1} = 0 (position n may be a peak)."""
    n = len(w)
    return tuple(i + 1 for i in range(1, n)
                 if w[i - 1] < w[i] > (w[i + 1] if i < n - 1 else 0))


def peaks(w):
    return len(peak_set(w))


def valleys(w):
    return len(valley_set(w))


def excedances(w):
    return sum(1 for i, v in enumerate(w) if v > i + 1)


def cycles(w):
    seen = [False] * len(w)
    c = 0
    for i in range(len(w)):
        if not seen[i]:
            c += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = w[j] - 1
    return c


def lr_maxima(w):
    best = 0
    c = 0
    for v in w:
        if v > best:
            best = v
            c += 1
    return c


def adjacent_ides(w):
    """#{i : i and i+1 both inverse descents} (double inverse descent)."""
    pos = positions(w)
    return sum(1 for i in range(1, len(w) - 1)
               if pos[i] > pos[i + 1] > pos[i + 2])


def adjacent_des(w):
    return sum(1 for i in range(len(w) - 2) if w[i] > w[i + 1] > w[i + 2])


# ------------------------------------------------------------- census

def census(n, key, stat=ides):
    """dict class -> Counter of stat values, over all permutations."""
    by = defaultdict(Counter)
    for w in permutations(range(1, n + 1)):
        by[key(w)][stat(w)] += 1
    return dict(by)


def coeffs(counter, n):
    """Coefficient list a_0..a_{n-1} from a Counter of exponents."""
    return [counter.get(j, 0) for j in range(n)]


def peak_polynomials(n, stat=ides):
    """{k: coefficient list} for the fixed-peak-count polynomials."""
    by = census(n, peaks, stat)
    return {k: coeffs(by[k], n) for k in sorted(by)}


# ------------------------------------------------------- gamma basis

def trim(c):
    """(shift, trimmed list) removing zero coefficients at both ends."""
    lo = next((i for i, v in enumerate(c) if v), None)
    if lo is None:
        return 0, []
    hi = len(c) - 1 - next(i for i, v in enumerate(reversed(c)) if v)
    return lo, c[lo:hi + 1]


def gamma_coeffs(c):
    """Gamma coefficients of the trimmed polynomial, or None.

    Returns (shift, [gamma_0, ...]) if the trimmed polynomial is
    palindromic, else None.  The gamma_i may be negative; check with
    is_gamma_positive.  Exact integer arithmetic: with d = degree,
    a_k = sum_{i<=k} gamma_i * C(d-2i, k-i), solved triangularly.
    """
    shift, a = trim(c)
    if not a or a != a[::-1]:
        return None
    d = len(a) - 1
    g = []
    for k in range(d // 2 + 1):
        g.append(a[k] - sum(g[i] * comb(d - 2 * i, k - i)
                            for i in range(k)))
    return shift, g


def is_gamma_positive(c):
    r = gamma_coeffs(c)
    return r is not None and all(x >= 0 for x in r[1])


def expand_gamma(shift, gammas, degree):
    """Inverse of gamma_coeffs: rebuild the coefficient list."""
    a = [0] * (degree + 1)
    for i, g in enumerate(gammas):
        for j in range(degree - 2 * i + 1):
            a[i + j] += g * comb(degree - 2 * i, j)
    return [0] * shift + a


def audit(n, key, stat=ides):
    """Classify every class of a refinement by gamma-positivity.

    Returns (ok, bad) where ok is the number of gamma-positive
    classes and bad is a list of (class, coeffs, gamma_result).
    """
    by = census(n, key, stat)
    ok = 0
    bad = []
    for k in sorted(by, key=str):
        c = coeffs(by[k], n)
        r = gamma_coeffs(c)
        if r is not None and all(x >= 0 for x in r[1]):
            ok += 1
        else:
            bad.append((k, c, r))
    return ok, bad


# ------------------------------------------------- independent oracles

def eulerian_row(n):
    """Eulerian numbers A(n, m), m=0..n-1, by the classical recurrence
    A(n,m) = (n-m) A(n-1,m-1) + (m+1) A(n-1,m).  Independent of the
    permutation census."""
    row = [1]
    for size in range(2, n + 1):
        new = [0] * size
        for m in range(size):
            if m > 0:
                new[m] += (size - m) * row[m - 1]
            if m < size - 1:
                new[m] += (m + 1) * row[m]
        row = new
    return row


def peak_numbers(n):
    """Total permutations by peak count, from the census (checked
    against sum = n! and the Eulerian gamma decomposition in tests)."""
    by = census(n, peaks, lambda w: 0)
    return {k: by[k][0] for k in sorted(by)}


# --------------------------------------------------------- involutions

def reverse(w):
    return tuple(reversed(w))


def complement(w):
    n = len(w)
    return tuple(n + 1 - v for v in w)


def reverse_complement(w):
    return complement(reverse(w))


# ------------------------------------------------------------- moments

def moments(counter):
    """Exact (total, mean, variance) of a Counter distribution."""
    total = sum(counter.values())
    mean = Fraction(sum(j * c for j, c in counter.items()), total)
    var = Fraction(sum(c * (j - mean) ** 2 for j, c in counter.items()),
                   total)
    return total, mean, var


def covariance(joint):
    """Exact covariance from a Counter over (x, y) pairs."""
    total = sum(joint.values())
    mx = Fraction(sum(x * c for (x, _), c in joint.items()), total)
    my = Fraction(sum(y * c for (_, y), c in joint.items()), total)
    cov = Fraction(sum(c * (x - mx) * (y - my)
                       for (x, y), c in joint.items()), total)
    return cov
