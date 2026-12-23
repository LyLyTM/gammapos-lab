"""Benchmark tables for gammapos-lab (exact census, stdlib only).

Run: python3 -m benchmarks.bench
"""

import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from math import factorial

from gammapos.core import (
    adjacent_des, adjacent_ides, audit, census, coeffs, complement,
    covariance, cycles, des, eulerian_row, excedances, gamma_coeffs,
    ides, inverse, left_peak_set, lr_maxima, moments, peak_polynomials,
    peak_set, peaks, reverse, reverse_complement, right_peak_set, trim,
    valley_set, valleys,
)


def table1_peak_polynomials():
    print("== 1. Inverse descent polynomials by peak count, n=3..10 ==")
    for n in range(3, 11):
        polys = peak_polynomials(n)
        for k, c in polys.items():
            shift, gammas = gamma_coeffs(c)
            print(f"n={n} pk={k} total={sum(c)} shift={shift} "
                  f"deg={len(trim(c)[1]) - 1} gamma={gammas} "
                  f"all>=0: {all(g >= 0 for g in gammas)}")
    print()


def table2_peak_set_refinement():
    print("== 2. Peak-set / valley-set refinement (stronger than count) ==")
    for n in range(4, 10):
        for name, key in [("peak set", peak_set), ("valley set", valley_set)]:
            ok, bad = audit(n, key)
            print(f"n={n} {name}: {ok} classes gamma-positive, {len(bad)} bad")
    print("n=8 peak-set classes in detail:")
    by = census(8, peak_set)
    for pset in sorted(by):
        c = coeffs(by[pset], 8)
        print(f"  {pset} total={sum(c)} gamma={gamma_coeffs(c)[1]}")
    print()


def table3_refinement_audit():
    print("== 3. Refinement audit at n=8: which refinements survive? ==")
    keys = {
        "peak count": peaks,
        "peak set": peak_set,
        "valley set": valley_set,
        "valley count": valleys,
        "inverse peak count": lambda w: peaks(inverse(w)),
        "left peak set (w0=0)": left_peak_set,
        "right peak set (w_{n+1}=0)": right_peak_set,
        "left peak count": lambda w: len(left_peak_set(w)),
        "inverse peak set": lambda w: peak_set(inverse(w)),
        "pk + valley count": lambda w: (peaks(w), valleys(w)),
        "pk + inverse pk": lambda w: (peaks(w), peaks(inverse(w))),
        "pk + excedances": lambda w: (peaks(w), excedances(w)),
        "pk + cycles": lambda w: (peaks(w), cycles(w)),
        "pk + lr-maxima": lambda w: (peaks(w), lr_maxima(w)),
    }
    for name, key in keys.items():
        ok, bad = audit(8, key)
        first = f" first bad {bad[0][0]} {bad[0][1]}" if bad else ""
        print(f"{name}: {ok} ok / {len(bad)} bad.{first}")
    ok, bad = audit(8, peak_set, stat=des)
    print(f"peak set but statistic=des (not inverse): {ok} ok / {len(bad)} bad")
    print()


def table4_des_vs_ides():
    print("== 4. Descent vs inverse descent by peak count, n=8 ==")
    ides_polys = peak_polynomials(8, stat=ides)
    des_polys = peak_polynomials(8, stat=des)
    for k in ides_polys:
        print(f"pk={k} ides gamma={gamma_coeffs(ides_polys[k])} "
              f"des gamma={gamma_coeffs(des_polys[k])} "
              f"L1/total={Fraction(sum(abs(a - b) for a, b in zip(ides_polys[k], des_polys[k])), sum(ides_polys[k]))}")
    eul = eulerian_row(8)
    print(f"Eulerian row n=8: {eul} gamma={gamma_coeffs(eul)[1]}")
    print()


def table5_moments():
    print("== 5. Exact moments by peak count, n=9 (mean is (n-1)/2) ==")
    n = 9
    byi = census(n, peaks, ides)
    byd = census(n, peaks, des)
    joint = defaultdict(Counter)
    for w in permutations(range(1, n + 1)):
        joint[peaks(w)][(des(w), ides(w))] += 1
    for k in sorted(byi):
        total, mean, var = moments(byi[k])
        _, _, vard = moments(byd[k])
        cov = covariance(joint[k])
        corr = (float(cov) / float(var * vard) ** 0.5) if vard else float("nan")
        print(f"pk={k} total={total} mean={mean} var_ides={var} "
              f"({float(var):.4f}) var_des={vard} cov={cov} corr={corr:.4f}")
    print(f"unconditional Eulerian variance (n+1)/12 = {Fraction(n + 1, 12)}")
    print()


def table6_involutions():
    print("== 6. Involution actions, census n=7 ==")
    n = 7
    fixed = Counter()
    rules = Counter()
    for w in permutations(range(1, n + 1)):
        for name, f in [("reverse", reverse), ("complement", complement),
                        ("inverse", inverse),
                        ("reverse-complement", reverse_complement)]:
            if f(w) == w:
                fixed[name] += 1
        rules["reverse: pk same, ides -> n-1-ides"] += (
            peaks(reverse(w)) == peaks(w)
            and ides(reverse(w)) == n - 1 - ides(w))
        rules["complement: pk -> valleys, ides -> n-1-ides"] += (
            peaks(complement(w)) == valleys(w)
            and ides(complement(w)) == n - 1 - ides(w))
        rules["inverse: ides <-> des"] += (
            ides(inverse(w)) == des(w) and des(inverse(w)) == ides(w))
    print(f"total permutations {factorial(n)}")
    for name, count in rules.items():
        print(f"{name}: holds for {count}/{factorial(n)}")
    print(f"fixed points: {dict(fixed)}")
    print("note: reverse alone explains palindromicity by peak COUNT,")
    print("but maps peak set S to its mirror, so peak-set palindromicity")
    print("needs a finer action (the paper's group actions).")
    print()


def table7_gamma_interpretation():
    print("== 7. Gamma coefficient interpretation hunt, n=9 ==")
    n = 9
    candidates = [
        ("no adjacent des", lambda w: adjacent_des(w) == 0),
        ("no adjacent ides", lambda w: adjacent_ides(w) == 0),
        ("valleys = peaks", lambda w: valleys(w) == peaks(w)),
    ]
    for k, c in peak_polynomials(n).items():
        shift, gammas = gamma_coeffs(c)
        print(f"pk={k} gamma={gammas}")
        for name, cond in candidates:
            cnt = Counter(ides(w) for w in permutations(range(1, n + 1))
                          if peaks(w) == k and cond(w))
            guess = [cnt[shift + i] for i in range(len(gammas))]
            print(f"   {name}: {guess} match={guess == gammas}")
    print()


def table8_peak_numbers():
    print("== 8. Peak numbers and Eulerian gamma decomposition ==")
    for n in range(1, 11):
        polys = peak_polynomials(n)
        totals = [sum(polys[k]) for k in sorted(polys)]
        eul_gamma = gamma_coeffs(eulerian_row(n))[1] if n >= 2 else [1]
        print(f"n={n} peak totals={totals} sum={sum(totals)} "
              f"(n!={factorial(n)}) Eulerian gamma={eul_gamma}")
    print()


def main():
    start = time.time()
    table1_peak_polynomials()
    table2_peak_set_refinement()
    table3_refinement_audit()
    table4_des_vs_ides()
    table5_moments()
    table6_involutions()
    table7_gamma_interpretation()
    table8_peak_numbers()
    print(f"total {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
