"""Exact finite tests for minors.tex. Compile residues.cpp before running.

With no arguments, use n=3,...,64. Alternatively supply a list of n.
Python >= 3.11. Optional gmpy2 speeds up the big-integer calculations.
"""
import argparse
import hashlib
import math
import pathlib
import subprocess
import sys

try:
    from gmpy2 import mpz
except ImportError:
    mpz = int

HERE = pathlib.Path(__file__).resolve().parent
APP = HERE / ("residues.exe" if sys.platform == "win32" else "residues")
HEADER = "n length primes digest smallest_gap_index last_positive_order first_failure_index"


def coefficients(n):
    """Reconstruct the coefficients in ascending order."""
    length = math.comb(n, 3) + 1
    bound = math.prod(mpz(k)**k for k in range(1, n))
    primes = (bound.bit_length() + 29) // 30
    values = [mpz(0)] * length
    modulus = mpz(1)
    with subprocess.Popen([APP, str(n), str(primes)], stdout=subprocess.PIPE) as p:
        rows = 0
        for line in p.stdout:
            q, *row = map(int, line.split())
            rows += 1
            assert 2**30 < q < 2**31 and len(row) == length
            assert min(row) >= 0 and max(row) < q
            inverse = pow(int(modulus % q), -1, q)
            values = [a + modulus * (((b - a) * inverse) % q)
                      for a, b in zip(values, row)]
            modulus *= q
        assert p.wait() == 0 and rows == primes
    assert modulus > bound and sum(values) == bound and min(values) > 0
    assert values[0] == 1
    assert values[-1] * n**n == math.prod(math.comb(n, j)**2 for j in range(1, n))
    values.reverse()
    L = length - 1
    assert 4 * sum(j * x for j, x in enumerate(values)) == L * bound
    assert 3 * sum((4*j-L)**2 * x for j, x in enumerate(values)) == (n+6)*L*bound
    return values, primes


def determinant(a):
    """Bareiss elimination with row interchanges."""
    sign = den = mpz(1)
    for k in range(len(a)-1):
        if not a[k][k]:
            i = next((j for j in range(k+1, len(a)) if a[j][k]), None)
            if i is None:
                return 0
            a[k], a[i] = a[i], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j], rem = divmod(a[i][j]*pivot - a[i][k]*a[k][j], den)
                assert not rem
        den = pivot
    return sign * a[-1][-1]


def original(n, q):
    """Evaluate P directly from the input polynomial and its derivative."""
    q = mpz(q)
    f = [math.comb(n, i) * q**math.comb(i, 2) for i in range(n+1)]
    deriv = [i * f[i] for i in range(1, n+1)]
    a = []
    for b, count in [(f, n-1), (deriv, n)]:
        for j in range(count):
            a.append([0]*j + b[::-1] + [0]*(count-1-j))
    N, L = math.comb(n, 2), math.comb(n, 3)
    top = (-1)**N * determinant(a)
    bottom = f[n] * n**n * q**(2*L) * (1-q)**N
    value, rem = divmod(top, bottom)
    assert not rem
    return value


def independent(n, a):
    # Through n=10, L+1 points suffice to identify the entire polynomial.
    points = range(2, len(a)+2) if n <= 10 else ()
    for q in [-1, *points]:
        value = mpz(0)
        for x in reversed(a):
            value = q * value + x
        assert value == original(n, q)


def tests(a, order):
    """Check every consecutive minor in successively larger orders."""
    L = len(a) - 1
    previous, current = [mpz(1)] * (L+1), a
    worst = None
    for r in range(2, order+1):
        new = [a[0]**r]
        bad = None
        for j in range(1, L):
            square = current[j]**2
            diff = square - current[j-1]*current[j+1]
            if r == 2:
                assert diff > 0
                if worst is None or diff * denominator < numerator * square:
                    worst, numerator, denominator = j, diff, square
            if diff <= 0 and bad is None:
                bad = j
            value, rem = divmod(diff, previous[j])
            assert not rem
            new.append(value)
        new.append(a[L]**r)
        # Compare selected determinants with separate fraction-free elimination.
        samples = {0, 1, L//2, L-1, L}
        if bad is not None:
            samples.add(bad)
        for j in samples:
            b = [[a[j+y-x] if 0 <= j+y-x <= L else 0
                  for y in range(r)] for x in range(r)]
            assert determinant(b) == new[j]
        if bad is not None:
            return worst, r-1, bad
        previous, current = current, new
    return worst, order, None


def run(n, order):
    a, primes = coefficients(n)
    independent(n, a)
    digest = hashlib.sha256()
    for x in a:
        digest.update((format(int(x), "x") + "\n").encode("ascii"))
    worst, positive, bad = tests(a, order)
    print(n, len(a), primes, digest.hexdigest(), worst if worst is not None else "-",
          positive, bad if bad is not None else "-", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Use normal Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", nargs="*", type=int, default=list(range(3, 65)))
    parser.add_argument("--order", type=int, default=8)
    args = parser.parse_args()
    assert args.order >= 2
    print(HEADER, flush=True)
    for n in args.degrees:
        assert 3 <= n <= 64
        run(n, args.order)


if __name__ == "__main__":
    main()
