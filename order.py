"""Certify maximum PF orders for n >= 4 by ball arithmetic and exact checks.

This optional companion to verify.py uses python-flint for Arb balls.
Compile residues.cpp first, as in CHECKS.md. Assertions must be enabled.
"""
import argparse
import hashlib
import verify
from flint import arb, ctx


HEADER = 'n max_order first_negative_index negative_count coefficient_digest'


def certify(coeffs, n):
    """Return when all previous orders are positive and the next has a negative."""
    L = len(coeffs)-1
    for bits in [16*n+256, 32*n+512, 64*n+1024]:
        ctx.prec = bits
        previous, current = [arb(1)] * (L+1), [arb(int(v)) for v in coeffs]
        for r in range(2, 2*n+1):
            new = [current[0]*current[0]/previous[0]]
            new.extend((current[j]*current[j] - current[j-1]*current[j+1])/previous[j]
                       for j in range(1, L))
            new.append(current[-1]*current[-1]/previous[-1])
            if any(not (x > 0 or x < 0) for x in new):
                break
            neg = [j for j, x in enumerate(new) if x < 0]
            if neg:
                j = neg[0]
                a = [[coeffs[j+y-x] if 0 <= j+y-x <= L else 0
                      for y in range(r)] for x in range(r)]
                exact = verify.determinant(a)
                assert exact < 0 and new[j].contains(int(exact))
                return r-1, j, len(neg)
            previous, current = current, new
    raise ArithmeticError('Increase the precision or order search range.')


def check(coeffs, n):
    digest = hashlib.sha256()
    for x in coeffs:
        digest.update((format(int(x), 'x') + '\n').encode('ascii'))
    return (n, *certify(coeffs, n), digest.hexdigest())


def main():
    if not __debug__:
        raise RuntimeError('Use normal Python without -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('degrees', nargs='*', type=int, default=list(range(4, 65)))
    args = parser.parse_args()
    print(HEADER, flush=True)
    for n in args.degrees:
        assert 4 <= n <= 64
        a, _ = verify.coefficients(n)
        print(*check(a, n), flush=True)


if __name__ == '__main__':
    main()
