import os
import sys
from math import gcd, isqrt

# Primes up to 1000. Their product is a compile-time constant, so one
# C-implemented gcd against it strips every small factor at once
# (~1 us) instead of 168 Python-level trial divisions (~32 us).
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733,
    739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827,
    829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929,
    937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = (
    2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47
    * 53 * 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97 * 101 * 103 * 107
    * 109 * 113 * 127 * 131 * 137 * 139 * 149 * 151 * 157 * 163 * 167
    * 173 * 179 * 181 * 191 * 193 * 197 * 199 * 211 * 223 * 227 * 229
    * 233 * 239 * 241 * 251 * 257 * 263 * 269 * 271 * 277 * 281 * 283
    * 293 * 307 * 311 * 313 * 317 * 331 * 337 * 347 * 349 * 353 * 359
    * 367 * 373 * 379 * 383 * 389 * 397 * 401 * 409 * 419 * 421 * 431
    * 433 * 439 * 443 * 449 * 457 * 461 * 463 * 467 * 479 * 487 * 491
    * 499 * 503 * 509 * 521 * 523 * 541 * 547 * 557 * 563 * 569 * 571
    * 577 * 587 * 593 * 599 * 601 * 607 * 613 * 617 * 619 * 631 * 641
    * 643 * 647 * 653 * 659 * 661 * 673 * 677 * 683 * 691 * 701 * 709
    * 719 * 727 * 733 * 739 * 743 * 751 * 757 * 761 * 769 * 773
    * 787 * 797 * 809 * 811 * 821 * 823 * 827 * 829 * 839 * 853 * 857
    * 859 * 863 * 877 * 881 * 883 * 887 * 907 * 911 * 919 * 929 * 937
    * 941 * 947 * 953 * 967 * 971 * 977 * 983 * 991 * 997
)

# Deterministic Miller-Rabin bases for n < 2**64 (Sinclair's set).
# Seven C-implemented pow() calls beat a Python-level Lucas test.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for odd n > 1 with no factor <= 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """One nontrivial factor of composite n; batch-gcd Brent rho."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def sigma(x):
    """Sum of all positive divisors of x, 2 <= x < 2**62."""
    ans = 1
    n = x
    g = gcd(n, PRIMORIAL)
    if g > 1:
        gg = g
        for p in PRIMES:
            if p * p > gg:
                break
            if gg % p == 0:
                total = 1
                term = 1
                while n % p == 0:
                    n //= p
                    term *= p
                    total += term
                ans *= total
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
        if gg > 1:
            # gg divides the squarefree primorial and has no prime
            # factor <= sqrt(gg) left, so gg itself is prime.
            total = 1
            term = 1
            while n % gg == 0:
                n //= gg
                term *= gg
                total += term
            ans *= total
        if n == 1:
            return ans
    if is_prime(n):
        return ans * (n + 1)
    # Composite remainder, coprime to every prime <= 1000. Split it
    # with square/cube fast paths (prime powers) and Pollard-Brent,
    # carrying multiplicities so repeated factors are tested once.
    factors = {}
    stack = [(n, 1)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        cube = round(m ** (1.0 / 3.0))
        while cube * cube * cube < m:
            cube += 1
        while cube * cube * cube > m:
            cube -= 1
        if cube * cube * cube == m:
            stack.append((cube, mult * 3))
            continue
        d = pollard_brent(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    for p, e in factors.items():
        total = 1
        term = 1
        for _ in range(e):
            term *= p
            total += term
        ans *= total
    return ans


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    count = int(data[0])
    values = data[1:1 + count]
    # Cache by the raw input bytes: a repeated case costs one lookup
    # instead of a second factorisation.
    cache = {}
    lines = []
    for v in values:
        line = cache.get(v)
        if line is None:
            line = str(sigma(int(v)))
            cache[v] = line
        lines.append(line)
    out = "\n".join(lines)
    os.write(1, (out + "\n").encode())
    os._exit(0)


if __name__ == "__main__":
    main()
