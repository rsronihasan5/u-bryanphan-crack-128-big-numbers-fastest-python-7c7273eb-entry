"""Fast prime factorisation for up to 128 integers below 2^62.

Strategy, in order of the cost it avoids:
  * one batch gcd against the product of the primes below 1000 strips every
    small factor (with multiplicity) without a Python-level trial loop;
  * a square / cube check (C isqrt / cbrt) removes prime powers before any
    Miller-Rabin or rho work;
  * deterministic Miller-Rabin, size-tiered, with the seven bases proven for
    every n < 2^64 at the top tier, so strong pseudoprimes and Carmichael
    numbers are judged composite;
  * one shared batch gcd against the product of the primes up to 100000
    (primorial.bin) for all remaining composite leftovers at once: with
    M the product of the leftovers, gcd(m, P mod M mod m) = gcd(m, P), so a
    single big reduction finds every factor up to 100000 in every number;
  * a few Fermat steps, which split close prime pairs (like the brief's
    1000000007 x 1000000009) instantly instead of by rho search;
  * Pollard-Brent rho with batched gcd and an unrolled inner loop for what
    is left (products of two large primes).
Duplicate inputs are factored once.  Everything is deterministic.
"""
from os import environ, listdir
from math import gcd, isqrt, cbrt

_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
_P1000 = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
_MASK1000 = 0x20808208800208220200808800008a20008a20008028a00a00200800220220808820808020200808220028208a00800a20828208020a08200820000a00208808808008a20208828028020220208820808228020800228800200a20a08208028228800800a28028208820a00a08800228a20208828828208a20a08a28ac
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

try:
    _here = __file__.rfind("/")
    with open((__file__[:_here + 1] if _here >= 0 else "") + "primorial.bin", "rb") as _fh:
        _PBIG = int.from_bytes(_fh.read(), "big")
except Exception:
    _PBIG = None


def _is_prime(n):
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """A nontrivial divisor of composite n (Pollard-Brent, batched gcd)."""
    c = (n >> 32) % 997 + 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            i = 0
            while i + 4 <= r:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i += 4
            while i < r:
                y = (y * y + c) % n
                i += 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                i = 0
                while i + 8 <= lim:
                    y = (y * y + c) % n; d1 = x - y
                    y = (y * y + c) % n; d2 = x - y
                    y = (y * y + c) % n; d3 = x - y
                    y = (y * y + c) % n; d4 = x - y
                    y = (y * y + c) % n; d5 = x - y
                    y = (y * y + c) % n; d6 = x - y
                    y = (y * y + c) % n; d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    i += 8
                while i < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i += 1
                g = gcd(q, n)
                k += 128
            r <<= 1
            if r > 1 << 22:
                g = n
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1



def _fermat(m):
    """Split m if its factors are close, else None (16 Fermat steps)."""
    a = isqrt(m) + 1
    b2 = a * a - m
    for _ in range(16):
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b, a + b
        b2 += 2 * a + 1
        a += 1
    return None

def _direct(m, out):
    """Append the prime factors of m to out (no small-factor assumptions)."""
    stack = [m]
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        r = isqrt(x)
        if r * r == x:
            stack.append(r)
            stack.append(r)
            continue
        if x > 1000000:
            c = round(cbrt(x))
            if c * c * c == x:
                stack.extend((c, c, c))
                continue
        if _is_prime(x):
            out.append(x)
            continue
        split = _fermat(x)
        if split is not None:
            stack.extend(split)
            continue
        d = _rho(x)
        stack.append(d)
        stack.append(x // d)


def _factor_all(nums):
    results = {}
    pending = []
    for n in nums:
        if n not in results:
            out = []
            results[n] = out
            pending.append((out, n, True))
    while pending:
        cand = {}
        nxt = []
        for out, m, strip in pending:
            if strip:
                g = gcd(m, _P1000)
                if g > 1:
                    if g < 1000 and (_MASK1000 >> g) & 1:
                        while m % g == 0:
                            out.append(g)
                            m //= g
                    else:
                        gg = g
                        for p in _PRIMES:
                            if p * p > gg:
                                break
                            if gg % p == 0:
                                while m % p == 0:
                                    out.append(p)
                                    m //= p
                                while gg % p == 0:
                                    gg //= p
                        if gg > 1:
                            while m % gg == 0:
                                out.append(gg)
                                m //= gg
                    if m == 1:
                        continue
            r = isqrt(m)
            if r * r == m:
                nxt.append((out, r, False))
                nxt.append((out, r, False))
                continue
            if m > 1000000:
                c = round(cbrt(m))
                if c * c * c == m:
                    nxt.extend(((out, c, False), (out, c, False), (out, c, False)))
                    continue
            if m < 1000000:
                out.append(m)
                continue
            if _is_prime(m):
                out.append(m)
                continue
            split = _fermat(m)
            if split is not None:
                nxt.append((out, split[0], False))
                nxt.append((out, split[1], False))
                continue
            if m in cand:
                cand[m].append(out)
            else:
                cand[m] = [out]
        pending = nxt
        if not cand:
            continue
        if _PBIG is None:
            for m, outs in cand.items():
                for out in outs:
                    _direct(m, out)
            continue
        prod = 1
        for m in cand:
            prod *= m
        rem = _PBIG % prod
        for m, outs in cand.items():
            g = gcd(m, rem % m)
            for out in outs:
                if g == 1:
                    _direct(m, out)
                else:
                    primes = []
                    _direct(g, primes)
                    mm = m
                    for p in primes:
                        while mm % p == 0:
                            out.append(p)
                            mm //= p
                    if mm > 1:
                        _direct(mm, out)
    for out in results.values():
        out.sort()
    return [results[n] for n in nums]


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    nums = list(map(int, data[1:1 + count]))
    lines = [" ".join(map(str, factors)) for factors in _factor_all(nums)]
    stem = name[:-3] if name.endswith(".in") else name
    with open(out_dir + "/" + stem + ".out", "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())


main()
