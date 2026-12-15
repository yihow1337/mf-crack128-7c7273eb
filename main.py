# SPDX-License-Identifier: MIT
"""Factor up to 128 integers below 2^62 into primes, as fast as CPython can.

Reads the single <id>.in under $MAKEFUN_INPUT_DIR (default /input) and writes
one line of space separated prime factors per number to <id>.out under
$MAKEFUN_OUTPUT_DIR (default /output).

Method: strip twos with a bit trick, find the primes below 1000 with one
gcd against their product, decide primality with Miller-Rabin over the
smallest base set proven for the number's size, split the rest with
Pollard's rho (Brent's cycle search, one gcd per 128 steps).
"""
import os
from math import gcd, isqrt

# odd primes below 1000 and their product
SMALL = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
    239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317,
    331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419,
    421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
    509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701,
    709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811,
    821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911,
    919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIM = 1
for _p in SMALL:
    PRIM *= _p

# Miller-Rabin base sets, each proven to decide every odd number below its
# bound: the last one decides everything below 2^64, so below 2^62 too.
BASES = (
    (3215031751, (2, 3, 5, 7)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)
# a number with no factor below 1000 and smaller than this is prime
CERT = 1018081  # 1009 * 1009

# lcm(1, ..., 2000), the exponent of one stage of Pollard's p-1.  Rebuild it
# with: e = 1
#       for q in primes below 2000: e *= q ** int(log(1999, q))
# A prime factor p of n falls out of gcd(2**e - 1, n) when p - 1 divides e,
# which happens for about a fifth of the hard numbers here and costs far less
# than the rho search it saves; when it does not, rho carries on.
PM1 = int(
    "29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb"
    "685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d"
    "624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6f"
    "b3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916"
    "de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9"
    "c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e7286"
    "2409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628"
    "e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4"
    "afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005"
    "afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752"
    "e2c4a5d24cab886f36a1318648054f2cb3ce5400", 16)


def is_prime(n):
    """n is odd, above 1000**2 and has no prime factor below 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for bound, bases in BASES:
        if n < bound:
            break
    for a in bases:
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


def rho(n):
    """A non-trivial factor of composite n (odd, no factor below 1000).

    Brent's cycle search: round r saves x, advances y by r, then tests the
    next r differences, so every test is of a gap not tested before.  Four
    differences share one reduction mod n, which is the dear part of a step.
    """
    c = 1
    # try p-1 once, after about 4000 steps have found nothing: by then the
    # smallest factor is above 2**22, so the search this may save is long
    # enough to be worth one modular exponentiation
    t = 2048
    while True:
        x = y = ys = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            if r == t:
                t = 0
                h = gcd(pow(2, PM1, n) - 1, n)
                if 1 < h < n:
                    return h
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = r
            while k and g == 1:
                lim = 128 if k > 128 else k
                k -= lim
                ys = y
                if lim > 3:
                    for _ in range(lim >> 2):
                        y = (y * y + c) % n
                        d = x - y
                        y = (y * y + c) % n
                        d *= x - y
                        y = (y * y + c) % n
                        d *= x - y
                        y = (y * y + c) % n
                        q = q * d * (x - y) % n
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
            r += r
        if g != n:
            return g
        # the batch held both factors: walk it again a step at a time
        y = ys
        g = 1
        while g == 1:
            y = (y * y + c) % n
            g = gcd(x - y if x > y else y - x, n)
        if g != n:
            return g
        c += 1


def factor(x):
    """The prime factors of x > 1, in non-decreasing order."""
    out = []
    t = (x & -x).bit_length() - 1
    if t:
        out = [2] * t
        x >>= t
        if x == 1:
            return out
    g = gcd(x, PRIM)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                x //= p
                out.append(p)
                while x % p == 0:
                    x //= p
                    out.append(p)
                g //= p
                if g == 1:
                    break
        if x == 1:
            return out
    if x < CERT:  # no factor below 1000 and too small to be composite
        out.append(x)
        return out
    big = []
    stack = [x]
    while stack:
        m = stack.pop()
        if m < CERT:
            big.append(m)
            continue
        # a square costs one isqrt; left to rho it would cost as much as a
        # semiprime of the same size, so test for one before the pows
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(m):
            big.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)
    if len(big) > 1:
        big.sort()
    return out + big


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    name = ""
    for entry in os.listdir(indir):
        if entry[-3:] == ".in":
            name = entry
            break
    fd = os.open(indir + "/" + name, os.O_RDONLY)
    data = os.read(fd, 1 << 16)
    while data[-1:] != b"\n":  # every line ends with one, so this is a short read
        more = os.read(fd, 1 << 16)
        if not more:
            break
        data += more
    os.close(fd)
    tok = data.split()
    seen = {}
    lines = []
    append = lines.append
    for t in tok[1 : int(tok[0]) + 1]:
        line = seen.get(t)
        if line is None:
            line = " ".join(map(str, factor(int(t))))
            seen[t] = line
        append(line)
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    fd = os.open(
        outdir + "/" + name[:-3] + ".out",
        os.O_WRONLY | os.O_CREAT | os.O_TRUNC,
        0o644,
    )
    blob = ("\n".join(lines) + "\n").encode()
    at = os.write(fd, blob)
    while at < len(blob):  # a partial write would lose the last answers
        at += os.write(fd, blob[at:])
    os.close(fd)


main()
