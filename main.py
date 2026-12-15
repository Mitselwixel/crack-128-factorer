"""Factor up to 128 integers below 2^62, as fast as plain Python allows.

Method, per number:
  1. One gcd against the primorial of the primes below 1000 strips every
     small prime factor at once (the gcd runs in C; trial division would
     need a Python-level loop over all 168 primes).  The distinct small
     primes are then read off the gcd itself, which is tiny.
  2. The remaining cofactor, coprime to every prime below 1000, is tested
     with deterministic Miller-Rabin: the first prime bases in tiers where
     they are proven to decide primality, and the seven bases
     2, 325, 9375, 28178, 450775, 9780504, 1795265022 above that, which
     decide every integer below 2^64.
  3. A composite cofactor is split with Pollard's rho using Brent's cycle
     search, accumulating the product of differences and taking one gcd
     per batch of 128 steps; the inner loop is unrolled eight steps at a
     time with the product reduced modulo n once per unrolled block.
     If rho has run long enough that the smallest factor is probably
     large, one Pollard p-1 attempt (exponent lcm(1..2048), computed by
     the C implementation of pow) is interleaved before rho continues.
     A polynomial that runs absurdly long is abandoned for the next c.

Results are cached per distinct input value within a run.  Everything is
deterministic: the same input always produces the same output bytes.

Revision: perfect squares and cubes are recognised before Miller-Rabin
runs.  The hidden mix includes prime powers, and for a square or cube of
a large prime the root checks (one C isqrt, one float cbrt verified by
exact integer cubing) are far cheaper than a full primality proof of the
power followed by rho.  The cube root from float is only a starting
guess: it is nudged to the exact integer root and accepted solely when
root**3 == m, so float rounding can never change an answer.
"""

from math import cbrt, gcd, isqrt, prod
from os import environ, listdir, umask

# Every prime below 1000.
SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(SMALL)

# lcm(1..2048): the Pollard p-1 stage-1 exponent for bound 2048.
P1_EXP = 0x134c43df05c1b2271bb1d3eacca431a87bdfd6193b3da20584feed2db5d79762955a76c03d726defb75b0ed5b77545c660545973c5eeac854abcc980fd38cfa87d63d24bca0ca6dc5d144ec32741caee69d8c17bda126c3606f4f54110f5aa8afb07f0800715ba8103dcbd38a1efdbc3b8eded49fba5e348c5d3699ab5627c656fc3e6ff6fce67b917dae2817d23c4e8c2ad94a68821db300d37a2b4742c2220df58c067ac037d73f4e78db5e64a2ebe82de8cd63ccc1694ce7b7c4229d406f1bb4005cca805859f0a6fadba86f6cbcdb91b7c6b4421cf2da4d9da334d1edc07a110535632b8b939741024f19e691b1c7f767ed656a1e4397e8ace81d8dbcc455b7924251d2ea670b64e6624203372af08abde2a694dd1f941882f4a724253b92024f3978f17990d6e9f22c6e98d3b822e5ef0b5b260254b9538bd1ddc15eb80183d041c1df7744a006ae549814c71910c23ac3472b608810c7b6f1f3d9ca2d55ae26b06e46c2249d8b4e4fe67dbe6800


def is_prime(n):
    """Deterministic Miller-Rabin for n below 2^64.

    The caller guarantees n > 1 and n coprime to every prime below 1000,
    so no base below is a multiple of n and n itself is never a small
    prime that a base would coincide with.  The first-prime-base tiers
    stop below the smallest strong pseudoprime to those bases
    (25326001, 3215031751, 2152302898747 and 3474749660383); the last
    tier is the seven-base set proven for all of 64 bits.
    """
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def rho(n):
    """Return a nontrivial divisor of the odd composite n.

    Pollard-Brent with batch gcd.  Deterministic: start 2, polynomial
    x^2 + c for c = 1, 2, ... until one splits n.
    """
    c = 1
    tried_p1 = False
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            if r == 4096 and not tried_p1:
                # About 8192 rho steps have failed, so the smallest
                # factor is probably well above 2^24; a single p-1
                # attempt is cheap next to the rho work still ahead.
                tried_p1 = True
                d = gcd(pow(2, P1_EXP, n) - 1, n)
                if d == n:
                    d = gcd(pow(3, P1_EXP, n) - 1, n)
                if 1 < d < n:
                    return d
            if r > 1 << 20:
                break  # unlucky polynomial; restart with the next c
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            for _ in range(rr):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = 128 if r - k > 128 else r - k
                while m >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    m -= 8
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == 1:
            c += 1
            continue
        if g == n:
            # Both factors collided inside the last batch; replay it one
            # step at a time to separate them.
            for _ in range(128):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
            if g == n or g == 1:
                c += 1
                continue
        return g


def factorize(value):
    """Sorted list of the prime factors of value, with multiplicity."""
    out = []
    n = value
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the product of the distinct primes below 1000 dividing n.
        # Read them off g, stopping once the remainder must be prime.
        rem = g
        for p in SMALL:
            if p * p > rem:
                break
            if rem % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                rem //= p
                if rem == 1:
                    break
        if rem > 1:
            # rem divides the squarefree primorial and has no prime
            # factor at or below its square root, so rem is prime.
            while n % rem == 0:
                out.append(rem)
                n //= rem
    # n is now 1 or coprime to every prime below 1000; so is every
    # divisor of n that the stack below produces.
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        # Perfect powers first: cheaper than proving m composite and
        # letting rho rediscover the root, and exact by construction.
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if m > 1000000:
            cube_root = int(cbrt(m))
            # Float cbrt is within a couple of units at this size;
            # walk to the exact floor root before testing equality.
            while (cube_root + 1) ** 3 <= m:
                cube_root += 1
            while cube_root ** 3 > m:
                cube_root -= 1
            if cube_root ** 3 == m:
                stack.append(cube_root)
                stack.append(cube_root)
                stack.append(cube_root)
                continue
        if is_prime(m):
            out.append(m)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    umask(0o022)
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in listdir(in_dir) if f.endswith(".in")][0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    cache_get = cache.get
    lines = []
    append_line = lines.append
    for token in data[1:1 + count]:
        value = int(token)
        line = cache_get(value)
        if line is None:
            line = " ".join(map(str, factorize(value)))
            cache[value] = line
        append_line(line)
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
