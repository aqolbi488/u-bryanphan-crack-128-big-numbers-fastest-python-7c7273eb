from os import environ, listdir
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97)


def is_prime(n):
    # n has no prime factor <= 97. Deterministic Miller-Rabin: small base
    # sets below their proven bounds, the known 7-base set for < 2^64 above.
    if n < 2152302898747:
        if n < 3215031751:
            if n < 25326001:
                bases = (2, 3) if n < 1373653 else (2, 3, 5)
            else:
                bases = (2, 3, 5, 7)
        else:
            bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho_scalar(n, c):
    # Brent cycle search, batched gcd; n odd composite, no factor <= 97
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
                    q = (q * (x - y)) % n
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


def rho_batch(batch, stack):
    # Run Brent rho for several pairwise-coprime n at once: one packed
    # sequence modulo M = product of the batch, whose residues modulo each
    # n are exactly that job's own rho sequence (same start, same c).
    # A job whose factor appears in gcd(q, M) is split off and removed;
    # reducing x, y, q modulo the smaller M keeps the other jobs' residues.
    ns = [n for n, _ in batch]
    outs = [out for _, out in batch]
    M = 1
    for n in ns:
        M *= n
    c = 1
    y = 2
    r = 1
    q = 1
    while ns:
        x = y
        for _ in range(r):
            y = (y * y + c) % M
        k = 0
        while k < r and ns:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + c) % M
                q = (q * (x - y)) % M
            k += 128
            if gcd(q, M) == 1:
                continue
            for i in range(len(ns) - 1, -1, -1):
                ni = ns[i]
                gi = gcd(q, ni)
                if gi == 1:
                    continue
                if gi == ni:
                    # Backtrack this job's own sequence through the chunk.
                    xi = x % ni
                    yi = ys % ni
                    gi = 1
                    while gi == 1:
                        yi = (yi * yi + c) % ni
                        gi = gcd(xi - yi, ni)
                    if gi == ni:
                        gi = rho_scalar(ni, c + 1)
                stack.append((gi, outs[i]))
                stack.append((ni // gi, outs[i]))
                del ns[i]
                del outs[i]
                if ns:
                    M //= ni
                    x %= M
                    y %= M
                    q %= M
                    ys %= M
        r <<= 1


def solve(nums):
    # One factor list per distinct input value.
    outs = {}
    stack = []
    for x in nums:
        if x in outs:
            continue
        out = []
        outs[x] = out
        n = x
        for p in SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
        if n > 1:
            stack.append((n, out))
    rho_jobs = []
    while stack or rho_jobs:
        while stack:
            n, out = stack.pop()
            r = isqrt(n)
            if r * r == n:
                stack.append((r, out))
                stack.append((r, out))
                continue
            if is_prime(n):
                out.append(n)
                continue
            # Cube check only where a prime cube can survive trial
            # division (p > 97); adjust the float root exactly so a
            # root off by more than one cannot hide a perfect cube.
            r = round(n ** (1 / 3)) if n > 1030301 else 0
            if r:
                while (r + 1) ** 3 <= n:
                    r += 1
                while r * r * r > n:
                    r -= 1
            if r > 1 and r * r * r == n:
                stack.append((r, out))
                stack.append((r, out))
                stack.append((r, out))
                continue
            rho_jobs.append((n, out))
        if not rho_jobs:
            break
        # Form a batch of pairwise-coprime jobs whose product stays under
        # about 512 bits (packed steps get dearer as the modulus grows).
        # A job sharing a factor with the batch product splits for free on
        # that gcd; a job dividing the product waits for a later batch.
        batch = []
        rest = []
        M = 1
        for job in rho_jobs:
            n = job[0]
            if len(batch) < 24 and M.bit_length() + n.bit_length() <= 512:
                g = gcd(n, M)
                if g == 1:
                    batch.append(job)
                    M *= n
                    continue
                if g < n:
                    stack.append((g, job[1]))
                    stack.append((n // g, job[1]))
                    continue
            rest.append(job)
        rho_jobs = rest
        if batch:
            rho_batch(batch, stack)
    lines = {}
    for x, out in outs.items():
        out.sort()
        lines[x] = " ".join(map(str, out))
    return lines


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for f in listdir(in_dir):
        if f.endswith(".in"):
            name = f
            break
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:1 + int(data[0])]))
    lines = solve(nums)
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines[x] for x in nums))
        fh.write("\n")


main()
