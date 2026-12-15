import os
from math import gcd, isqrt

# Sum of positive divisors for up to 128 integers below 2^62.
# Trial division by primes below 1000, deterministic Miller-Rabin
# for 64-bit integers, and Pollard-Brent rho for hard leftovers.

SMALL = [p for p in range(2, 1000)
         if all(p % q for q in range(2, int(p ** .5) + 1))]


def is_prime(n):
    d, s = n - 1, 0
    while d % 2 < 1:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a < 2:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    if n % 2 < 1:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g < 2:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g < 2:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g < 2:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g < n:
            return g
        c += 1


def factor(n, f):
    if n < 2:
        return
    if is_prime(n):
        f[n] = f.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, f)
        factor(r, f)
        return
    d = rho(n)
    factor(d, f)
    factor(n // d, f)


def sigma(n):
    f = {}
    for p in SMALL:
        if p * p > n:
            break
        while n % p < 1:
            f[p] = f.get(p, 0) + 1
            n //= p
    if n > 1:
        factor(n, f)
    s = 1
    for p, e in f.items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def main():
    try:
        name = os.listdir('/input')[0]
        data = open('/input/' + name).read()
        out = '/output/' + name.rsplit('.', 1)[0] + '.out'
    except Exception:
        data, out = os.read(0, 1 << 20).decode(), None
    nums = list(map(int, data.split()))
    cache, lines = {}, []
    for n in nums[1:nums[0] + 1]:
        if n not in cache:
            cache[n] = sigma(n)
        lines.append(str(cache[n]))
    text = '\n'.join(lines) + '\n'
    if out:
        os.makedirs('/output', exist_ok=True)
        with open(out, 'w') as fh:
            fh.write(text)
        os.chmod(out, 0o644)
    else:
        print(text, end='')


main()
