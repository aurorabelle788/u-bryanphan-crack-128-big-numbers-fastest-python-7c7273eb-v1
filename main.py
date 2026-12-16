"""Fastest-Python prime factorer for batches of up to 128 integers < 2^62.

Strategy (all standard library, deterministic):
  * strip factors of two by bit tricks, then one gcd against the product of
    the odd primes below 1000 removes every other small factor at once;
  * perfect squares / cubes are split with isqrt / a float cube root that is
    then verified exactly;
  * primality is deterministic Miller-Rabin, with the base set chosen by size
    (2,7,61 below 4,759,123,141; the first five primes below
    2,152,302,898,747; Sinclair's seven bases below 2^64);
  * remaining composites go to Pollard's rho with Brent's cycle search and a
    batched gcd.  Once the search has run 256-phase deep without a factor,
    a staged Pollard p-1 attempt is interleaved: pow() runs in C, so raising
    2 to lcm(1..B) for growing B is cheap next to Python-level rho steps,
    and it cracks any factor p whose p-1 is B-smooth.  The stage bound grows
    with the size of n, so easy composites never pay for a large stage.
"""

import os
from math import gcd, isqrt, prod

# Primes below 1000.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_P_ODD = prod(_SMALL[1:])

# Pollard p-1 stages: bounds B, and the exponent ratio
# lcm(1..B) / lcm(1..previous B) for each stage, so that successively
# raising a to these ratios walks a through 2**lcm(1..B) for each B.
_PM1_STAGES = (50, 120, 280, 650, 1500, 3400)
_PM1_RATIOS = (
    3099044504245996706400,
    308446055233013764369005385434,
    23808704180692516093129803316806942526381015396133438324832941522923380,
    2691847166291119423934720389988045257479904891800722684630115155183533730665437040977527149835016090200355484123352140046655153741033063165956344768332252415668010,
    483571583034030094072594718892081376822712496419515905466121562526263717855962780927454179181915190749135488610142958092708204171440764176544403338857527045502566870208438871081613762872431083720269902001873281378613186305308727724789982911072811514628075071093400280090196763820208995385885720981032258132208751327719460972763984226283910474160919567995279126660908616998,
    7309678037681375601483326599127475497890522025400106542370424045060309047340808627213348340760848726986212105187729174326826914662344289614529847871971334746371342437065117228605305093827833293450169982014763569781549061300368358097552725482852854801119798981626296851707409809715317511441277463143953886902309696619953188161386430519724164398338983436407650765577898670329069974755310529404205282367039612999954353095938130050540193282772896846512514415474256608483020009646931923974337644003657491681726685253632462836138313749906156413957624150164346983491555341771205696852983054410283394939862396304370957266757829935790488388361677667459696407838933760461723613535978104306915348281499076988321510652280508708620141484918505470810356622251246885904923824444092168057259927649235754226556512166988188328438113790,
)


def _pm1(n):
    """Staged Pollard p-1: return a nontrivial factor of n, or None."""
    bits = n.bit_length()
    cap = 650 if bits <= 52 else 1500 if bits <= 60 else 3400
    a = 2
    for bound, ratio in zip(_PM1_STAGES, _PM1_RATIOS):
        if bound > cap:
            break
        a = pow(a, ratio, n)
        g = gcd(a - 1, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor < 1000)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _brent(n):
    """Return a nontrivial factor of composite odd n.

    Brent's rho with a gcd every 64 steps and an unrolled inner loop; after
    the r=256 phase, one staged Pollard p-1 attempt is interleaved.
    """
    c = 1
    tried_pm1 = False
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            i = r
            while i >= 8:
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                i = 64 if r - k >= 64 else r - k
                while i >= 8:
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    y = (y * y + c) % n; q = q * (x - y) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n; q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                k += 64
            if g == 1 and r == 256 and not tried_pm1:
                tried_pm1 = True
                d = _pm1(n)
                if d is not None:
                    return d
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(x):
    """Sorted prime factors of x (2 <= x < 2^62), with multiplicity."""
    fac = []
    n = x
    if n % 2 == 0:
        tz = (n & -n).bit_length() - 1
        fac.extend([2] * tz)
        n >>= tz
    if n > 1:
        g = gcd(n, _P_ODD)
        if g > 1:
            gg = g
            for p in _SMALL[1:]:
                if p * p > gg:
                    break
                if gg % p == 0:
                    gg //= p
                    while n % p == 0:
                        fac.append(p)
                        n //= p
                    if n == 1:
                        break
            if gg > 1 and n > 1:
                p = gg
                while n % p == 0:
                    fac.append(p)
                    n //= p
    if n > 1:
        stack = [n]
        while stack:
            m = stack.pop()
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append(r)
                stack.append(r)
                continue
            if m > 1000000000:
                cr = int(round(m ** (1.0 / 3.0)))
                hit = 0
                for cand in (cr - 2, cr - 1, cr, cr + 1, cr + 2):
                    if cand > 1 and cand * cand * cand == m:
                        hit = cand
                        break
                if hit:
                    stack.append(hit)
                    stack.append(hit)
                    stack.append(hit)
                    continue
            if _is_prime(m):
                fac.append(m)
                continue
            d = _brent(m)
            stack.append(d)
            stack.append(m // d)
    fac.sort()
    return fac


def main():
    try:
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out_path = "/output/" + (
            name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        )
    except (OSError, IndexError):
        # Local sample check only; the grader always provides /input.
        import sys
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


main()
