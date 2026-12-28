"""Conservative rational rank upper bounds via the two x-coordinate maps.

Input y^2 = x(x^2 + A x + B) with integral A,B and a rational two-torsion
point (0,0). Only that point is required, even if more are rational.
"""


def _valuation(n, p):
    if not n:
        raise ValueError("valuation of zero")
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count, n


def _bits(n, p):
    v, u = _valuation(n, p)
    if p == 2:
        return (v & 1) | (u & 2) | ((u+1) & 4)
    return (v & 1) | (2 if pow(u, (p-1)//2, p) != 1 else 0)


def _span(values):
    result = {0}
    for v in values:
        result |= {v ^ w for w in result}
    return result


def _odd_line(A, B, p, pari):
    """The p-adic Kummer image, given that its order is two."""
    C = A*A - 4*B
    b = _bits(B, p)
    if b:
        return {0, b}
    c = _bits(C, p)
    if c:
        # Orthogonal complement of the dual torsion class.
        return {0, c ^ (2 if (c & 1 and p % 4 == 3) else 0)}
    # B and C are both squares locally. Remove the common scaling.
    g = min(_valuation(B, p)[0], _valuation(C, p)[0]) // 2
    if g % 2 == 0:
        return {0, 2}
    a = A // p**g
    delta = (C // p**(2*g)) % p
    root = int(pari.Mod(delta, p).sqrt().lift()) if delta else 0
    z = ((root-a) * ((p+1)//2)) % p
    if not z:
        z = ((-root-a) * ((p+1)//2)) % p
    if not z:
        raise ArithmeticError("missing unit root")
    return {0, 1 | _bits(z, p)}


def _dyadic(A, B, size):
    """Enumerate actual local images until full. Fall back to no restriction."""
    b, beta = _valuation(B, 2)
    a, alpha = _valuation(A, 2) if A else (2*b+16, 0)
    out = {0, _bits(B, 2)}
    tests = []
    for n in range(-2, b+3):
        w = min(2*n, a+n, b)
        tests.append((n, w, 1 << (2*n-w), alpha << (a+n-w), beta << (b-w)))
    for u in range(1, 1024, 2):
        for n, w, c2, c1, c0 in tests:
            bit = (n & 1) | _bits(u, 2)
            if bit in out:
                continue
            v = u*((c2*u+c1)*u+c0)
            if v:
                j, unit = _valuation(v, 2)
                if (j+w+n) % 2 or unit % 8 != 1:
                    continue
            out = _span(out | {bit})
            if len(out) == size:
                return out
    return set(range(8))


def _rank(rows):
    pivots = {}
    for r in rows:
        while r:
            k = r.bit_length()
            if k not in pivots:
                pivots[k] = r
                break
            r ^= pivots[k]
    return len(pivots)


def _reduction(A, B, pari):
    data = pari.ellinit([0, A, 0, B, 0]).ellglobalred()
    return int(data[1][0]), {int(q): int(row[3]) for q,row in zip(data[3][0],data[4],strict=True)}


def _dim(A, B, support, places, src, dual, differential, pari):
    generators = [-1] + sorted(support)
    rows = []
    if B > 0 and (A < 0 or A*A < 4*B):
        rows.append(1)
    for p in places:
        # Index of the dual isogeny in the local points of the first model.
        width = 3 if p == 2 else 2
        num = 2 * src[1].get(p,1)
        den = dual[1].get(p,1)
        shift = _valuation(differential*src[0],p)[0] - _valuation(dual[0],p)[0]
        num <<= max(0, shift)
        den <<= max(0, -shift)
        if num % den or num//den not in (1,2,4,8) or num//den > 1 << width:
            raise ArithmeticError("invalid local index")
        size = num//den
        if size == 1 << width:
            continue
        lower = {0, _bits(B,p)}
        if len(lower) > size:
            raise ArithmeticError("inconsistent torsion image")
        if len(lower) == size:
            allowed = lower
        elif p != 2:
            allowed = _odd_line(A, B, p, pari)
        else:
            allowed = _dyadic(A, B, size)
        if not lower <= allowed or len(allowed) < size:
            raise ArithmeticError("inconsistent local bound")
        if len(allowed) == 1 << width:
            continue
        columns = [_bits(g, p) for g in generators]
        for mask in range(1, 1 << width):
            if any((mask & v).bit_count() % 2 for v in allowed):
                continue
            rows.append(sum(((mask & v).bit_count() & 1) << i
                            for i, v in enumerate(columns)))
    return len(generators) - _rank(rows)


def dimensions(A, B, pari=None):
    """Upper dimensions for E and E' respectively. PARI proves support primes."""
    if type(A) is not int or type(B) is not int:
        raise TypeError("expected integral coefficients")
    C = A*A-4*B
    if not B or not C:
        raise ValueError("singular curve")
    if pari is None:
        from cypari2 import Pari
        pari = Pari()

    def factors(n):
        remaining = abs(n)
        primes = set()
        for q in pari(remaining).factor()[0]:
            p = int(q)
            if not q.isprime() or remaining % p:
                raise ArithmeticError("uncertified factor")
            primes.add(p)
            remaining = _valuation(remaining, p)[1]
        if remaining != 1:
            raise ArithmeticError("missing factors")
        return primes

    S, T = factors(B), factors(C)
    places = sorted(S | T | {2})
    one = _reduction(A, B, pari)
    two = _reduction(-2*A, C, pari)
    return _dim(A, B, S, places, one, two, 2, pari), _dim(-2*A, C, T, places, two, one, 1, pari)


def bound(A, B, pari=None):
    """Upper bound only. No parity, BSD or analytic rank assumptions."""
    r = sum(dimensions(A, B, pari))-2
    if r < 0:
        raise ArithmeticError("inconsistent dimensions")
    return r
