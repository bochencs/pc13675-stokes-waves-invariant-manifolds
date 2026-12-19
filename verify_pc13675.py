"""Offline exact checks. Run with python3 -I -B verify_pc13675.py.

Fourier series use powers of exp(i x). We remove an overall i from
the potential and vertical velocity, so rational arithmetic suffices.
Analytic convergence and existence of the Euler flow on the disks
are mathematical arguments in PROOF.md, not finite computations here.
"""
from fractions import Fraction as Q
from math import ceil, factorial
from random import Random


def check(cond, message):
    if not cond:
        raise AssertionError(message)


H = Q(1, 2)
ORDER = 3


class Series:
    """Fourier polynomials with coefficients in Q[epsilon]/(epsilon^4)."""
    def __init__(self, data):
        self.d = {k: Q(v) for k, v in data.items() if v}

    def at(self, degree, freq):
        return self.d.get((degree, freq), Q(0))

    def __add__(self, other):
        d = self.d.copy()
        for k, v in other.d.items():
            d[k] = d.get(k, 0) + v
        return Series(d)

    def __neg__(self):
        return (-1)*self

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series({k: v*other for k, v in self.d.items()})
        d = {}
        for (j, n), a in self.d.items():
            for (k, m), b in other.d.items():
                if j+k <= ORDER:
                    key = (j+k, n+m)
                    d[key] = d.get(key, 0) + a*b
        return Series(d)

    __rmul__ = __mul__

    def freq(self):
        # Horizontal differentiation divided by i.
        return Series({(j,n): v*n for (j,n),v in self.d.items()})

    def dy(self):
        # Vertical differentiation of the flat harmonic extension.
        return Series({(j,n): v*abs(n) for (j,n),v in self.d.items()})

    def layer(self, j):
        return Series({k:v for k,v in self.d.items() if k[0] == j})


def mode(n, j=0):
    return Series({(j,n): 1})


def cosine(n, j):
    return H*(mode(n,j) + mode(-n,j))


def sine_over_i(n, j):
    return H*(mode(-n,j) - mode(n,j))


unit = mode(0)


def graph_trace(flat, height):
    """Evaluate exp(|n| height) exp(i n x) by exact Taylor convolution."""
    out, power = flat, unit
    for j in range(1, ORDER+1):
        power = power*height
        flat = flat.dy()
        out = out + Q(1, factorial(j))*power*flat
    return out


def flux(height, trace):
    # Invert the triangular trace relation coefficient by coefficient.
    flat = trace
    for j in range(1, ORDER+1):
        flat = flat + (trace - graph_trace(flat, height)).layer(j)
    check((graph_trace(flat, height) - trace).d == {}, "Dirichlet trace")
    return graph_trace(flat.dy(), height) + height.freq()*graph_trace(flat.freq(), height)


def carrier(speed=H, harmonic=H):
    eta = cosine(1,1) + harmonic*cosine(2,2)
    psi = sine_over_i(1,1) + H*sine_over_i(2,2) - Q(1,4)*sine_over_i(1,3)
    c = unit + speed*mode(0,2)
    G = flux(eta, psi)
    slope, q = eta.freq(), psi.freq()
    B = (G - slope*q)*(unit + slope*slope)
    p = c + q - B*slope
    a = unit + p*B.freq()
    eq1 = c*slope + G
    eq2 = -c*q - eta - H*q*q - H*(unit - slope*slope)*B*B
    # Third harmonics have no effect on the order-three solvability condition.
    for eq in (eq1, eq2):
        check(all(j == 3 and abs(n) == 3 for j,n in eq.d), "carrier residual")
    for j in range(3):
        check(not (p - unit + cosine(1,1) + H*cosine(2,2)).layer(j).d, "transport")
        check(not (a - unit + cosine(1,1) - H*mode(0,2) + H*cosine(2,2)).layer(j).d,
              "Taylor coefficient")
    return eta, p, a


def apply(A, v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in A)


def reduced(drop_fast=False):
    eta, p, a = carrier()

    def block(j, n, m):
        # Matrix in coordinates (h,i*k), divided by a common factor i.
        return ((n*p.at(j,n-m), flux(eta, mode(m)).at(j,n)),
                (a.at(j,n-m), m*p.at(j,n-m)))

    def v(s):
        return 1, -s

    def proj(s, u):
        return H*(u[0] - s*u[1])

    out = {}
    for s in (1,-1):
        check(apply(block(0,s,s), v(s)) == (0,0), "flat kernel")
        check(apply(block(1,0,s), v(s)) == (0,0), "singular low mode")
        check(apply(block(1,s,0), (0,1)) == (0,0), "low-mode return")
        b = apply(block(1,2*s,s), v(s))
        w = 1, -s*H
        check(apply(block(0,2*s,2*s), w) == tuple(-x for x in b), "fast solve")
        fast = proj(s, apply(block(1,s,2*s), w))
        check(fast == -s*Q(1,4), "fast return")
        for t in (s,-s):
            direct = proj(s, apply(block(2,s,t), v(t)))
            out[s,t] = direct + (fast if s == t and not drop_fast else 0)
            check(out[s,t] == -s*H, "reduced coupling")
    return out


def sideband(t, C):
    check(Q(3,2) <= t <= 2, "sideband interval")
    M = tuple(tuple(C[s,u] + (s*t*t/8 if s == u else 0)
                    for u in (1,-1)) for s in (1,-1))
    d2 = t*t*(8-t*t)/64
    for v in ((1,0), (0,1)):
        check(apply(M, apply(M,v)) == tuple(-d2*x for x in v), "matrix square")
    check(Q(9,64) <= d2 <= Q(1,4), "positive gap")


def sector(a, b, K, x, p, q):
    check(a >= 1 and abs(b) <= K*a, "sector hypothesis")
    check(1 + x*x <= (3+2*K*K)*(a*a+(b-x)**2), "one derivative")
    check((p+q)*a > a and abs((p-q)*b) <= K*(p+q)*a, "nonresonance")


def stress(C):
    rng = Random(13675)
    for j in range(501):
        sideband(Q(3,2) + Q(j,1000), C)
    for j in range(4096):
        e = Q(1,rng.randint(9,10**7))
        N = ceil(2/e) + rng.randrange(10**9)
        k = ceil(Q(3,2)*N*e)
        check(Q(3,2)*e <= Q(k,N) <= 2*e < Q(1,4), "period lattice")
        a = 1 + Q(rng.randrange(10**6),rng.randrange(1,999))
        K = Q(rng.randrange(10**9),rng.randrange(1,999))
        b = a*K*(1 if j%2 else Q(rng.randrange(-100,101),100))
        x = b if j%3 == 0 else b + rng.randrange(-10**12,10**12)
        n = rng.randint(2,10**5)
        p = rng.randint(0,n)
        sector(a, b, K, x, p, n-p)


def majorants():
    # Independently expand b = B t + A b^2/(1-b/R) by convolution.
    for A,R,B in [(Q(1),Q(1),Q(1)), (Q(3,7),Q(2,9),Q(6)), (Q(50),Q(3),H)]:
        r = min(R/2, 1/(4*A))
        t = r/(2*B)
        b, tail = [Q(0),B], [Q(0),Q(0)]
        s = B*t
        for n in range(2,65):
            tail.append(sum(b[k]*(A*b[n-k] + tail[n-k]/R) for k in range(1,n)))
            b.append(tail[n])
            old, s = s, s + b[n]*t**n
            check(s <= B*t + A*old**2/(1-old/R) <= r, "majorant induction")


def reject(f, expected):
    try:
        f()
    except AssertionError as err:
        if str(err) == expected:
            return
        raise
    raise AssertionError("negative control survived: " + expected)


if __name__ == "__main__":
    C = reduced()
    print("PASS carrier through cubic solvability, flux and both sideband couplings")
    stress(C)
    majorants()
    print("PASS 501 matrix squares, 4096 sector and period tests, 3 majorants to degree 64")
    reject(lambda: carrier(speed=Q(1,4)), "carrier residual")
    reject(lambda: carrier(harmonic=-H), "carrier residual")
    reject(lambda: reduced(drop_fast=True), "reduced coupling")
    reject(lambda: sideband(Q(2), {**C, (1,-1): H}), "matrix square")
    reject(lambda: sector(1, 1, 1, 1, 1, 0), "nonresonance")
    print("PASS 5 negative controls")
