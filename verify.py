#!/usr/bin/env python3
"""Outward-rounded certificates for the radial inequalities in PROOF.md.
Run with Python 3 and python-flint. No network or input data needed.
"""

from functools import lru_cache
from math import factorial

try:
    from flint import arb as R, arb_poly as Poly, ctx
except ModuleNotFoundError:
    # In a multi-interpreter workspace, allow the installed Python 3.13
    # distribution to run this script with its own python-flint.
    import os, shutil, sys

    alt = shutil.which("python3.13")
    if __name__ == "__main__" and alt and not os.path.samefile(alt, sys.executable):
        os.execv(alt, [alt, "-B", os.path.abspath(__file__)])
    raise
ctx.prec = 160
ZERO = R(0)
ONE = R(1)
ERR = R(0, R(2) ** -95)


def require(cond, *info):
    if not cond:
        raise ArithmeticError(info)


def sq(t):
    return t * t


def span(a, b):
    return R(a).union(R(b))


def series_budget():
    """Check the two geometric tail bounds used in section 6.2."""

    def bound(n):
        # (m+1)*35^m/(m!)^2 has successive ratio <= 70/(n+1)^2 at m>=n.
        first = R((n + 1) * 35**n) / factorial(n) ** 2
        ratio = R(70) / (n + 1) ** 2
        require(ratio < 1)
        return first / (1 - ratio)

    eps = R(2) ** -95
    require(bound(81) < eps)
    tail = 2**18 * R(35).exp() * bound(65)
    require(tail < R(2) ** -185)
    # Weighted l1 norm after forming F^2-(1-x)H^2. Shifts decrease this norm.
    require(4 * tail * (2 * 2**20 + tail) < eps)


def parameters(d):
    # exterior scale, exterior logarithmic derivative, mixing decay,
    # height*S, two asymptotes times (d-1), widths, slope, budget*(d-1).
    if d == 2:
        row = "2 5.25 .7 4.2 .6 .8 .26 .25 0 .8"
    elif d == 3:
        row = "2 5.6 .8 3.8 1.4 1.4 .24 .24 0 1.4"
    elif d <= 5:
        row = "2.5 6.7 1.2 3.8 1.4 1.4 .15 .15 0 1.4"
    elif d <= 8:
        row = "3 7.9 1.2 3.2 1.4 1.4 .12 .12 0 1.4"
    elif d <= 10:
        row = "3.5 9.1 1.2 3.2 1.4 1.4 .12 .12 0 1.4"
    elif d <= 13:
        row = "4 10.4 1.2 3.06 2.25 .65 .1 .14 -.4 2.4"
    else:
        row = "4.05 10.6 .8 3.015 2.84 .35 .062 .138 -.68 2.83"
    return tuple(map(R, row.split()))


# Bounds for the normalized Bessel series in the variable x=1-r^2.
def series(order, lam):
    # _0F_1(order+1;-lam/4) and its derivative in x at x=0
    z = val = ONE
    der = ZERO
    for n in range(1, 81):
        z = -z * lam / (4 * n * (order + n))
        val += z
        der -= n * z
    return val + ERR, der + ERR


@lru_cache(None)
def root_and_profile(k):
    nu = R(k) / 2
    a = R((5, 9, 14, 20, 26, 33, 40, 48, 57, 66, 76, 87, 98, 110, 122)[k])
    b = a + 1
    require(series(nu, a)[0] > 0 and series(nu, b)[0] < 0)
    for _ in range(80):
        mid = (a + b) / 2
        v = series(nu, mid)[0]
        if v > 0:
            a = mid
        elif v < 0:
            b = mid
        else:
            raise ArithmeticError("unresolved root bracket")
    lam = span(a, b)
    require(lam < 140 and series(nu, lam)[1] > R(2) ** -18)
    # X=x*F, X'(0)=1. See the coefficient and remainder bounds in PROOF.md.
    c = [ONE, (1 + nu) / 2]
    for n in range(2, 64):
        c.append((n * (n + nu) * c[-1] - lam * c[-2] / 4) / (n * (n + 1)))
    require(sum((j + 1) * u.abs_upper() for j, u in enumerate(c)) < 2**20)
    require(1 + sum(u.min(ZERO) for u in c[1:]) > R("0.99"))
    return lam, Poly(c)


def exprel(x):
    # (exp(x)-1)/x increases on R, with the value 1 at 0.
    def endpoint(z):
        return ONE if z == 0 else z.expm1() / z

    return span(endpoint(x.lower()), endpoint(x.upper()))


class Data:
    def __init__(self, d):
        self.d = d
        self.l = d - 1
        self.nu = R(d - 2) / 2
        self.A, self.F = root_and_profile(d - 2)
        B, self.H = root_and_profile(d)
        self.D = B - self.A
        self.S = self.D - self.l
        require(self.S > 0)
        self.alpha = self.S / 3
        self.U = (self.F * self.F - Poly([1, -1]) * self.H * self.H).right_shift(2)
        self.F1 = self.F.right_shift(1)
        self.H1 = self.H.right_shift(1)
        self.U1 = self.U.right_shift(1)
        self.U0 = self.S / 12
        require((self.U[0] - self.U0).contains(0))
        self.Up = self.U.derivative()
        self.Fp = self.F.derivative()
        self.Hp = self.H.derivative()
        self.b, self.c, self.a, M, yl, yr, wl, wr, self.m, cc = parameters(d)
        self.yl, self.yr, self.c0 = yl / self.l, yr / self.l, cc / self.l
        self.kl, self.kr = 1 / wl**2, 1 / wr**2
        self.y0 = M / self.S
        self.K = (3 / M).sqrt()
        require(self.K < 1)

    def weight(self, s, left, tail=False):
        k, u = (self.kl, self.yl) if left else (self.kr, self.yr)
        m, q = self.m, ZERO
        if self.d == 14:
            m, q = (self.m, ONE) if left else (R("-.56"), R("1.3"))
        if tail:
            # s is the finite endpoint. Enclose s^j exp(-k s^2) for j=0,1,2,3.
            require(k * s * s > 2)
            e = (-k * s * s).exp()
            e0, e1, e2, e3 = (span(0, e * s**j) for j in range(4))
            return (
                u + (self.y0 - u) * e0 + m * e1 + q * e2,
                m * e0 + 2 * q * e1 - 2 * k * ((self.y0 - u) * e1 + m * e2 + q * e3),
                None,
            )
        e = (-k * s * s).exp()
        w = self.y0 - u + s * (m + q * s)
        y = u + w * e
        dy = (m + 2 * q * s - 2 * k * s * w) * e
        diff = (m + q * s) * e - (self.y0 - u) * k * s * exprel(-k * s * s)
        return y, dy, diff  # last entry is (y-y0)/s

    def inner(self, s, tail=False):
        z = (2 * s).exp()
        if tail:
            z = span(0, z)
        x = 1 - z
        F, H, U = self.F(x) + ERR, self.H(x) + ERR, self.U(x) + ERR
        Up = self.Up(x) + ERR
        require(F > 0 and H > 0 and U > 0, "profile", s, F, H, U)
        W = z * (H / F) ** 2
        p = x * x * U / F**2
        G = H / F - 2 * z * ((self.Hp(x) + ERR) * F - (self.Fp(x) + ERR) * H) / F**2
        gd2 = z * G * G
        Wd = 2 * z * (H / F) * G
        y, dy, ys = self.weight(s, True, tail)
        t = p + y
        require(t > 0, "inner t", s, t)
        E = (-self.a * s * s).exp()
        J = -self.K * E
        Jd = -2 * self.a * s * J
        if tail:
            require(2 * self.a * s * s > 1)
            J, Jd = span(J, 0), span(Jd, 0)
        f0 = -self.nu + z * Up / U
        if tail or s < R("-.12"):
            C = 2 * W / (p * t).sqrt() + J * (4 * z / x + f0) - Jd
        else:
            # Divided differences at x=0. N=F^2 U t/(U0*y0), N(0)=1.
            nx = (
                x * U**2
                + F**2 * U * (-ys / (2 * exprel(2 * s)))
                + self.y0 * ((self.F1(x) + ERR) * (F + 1) * U + (self.U1(x) + ERR))
            ) / (self.U0 * self.y0)
            rootN = F * (U * t / (self.U0 * self.y0)).sqrt()
            hx = ((self.H1(x) + ERR) * (H + 1) - nx / (rootN + 1)) / rootN
            epart = -self.a * s * exprel(-self.a * s * s) / (2 * exprel(2 * s))
            C = 4 * z * self.K * (hx + epart) + J * f0 - Jd
        if tail and self.d == 2:
            # |y'/r| is bounded here by evaluating the absolute
            # Gaussian derivative at -4 (the linear slope vanishes).
            require(self.m == 0 and s == -4 and self.kl > 1)
            dyr = (
                2
                * self.kl
                * abs(s)
                * abs(self.y0 - self.yl)
                * (-self.kl * s * s - s).exp()
            )
            dd = dyr + 2 * s.exp() * abs(H / F * G)
            require(
                100
                - 2500 * z
                - self.A
                - (self.l * (H / F) ** 2 + G * G) / t
                - self.A * sq(y - self.c0) / (4 * (1 + self.c0) * t)
                - sq(dd / (2 * t))
                > 0
            )
        return self.finish(z, W, gd2, t, dy - Wd, y, J, C)

    def outer(self, s, tail=False):
        z = (2 * s).exp()
        t, td, ys = self.weight(s, False, tail)
        require(t > 0, "outer t", s, t)
        b, c, al = self.b, self.c, self.alpha
        h = 1 + b * s
        if tail:
            w = span(0, 1 / s)
            p = al / (w + b) ** 2
            # Normalized axial remainder divided by exp(2s).
            ax = (
                self.D / p
                - self.A * (1 + p / 4)
                + span(0, 1 / z)
                * (
                    self.nu**2
                    - self.l / p
                    - 2 * w * w
                    - w**4 / (w + b) ** 2
                    - 4 * c * w
                    - c * c
                )
            )
            C = 2 * (w + b) / (al * t).sqrt() - self.K * (2 * w + c)
        else:
            p = al * (s / h) ** 2
            # s*(A_ext + f' - f^2), with the removable singularity removed.
            ax = (
                2 * self.D * exprel(2 * s) * h * h / al
                + (2 * b + b * b * s) * (3 + 1 / h**2)
                - 4 * c
            )
            ax -= s * (self.A * z * (1 + p / 4) - self.nu**2 + c * c)
            v = (t / self.y0).sqrt()
            C = self.K * (2 * (b - ys / (self.y0 * (v + 1))) / v - c)
        require(ax > 0, "outer axis", s, ax)
        if tail:
            # Keep the most unfavorable coefficient of exp(2s).
            require((self.D - self.A * (t + sq(t - self.c0) / (4 * (1 + self.c0)))) > 0)
        return self.finish(z, ONE, ZERO, t, td, t, self.K, C)

    def finish(self, z, W, gd2, t, td, y, J, C):
        R0 = self.nu**2 + z * (
            (self.D * W - self.A * sq(y - self.c0) / (4 * (1 + self.c0))) / t - self.A
        )
        R0 -= (self.l * W + gd2) / t + sq(td / (2 * t))
        ratio = W / t
        R1 = R0 + self.l - 2 * ratio
        slack = (ratio - self.nu - 2).max(ZERO)
        R2 = R0 + 4 * (self.nu + 1) - 4 * ratio - slack * slack
        Q = 1 - J * J
        Bp = R0 + 4 * self.nu * ratio + self.l * Q
        require(Q > 0, "mixing", J)
        return R0, R1, Bp, J, C, Q, R2


def advance(h, step, L, D=ZERO, Q=ONE, far=False):
    """One affine Riccati segment. Only the last checked inequality is used."""
    # Need h' >= L + (h+D)^2/Q. Over a segment the RHS is convex.
    if far and Q < R(".1") and L < -1:
        # A jump upwards is allowed. Keep a uniform reserve inside the
        # interval of constant admissible barriers for a stiff equation.
        j = (-D - (-L * Q).sqrt() / 2).upper()
        if j >= h and L + sq(j + D) / Q <= 0:
            return j
    a = (L + sq(h + D) / Q).upper()
    slope = a
    for _ in range(30):
        end = (h + step * slope).upper()
        if abs(end) > 1000:
            break
        b = (L + sq(end + D) / Q).upper()
        # The exact affine function joins the two dyadic endpoints.
        if (end - h) / step >= a and (end - h) / step >= b:
            return end
        slope = a.max(b).upper() + R(2) ** -38
    raise ArithmeticError("Riccati enclosure", h, step, L, D, Q)


def tail(obj, left):
    row = obj.inner(R(-4), True) if left else obj.outer(R(4), True)
    v0, v1, B, J, C, Q, v2 = row
    require(v1 > 0 and v2 > 0 and B - C * C / Q > 0, "tail", left, row)
    if left and obj.d == 2:
        return [(50 * R(-8).exp()).upper(), ZERO, ZERO, ZERO]
    require(v0 > 0, "radial tail", left, v0)
    return [ZERO] * 4


def check(d, detail=False, div=1024):
    obj = Data(d)
    cut = R(-1) / 4
    left = tail(obj, True)
    right = tail(obj, False)
    n = 0

    def mesh(sign):
        pieces = (
            [(-4, -1, 2048), (-1, -0.5, 8192), (-0.5, 0, div)]
            if sign == 1
            else [(1, 4, 2048), (0.5, 1, 8192), (0, 0.5, div), (-0.25, 0, div)]
        )
        for x, y, nmax in pieces:
            N = min(div, nmax)
            ids = range(int(x * N), int(y * N))
            for i in ids if sign == 1 else reversed(ids):
                yield i, R(i) / N, R(i + 1) / N

    for sign in (1, -1):
        H = left if sign == 1 else right
        for i, a, b in mesh(sign):
            try:
                v0, v1, B, J, C, Q, v2 = (
                    obj.inner(span(a, b)) if i < 0 else obj.outer(span(a, b))
                )
                if (sign == 1 and b <= cut) or sign == -1:
                    if abs(a) < 1.25 or not (H[0] == 0 and v0 > 0):
                        H[0] = advance(H[0], b - a, -v0)
                if sign == 1 or i >= 0:
                    if abs(a) < 1.25 or not (H[1] == 0 and v1 > 0):
                        H[1] = advance(H[1], b - a, -v1)
                    if abs(a) < 1.25 or not (H[3] == 0 and v2 > 0):
                        H[3] = advance(H[3], b - a, -v2)
                    if abs(a) < 1.25 or not (H[2] == 0 and B - C * C / Q > 0):
                        H[2] = advance(
                            H[2], b - a, C * C - B, sign * J * C, Q, abs(a) > R(".5")
                        )
                n += 1
            except ArithmeticError as e:
                raise ArithmeticError(d, i, float(a), list(map(float, H)), e)
            if detail and i % (div // 8) == 0:
                print(d, float(a), [float(w) for w in H])
    M, N, O = (left[i] + right[i] for i in (1, 2, 3))
    print(
        d,
        "cells",
        n,
        "radial",
        float(left[0]),
        float(right[0]),
        "join",
        float(M),
        float(N),
        float(O),
        flush=True,
    )
    require(
        M < 0 and N < 0 and O < 0,
        "seam",
        d,
        list(map(float, left)),
        list(map(float, right)),
    )


@lru_cache(None)
def bessel_zero(k):
    # For orders k/2 >= 7.5, the first positive zero exceeds nu-1
    # and consecutive zeros are at least pi apart (OBSTRUCTION.md).
    n = R(k) / 2
    a = n - 1
    require(a.bessel_j(n) > 0)
    for _ in range(40):
        b = a + 1
        s = b.bessel_j(n)
        if s < 0:
            break
        require(s > 0)
        a = b
    else:
        raise ArithmeticError("no bracket", k)
    for _ in range(60):
        x = (a + b) / 2
        s = x.bessel_j(n)
        if s < 0:
            b = x
        else:
            require(s > 0)
            a = x
    return span(a, b) ** 2


def exterior17(A, D):
    # Compare up to the first zero with the full integral on [0,11/50].
    N = R(72)
    h = R(11) / 50
    require(A + 4 * N < 24**2 and D > 18)
    co = [ONE, R(2)]
    for n in range(79):
        term = (N - A - n * (n - 1)) * co[n] - 2 * n * (n + 1) * co[n + 1]
        if n >= 1:
            term -= 2 * A * co[n - 1]
        if n >= 2:
            term -= A * co[n - 2]
        co.append(term / ((n + 1) * (n + 2)))
    P = Poly(co)
    error = R(12).exp() * (2 * h) ** 81 / (1 - 2 * h)
    require(P(h) + error < 0, "zero not captured")
    I = ZERO
    for i in range(4096):
        x = span(i, i + 1) * h / 4096
        I += (D - 18 / (1 + x) ** 2) * sq(P(x) + R(0, error.upper()))
    return h * I / 4096


def obstruction():
    pi = R.pi()
    worst = R(-1000)
    for d in range(17, 130):
        n = R(d - 2) / 2
        A = bessel_zero(d - 2)
        D = bessel_zero(d) - A
        S = D - (d - 1)
        require(S > 2)
        if d == 17:
            sigma = R(10)
            I = exterior17(A, D)
        else:
            sigma = n + ONE / 2
            k = (A - (n + 1) ** 2 + ONE / 4).sqrt()
            I = (S - 2) * pi / (4 * k) + (d + 1) * (pi**2 - 4) / (8 * k * k)
        upper = 1 + I - 3 * sigma / S
        require(upper < 0, "obstruction failed", d, upper)
        worst = worst.max(upper)
    print(
        "obstruction for d=17..129, maximum upper estimate",
        float(worst.upper()),
        flush=True,
    )


if __name__ == "__main__":
    series_budget()
    for d in range(2, 15):
        check(d, div={13: 16384, 14: 65536}.get(d, 4096))
    obstruction()
    print("PASS: radial certificates d=2..14 and obstruction inequalities d=17..129")
