"""Two-sided Student-t critical value, in pure Python.

The notebook had these as literal lookup tables keyed by sample size:

    T_CRIT = {7: 2.3646, 6: 2.4469}[len(FIT) - 1]
    _t = {6: 2.5706, 7: 2.4469, 8: 2.3646}[len(pool)]

which is fine until the fitted set changes size, and then it is a KeyError
rather than a wrong number -- the one merciful failure mode. Adding PFPeS
took the set to nine and every prediction interval in the document stopped.

scipy is not available in this environment, so t_crit() inverts the exact
Student-t CDF by bisection. The CDF uses the regularised incomplete beta
function evaluated with Lentz's continued fraction, so it is accurate to
machine precision rather than interpolated from a table.

Verified against the literal values it replaces; see self-test at the foot.
"""
import math


def _betacf(a, b, x, itmax=300, eps=3e-16, fpmin=1e-300):
    """Continued fraction for the incomplete beta function (Lentz)."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betainc(a, b, x):
    """Regularised incomplete beta I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lead = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                    + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return lead * _betacf(a, b, x) / a
    return 1.0 - lead * _betacf(b, a, 1.0 - x) / b


def t_cdf(t, df):
    """P(T <= t) for Student's t with df degrees of freedom."""
    x = df / (df + t * t)
    p = 0.5 * betainc(0.5 * df, 0.5, x)
    return 1.0 - p if t > 0 else p


def t_crit(df, conf=0.95):
    """Two-sided critical value: t such that P(-t < T < t) = conf.

    df must be >= 1. Bisection on the exact CDF, 200 iterations, which
    converges well past double precision on any df this project uses.
    """
    if df < 1:
        raise ValueError("df must be >= 1, got %r" % (df,))
    target = 0.5 * (1.0 + conf)
    lo, hi = 0.0, 1e4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if t_cdf(mid, df) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


if __name__ == "__main__":
    # the literals this replaces, from standard tables, t(0.975, df)
    KNOWN = {1: 12.7062, 2: 4.3027, 3: 3.1824, 4: 2.7764, 5: 2.5706,
             6: 2.4469, 7: 2.3646, 8: 2.3060, 9: 2.2622, 10: 2.2281,
             20: 2.0860, 30: 2.0423, 100: 1.9840}
    bad = 0
    for df, want in sorted(KNOWN.items()):
        got = t_crit(df)
        ok = abs(got - want) < 5e-5
        bad += not ok
        print("  t(0.975, %3d) = %.6f   table %.4f   %s"
              % (df, got, want, "ok" if ok else "MISMATCH"))
    print("normal limit t(0.975, 1e7) = %.4f (should approach 1.9600)"
          % t_crit(10 ** 7))
    raise SystemExit(bad)
