## Reference values for tests/testthat/test-edw-kies.R (EDW and known-endpoint Kies).
## Python with mpmath, run in a local virtual environment; not a package or test dependency:
##   python3 -m venv .venv && .venv/bin/pip install mpmath
##   .venv/bin/python data-raw/edw_kies_reference.py appendix
##   .venv/bin/python data-raw/edw_kies_reference.py derivs > tests/testthat/fixtures/edw_kies_derivs.csv
##   .venv/bin/python data-raw/edw_kies_reference.py stress > tests/testthat/fixtures/edw_kies_stress.csv
## Generated with mpmath 1.4.1. Parameters are the binary (double) inputs R passes.
import sys

def appendix():
    import mpmath as mp
    
    # y, scale, b, alpha, endpoint (None means EDW)
    cases = [
        (0, "2", "1", "1", None),
        (3, "2", "1", "1", None),
        (0, "0.05", "2", "3", None),
        (1, "0.05", "2", "3", None),
        (4, "3.2", "0.7", "2.1", None),
        (10, "10", "50", "1", None),
        (11, "10", "50", "1", None),
        (40, "1", "2", "2", None),
        (0, "1e8", "7", "3", None),
        (0, "4", "2", "1.2", "1"),
        (3, "6", "1.5", "0.9", "10"),
        (8, "6", "1.5", "0.9", "10"),
        (9, "6", "1.5", "0.9", "10"),
        (10, "6", "1.5", "0.9", "10"),
        (9, "6", "1.5", "0.9", "9.75"),
        (9, "6", "1.5", "0.9", "10.0001"),
        (7, "10", "2", "2", "8"),
    ]
    
    def cdf(z, s, b, a, M):
        if z <= 0:
            return mp.mpf(0)
        if z >= M:
            return mp.mpf(1)
        h = (z / (s * (1 - z/M)))**b
        return (-mp.expm1(-h))**(a/b)
    
    def oracle(row, digits, binary=False):
        with mp.workdps(digits):
            y, s, b, a, M = row
            if binary:
                args = [mp.mpf(float(v)) for v in (s, b, a)] + [mp.inf if M is None else mp.mpf(float(M))]
            else:
                args = [mp.mpf(v) for v in (s, b, a)] + [mp.inf if M is None else mp.mpf(M)]
            lo, hi = cdf(y, *args), cdf(y+1, *args)
            if y < args[-1] and hi <= lo:
                raise ArithmeticError("increase precision")
            if hi - lo == 0: return "-inf"
            return mp.nstr(mp.log(hi-lo), 17)
    
    for row in cases:
        ans = oracle(row, 1000)
        assert ans == oracle(row, 1600)
        print(*row, ans, oracle(row, 1000, True))

def derivs():
    # High-precision derivatives of the EDW/Kies count log mass in the link predictors
    # (u, v, h) = (log scale, log b, log alpha), by mpmath numerical differentiation of the
    # direct CDF difference log(F(y+1) - F(y)) at 150 significant digits.
    import mpmath as mp, sys
    mp.mp.dps = 150
    cases = [  # y, s, b, alpha, M ("inf" = EDW)
        (3, "2.5", "1.7", "0.8", "inf"),
        (0, "2.5", "1.7", "0.8", "inf"),
        (12, "2.5", "1.7", "0.8", "inf"),
        (25, "3", "2.2", "1.4", "inf"),
        (2, "50", "3", "2", "inf"),
        (6, "4", "0.6", "3.5", "inf"),
        (4, "6", "1.5", "0.9", "10"),
        (9, "6", "1.5", "0.9", "9.75"),
        (8, "6", "1.2", "0.9", "9.75"),
        (3, "3", "0.7", "1.4", "9.3"),
        (9, "6", "1.5", "0.9", "10"),
        (0, "6", "1.5", "0.9", "10"),
    ]
    def cdf(z, s, b, a, M):
        if z <= 0: return mp.mpf(0)
        if z >= M: return mp.mpf(1)
        h = (z / (s * (1 - z/M)))**b
        return (-mp.expm1(-h))**(a/b)
    def logp(y, u, v, h, M):
        s, b, a = mp.exp(u), mp.exp(v), mp.exp(h)
        return mp.log(cdf(y+1, s, b, a, M) - cdf(y, s, b, a, M))
    idx = []
    for d in range(1, 5):
        for a in range(d, -1, -1):
            for b in range(d - a, -1, -1):
                idx.append((a, b, d - a - b))
    print(",".join(["y","s","b","alpha","M","lp"] + ["d%d%d%d" % t for t in idx]))
    for (y, s, b, a, M) in cases:
        sb = [mp.mpf(float(x)) for x in (s, b, a)]   # the binary inputs R will pass
        Mv = mp.inf if M == "inf" else mp.mpf(float(M))
        u0, v0, h0 = [mp.log(x) for x in sb]
        f = lambda u, v, h: logp(y, u, v, h, Mv)
        out = [mp.nstr(f(u0, v0, h0), 17)]
        for t in idx:
            out.append(mp.nstr(mp.diff(f, (u0, v0, h0), t), 17))
        print(",".join([str(y), s, b, a, M] + out)); sys.stdout.flush()

def stress():
    # Seeded stress grid (spec Appendix A spot check, random.Random(712)), reference log masses
    # by direct arbitrary-precision tails of the binary inputs: the lower-tail CDF difference when
    # F(y) < 1/2, else the upper-tail survival difference S(y) - S(y+1) with
    # log S(z) = log(-expm1(kappa*log1p(-exp(-H)))).
    import random, mpmath as mp
    mp.mp.dps = 80
    rng = random.Random(712)
    def H(z, s, b, M):
        return (z / (s * (1 - z / M)))**b if M != mp.inf else (z / s)**b
    def lF(z, s, b, a, M):
        if z <= 0: return mp.ninf
        if z >= M: return mp.mpf(0)
        return (a / b) * mp.log(-mp.expm1(-H(z, s, b, M)))
    def S(z, s, b, a, M):
        if z <= 0: return mp.mpf(1)
        if z >= M: return mp.mpf(0)
        return -mp.expm1((a / b) * mp.log1p(-mp.exp(-H(z, s, b, M))))
    print("y,s,b,alpha,M,lp")
    for i in range(300):
        y = rng.randrange(101)
        Mc = rng.choice([None, y + 0.5, y + 1, y + 1.001, y + 0.25 + rng.random() * 250])
        ls, lb, la = rng.uniform(-1, 2.5), rng.uniform(-0.55, 1.25), rng.uniform(-1.5, 1.5)
        s, b, a = float(10**ls), float(10**lb), float(10**la)
        M = float(Mc) if Mc is not None else None
        sm, bm, am = mp.mpf(s), mp.mpf(b), mp.mpf(a)
        Mm = mp.inf if M is None else mp.mpf(M)
        if mp.exp(lF(y, sm, bm, am, Mm)) < 0.5:
            p = mp.exp(lF(y + 1, sm, bm, am, Mm)) - mp.exp(lF(y, sm, bm, am, Mm))
        else:
            p = S(y, sm, bm, am, Mm) - S(y + 1, sm, bm, am, Mm)
        with mp.workdps(200):
            # confirm at higher precision
            if mp.exp(lF(y, sm, bm, am, Mm)) < 0.5:
                p2 = mp.exp(lF(y + 1, sm, bm, am, Mm)) - mp.exp(lF(y, sm, bm, am, Mm))
            else:
                p2 = S(y, sm, bm, am, Mm) - S(y + 1, sm, bm, am, Mm)
        assert p > 0 and abs(mp.log(p) - mp.log(p2)) <= mp.mpf(10)**-30 * max(1, abs(mp.log(p2))), (y, s, b, a, M)
        print("%d,%s,%s,%s,%s,%s" % (y, repr(s), repr(b), repr(a), "Inf" if M is None else repr(M), mp.nstr(mp.log(p2), 17)))

if __name__ == "__main__":
    {"appendix": appendix, "derivs": derivs, "stress": stress}[sys.argv[1]]()
