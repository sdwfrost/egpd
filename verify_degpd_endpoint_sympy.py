#!/usr/bin/env python3
"""Symbolic checks (SymPy) of the bounded-tail DEGPD power-model formulas used by the
exact endpoint kernels and degpd_endpoint() (EXACT_ENDPOINT_BRIEF sections 1-3).

Run:  python verify_degpd_endpoint_sympy.py     (exit status 1 if a check fails)

Notation: continuous baseline GPD with scale sigma > 0 and shape xi < 0, endpoint
M = -sigma/xi, a = -1/xi (sigma = M/a); baseline survival S0(z) = (1 - z/M)^a on
0 <= z < M; model 1 (ddiscegpd(type = 1)): G(u) = u^kappa, F(z) = 1 - S0(z),
S(z) = 1 - F(z)^kappa; count Y = floor(Z), p(y) = S(y) - S(y + 1).
"""
import sys
import sympy as sp

z, M, a, k, y, s, xi, sig, x = sp.symbols("z M a kappa y s xi sigma x", positive=True)
fails = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


def is_zero(e):
    return sp.simplify(e) == 0


# 1. endpoint parameterisation: (1 + xi z/sigma)^(-1/xi) = (1 - z/M)^a, and the
#    log form L0 = -log1p(xi z/sigma)/xi = a [log(M - z) - log M]
S0_gpd = (1 + (-1 / a) * z / (M / a)) ** a          # xi = -1/a, sigma = M/a
check("S0 in endpoint parameters", is_zero(S0_gpd - (1 - z / M) ** a))
L0_signed = -sp.log(1 + (-1 / a) * z / (M / a)) / (-1 / a)
L0_end = a * (sp.log(M - z) - sp.log(M))
check("L0 = -log1p(xi z/sigma)/xi = a(log(M - z) - log M)",
      is_zero(sp.expand_log(L0_signed - L0_end, force=True).subs(z, M * x).simplify()))

# 2. the baseline survival ratio of a cell: S0(y + 1)/S0(y) = (1 - 1/(M - y))^a,
#    i.e. log ratio = a log1p(-1/(M - y)) (brief section 2; exact for kappa = 1)
ratio = ((1 - (y + 1) / M) / (1 - y / M)) ** a
check("S0(y+1)/S0(y) = (1 - 1/(M - y))^a",
      is_zero(sp.powsimp(sp.simplify(ratio - (1 - 1 / (M - y)) ** a), force=True)))

# 3. the model-1 cell: G(F(y+1)) - G(F(y)) = F(y+1)^kappa (1 - exp(-kappa w)),
#    w = log(F(y+1)/F(y)) (the representation used by ddiscegpd(type = 1) and the
#    native kernel; no difference of two rounded tail probabilities)
F0, F1 = sp.symbols("F0 F1", positive=True)
w = sp.log(F1 / F0)
check("model-1 cell = F(y+1)^kappa (1 - exp(-kappa w))",
      is_zero(sp.expand_power_base(sp.expand(F1 ** k * (1 - sp.exp(-k * w))) - (F1 ** k - F0 ** k),
                                   force=True).simplify()))
# model 2 (type 6) is a mixture of two such cells
pr, d = sp.symbols("prob delta", positive=True)
G6 = lambda u: pr * u ** k + (1 - pr) * u ** d
cell6 = pr * F1 ** k * (1 - sp.exp(-k * w)) + (1 - pr) * F1 ** d * (1 - sp.exp(-d * w))
check("type-6 cell is the mixture of two power cells",
      is_zero(sp.expand_power_base(sp.expand(cell6 - (G6(F1) - G6(F0))), force=True).simplify()))

# 4. near an interior support switch M -> k+ (k > 0 an integer count):
#    S(k) ~ kappa ((M - k)/k)^a, since 1 - G(1 - s) = 1 - (1 - s)^kappa ~ kappa s
e = sp.symbols("e", positive=True)               # e = M - k
kk = sp.symbols("k", positive=True)
# S0(k) = (e/(k + e))^a = ((M - k)/k)^a (k/M)^a; write s = S0(k):
#   S(k)/s = (1 - (1 - s)^kappa)/s -> kappa as s -> 0+, and (k/M)^a -> 1 as e -> 0+
lim1 = sp.limit((1 - (1 - s) ** k) / s, s, 0, "+")
lim2 = sp.limit((kk / (kk + e)) ** a, e, 0, "+")
check("S(k) / ((M - k)/k)^a -> kappa as M -> k+", is_zero(lim1 - k) and is_zero(lim2 - 1))

# 5. regularity at the switch, by the order of the leading term c e^a (brief table):
#    the r-th derivative of e^a at e -> 0+ is 0 for a > r, finite nonzero for a = r,
#    and infinite for a < r.
def deriv_limit(av, r):
    return sp.limit(sp.diff(e ** av, e, r), e, 0, "+")

tab = [(sp.Rational(1, 2), 1, sp.oo), (1, 1, 1), (sp.Rational(3, 2), 1, 0),
       (sp.Rational(3, 2), 2, sp.oo), (2, 2, 2), (sp.Rational(5, 2), 2, 0),
       (sp.Rational(7, 2), 4, sp.oo), (4, 4, 24), (sp.Rational(9, 2), 4, 0)]
check("one-sided derivatives of e^a at the switch follow the regularity table",
      all(deriv_limit(av, r) == want for av, r, want in tab))

# 6. the jump of the derivative of a row's log PMF in log M at its switch M = y + 1
#    (rows at y, a = 1): left of the switch log p = log S(y); right of it
#    log p = log(S(y) - S(y + 1)). With a = 1, S(y + 1) = 1 - ((y + 1)/M)^kappa, so
#    the right-minus-left jump is -kappa/S(y) (J = kappa/S(y) in degpd_endpoint()).
Sy = sp.symbols("S_y", positive=True)             # S(y), smooth through the switch
Sy1 = 1 - ((y + 1) / M) ** k                      # S(y + 1) for a = 1, M >= y + 1
dSy1_dlogM = sp.simplify(M * sp.diff(Sy1, M))     # derivative in log M
jump = sp.limit(-dSy1_dlogM / Sy, M, y + 1)       # d/dlogM log(Sy - Sy1) - d/dlogM log Sy at M = y+1
check("a = 1: jump of d log p / d log M at the switch = -kappa/S(y)", is_zero(jump + k / Sy))
# and for a > 1 the jump vanishes, for a < 1 it is infinite (from the e^a term)
Sy1a = lambda av: 1 - (1 - (1 - (y + 1) / M) ** av) ** k
for av, want in [(sp.Rational(3, 2), 0), (sp.Rational(1, 2), -sp.oo)]:
    yy, kv = 3, sp.Rational(7, 4)
    j = sp.limit(-M * sp.diff(Sy1a(av), M).subs({y: yy, k: kv}), M, yy + 1, "+")
    check(f"a = {av}: jump numerator d S(y+1)/d log M -> {want}", sp.simplify(j - want) == 0
          if want != -sp.oo else j == -sp.oo)

# 7. the signed-shape baseline log survival through xi = 0: -log1p(xi z/sigma)/xi has
#    the series -(z/sigma) sum_j (-xi z/sigma)^j/(j + 1), so it is analytic at xi = 0
#    with the exponential limit -z/sigma as log S0
xs = sp.symbols("xi")
ser = sp.series(-sp.log(1 + xs * z / sig) / xs, xs, 0, 5).removeO()
want = -sum((z / sig) * (-xs * z / sig) ** j / (j + 1) for j in range(5))
check("-log1p(xi z/sigma)/xi series through xi = 0", is_zero(sp.expand(ser - want)))

# 8. the endpoint of a common-endpoint fit: with M = m + gap the top count m has
#    log p = log S(m) = log(1 - (1 - (gap/M)^a)^kappa) for 0 < gap <= 1, and the
#    support ends at N = ceil(M) - 1 (also for an integer M): p(N + 1) = 0
mm, g = sp.symbols("m g", positive=True)
Mg = mm + g
SmN = 1 - (1 - ((Mg - mm) / Mg) ** a) ** k        # S(m) with M = m + g
check("S(m) in the gap coordinate", is_zero(sp.simplify(SmN - (1 - (1 - (g / Mg) ** a) ** k))))
check("an integer endpoint M = m + 1 leaves S(m + 1) = 0",
      sp.simplify((1 - (1 - (1 - (mm + 1) / (mm + 1)) ** a) ** k)) == 0)

if fails:
    print(f"{len(fails)} check(s) failed")
    sys.exit(1)
print("all checks passed")
