# kummer_check.py -- checks logM_kummer (exact Python copy of the Julia MLE function) against mpmath, 40 digits.
# Usage: python kummer_check.py [number of points, default 600]   (needs numpy and mpmath; up to about 1 s per point)
# The check described in Methods used 3600 points:  python kummer_check.py 3600
import math, sys, time
import numpy as np, mpmath as mp
mp.mp.dps = 40
lg = math.lgamma

def logM(a, b, x, maxiter=10_000_000, tol=1e-17):
    if x <= 0: return 0.0
    c = x - b + 1.0
    disc = c*c + 4.0*(a - 1.0)*x
    ks = 0 if disc < 0 else max(0, math.floor((c + math.sqrt(disc))/2))
    lp = lg(a+ks) - lg(a) + ks*math.log(x) - lg(b+ks) + lg(b) - lg(ks+1.0)
    s = 1.0; t = 1.0; k = ks; n = 0
    while n < maxiter:
        t *= (a+k)*x/((b+k)*(k+1)); k += 1; n += 1; s += t
        if t < tol*s: break
    t = 1.0; k = ks
    while k > 0 and n < maxiter:
        t *= (b+k-1)*k/((a+k-1)*x); k -= 1; n += 1; s += t
        if t < tol*s: break
    return lp + math.log(s)

def ref(a, b, x):
    return float(mp.log(mp.hyp1f1(a, b, x, maxterms=10**7)))

rng = np.random.default_rng(0)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 600
worst = (0, None); worst_abs = (0, None); t0 = time.time()
for i in range(N):
    a  = math.exp(rng.uniform(math.log(5e-4), math.log(2e3)))
    ba = math.exp(rng.uniform(math.log(1e-3), math.log(1e5)))
    x  = math.exp(rng.uniform(math.log(1e-3), math.log(1e6)))
    if i < 60: x = math.exp(rng.uniform(math.log(1e5), math.log(1e6)))   # extra points at the top
    b = a + ba
    r = ref(a, b, x); g = logM(a, b, x)
    rel = abs(g - r) / max(abs(r), 1e-300)
    ab = abs(g - r)                       # = relative error of M itself
    if ab > worst_abs[0]: worst_abs = (ab, (a, b, x))
    if abs(r) > 1e-3 and rel > worst[0]: worst = (rel, (a, b, x, r, g))
print(f"{N} points (relative error where |log M| > 1e-3), a in [5e-4,2e3], b-a in [1e-3,1e5], x in [1e-3,1e6]: "
      f"max relative error {worst[0]:.2e} at a={worst[1][0]:.3g}, b={worst[1][1]:.3g}, x={worst[1][2]:.3g}  "
      f"({time.time()-t0:.0f} s)")
print(f"max absolute error of log M (= relative error of M): {worst_abs[0]:.2e} at a={worst_abs[1][0]:.3g}, "
      f"b={worst_abs[1][1]:.3g}, x={worst_abs[1][2]:.3g}")
