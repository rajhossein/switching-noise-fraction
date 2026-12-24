"""
Independent reference simulator for Fig 1 (numba, float64 throughout).

Models
  cyclic:        G1 -> ... -> G_{N-1} -> G_N -> G1, inactive steps of equal mean
                 Toff/(N-1), mRNA made at rate rho in G_N, degraded at rate d.
                 Sampled on a grid of spacing dt = T_M after burn-in.
  deterministic: promoter ON for exactly Ton, OFF for exactly Toff; synthesis and
                 degradation stochastic. Exact time-weighted moments over a whole
                 number of cycles (no grid, no interpolation).

For every trajectory we store (weight, sum x, sum x^2): number of grid samples for
the cyclic model, elapsed time for the deterministic one. Pooled moments and their
delete-one jackknife standard errors are computed from these sums.

Usage: python fig1_reference.py [ntraj]   -> fig1_reference.npz
"""
import sys, time
import numpy as np
from numba import njit, prange

RHO, D = 100.0, 1.0
ALPHAS = (0.1, 1.0, 10.0)
BETAS = np.logspace(-4, 2.7, 40)        # same grid as the original scripts
NS = (2, 3, 10)


def run_length(T):
    """t_max = max(1000 T, 2000 T_M) rounded up to whole cycles; burn-in 100 cycles."""
    ncyc = int(np.ceil(max(1000.0 * T, 2000.0 / D) / T))
    return ncyc * T, 100 * T


@njit(cache=True)
def cyclic_traj(N, Ton, Toff, rho, d, tmax, tburn, dt, seed, M0):
    np.random.seed(seed)
    k_off = 1.0 / Ton
    k_step = (N - 1) / Toff
    s = N - 1                     # start active
    M = M0
    t = 0.0
    tnext = tburn                 # next grid time
    n = 0.0; s1 = 0.0; s2 = 0.0
    while True:
        on = s == N - 1
        a_sw = k_off if on else k_step
        a_b = rho if on else 0.0
        a_d = d * M
        a0 = a_sw + a_b + a_d
        tau = -np.log(np.random.random()) / a0
        tn = t + tau
        # record grid samples in [t, tn): state is constant there
        while tnext < tn and tnext <= tmax:
            n += 1.0; s1 += M; s2 += M * M
            tnext += dt
        if tnext > tmax:
            break
        t = tn
        r = np.random.random() * a0
        if r < a_sw:
            s = (s + 1) % N
        elif r < a_sw + a_b:
            M += 1
        else:
            M -= 1
    return n, s1, s2


@njit(cache=True)
def det_traj(Ton, Toff, rho, d, tmax, tburn, seed, M0):
    np.random.seed(seed)
    on = True
    t = 0.0
    tsw = Ton
    M = M0
    w = 0.0; s1 = 0.0; s2 = 0.0
    while t < tmax:
        a_b = rho if on else 0.0
        a0 = a_b + d * M
        tn = np.inf if a0 == 0.0 else t - np.log(np.random.random()) / a0
        tend = min(tn, tsw, tmax)
        # accumulate exact time-weighted moments of the piecewise-constant path
        lo = max(t, tburn)
        if tend > lo:
            dtw = tend - lo
            w += dtw; s1 += M * dtw; s2 += M * M * dtw
        if tend == tmax:
            break
        if tsw <= tn:                # switch comes first (exact: waiting times memoryless)
            t = tsw
            on = not on
            tsw += Ton if on else Toff
        else:
            t = tn
            if np.random.random() * a0 < a_b:
                M += 1
            else:
                M -= 1
    return w, s1, s2


@njit(parallel=True, cache=True)
def batch(kind, N, Ton, Toff, rho, d, tmax, tburn, ntraj, seed0, M0):
    out = np.zeros((ntraj, 3))
    for i in prange(ntraj):
        if kind == 0:
            r = cyclic_traj(N, Ton, Toff, rho, d, tmax, tburn, 1.0 / d, seed0 + i, M0)
        else:
            r = det_traj(Ton, Toff, rho, d, tmax, tburn, seed0 + i, M0)
        out[i, 0] = r[0]; out[i, 1] = r[1]; out[i, 2] = r[2]
    return out


def pooled(S):
    w, a, b = S[..., 0], S[..., 1], S[..., 2]
    m = a / w
    return m, b / w - m * m


def jackknife(S):
    """Pooled mean/variance and delete-one jackknife SEs over trajectories."""
    tot = S.sum(0)
    m, v = pooled(tot)
    loo = tot[None, :] - S
    mj, vj = pooled(loo)
    n = len(S)
    se = lambda x: np.sqrt((n - 1) / n * np.sum((x - x.mean()) ** 2))
    return m, v, se(mj), se(vj)


if __name__ == "__main__":
    ntraj = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    shape = (len(ALPHAS), len(BETAS))
    res = {f"{q}_{k}": np.zeros(shape) for k in ["N2", "N3", "N10", "D"]
           for q in ("mu", "var", "se_mu", "se_var")}
    seed = 1
    t0 = time.time()
    for ia, a in enumerate(ALPHAS):
        for ib, b in enumerate(BETAS):
            T = a + b
            tmax, tburn = run_length(T)
            M0 = int(round(RHO * a / T))
            for key, kind, N in [("N2", 0, 2), ("N3", 0, 3), ("N10", 0, 10), ("D", 1, 2)]:
                S = batch(kind, N, a, b, RHO, D, tmax, tburn, ntraj, seed, M0)
                seed += ntraj
                m, v, sm, sv = jackknife(S)
                res[f"mu_{key}"][ia, ib] = m; res[f"var_{key}"][ia, ib] = v
                res[f"se_mu_{key}"][ia, ib] = sm; res[f"se_var_{key}"][ia, ib] = sv
        print(f"alpha={a} done [{time.time()-t0:.0f}s]", flush=True)
    np.savez("fig1_reference.npz", alphas=ALPHAS, betas=BETAS, gamma=RHO / D, ntraj=ntraj, **res)
