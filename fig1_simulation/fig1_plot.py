"""Fig 1 with +-2 Monte Carlo SE error bars, and the numbers for the Methods todos.

python fig1_plot.py fig1_reference.npz        (reference simulator output)
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = np.load(sys.argv[1] if len(sys.argv) > 1 else "fig1_reference.npz")
A, B, g = R["alphas"], R["betas"], float(R["gamma"])


def mu_th(a, b): return g * a / (a + b)
def varN_th(a, b, N):
    m = mu_th(a, b); Pi = (1 + b / (N - 1)) ** (-(N - 1))
    return m + m ** 2 * ((a + b) / (a + 1 - Pi) - 1)
def varD_th(a, b):
    u, v, E = np.expm1(a), np.expm1(b), np.expm1(a + b)
    return mu_th(a, b) + g ** 2 * (a * b / (a + b) ** 2 - u * v / ((a + b) * E))


cols = {"N2": "#1f77b4", "N3": "#ff7f0e", "N10": "#2ca02c", "D": "#d62728"}
Nof = {"N2": 2, "N3": 3, "N10": 10}
bf = np.logspace(np.log10(B[0]), np.log10(B[-1]), 400)

# f and its SE: f = 1 - vD/vN, first-order propagation, runs independent
f, sef = {}, {}
for k, N in Nof.items():
    vN, vD = R[f"var_{k}"], R["var_D"]
    f[k] = 1 - vD / vN
    sef[k] = (vD / vN) * np.sqrt((R["se_var_D"] / vD) ** 2 + (R[f"se_var_{k}"] / vN) ** 2)

fig, ax = plt.subplots(3, 3, figsize=(11, 10), sharex=True)
for i, a in enumerate(A):
    for k in ["N2", "N3", "N10", "D"]:
        mk = "s" if k == "D" else "o"
        kw = dict(fmt=mk, mfc="none", mec=cols[k], ecolor=cols[k], ms=5, elinewidth=1, capsize=1.5)
        ax[0, i].errorbar(B, R[f"mu_{k}"][i], yerr=2 * R[f"se_mu_{k}"][i], **kw)
        ax[1, i].errorbar(B, R[f"var_{k}"][i], yerr=2 * R[f"se_var_{k}"][i], **kw)
        if k != "D":
            ax[2, i].errorbar(B, f[k][i], yerr=2 * sef[k][i], **kw)
    ax[0, i].plot(bf, mu_th(a, bf), "k--", lw=1)
    for k, N in Nof.items():
        ax[1, i].plot(bf, varN_th(a, bf, N), "k--", lw=1)
        ax[2, i].plot(bf, 1 - varD_th(a, bf) / varN_th(a, bf, N), "k--", lw=1)
    ax[1, i].plot(bf, varD_th(a, bf), "k--", lw=1)
    ax[0, i].set_title(rf"$\alpha=T_{{on}}/T_M={a:g}$")
    ax[2, i].set_xlabel(r"$\beta=T_{off}/T_M$"); ax[2, i].set_xscale("log")
ax[0, 0].set_ylabel(r"mean $\mu_N,\ \mu_D$")
ax[1, 0].set_ylabel(r"variance $\sigma_N^2,\ \sigma_D^2$")
ax[2, 0].set_ylabel(r"$f_N=1-\sigma_D^2/\sigma_N^2$")
for j, l in enumerate("ABCDEFGHI"):
    ax.flat[j].text(-0.12, 1.04, l, transform=ax.flat[j].transAxes, weight="bold", fontsize=13)
h = [plt.Line2D([], [], ls="", marker="o", mfc="none", mec=cols[k], label=f"simulation, N = {Nof[k]}") for k in Nof]
h += [plt.Line2D([], [], ls="", marker="s", mfc="none", mec=cols["D"], label="simulation, deterministic switching"),
      plt.Line2D([], [], ls="--", c="k", label="analytical prediction")]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig("figure1.pdf"); fig.savefig("figure1.png", dpi=150)

# ---- numbers for Methods ----
rse = max(np.max(R[f"se_var_{k}"] / R[f"var_{k}"]) for k in cols)
z = {}
for k, N in Nof.items():
    th = np.array([[1 - varD_th(a, b) / varN_th(a, b, N) for b in B] for a in A])
    z[k] = (f[k] - th) / sef[k]
for k, N in Nof.items():
    zv = (R[f"var_{k}"] - np.array([[varN_th(a, b, N) for b in B] for a in A])) / R[f"se_var_{k}"]
    print(f"var N={N}: max|z|={np.max(np.abs(zv)):.2f}")
zv = (R["var_D"] - np.array([[varD_th(a, b) for b in B] for a in A])) / R["se_var_D"]
print(f"var D: max|z|={np.max(np.abs(zv)):.2f}")
Z = np.concatenate([np.abs(z[k]).ravel() for k in Nof])
print(f"max relative SE of any variance: {100*rse:.2f}%")
print(f"f: max|z| = {Z.max():.2f}; fraction within 2 SE = {np.mean(Z<2):.3f}; within 3 SE = {np.mean(Z<3):.3f} (n={Z.size})")
print(f"largest SE of f: {max(np.max(sef[k]) for k in Nof):.4f}")
for k in Nof:
    for i, j in zip(*np.where(np.abs(z[k]) > 2.5)):
        print(f"  {k} alpha={A[i]} beta={B[j]:.3g}: f={f[k][i,j]:.4f} se={sef[k][i,j]:.4f} z={z[k][i,j]:+.2f}")
