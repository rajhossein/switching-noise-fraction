"""Simulate one parametric-bootstrap replicate of a Tabula Sapiens group from its fitted parameters and
its real per-cell size factors (total UMI counts from the consortium metadata), and write pbfit input."""
import sys, struct, numpy as np, pandas as pd
import os
D = os.environ.get("DATA_ROOT", "..")  # repository root (holds Tabula_Sapiens/estimate_TS and Tabula_Sapiens_metadata.csv)
def size_factors(tissue, donor, ctype, meta=None):
    m = meta if meta is not None else pd.read_csv(f"{D}/Tabula_Sapiens/Tabula_Sapiens_metadata.csv", low_memory=False,
                usecols=["organ_tissue", "method", "donor", "cell_ontology_class", "n_counts_UMIs"])
    sel = m[(m.organ_tissue == tissue) & m.method.astype(str).str.contains("10X") & (m.donor == donor)
            & (m.cell_ontology_class == ctype)]
    N = sel.n_counts_UMIs.to_numpy(float)
    return N / N.mean()
def write_bin(path, s, Y):
    G, J = Y.shape
    with open(path, "wb") as f:
        f.write(struct.pack("<ii", J, G)); f.write(np.asarray(s, "<f8").tobytes()); f.write(np.asarray(Y, "<i4").tobytes())
if __name__ == "__main__":
    tissue, donor, ctype, est, out, seed = sys.argv[1:7]
    s = size_factors(tissue, donor, ctype)
    e = pd.read_csv(est)
    rng = np.random.default_rng(int(seed))
    X = rng.beta(e.k_on_Est.to_numpy()[:, None], e.k_off_Est.to_numpy()[:, None], size=(len(e), len(s)))
    Y = rng.poisson(e.k_eff_Est.to_numpy()[:, None] * s[None, :] * X)
    write_bin(out, s, Y)
    print(len(s), "cells;", len(e), "genes; s CV", s.std() / s.mean(), "; sim means vs obs (median ratio)",
          np.median(Y.mean(1) / e.Mean_Obs.to_numpy()))
