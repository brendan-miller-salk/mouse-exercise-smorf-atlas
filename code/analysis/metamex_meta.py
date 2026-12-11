#!/usr/bin/env python3
"""Random-effects meta-analysis of MetaMEx's mouse endurance-training studies (Figure 4 I).

MetaMEx (Pillon et al. 2020, Nat Commun 11:470) publishes per-study limma statistics; its web app
meta-analyses them on the fly. This reproduces that for a fixed, pre-registered subset, chosen before
looking at our data:
  - contrasts: wild-type (_WT_) animals, endurance training (TrRUN treadmill, TrWHE wheel, TrSWI swim);
    knockouts, drug arms, TrPOW and TrREC excluded
  - per study: logFC, SE = (CI.R - CI.L) / (2 * 1.96)
  - per gene: DerSimonian-Laird random effects over the contrasts that measured it, genes measured in
    >= half of them; two-sided normal p, BH FDR

Input: results/figures/figure4/data/metamex/stats_mouse_training.tsv.gz (see SOURCE.txt there).
Writes results/figures/figure4/data/metamex/mouse_training_meta.tsv (symbol, k, logFC, SE, z, p, FDR, tau2).

    python code/analysis/metamex_meta.py        (from the project root)
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
DIR = rp.fig_data("figure4") / "metamex"
IN = DIR / "stats_mouse_training.tsv.gz"
OUT = DIR / "mouse_training_meta.tsv"
KEEP = re.compile(r"^GSE\d+_Tr(RUN|WHE|SWI)_[^_]+_[MFU]_A\d+_WT_W\d+$")


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(q, 0, 1)
    return out


def main():
    d = pd.read_csv(IN, sep="\t")
    names = [c[6:] for c in d.columns if c.startswith("logFC_") and KEEP.match(c[6:])]
    print(f"{len(names)} WT endurance contrasts:", ", ".join(names))
    y = d[[f"logFC_{n}" for n in names]].to_numpy(float)
    se = ((d[[f"CI.R_{n}" for n in names]].to_numpy(float) - d[[f"CI.L_{n}" for n in names]].to_numpy(float))
          / (2 * 1.96))
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0)
    k = ok.sum(axis=1)
    keep = k >= np.ceil(len(names) / 2)
    y, se, ok, k = y[keep], se[keep], ok[keep], k[keep]
    sym = d["SYMBOL"].to_numpy()[keep]
    w = np.where(ok, 1 / np.where(ok, se, 1) ** 2, 0.0)
    yy = np.where(ok, y, 0.0)
    fixed = (w * yy).sum(1) / w.sum(1)
    q = (w * (yy - fixed[:, None]) ** 2).sum(1)
    c = w.sum(1) - (w ** 2).sum(1) / w.sum(1)
    tau2 = np.maximum(0, (q - (k - 1)) / c)                  # DerSimonian-Laird
    wr = np.where(ok, 1 / (np.where(ok, se, 1) ** 2 + tau2[:, None]), 0.0)
    est = (wr * yy).sum(1) / wr.sum(1)
    est_se = 1 / np.sqrt(wr.sum(1))
    z = est / est_se
    p = 2 * norm.sf(np.abs(z))
    out = pd.DataFrame({"symbol": sym, "k": k, "logFC": est, "SE": est_se, "z": z, "p": p, "FDR": bh(p),
                        "tau2": tau2}).sort_values("p")
    out.to_csv(OUT, sep="\t", index=False, float_format="%.6g")
    print(f"{len(out):,} genes in >= {int(np.ceil(len(names) / 2))} contrasts; FDR < 0.05: "
          f"{(out.FDR < 0.05).sum():,} ({((out.FDR < 0.05) & (out.logFC > 0)).sum():,} up)")
    print(out.head(12).to_string(index=False))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
