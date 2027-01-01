"""Check the reported GO tables without any annotation database."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
ROOT = Path(__file__).resolve().parents[1]
a = pd.concat([pd.read_csv(ROOT / f"data/reported_go_{o}.csv") for o in ("bp", "cc", "mf")],
              ignore_index=True)
s = pd.read_csv(ROOT / "data/shared_gene_directions.csv")
k, n = (a.GeneRatio.str.split("/", expand=True).astype(int)[i] for i in (0, 1))
M, N = (a.BgRatio.str.split("/", expand=True).astype(int)[i] for i in (0, 1))
p = hypergeom.sf(k - 1, N, M, n)
err = np.max(np.abs(p - a.pvalue) / a.pvalue)
print(f"{len(a)} terms; largest relative difference in raw P: {err:.1e}")
assert err < 1e-6
for d in ("Up", "Down"):
    allowed = set(s.Gene_symbol[(s.GSE9210_direction == d) & (s.GSE190752_direction == d)])
    used = set("/".join(a.geneID[a.Direction == d]).split("/"))
    assert used <= allowed, d
assert (a.geneID.str.split("/").str.len() == a.Count).all()
assert M.between(10, 500).all()
print("PASS: P values, gene membership, counts and set-size limits are consistent")
