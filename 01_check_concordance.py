"""Recompute the cross-dataset direction counts (manuscript Table 2, Fig. 3)."""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
s = pd.read_csv(ROOT / "data/shared_gene_directions.csv")
ct = pd.crosstab(s.GSE9210_direction, s.GSE190752_direction)
print(ct)
same = int((s.GSE9210_direction == s.GSE190752_direction).sum())
print(f"shared={len(s)} concordant={same} ({100 * same / len(s):.2f}%)")
assert (len(s), same) == (11453, 8648)
assert (ct.loc["Up", "Up"], ct.loc["Down", "Down"]) == (4909, 3739)
print("PASS")
