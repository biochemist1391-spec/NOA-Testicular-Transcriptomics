"""Greedy Jaccard reduction of significant GO terms (threshold 0.50).

Within each direction x ontology, terms are taken in order of adjusted P value;
a term is dropped if its gene set has Jaccard similarity >= 0.50 with a retained term.
Reconstructed rule; verified to reproduce Supporting Table S7 exactly.
"""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
a = pd.concat([pd.read_csv(ROOT / f"data/reported_go_{o}.csv") for o in ("bp", "cc", "mf")],
              ignore_index=True)
kept = []
for _, u in a.groupby(["Direction", "Ontology"], sort=False):
    sets = []
    for i, r in u.sort_values("p.adjust", kind="stable").iterrows():
        g = set(r.geneID.split("/"))
        if all(len(g & h) / len(g | h) < 0.50 for h in sets):
            sets.append(g)
            kept.append(i)
out = a.loc[kept]
(ROOT / "results").mkdir(exist_ok=True)
out.to_csv(ROOT / "results/go_jaccard.csv", index=False)
ref = pd.read_csv(ROOT / "data/reported_go_jaccard.csv")
key = lambda t: set(zip(t.Direction, t.Ontology, t.ID))
print(f"significant={len(a)} retained={len(out)} reported={len(ref)}")
assert key(out) == key(ref)
print("PASS: identical to the reported reduced table")
