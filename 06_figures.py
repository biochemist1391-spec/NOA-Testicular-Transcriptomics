"""Redraw Figures 1-3 and Supporting Figures S1-S2 from the tables in data/."""
from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
O = str(ROOT / "results/figures") + "/"
Path(O).mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8})
W = 165 / 25.4
D = ROOT / "data"

def save(f, name):
    f.savefig(O + name, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(f)

def volcano(x, q, xlabel, title, name):
    f, ax = plt.subplots(figsize=(W, 130 / 25.4), layout="constrained")
    sig = q < 0.05
    col = np.where(sig & (x > 0), "#d9534f", np.where(sig & (x < 0), "#2878b5", "#bbbbbb"))
    ax.scatter(x, -np.log10(q), s=3, c=col, linewidths=0)
    ax.axhline(-np.log10(0.05), ls="--", c="k", lw=0.8)
    ax.set(xlabel=xlabel, ylabel="-log10(adjusted P)", title=title)
    save(f, name)

g = pd.read_csv(D / "gse9210_probe_results.csv.gz")
volcano(g.logFC, g["adj.P.Val"], "Natural-log ratio difference (NOA - OA)",
        "GSE9210: NOA vs OA", "Figure1.tiff")
g = pd.read_csv(D / "gse190752_gene_results.csv.gz")
volcano(g.logFC, g.FDR, "log2 fold change (NOA - OA)", "GSE190752: NOA vs OA", "Figure2.tiff")

s = pd.read_csv(D / "shared_gene_directions.csv")
t = pd.read_csv(D / "reported_go_jaccard.csv")
a = pd.concat([pd.read_csv(D / f"reported_go_{o}.csv") for o in ("bp", "cc", "mf")])
ct=pd.crosstab(s.GSE9210_direction,s.GSE190752_direction).loc[['Down','Up'],['Down','Up']].values
assert ct.tolist()==[[3739,811],[1994,4909]]
f,ax=plt.subplots(figsize=(120/25.4,100/25.4),layout='constrained')
im=ax.imshow(ct,cmap='Blues',vmin=0)
for i in range(2):
    for j in range(2):
        ax.text(j,i,f'{ct[i,j]:,}\n({ct[i,j]/ct.sum()*100:.1f}%)',ha='center',va='center',fontsize=10,color='white' if ct[i,j]>2800 else 'black')
ax.set_xticks([0,1],['Lower in NOA','Higher in NOA']); ax.set_yticks([0,1],['Lower in NOA','Higher in NOA'],rotation=90,va='center')
ax.set_xlabel('GSE190752 (RNA sequencing)'); ax.set_ylabel('GSE9210 (microarray)')
f.colorbar(im,ax=ax,label='Number of genes',shrink=.85)
save(f,'Figure3.tiff')
f,axs=plt.subplots(3,2,figsize=(W,230/25.4),layout='constrained')
names={'BP':'biological process','CC':'cellular component','MF':'molecular function'}
L=iter('ABCDEF')
for i,o in enumerate(['BP','CC','MF']):
    for j,(di,lab,col) in enumerate([('Down','Lower','#2878b5'),('Up','Higher','#d9534f')]):
        u=t[(t.Direction==di)&(t.Ontology==o)].sort_values(['p.adjust','Count'],ascending=[True,False],kind='stable').head(7)[::-1]
        ax=axs[i,j]; y=range(len(u)); x=-np.log10(u['p.adjust'])
        ax.scatter(x,y,s=u.Count*.45,color=col,edgecolor='k',linewidth=.3)
        ax.set_yticks(list(y),[textwrap.fill(a,40) for a in u.Description],fontsize=8)
        ax.set_xlim(0,x.max()*1.15); ax.set_ylim(-.7,len(u)-.3); ax.grid(axis='x',alpha=.3)
        ax.set_title(f'{next(L)}  {lab} in NOA: {names[o]}',fontsize=8,fontweight='bold',loc='right')
        ax.set_xlabel('−log$_{10}$ adjusted P')
h=[axs[0,0].scatter([],[],s=n*.45,color='white',edgecolor='k',linewidth=.5) for n in (50,150,250)]
f.legend(h,['50','150','250'],title='Gene count',loc='outside lower center',ncol=3,frameon=False)
save(f,'FigureS1.tiff')
f,ax=plt.subplots(figsize=(W,85/25.4),layout='constrained')
keys=[(di,o) for di in ['Down','Up'] for o in ['BP','CC','MF']]
for k,(di,o) in enumerate(keys[::-1]):
    b=((a.Direction==di)&(a.Ontology==o)).sum(); c=((t.Direction==di)&(t.Ontology==o)).sum()
    ax.plot([c,b],[k,k],color='grey',lw=1,zorder=1)
    ax.scatter(b,k,s=35,color='white',edgecolor='k',zorder=2,label='All significant terms' if k==0 else None)
    ax.scatter(c,k,s=35,color='k',zorder=3,label='After Jaccard reduction' if k==0 else None)
    ax.text(b*1.12,k,f'{b} → {c}',va='center')
ax.set_xscale('log'); ax.set_xlim(5,2500)
ax.set_xticks([10,30,100,300,1000],['10','30','100','300','1000'])
ax.set_yticks(range(6),[f"{'Lower' if di=='Down' else 'Higher'} in NOA: {o}" for di,o in keys[::-1]])
ax.set_xlabel('Number of GO terms (log scale)'); ax.legend(frameon=False,loc='lower right')
save(f,'FigureS2.tiff')
