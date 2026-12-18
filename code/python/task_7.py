
"""Usage: python task_compare_pdf.py [name=letterC] [alpha=0.1]
Lit out_<name>_{base,before,after}.txt et stats_<name>.csv (produits par task_compare.c) -> compare_<name>.pdf"""
import sys, csv, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np

name = sys.argv[1] if len(sys.argv) > 1 else "letterC"
alpha = sys.argv[2] if len(sys.argv) > 2 else "0.1"
S = {r["case"]: r for r in csv.DictReader(open(f"/mnt/c/Users/corsa/LMECA2170/code/stats_{name}.csv"))}
titles = {"base": "1. Delaunay (sans alpha shape)", "before": "2. Chew puis alpha shape", "after": "3. Alpha shape puis Chew"}

fig, ax = plt.subplots(1, 3, figsize=(18, 6.8))
for a, k in zip(ax, titles):
    for t in np.loadtxt(f"/mnt/c/Users/corsa/LMECA2170/code/out_{name}_{k}.txt", ndmin=2):
        a.fill(t[0::2], t[1::2], fc="#9ecae1", ec="k", lw=0.15)
    s = S[k]
    a.set_aspect("equal"); a.axis("off")
    a.set_title(f"{titles[k]}\n{s['ntri']} tri | +{s['added']} noeuds", fontsize=15)
rows = [[titles[k], S[k]["ntri"], S[k]["bad"], S[k]["added"]] for k in titles]
tb = fig.add_axes([0.1, 0.02, 0.8, 0.14]); tb.axis("off")
fig.subplots_adjust(top=0.88, bottom=0.2, wspace=0.05)
fig.savefig(f"compare_{name}.pdf")
print(f"-> compare_{name}.pdf")
