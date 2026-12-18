import sys, glob, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
alphas=[0.01,0.05,0.3,1]
for shape in ["annulus","dumbbell","letterC","number8"]:
    fig,ax=plt.subplots(1,4,figsize=(24,3.8))
    for k,a in enumerate(ax):
        T=np.loadtxt(f"/mnt/c/Users/corsa/LMECA2170/code/out_{shape}_{k}.txt",ndmin=2)
        for t in T: a.fill(t[0::2],t[1::2],fc="#9ecae1",ec="k",lw=0.15)
        a.set_aspect("equal"); a.axis("off"); a.set_title(f"α={alphas[k]}  ({len(T)} tri)")
        plt.tight_layout()
    fig.suptitle(shape); fig.tight_layout(); fig.savefig(f"alpha_{shape}.pdf",dpi=110)