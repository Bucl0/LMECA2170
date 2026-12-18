import re, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

TANK_W, TANK_H = 6.0, 3.0

def hill(c, w, H, N):
    return [(c - w + 2*w*k/N, 0.5*H*(1 + np.cos(np.pi*(-w + 2*w*k/N)/w))) for k in range(N + 1)]

def profile(tid):  # same as terrain_profile() in 4_complete_project.c
    if tid == 2:
        p = [(0,.6),(1.4,.6),(1.6,.4),(2.2,.4),(2.4,.2),(3,.2),(3.2,0)]
    else:
        p = [(0, 0)]
        if tid == 1: p += [(2.4,0),(2.8,.3),(3.2,.3),(3.6,0)]
        if tid == 3: p += hill(2.4,.8,.55,16) + hill(4.4,.6,.35,12)
    return p + [(TANK_W, 0)]

num = r'[-+0-9.eE]+'
def read_pos(fn):
    tris, vals, bnd = [], [], []
    for line in open(fn):
        if line.startswith("ST("):
            m = re.match(r'ST\(([^)]*)\)\{([^}]*)\}', line)
            c = [float(s) for s in m.group(1).split(",")]
            tris.append([(c[0], c[1]), (c[3], c[4]), (c[6], c[7])])
            vals.append(np.mean([float(s) for s in m.group(2).split(",")]))
        elif line.startswith("SL("):
            m = re.match(r'SL\(([^)]*)\)', line)
            c = [float(s) for s in m.group(1).split(",")]
            bnd.append([(c[0], c[1]), (c[3], c[4])])
    return tris, np.array(vals), bnd

import glob, os

def last_snap(tr):
    files = sorted(glob.glob(f"results/terrain_{tr}/snaps/snap_[0-9]*.pos"))
    return files[-1]

data = {}
for tr in range(4):
    data[(tr, 0)] = read_pos(f"results/terrain_{tr}/snaps/snap_init.pos")
    data[(tr, 1)] = read_pos(last_snap(tr))
vmax = max((d[1].max() for d in data.values() if len(d[1])), default=1.0)

fig, axs = plt.subplots(2, 4, figsize=(18, 6), sharex=True, sharey=True,
                        constrained_layout=True)
for tr in range(4):
    for k in (0, 1):
        ax = axs[k, tr]                       # row = time, column = terrain
        tris, vals, bnd = data[(tr, k)]
        if tris:
            pc = PolyCollection(tris, array=vals, cmap="viridis", edgecolors="k", linewidths=0.15)
            pc.set_clim(0, vmax); ax.add_collection(pc)
        p = np.array(profile(tr))
        ax.fill_between(p[:, 0], 0, p[:, 1], color="0.6")
        ax.plot([0, *p[:, 0], TANK_W], [TANK_H, *p[:, 1], TANK_H], "k", lw=1.5)
        ax.set_xlim(-0.1, TANK_W + 0.1); ax.set_ylim(-0.1, TANK_H); ax.set_aspect("equal")
        ax.set_title(f"terrain {tr}, " + ("t = 0" if k == 0 else "t = 1 s"), fontsize=9)
fig.colorbar(pc, ax=axs, label="|u| (m/s)", shrink=0.8)
fig.savefig("results/terrains_t0_t1.pdf", dpi=150)
print("saved results/terrains_t0_t1.pdf")