import pandas as pd, matplotlib.pyplot as plt
d = pd.read_csv("results/task8.csv"); n = d.nedges
for c, s in [("t_brute_us","k--"),("t_quadtree_us","C0o-"),("t_hilbert_us","C1s-")]:
    plt.loglog(n, d[c], s, label="nearest: "+c[2:-3])
for c, s in [("ix_brute_us","k:"),("ix_quadtree_us","C0^-"),("ix_hilbert_us","C1v-")]:
    plt.loglog(n, d[c], s, label="intersect: "+c[3:-3])
plt.loglog(n, d.t_brute_us[0]*n/n[0], color="gray", lw=.5, label="O(N)")
plt.xlabel("number of wall edges N"); plt.ylabel("time per query [µs]")
plt.legend(fontsize=7); plt.grid(True, which="both", alpha=.3); plt.tight_layout()
plt.savefig("results/task8_scaling.png", dpi=150)