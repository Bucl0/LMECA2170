import sys
import os
import pandas as pd
import matplotlib.pyplot as plt

# Output directory
out = "results"

# Load data
d1 = pd.read_csv(os.path.join(out, "walk.csv"))
d2 = pd.read_csv(os.path.join(out, "task8.csv"))

# Create figure (1 row, 2 columns)
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# ============================================================
# (a) Walk steps per point
# ============================================================
ax = axes[0]

ax.loglog(d1.n, d1.steps_unsorted, "o-", label="Unsorted")
ax.loglog(d1.n, d1.steps_hilbert, "s-", label="Hilbert")

ax.set_xlabel("Number of points $n$")
ax.set_ylabel("Walk steps / point")
ax.set_title("(a) Walk complexity")
ax.legend()
ax.grid(True, which="both", alpha=0.3)

# ============================================================
# (b) Scaling of nearest/intersection queries
# ============================================================
ax = axes[1]

n = d2.nedges

for c, s in [
    ("t_brute_us", "k--"),
    ("t_quadtree_us", "C0o-"),
    ("t_hilbert_us", "C1s-")
]:
    ax.loglog(n, d2[c], s, label="Nearest: " + c[2:-3])

for c, s in [
    ("ix_brute_us", "k:"),
    ("ix_quadtree_us", "C0^-"),
    ("ix_hilbert_us", "C1v-")
]:
    ax.loglog(n, d2[c], s, label="Intersect: " + c[3:-3])

# O(N) reference line
ax.loglog(
    n,
    d2.t_brute_us.iloc[0] * n / n.iloc[0],
    color="gray",
    lw=0.8,
    label="O(N)"
)

ax.set_xlabel("Number of wall edges $N$")
ax.set_ylabel("Time per query [$\\mu$s]")
ax.set_title("(b) Query scaling")
ax.legend(fontsize=7)
ax.grid(True, which="both", alpha=0.3)

# ============================================================
# Save figure
# ============================================================
plt.tight_layout()

plt.savefig(
    os.path.join(out, "combined_results48.pdf"),
    bbox_inches="tight"
)

plt.savefig(
    os.path.join(out, "combined_results48.png"),
    dpi=300,
    bbox_inches="tight"
)

plt.show()
