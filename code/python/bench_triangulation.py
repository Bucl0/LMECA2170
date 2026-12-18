# Run from code/ :  python results/bench_triangulation.py build/bench_triangulation
import subprocess, sys, os, csv
import matplotlib.pyplot as plt

exe = sys.argv[1]
max_exp = int(sys.argv[2]) if len(sys.argv) > 2 else 8     # 10^8 by default
timeout = 600                                              # seconds per run
os.makedirs("results", exist_ok=True)
plt.figure(figsize=(10,6))
rows = {d: [] for d in ("uniform", "disk", "line")}
for d in rows:
    for e in range(1, max_exp + 1):
        n = 10**e
        reps = 5 if n <= 10**5 else 1
        try:
            out = subprocess.run([exe, d, str(n), str(reps)], capture_output=True,
                                 text=True, timeout=timeout, check=True).stdout
            t = float(out.strip().split(",")[2])
            rows[d].append((n, t)); print(d, n, f"{t:.4f}s", flush=True)
        except Exception as ex:                            # timeout / OOM / crash: stop this curve
            print(d, n, "FAILED:", type(ex).__name__); break

with open("results/bench_triangulation.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["dist", "n", "time_s"])
    for d, r in rows.items():
        for n, t in r: w.writerow([d, n, t])

for d, r in rows.items():
    if r: plt.loglog(*zip(*r), "o-", label=d)
plt.xlabel("number of points n"); plt.ylabel("mesh_triangulate time [s]")
plt.title("Incremental Delaunay (Hilbert + walk)"); plt.grid(True, which="both", alpha=.3)
plt.legend(); plt.savefig(f"results/bench_triangulation_{max_exp}.pdf", dpi=200, bbox_inches="tight")