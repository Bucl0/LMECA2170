import sys, os, pandas as pd, matplotlib.pyplot as plt
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "results")
d = pd.read_csv(os.path.join(out, "walk.csv"))
plt.figure(figsize=(10,5))
plt.loglog(d.n, d.steps_unsorted, "o-", label="unsorted")
plt.loglog(d.n, d.steps_hilbert, "s-", label="Hilbert")
plt.xlabel("n points"); plt.ylabel("walk steps / point"); plt.legend(); plt.grid(True, which="both")
plt.savefig(os.path.join(out, "task2_walk.pdf"), bbox_inches="tight")


"""plt.figure(figsize=(8, 5))

plt.loglog(d.n, d.time_unsorted, "o-", label="Unsorted") 
plt.loglog(d.n, d.time_hilbert, "s-", label="Hilbert")
plt.xlabel("Number of points (n)") 
plt.ylabel("Execution time (seconds)") 
plt.title("Execution time: Hilbert vs Unsorted") 
plt.legend() 
plt.grid(True, which="both")

plt.savefig("task2_time.pdf", bbox_inches="tight") 
plt.close()
print("Both plots successfully generated!")"""