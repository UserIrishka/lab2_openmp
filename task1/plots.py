import subprocess, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]   
INK, SUB, GRID = "#191919", "#666666", "#e6e6e6"
CORES = 2
plt.rcParams.update({"font.size": 10, "axes.edgecolor": SUB, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": SUB, "ytick.color": SUB, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.markersize": 6,
                     "legend.frameon": False, "figure.dpi": 130})

def nlabel(n):
    e = int(round(np.log10(n))); return f"10^{e}"

def scaling_panels(df, axs, title_prefix=""):
    """df: threads,n,time -> время(N), ускорение(p), эффективность(p)"""
    ns = sorted(df.n.unique()); ths = sorted(df.threads.unique())
    for i, p in enumerate(ths):
        d = df[df.threads == p].sort_values("n")
        axs[0].plot(d.n, d.time, marker="o", color=CAT[i], label=f"p = {p}")
    axs[0].set(xscale="log", yscale="log", xlabel="N", ylabel="время, с", title=title_prefix + "время")
    axs[0].legend()
    t1 = df[df.threads == 1].set_index("n").time
    for j, n in enumerate(ns):
        d = df[df.n == n].sort_values("threads")
        s = t1[n] / d.time.values
        axs[1].plot(d.threads, s, marker="o", color=CAT[j], label=f"N={nlabel(n)}")
        axs[2].plot(d.threads, s / d.threads.values, marker="o", color=CAT[j])
    axs[1].plot(ths, ths, "--", color=SUB, lw=1, label="идеал")
    axs[2].axhline(1, ls="--", color=SUB, lw=1)
    for a in axs[1:]:
        a.axvline(CORES, color=SUB, lw=1, ls=":"); a.set_xticks(ths); a.set_xlabel("число потоков")
    axs[1].set(ylabel="ускорение S = T1/Tp", title=title_prefix + "ускорение")
    axs[2].set(ylabel="эффективность E = S/p", title=title_prefix + "эффективность", ylim=(0, 1.15))
    axs[1].legend(fontsize=8)

# ---------- задание 1 ----------
pi = pd.read_csv("pi_bench.csv")
fig, axs = plt.subplots(1, 3, figsize=(14, 4))
scaling_panels(pi, axs)
fig.suptitle("Задание 1: π методом Монте-Карло (точечная линия — число физических ядер = %d)" % CORES, color=SUB, fontsize=10)
fig.tight_layout(); fig.savefig("pi_scaling.png"); plt.close(fig)

rows = []
for n in [10**k for k in range(3, 9)]:
    errs = [float(subprocess.check_output(["./pi", "2", str(n), str(s)]).split()[3]) for s in range(1, 21)]
    rows.append((n, np.sqrt(np.mean(np.square(errs)))))
acc = pd.DataFrame(rows, columns=["n", "rms"]); acc.to_csv("pi_acc.csv", index=False)
fig, ax = plt.subplots(figsize=(5.5, 4))
ax.plot(acc.n, acc.rms, marker="o", color=CAT[0], label="RMS-ошибка (20 запусков)")
ax.plot(acc.n, np.sqrt(np.pi/4*(1-np.pi/4)) * 4 / np.sqrt(acc.n), "--", color=SUB, lw=1, label="теория: 4·√(p(1−p)) / √N")
ax.set(xscale="log", yscale="log", xlabel="N", ylabel="|π̂ − π|", title="Задание 1: точность от N"); ax.legend()
fig.tight_layout(); fig.savefig("pi_error.png"); plt.close(fig)

