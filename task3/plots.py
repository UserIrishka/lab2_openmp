import numpy as np
import pandas as pd
import matplotlib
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
    return str(int(n))

def scaling_panels(df, axs, title_prefix=""):
    ns = sorted(df.n.unique())
    ths = sorted(df.threads.unique())
    for i, p in enumerate(ths):
        d = df[df.threads == p].sort_values("n")
        axs[0].plot(d.n.to_numpy(), d.time.to_numpy(), marker="o", color=CAT[i], label=f"p = {p}")
    axs[0].set(xscale="log", yscale="log", xlabel="N (размер сетки)", ylabel="время, с",
               title=title_prefix + "время")
    axs[0].legend()
    t1 = df[df.threads == 1].set_index("n").time
    for j, n in enumerate(ns):
        d = df[df.n == n].sort_values("threads")
        s = t1[n] / d.time.to_numpy()
        axs[1].plot(d.threads.to_numpy(), s, marker="o", color=CAT[j], label=f"N={nlabel(n)}")
        axs[2].plot(d.threads.to_numpy(), s / d.threads.to_numpy(), marker="o", color=CAT[j])
    axs[1].plot(ths, ths, "--", color=SUB, lw=1, label="идеал")
    axs[2].axhline(1, ls="--", color=SUB, lw=1)
    for a in axs[1:]:
        a.axvline(CORES, color=SUB, lw=1, ls=":")
        a.set_xticks(ths)
        a.set_xlabel("число потоков")
    axs[1].set(ylabel="ускорение S = T1/Tp", title=title_prefix + "ускорение")
    axs[2].set(ylabel="эффективность E = S/p", title=title_prefix + "эффективность", ylim=(0, 1.15))
    axs[1].legend(fontsize=8)

df = pd.read_csv("results/dirichlet_bench.csv")
fig, axs = plt.subplots(1, 3, figsize=(14, 4))
scaling_panels(df, axs)
fig.suptitle("Задание 3: Дирихле, Гаусс–Зейдель, блочная волна (точечная линия — физических ядер = %d)" % CORES,
             color=SUB, fontsize=10)
fig.tight_layout()
fig.savefig("results/dirichlet_scaling.png")
plt.close(fig)
