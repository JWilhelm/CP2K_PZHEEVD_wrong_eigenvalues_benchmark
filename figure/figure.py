# Figure of the pull request: python3 figure.py (in this folder)
import glob
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MultipleLocator

for font in glob.glob("*.ttf"):
    font_manager.fontManager.addfont(font)
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
MEV_PER_HARTREE = 27.211386e-6
BLUE, ORANGE = "#0072B2", "#D55E00"


def eigenvalues(build):
    rows = [line.split() for line in open(f"../outputs/saved_matrices/{build}/reo3.dat")]
    return [int(r[0]) for r in rows], [float(r[1])*MEV_PER_HARTREE for r in rows], [float(r[2])*MEV_PER_HARTREE for r in rows]


def slowest_run(build, group_size):
    times, memory = [], []
    for copy in (1, 2, 3, 4):
        text = open(f"../outputs/run_time/{build}.g{group_size}.{copy}/out").read()
        times.append(float(re.search(r"^ CP2K  +1 .* ([\d.]+)$", text, re.M).group(1)))
        memory.append(float(re.search(r"Estimated peak process memory.* ([\d.]+)$", text, re.M).group(1)))
    return max(times), max(memory)


fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.4, 2.9), gridspec_kw={"width_ratios": [2.3, 1, 1]})
number, reference, wrong = eigenvalues("master")
_, _, right = eigenvalues("pull_request")
a.plot(number, reference, "o", color="black", ms=5.5, mfc="white", label="reference (LAPACK ZHEEV)")
a.plot(number, right, "o", color=ORANGE, ms=2.5, label="this pull request")
a.plot(number, wrong, "s", color=BLUE, ms=2.5, label="current CP2K master")
a.set(xlabel="Number of the eigenvalue (lowest 100 of 2660)", ylabel="Eigenvalue (MeV)", xlim=(0, 100), ylim=(-100, 20))
a.xaxis.set_major_locator(MultipleLocator(20))
a.yaxis.set_major_locator(MultipleLocator(20))
for axis, k, label, top, step in ((b, 0, "Run time (s)", 40, 10), (c, 1, "Memory per MPI rank (MiB)", 2000, 500)):
    for shift, build, color, name in ((-0.2, "master", BLUE, "current CP2K master"), (0.2, "pull_request", ORANGE, "this pull request")):
        axis.bar([x + shift for x in (0, 1)], [slowest_run(build, g)[k] for g in (1, 4)], 0.36, color=color, label=name)
    axis.set(ylabel=label, ylim=(0, top), xlabel="MPI ranks per k-point".replace("k-", "$k$-"))
    axis.set_xticks((0, 1), ("1", "4"))
    axis.yaxis.set_major_locator(MultipleLocator(step))
for axis, name, x in ((a, "(a)", 0.02), (b, "(b)", 0.05), (c, "(c)", 0.05)):
    axis.grid(True, color="0.85", linewidth=0.5)
    axis.set_axisbelow(True)
    axis.text(x, 0.97, name, transform=axis.transAxes, va="top", fontweight="bold")
a.legend(loc="lower right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.tight_layout()
fig.savefig("wrong_eigenvalues.png", dpi=250)
