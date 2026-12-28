"""Old rule against new rule for crystals: error of the total energy and time of the grid optimization.
usage: python3 figure_crystals.py <results folder> <figure.png>; <results folder>/<crystal>/ contains reference.out (RS_AO_RATIO 14, old rule), old_rule.out and new_rule.out"""
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
COLOUR = {"old_rule": "#d95f02", "new_rule": "#1b6ca8"}
LABEL = {"old_rule": "old rule", "new_rule": "new rule"}
HARTREE_IN_MEV = 27211.386


def read(path):
    text = open(path, errors="replace").read()
    energy = re.findall(r"ENERGY\|.*?(-?\d+\.\d+)\s*$", text, re.M)
    if "PROGRAM ENDED" not in text or not energy or "SCF run NOT converged" in text:
        return None
    return float(energy[-1]), float(re.search(r"grid optimization completed,.*?([\d.]+) s", text)[1]), int(re.search(r"- Atoms:\s+(\d+)", text)[1])


results, figure = sys.argv[1:3]
rows = []
for folder in sorted(glob.glob(results + "/*/")):
    name = os.path.basename(folder[:-1])
    data = {run: read(folder + run + ".out") if os.path.exists(folder + run + ".out") else None for run in ("reference", "old_rule", "new_rule")}
    if None in data.values():
        print("%-18s NOT REACHED: %s" % (name, ", ".join(run for run, d in data.items() if d is None)))
        continue
    error = {rule: abs(data[rule][0] - data["reference"][0])*HARTREE_IN_MEV/data[rule][2] for rule in COLOUR}
    rows.append((name, error, {rule: data[rule][1] for rule in COLOUR}))
    print("%-18s error (meV/atom) old rule %6.2f new rule %6.2f   grid optimization (s) old rule %6.1f new rule %6.1f" % (
        name, error["old_rule"], error["new_rule"], data["old_rule"][1], data["new_rule"][1]))
for rule in COLOUR:
    print("%s, mean of %d crystals: error %.2f meV/atom, largest %.2f, grid optimization %.1f s" % (
        rule, len(rows), sum(r[1][rule] for r in rows)/len(rows), max(r[1][rule] for r in rows), sum(r[2][rule] for r in rows)/len(rows)))
rows.sort(key=lambda r: r[1]["old_rule"])
fig, axes = plt.subplots(2, 1, figsize=(7.2, 5.0), sharex=True)
for rule in COLOUR:
    for ax, column in zip(axes, (1, 2)):
        ax.plot(range(len(rows)), [r[column][rule] for r in rows], "o", ms=4, color=COLOUR[rule], label=LABEL[rule])
axes[0].set_ylabel("Hartree-Fock total\nenergy error vs 14 points\nper orbital (meV per atom)")
axes[1].set_ylabel("Grid optimization (s)")
formula = [re.sub(r"(\d+)", r"$_{\1}$", r[0].split(".", 1)[0]) + " " + re.sub(r"_(\d)", r"$_\1$", r[0].split(".", 1)[1]) for r in rows]
axes[1].set_xticks(range(len(rows)), formula, rotation=90, fontsize=7)
axes[0].yaxis.set_major_locator(MultipleLocator(5))
axes[1].yaxis.set_major_locator(MultipleLocator(20))
for ax, panel in zip(axes, "ab"):
    ax.set_ylim(bottom=0)
    ax.grid(True, color="0.85", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_title("(%s)" % panel, loc="left", fontsize=9)
axes[0].legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, loc="upper center")
fig.tight_layout()
fig.savefig(figure, dpi=250)
