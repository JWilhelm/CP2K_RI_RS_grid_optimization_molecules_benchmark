"""Old rule against new rule: run time and error of the total energy. usage: python3 figure_molecules.py <results folder> <figure.png>
<results folder> contains exact/, old_rule/ and new_rule/ with the CP2K outputs"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
SYSTEMS = [("w64", "64 H$_2$O"), ("w17", "17 H$_2$O"), ("chloride_water", "Cl$^-$ + 8 H$_2$O"),
           ("OH_radical_water", "OH + 4 H$_2$O"), ("cisplatin_water", "cisplatin + 4 H$_2$O"),
           ("water_methanol", "4 H$_2$O + 4 CH$_3$OH"), ("H2O2_conformers", "8 H$_2$O$_2$"),
           ("mirror_images", "4 CHFClBr"), ("nitrofluorobenzene", "C$_6$H$_4$FNO$_2$"), ("benzene", "C$_6$H$_6$")]
COLOUR = {"old_rule": "#d95f02", "new_rule": "#1b6ca8"}
LABEL = {"old_rule": "old rule", "new_rule": "new rule"}
HARTREE_IN_MEV = 27211.386


def read(path):
    text = open(path, errors="replace").read()
    energy = float(re.findall(r"ENERGY\|.*?(-?\d+\.\d+)\s*$", text, re.M)[-1])
    grid = re.search(r"grid optimization completed,.*?([\d.]+) s", text)
    total = re.findall(r"^ CP2K +1 .* ([\d.]+)$", text, re.M)[-1]
    atoms = int(re.search(r"- Atoms:\s+(\d+)", text)[1])
    return energy, float(grid[1]) if grid else 0.0, float(total), atoms


results, figure = sys.argv[1:3]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.9), sharey=True)
height = 0.36
for i, (name, _) in enumerate(SYSTEMS):
    exact = read(os.path.join(results, "exact", name + "_exact.out"))[0]
    for k, rule in enumerate(COLOUR):
        energy, grid, total, atoms = read(os.path.join(results, rule, name + "_r7.out"))
        y = i + (k - 0.5)*height
        label = LABEL[rule] if i == 0 else None
        for ax, value in zip(axes, (grid, total, abs(energy - exact)*HARTREE_IN_MEV/atoms)):
            ax.barh(y, value, height, color=COLOUR[rule], label=label)
        print("%-20s %-9s grid %6.1f s total %6.1f s error %7.3f meV/atom" % (name, rule, grid, total, (energy - exact)*HARTREE_IN_MEV/atoms))
axes[0].set_yticks(range(len(SYSTEMS)), [label for _, label in SYSTEMS])
axes[0].invert_yaxis()
for ax, title, spacing in zip(axes, ("Grid optimization (s)", "Total run time (s)", "Total energy error vs\nHartree-Fock without RI\n(meV per atom)"), (50, 200, 1)):
    ax.set_xlabel(title)
    ax.xaxis.set_major_locator(MultipleLocator(spacing))
for ax, panel in zip(axes, "abc"):
    ax.grid(True, axis="x", color="0.85", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_title("(%s)" % panel, loc="left", fontsize=9)
axes[0].legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, loc="lower right")
fig.tight_layout()
fig.savefig(figure, dpi=250)
