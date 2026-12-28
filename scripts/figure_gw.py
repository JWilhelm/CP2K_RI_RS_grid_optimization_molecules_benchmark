"""Old rule against new rule for G0W0@PBE: time of the grid optimization and error of the HOMO-LUMO gap.
usage: python3 figure_gw.py <results folder> <figure.png>; <results folder> contains old_rule/ (with the references gw_*_r20.out) and new_rule/"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
SYSTEMS = [("w17", "17 H$_2$O"), ("chloride_water", "Cl$^-$ + 8 H$_2$O"), ("OH_radical_water", "OH + 4 H$_2$O"),
           ("water_methanol", "4 H$_2$O + 4 CH$_3$OH"), ("H2O2_conformers", "8 H$_2$O$_2$"),
           ("nitrofluorobenzene", "C$_6$H$_4$FNO$_2$"), ("benzene", "C$_6$H$_6$")]
COLOUR = {"old_rule": "#d95f02", "new_rule": "#1b6ca8"}
LABEL = {"old_rule": "old rule", "new_rule": "new rule"}


def read(path):
    text = open(path, errors="replace").read()
    gap = float(re.findall(r"G0W0 HOMO-LUMO gap \(eV\):\s+([\d.]+)", text)[-1])
    return gap, float(re.search(r"grid optimization completed,.*?([\d.]+) s", text)[1])


results, figure = sys.argv[1:3]
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
height = 0.36
for i, (name, _) in enumerate(SYSTEMS):
    reference = read(os.path.join(results, "old_rule", "gw_" + name + "_r20.out"))[0]
    for k, rule in enumerate(COLOUR):
        gap, grid = read(os.path.join(results, rule, "gw_" + name + "_r7.out"))
        for ax, value in zip(axes, (grid, abs(gap - reference)*1000)):
            ax.barh(i + (k - 0.5)*height, value, height, color=COLOUR[rule], label=LABEL[rule] if i == 0 else None)
        print("%-20s %-9s grid %6.1f s gap %.3f eV reference %.3f eV" % (name, rule, grid, gap, reference))
axes[0].set_yticks(range(len(SYSTEMS)), [label for _, label in SYSTEMS])
axes[0].invert_yaxis()
for ax, title, panel in zip(axes, ("Grid optimization (s)", "Error of the G$_0$W$_0$ gap vs\n20 points per orbital (meV)"), "ab"):
    ax.set_xlabel(title)
    ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.grid(True, axis="x", color="0.85", linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_title("(%s)" % panel, loc="left", fontsize=9)
axes[0].legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, loc="lower right")
fig.tight_layout()
fig.savefig(figure, dpi=250)
