"""Total energy of rotated crystals, old and new rule. usage: python3 figure_rotated.py <results folder> <figure.png>
<results folder>/<crystal>/ contains old_rule_<k>.out and new_rule_<k>.out, k = 0 (not rotated) to 3 (random rotations)"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9})
CRYSTALS = [("Al.fcc", "Al"), ("Na.bcc", "Na"), ("Mg.hcp", "Mg"), ("MgCl2.R-3m", "MgCl$_2$")]
COLOUR = {"old_rule": "#d95f02", "new_rule": "#1b6ca8"}
LABEL = {"old_rule": "old rule", "new_rule": "new rule"}
HARTREE_IN_MEV = 27211.386


def energy_per_atom(path):
    text = open(path, errors="replace").read()
    assert "PROGRAM ENDED" in text and "SCF run NOT converged" not in text, path
    return float(re.findall(r"ENERGY\|.*?(-?\d+\.\d+)\s*$", text, re.M)[-1])*HARTREE_IN_MEV/int(re.search(r"- Atoms:\s+(\d+)", text)[1])


results, figure = sys.argv[1:3]
fig, ax = plt.subplots(figsize=(3.4, 2.6))
for i, (name, _) in enumerate(CRYSTALS):
    for k, rule in enumerate(COLOUR):
        energy = [energy_per_atom(os.path.join(results, name, "%s_%d.out" % (rule, j))) for j in range(4)]
        change = [e - energy[0] for e in energy[1:]]
        ax.plot([i + 0.25*(k - 0.5)]*3, change, "o", ms=4, color=COLOUR[rule], label=LABEL[rule] if i == 0 else None)
        print("%-12s %-9s energy change by rotation (meV/atom):" % (name, rule), *["%.3f" % c for c in change])
ax.set_xticks(range(len(CRYSTALS)), [label for _, label in CRYSTALS])
ax.set_ylabel("Energy change by rotation\n(meV per atom)")
ax.yaxis.set_major_locator(MultipleLocator(1))
ax.grid(True, color="0.85", linewidth=0.5)
ax.set_axisbelow(True)
ax.legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, loc="lower left")
fig.tight_layout()
fig.savefig(figure, dpi=250)
