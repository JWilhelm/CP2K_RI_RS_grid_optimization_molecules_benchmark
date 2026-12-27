"""Figure of the pull request: error of the Hartree-Fock energy and run time with the default RS_AO_RATIO. Run in the main folder."""
import sys; sys.path.insert(0, "scripts")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from table import rows
EV = 27.211386
NAMES = {"w17": "17 H$_2$O", "w64": "64 H$_2$O", "benzene": "Benzene", "nitrofluorobenzene": "1-Fluoro-4-nitrobenzene", "water_methanol": "4 H$_2$O + 4 CH$_3$OH",
  "mirror_images": "4 CHFClBr", "cisplatin_water": "Cisplatin + 4 H$_2$O", "OH_radical_water": "OH radical + 4 H$_2$O", "H2O2_conformers": "8 H$_2$O$_2$",
  "chloride_water": "Cl$^-$ + 8 H$_2$O", "water_ghost": "H$_2$O + ghost H$_2$O"}
data = [(NAMES[s], abs(a["E"] - e["E"])*EV*1000, abs(b["E"] - e["E"])*EV*1000, a["total"], b["total"]) for s, r, e, a, b in rows("hf") if r == "r7" and s in NAMES]
data.sort(key=lambda d: d[3])
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9, "axes.linewidth": 0.7})
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.9), sharey=True)
y = range(len(data))
for k, (i, j, label, step) in enumerate([(1, 2, "|Error of the total energy| (meV)", 50), (3, 4, "Run time (s)", 200)]):
    ax[k].barh([v + 0.2 for v in y], [d[i] for d in data], 0.38, color="0.6", label="Current CP2K master")
    ax[k].barh([v - 0.2 for v in y], [d[j] for d in data], 0.38, color="#0072B2", label="This pull request")
    ax[k].set_xlabel(label); ax[k].xaxis.set_major_locator(MultipleLocator(step)); ax[k].set_axisbelow(True)
    ax[k].grid(True, axis="x", color="0.85", linewidth=0.5); ax[k].tick_params(axis="y", length=0)
    ax[k].text(-0.02, 1.03, "(a)" if k == 0 else "(b)", transform=ax[k].transAxes, ha="right", fontweight="bold")
ax[0].set_yticks(list(y), [d[0] for d in data])
ax[1].legend(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, loc="lower right")
fig.tight_layout(); fig.savefig("errors_and_times.png", dpi=200)
