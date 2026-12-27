"""Inputs of the test list (fixed on 27 Dec 2026 before the first run). Usage: make_inputs.py <folder>
Hartree-Fock, cc-pVTZ-GTH-HF: <case>_exact (four-centre integrals), <case>_r7 (default RS_AO_RATIO), <case>_r12.
G0W0@PBE and RPA@PBE, aug-TZVP-MOLOPT-GTH tier 2 : gw_<case>_r7, _r12, _r20 (r20 with the current master: reference)."""
import sys, os, re
import numpy as np
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
S = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(1)

def coord(f):
    t = open(f).read(); b = t[t.index("&COORD")+6:t.index("&END COORD")]
    return [(l.split()[0], np.array(l.split()[1:4], float)) for l in b.strip().splitlines()]
def xyz(f): return [(l.split()[0], np.array(l.split()[1:4], float)) for l in open(f).read().splitlines()[2:] if l.split()]
def rot():
    q, r = np.linalg.qr(rng.normal(size=(3, 3))); q = q*np.sign(np.diag(r))
    return q if np.linalg.det(q) > 0 else q*[-1, 1, 1]
def place(mols, d):
    """molecules, each randomly rotated, on the points of a cubic lattice with distance d (Angstrom)"""
    res = []; n = int(np.ceil(len(mols)**(1/3)))
    pts = [np.array([i, j, k])*d for i in range(n) for j in range(n) for k in range(n)]
    for m, p in zip(mols, pts):
        R = rot(); c = np.mean([r for _, r in m], axis=0); res += [(e, R@(r-c)+p) for e, r in m]
    return res
def zmat(a, b, c, r, th, ph):
    """position at distance r from c, angle th with b, dihedral ph with a"""
    th, ph = np.radians([th, ph]); bc = (c-b)/np.linalg.norm(c-b); n = np.cross(b-a, bc); n /= np.linalg.norm(n); m = np.cross(n, bc)
    return c + r*(-np.cos(th)*bc + np.sin(th)*np.cos(ph)*m + np.sin(th)*np.sin(ph)*n)

w17 = coord(f"{S}/runs/w17_exact.inp"); w64 = coord(f"{S}/runs/w64_exact.inp")
ben = [(e, r*np.array([np.cos(np.pi*i/3), np.sin(np.pi*i/3), 0])) for e, r in (("C", 1.394), ("H", 2.479)) for i in range(6)]
O, H0 = np.zeros(3), np.array([-0.45, 0.85, 0.])
meoh = [("O", O), ("H", np.array([0.956, 0., 0.]))]
C = 1.427*np.array([np.cos(np.radians(108.9)), np.sin(np.radians(108.9)), 0]); meoh.append(("C", C))
meoh += [("H", zmat(meoh[1][1], O, C, 1.095, 110.3, p)) for p in (180, 61, -61)]
wat = [("O", O), ("H", np.array([.7572, .5865, 0])), ("H", np.array([-.7572, .5865, 0]))]
t = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/np.sqrt(3)
hand = [("C", O)] + [(e, r*v) for e, r, v in zip(("H", "F", "Cl", "Br"), (1.08, 1.36, 1.76, 1.94), t)]
mirror = [(e, r*[1, 1, 1] if e == "C" else np.array([r[1], r[0], r[2]])) for e, r in hand]
def h2o2(dih):
    a, b = O, np.array([1.45, 0, 0]); h1 = 0.965*np.array([np.cos(np.radians(100)), np.sin(np.radians(100)), 0])
    return [("O", a), ("O", b), ("H", h1), ("H", zmat(h1, a, b, 0.965, 100, dih))]
pt = xyz(f"{S}/../1013_metal_reaction/water_cluster/structures/re_m3_1.xyz")
cen = np.mean([r for _, r in w17], axis=0); near = sorted(range(0, 51, 3), key=lambda i: np.linalg.norm(w17[i][1]-cen))
cl5 = [a for i in near[:9] for a in w17[i:i+3]]
oh = cl5[:2] + cl5[3:15]                     # one H atom removed: OH radical and 4 H2O
chloride = [("Cl", cl5[0][1])] + cl5[3:]     # Cl- instead of the central H2O, 8 H2O
dimer = w17[near[0]:near[0]+3] + w17[near[1]:near[1]+3]
ghost = dimer[:3] + [(e+"_ghost", r) for e, r in dimer[3:]]
cases = {  # name: atoms, charge, multiplicity
 "w17": (w17, 0, 1), "w64": (w64, 0, 1), "benzene": (ben, 0, 1), "nitrofluorobenzene": (xyz(f"{S}/../1012_snar_workflow/g_arf.xyz"), 0, 1),
 "water_methanol": (place([wat, meoh]*4, 4.0), 0, 1), "mirror_images": (place([hand, mirror, hand, mirror], 5.5), 0, 1),
 "cisplatin_water": (pt, 0, 1), "OH_radical_water": (oh, 0, 2), "H2O2_conformers": (place([h2o2(x) for x in (100, 107, 112, 117, 124, 180, 112, 60)], 4.0), 0, 1),
 "chloride_water": (chloride, -1, 1), "water_ghost": (ghost, 0, 1)}
q = dict(H=1, C=4, N=5, O=6, F=7, Cl=7, Br=7, Pt=18)

def write(name, atoms, charge, mult, xc, files, basis, pot, eps_scf, extra="", prop="", schwarz=""):
    r = np.array([a[1] for a in atoms]); L = 24.0 if name.startswith("w17") else max(np.ceil((r.max(0)-r.min(0)).max()+10.0), 14.0)
    if name.startswith("w64"): L = float(re.search(r"ABC\s+([\d.]+)", open(f"{S}/runs/w64_exact.inp").read()).group(1))
    r = r - (r.max(0)+r.min(0))/2 + L/2
    kinds = ""
    for e in sorted({a[0] for a in atoms}):
        el = e.split("_")[0]
        kinds += f"    &KIND {e}\n      ELEMENT {el}\n      BASIS_SET {basis(el)}\n" + (f"      GHOST\n      ELEC_CONF {dict(H='1', O='2 4')[el]}\n" if "ghost" in e else f"      POTENTIAL {pot(el)}\n") + "    &END KIND\n"
    cut = 600 if any(a[0] == "Pt" for a in atoms) else (300 if "exact" in name or "GTH-HF" in basis("H") else 500)
    open(f"{out}/{name}.inp", "w").write(f"""&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT {name}
  RUN_TYPE ENERGY
  &TIMINGS
    THRESHOLD 0.001
  &END TIMINGS
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
{files}    CHARGE {charge}
    MULTIPLICITY {mult}
{"    UKS" + chr(10) if mult > 1 else ""}    &MGRID
      CUTOFF {cut}
      REL_CUTOFF 60
    &END MGRID
    &POISSON
      PERIODIC NONE
      POISSON_SOLVER WAVELET
    &END POISSON
    &QS
      EPS_DEFAULT 1.0E-14
      MIN_PAIR_LIST_RADIUS -1
    &END QS
    &SCF
      ADDED_MOS -1
      EPS_SCF {eps_scf}
      MAX_SCF 200
      SCF_GUESS ATOMIC
{extra}    &END SCF
    &XC
{xc}    &END XC
  &END DFT
{prop}  &SUBSYS
    &CELL
      ABC {L} {L} {L}
      PERIODIC NONE
    &END CELL
    &COORD
""" + "".join(f"      {e} {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}\n" for (e, _), x in zip(atoms, r)) + f"""    &END COORD
{kinds}  &END SUBSYS
&END FORCE_EVAL
""")

def rirs(ri, ratio, ind):
    s = "&AUTO_RI\n" + (f"  RI_AO_RATIO {ri}\n" if ri else "") + "&END AUTO_RI\n&GRID_OPTIMIZATION\n" + (f"  RS_AO_RATIO {ratio}\n" if ratio else "") + "&END GRID_OPTIMIZATION\n"
    return "".join(" "*ind + l + "\n" for l in s.splitlines())
for n, (at, ch, mu) in cases.items():
    f = ("    BASIS_SET_FILE_NAME BASIS_ccGTH\n    BASIS_SET_FILE_NAME BASIS_ccGRB_UZH\n    BASIS_SET_FILE_NAME BASIS_ADD\n    POTENTIAL_FILE_NAME HF_POTENTIALS\n")
    f = f.replace("    BASIS_SET_FILE_NAME BASIS_ADD\n", "")
    basis = lambda e: f"ccGRB-T-q{q[e]}" if e in ("Pt", "Br") else f"cc-pVTZ-GTH-HF-q{q[e]}"
    pot = lambda e: f"GTH-HF-q{q[e]}"
    head = "      &HF\n        FRACTION 1.0\n        &INTERACTION_POTENTIAL\n          POTENTIAL_TYPE COULOMB\n        &END INTERACTION_POTENTIAL\n"
    tail = "      &END HF\n      &XC_FUNCTIONAL NONE\n      &END XC_FUNCTIONAL\n"
    scf = "      EPS_DIIS 10.0\n"
    write(n+"_exact", at, ch, mu, head+f"        &SCREENING\n          EPS_SCHWARZ {'1.0E-9' if n=='w64' else '1.0E-10'}\n        &END SCREENING\n        &MEMORY\n          MAX_MEMORY {20000 if n=='w64' else 6000}\n        &END MEMORY\n"+tail, f, basis, pot, "1.0E-6", scf)
    for lab, ra in (("r7", None), ("r12", 12)):
        write(f"{n}_{lab}", at, ch, mu, head+"        &RI_RS\n          REGULARIZATION_RI 1.0E-5\n          EPS_FILTER 1.0E-12\n"+rirs(4, ra, 10)+"        &END RI_RS\n"+tail, f, basis, pot, "1.0E-6", scf)
# G0W0@PBE and RPA@PBE of molecules
f = "    BASIS_SET_FILE_NAME BASIS_AUG_MOLOPT_GTH\n    POTENTIAL_FILE_NAME GTH_POTENTIALS\n"
pbe = "      &XC_FUNCTIONAL PBE\n      &END XC_FUNCTIONAL\n"
for n in ("benzene", "nitrofluorobenzene", "water_methanol", "mirror_images", "H2O2_conformers", "OH_radical_water", "chloride_water", "w17"):
    at, ch, mu = cases[n]
    basis = lambda e: f"aug-TZVP-MOLOPT-GTH-q{q[e]}-tier-2"; pot = lambda e: f"GTH-PBE-q{q[e]}"
    for lab, ra in (("r7", None), ("r12", 12), ("r20", 20)):
        write(f"gw_{n}_{lab}", at, ch, mu, pbe, f, basis, pot, "1.0E-6", "", "  &PROPERTIES\n    &BANDSTRUCTURE\n      &GW\n        &RI_RS\n" + rirs(None, ra, 10) + "        &END RI_RS\n      &END GW\n    &END BANDSTRUCTURE\n  &END PROPERTIES\n")
        write(f"rpa_{n}_{lab}", at, ch, mu, "      &WF_CORRELATION\n        &RI_RS_RPA\n          &RI_RS\n" + rirs(None, ra, 12) + "          &END RI_RS\n        &END RI_RS_RPA\n      &END WF_CORRELATION\n" + pbe, f, basis, pot, "1.0E-6")
