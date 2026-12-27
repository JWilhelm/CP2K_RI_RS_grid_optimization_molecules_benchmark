"""Table of all test cases from the CP2K outputs in results/<version>/. Usage: table.py [hf|gw|rpa] (default hf), run in the main folder.
Reference of the energies: Hartree-Fock with four-centre integrals (hf); RS_AO_RATIO 20 with the current CP2K master (gw, rpa)."""
import gzip, os, re, sys
SYSTEMS = {"w17": "17 H2O", "w64": "64 H2O", "w17szv": "17 H2O, SZV-GTH", "w17dzvp": "17 H2O, DZVP-GTH", "benzene": "benzene", "nitrofluorobenzene": "1-fluoro-4-nitrobenzene",
  "water_methanol": "4 H2O + 4 CH3OH", "mirror_images": "4 CHFClBr (both mirror images)", "cisplatin_water": "cisplatin + 4 H2O", "OH_radical_water": "OH radical + 4 H2O",
  "H2O2_conformers": "8 H2O2 (different angles)", "chloride_water": "Cl- + 8 H2O", "water_ghost": "H2O + ghost H2O"}
def read(version, name):
    f = f"results/{version}/{name}.out"
    if os.path.exists(f): t = open(f, errors="replace").read()
    elif os.path.exists(f + ".gz"): t = gzip.open(f + ".gz", "rt", errors="replace").read()
    else: return None
    if "PROGRAM ENDED" not in t: return None
    last = lambda p: (re.findall(p, t) or [None])[-1]
    num = lambda x: None if x is None else float(x)
    timing = lambda r: num(last(rf"\n {r} +\d+ +[\d.]+ +[\d.]+ +[\d.]+ +[\d.]+ +([\d.]+)"))
    return dict(E=num(last(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*\n")), total=timing("CP2K"), grid=timing("optimize_ri_rs_grid"), points=last(r"Total grid points used for RI-RS: +(\d+)"),
      mem=num(last(r"Estimated peak process memory \[MiB\] +(\d+)")), error=last(r"Normalized 3C error: +(\S+)"), gap=num(last(r"G0W0 HOMO-LUMO gap \(eV\): +(-?\d+\.\d+)")))
def rows(mode="hf"):
    p = "" if mode == "hf" else mode + "_"
    for s in SYSTEMS:
        ref = read("master", p + s + ("_exact" if mode == "hf" else "_r20"))
        if ref is None: continue
        for r in ("r7", "r12"):
            a, b = read("master", f"{p}{s}_{r}"), read("pull_request", f"{p}{s}_{r}")
            if a and b: yield s, r, ref, a, b
if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "hf"
    q = "E error (mHa)" if mode != "gw" else "gap error (meV)"
    print(f"| System | RS_AO_RATIO | grid points | {q}, master | {q}, PR | grid time (s), master | PR | total time (s), master | PR | memory per rank (MiB), master | PR |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for s, r, ref, a, b in rows(mode):
        d = (lambda x: (x["E"] - ref["E"])*1000) if mode != "gw" else (lambda x: (x["gap"] - ref["gap"])*1000)
        print(f"| {SYSTEMS[s]} | {'7 (default)' if r == 'r7' else 12} | {a['points']} | {d(a):.2f} | {d(b):.2f} | {a['grid']:.1f} | {b['grid']:.1f} | {a['total']:.0f} | {b['total']:.0f} | {a['mem']:.0f} | {b['mem']:.0f} |")
