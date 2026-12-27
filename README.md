# RI-RS grid optimisation of molecules

Test cases for a CP2K pull request. RI-RS (real-space resolution of the identity) approximates the three-centre integrals (μν|P) by Σ_l ϕ_μ(r_l) ϕ_ν(r_l) Z_lP on grid points r_l. The positions of the grid points are optimised for every calculation. With the pull request, the grid of a molecule is optimised in two steps in Hartree-Fock calculations without periodic directions: at most 160 evaluations with small clusters (every cluster extends to the furthest atom bonded to its central atom; groups of atoms without a common cluster, usually molecules, have a minimisation of their own), then at most 40 evaluations with the clusters that the current CP2K master uses for all 200 evaluations. Negligible three-centre integrals and products of atomic orbitals are left out in d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|P); this holds for GW and RPA as well.

![Errors and run times](errors_and_times.png)

Commit of the current CP2K master: bd889df7c of 27 December 2026. All pairs of runs used the same number of MPI ranks and threads: 8 ranks x 8 threads for Hartree-Fock (two runs at the same time on one node with 128 cores), 16 x 8 for 64 H₂O, GW and RPA.

## Test cases

The list was fixed before the runs: 17 and 64 H₂O, 1-fluoro-4-nitrobenzene, benzene, 4 H₂O + 4 CH₃OH, two of each mirror image of CHFClBr, cisplatin with 4 H₂O, an OH radical with 4 H₂O, 8 H₂O₂ molecules with different dihedral angles, Cl⁻ with 8 H₂O, H₂O with the ghost atoms of a second H₂O. 17 H₂O with the small basis sets SZV-GTH and DZVP-GTH were added during the work, because a first version of the change failed for them. No case was removed. Four CHFClBr molecules stop in GW and RPA with both versions, see below the tables.

Hartree-Fock: cc-pVTZ-GTH-HF basis sets (Pt and Br: ccGRB-T), automatic RI basis with `RI_AO_RATIO` 4, default number of grid points (`_r7`, `RS_AO_RATIO` 7) and `RS_AO_RATIO` 12 (`_r12`). `_exact`: four-centre integrals without RI, the reference of the errors below. `_r20`: `RS_AO_RATIO` 20 with the current CP2K master; its difference from `_exact` is an estimate of the error of the RI basis.

G₀W₀@PBE (`gw_`) and RPA@PBE (`rpa_`): aug-TZVP-MOLOPT-GTH-tier-2 basis sets; the reference is `RS_AO_RATIO` 20 with the current CP2K master. GW and RPA keep the grid optimisation of the current CP2K master. In a test with the two steps (`results/new_clusters_for_GW_and_RPA/`), the G₀W₀ gap of 8 H₂O₂ molecules was 0.11 eV away from the reference instead of 0.01 eV.

## Files

- `inputs/`, `results/master/`, `results/pull_request/` (compressed outputs)
- `results/*_other_layouts/`: other numbers of MPI ranks and OpenMP threads
- `results/memory/`: memory measurements for 8 H₂O₂ in G₀W₀
- `scripts/`: `make_inputs.py` (inputs), `table.py` (tables below), `figure.py`

## Hartree-Fock

Errors relative to `_exact`; 1 mHa = 27.2 meV.

| System | RS_AO_RATIO | grid points | E error (mHa), master | E error (mHa), PR | grid time (s), master | PR | total time (s), master | PR | memory per rank (MiB), master | PR |
|---|---|---|---|---|---|---|---|---|---|---|
| 17 H2O | 7 (default) | 6783 | 1.76 | 1.85 | 75.9 | 28.2 | 159 | 111 | 1676 | 1648 |
| 17 H2O | 12 | 11628 | 0.40 | 0.66 | 112.7 | 46.0 | 199 | 128 | 1981 | 2018 |
| 64 H2O | 7 (default) | 25536 | 8.43 | 7.11 | 175.4 | 59.6 | 787 | 612 | 2356 | 2313 |
| 64 H2O | 12 | 43776 | 1.30 | 2.05 | 358.2 | 101.5 | 1286 | 960 | 3193 | 3218 |
| 17 H2O, SZV-GTH | 7 (default) | 714 | 14.79 | 13.23 | 1.0 | 0.3 | 32 | 32 | 1190 | 1190 |
| 17 H2O, SZV-GTH | 12 | 1224 | 14.46 | 14.51 | 0.3 | 0.4 | 30 | 32 | 1194 | 1194 |
| 17 H2O, DZVP-GTH | 7 (default) | 2737 | 2.41 | 0.19 | 8.7 | 2.3 | 53 | 42 | 1279 | 1274 |
| 17 H2O, DZVP-GTH | 12 | 4692 | 1.60 | 1.28 | 6.7 | 4.0 | 46 | 45 | 1372 | 1383 |
| benzene | 7 (default) | 1806 | -0.01 | 0.02 | 14.3 | 14.2 | 24 | 23 | 634 | 580 |
| benzene | 12 | 3096 | -0.01 | -0.01 | 5.8 | 6.3 | 16 | 17 | 669 | 622 |
| 1-fluoro-4-nitrobenzene | 7 (default) | 2422 | 0.42 | 0.99 | 15.4 | 15.4 | 41 | 42 | 799 | 757 |
| 1-fluoro-4-nitrobenzene | 12 | 4152 | -0.07 | -0.07 | 13.4 | 15.0 | 39 | 43 | 850 | 809 |
| 4 H2O + 4 CH3OH | 7 (default) | 4788 | 2.44 | 1.97 | 33.0 | 20.0 | 71 | 57 | 981 | 951 |
| 4 H2O + 4 CH3OH | 12 | 8208 | 0.83 | 0.71 | 34.1 | 22.2 | 84 | 68 | 1048 | 1037 |
| 4 CHFClBr (both mirror images) | 7 (default) | 3640 | 1.92 | 2.79 | 14.9 | 17.3 | 40 | 42 | 961 | 925 |
| 4 CHFClBr (both mirror images) | 12 | 6240 | 1.08 | 0.90 | 17.1 | 23.0 | 45 | 51 | 1008 | 962 |
| cisplatin + 4 H2O | 7 (default) | 3353 | 3.65 | 0.84 | 66.9 | 51.9 | 137 | 123 | 1871 | 1677 |
| cisplatin + 4 H2O | 12 | 5748 | 0.90 | 1.01 | 153.7 | 76.5 | 226 | 149 | 2008 | 1804 |
| OH radical + 4 H2O | 7 (default) | 1897 | -0.35 | 0.41 | 27.8 | 9.1 | 90 | 72 | 790 | 746 |
| OH radical + 4 H2O | 12 | 3252 | 0.31 | 0.27 | 26.0 | 15.5 | 88 | 76 | 829 | 793 |
| 8 H2O2 (different angles) | 7 (default) | 4816 | 1.50 | 2.72 | 32.8 | 26.1 | 75 | 68 | 968 | 930 |
| 8 H2O2 (different angles) | 12 | 8256 | 1.03 | 0.87 | 25.0 | 30.3 | 69 | 73 | 1097 | 1090 |
| Cl- + 8 H2O | 7 (default) | 3395 | -0.22 | 0.53 | 42.1 | 11.8 | 68 | 39 | 905 | 863 |
| Cl- + 8 H2O | 12 | 5820 | 0.45 | 0.55 | 45.7 | 24.7 | 75 | 52 | 954 | 906 |
| H2O + ghost H2O | 7 (default) | 798 | -0.51 | 0.56 | 8.0 | 4.7 | 16 | 13 | 649 | 615 |
| H2O + ghost H2O | 12 | 1368 | 0.07 | 0.07 | 6.6 | 4.4 | 14 | 12 | 660 | 624 |

## G₀W₀@PBE

| System | RS_AO_RATIO | grid points | gap error (meV), master | gap error (meV), PR | grid time (s), master | PR | total time (s), master | PR | memory per rank (MiB), master | PR |
|---|---|---|---|---|---|---|---|---|---|---|
| benzene | 7 (default) | 3234 | 1.00 | 1.00 | 49.4 | 52.0 | 104 | 105 | 860 | 756 |
| 1-fluoro-4-nitrobenzene | 7 (default) | 4424 | 39.00 | 39.00 | 112.0 | 111.3 | 228 | 241 | 1019 | 909 |
| 4 H2O + 4 CH3OH | 7 (default) | 8400 | 3.00 | 3.00 | 248.0 | 248.3 | 515 | 505 | 1383 | 1260 |
| OH radical + 4 H2O | 7 (default) | 3339 | 38.00 | 38.00 | 214.3 | 208.8 | 438 | 428 | 1057 | 1085 |
| 8 H2O2 (different angles) | 7 (default) | 8624 | 9.00 | 9.00 | 261.5 | 262.3 | 533 | 526 | 1061 | 1315 |
| Cl- + 8 H2O | 7 (default) | 5978 | 233.00 | 233.00 | 324.2 | 317.6 | 478 | 466 | 1086 | 1020 |

## RPA@PBE

| System | RS_AO_RATIO | grid points | E error (mHa), master | E error (mHa), PR | grid time (s), master | PR | total time (s), master | PR | memory per rank (MiB), master | PR |
|---|---|---|---|---|---|---|---|---|---|---|
| 17 H2O | 7 (default) | 11900 | 86.94 | 86.94 | 604.0 | 605.1 | 1057 | 985 | 2277 | 2223 |
| benzene | 7 (default) | 3234 | 0.66 | 0.66 | 48.1 | 51.0 | 97 | 100 | 1120 | 1005 |
| 1-fluoro-4-nitrobenzene | 7 (default) | 4424 | 1.69 | 1.70 | 112.8 | 115.5 | 211 | 214 | 1379 | 1246 |
| 4 H2O + 4 CH3OH | 7 (default) | 8400 | 12.19 | 12.19 | 240.6 | 251.4 | 448 | 443 | 1630 | 1525 |
| OH radical + 4 H2O | 7 (default) | 3339 | 15.61 | 15.61 | 212.4 | 212.5 | 425 | 420 | 1418 | 1341 |
| 8 H2O2 (different angles) | 7 (default) | 8624 | 10.54 | 10.54 | 282.2 | 267.3 | 472 | 457 | 1269 | 1518 |
| Cl- + 8 H2O | 7 (default) | 5978 | 39.38 | 39.38 | 325.2 | 317.7 | 440 | 429 | 1431 | 1326 |

The four CHFClBr molecules stop in GW and RPA with both versions (AUTO_RI: "conditioned atom-local eigensolver failed"), an error that cp2k/cp2k#7484 fixes. For the G₀W₀ gap of 17 H₂O, the reference with `RS_AO_RATIO` 20 is still missing; the gap with the default number of grid points is 8.208 eV with the current CP2K master and 8.208 eV with the pull request. The pull request does not change the grid of GW and RPA, so only the default number of grid points was run with it.

## Numbers of MPI ranks and OpenMP threads (Hartree-Fock, default number of grid points)

| System | ranks x threads | energy (Ha), master | energy (Ha), PR | grid time (s), master | PR | total time (s), master | PR |
|---|---|---|---|---|---|---|---|
| H2O + ghost H2O | 1 x 1 | -16.909392 | -16.908276 | 69.0 | 27.1 | 85.1 | 43.3 |
| H2O + ghost H2O | 1 x 2 | -16.909421 | -16.908323 | 37.1 | 14.5 | 53.0 | 31.0 |
| H2O + ghost H2O | 1 x 4 | -16.909380 | -16.908358 | 19.6 | 8.0 | 35.1 | 24.0 |
| H2O + ghost H2O | 1 x 8 | -16.909353 | -16.908316 | 10.8 | 4.8 | 24.8 | 18.3 |
| H2O + ghost H2O | 2 x 1 | -16.909488 | -16.908288 | 35.5 | 13.6 | 49.5 | 29.1 |
| H2O + ghost H2O | 4 x 1 | -16.909474 | -16.908323 | 19.9 | 7.7 | 31.7 | 19.8 |
| H2O + ghost H2O | 8 x 1 | -16.909464 | -16.908326 | 12.6 | 5.0 | 23.3 | 15.5 |
| Cl- + 8 H2O | 4 x 8 | -150.044200 | -150.043745 | 57.7 | 18.3 | 95.3 | 57.3 |
| Cl- + 8 H2O | 8 x 4 | -150.042904 | -150.043534 | 50.1 | 13.2 | 78.6 | 40.7 |
| Cl- + 8 H2O | 32 x 1 | -150.043376 | -150.043956 | 60.5 | 15.3 | 83.9 | 35.3 |
| 64 H2O | 1 node, 16 x 8 | -1082.537364 | -1082.538679 | 175.4 | 59.6 | 786.6 | 612.4 |
| 64 H2O | 4 nodes, 64 x 8 | -1082.539101 | -1082.538679 | 23.0 | 7.6 | 182.9 | 157.1 |

## Memory

The tables contain the line "Estimated peak process memory" of CP2K. It is the resident memory at a few points of the run, not the real peak, and it contains memory that the program has already freed but the memory allocator still holds. It rises for 8 H₂O₂ in GW and RPA. For G₀W₀ of this system, the memory was therefore measured in separate runs: the peak of every process with GNU time, and the memory of all 16 processes together every second. "Fixed allocator thresholds": `MALLOC_TRIM_THRESHOLD_=131072` and `MALLOC_MMAP_THRESHOLD_=131072`, which reduces the amount of freed memory that the allocator holds.

| | Current CP2K master | Pull request |
|---|---|---|
| Default settings: largest peak of a process (GB) | 1.49 | 1.44 |
| Default settings: peak of all processes together (GB) | 19.8 | 21.3 |
| Fixed allocator thresholds: largest peak of a process (GB) | 1.27 | 1.14 |
| Fixed allocator thresholds: peak of all processes together (GB) | 16.8 | 14.6 |

The largest peak of a process decreases with both settings. The peak of all processes together increases with the default settings and decreases with fixed thresholds.
