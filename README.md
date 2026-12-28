# RI-RS grid optimization: atomic clusters

Test calculations for the pull request [cp2k/cp2k#7501](https://github.com/cp2k/cp2k/pull/7501). CP2K optimizes the grid points of RI-RS (real-space resolution of the identity) for every atom in a small cluster of atoms around it. The pull request changes the rule that picks the atoms of these clusters.

- **Old rule**: all atoms within 1.4 times the distance of the nearest atom, at most 8 atoms. Hydrogen is ignored in the search for the nearest atom of all other elements.
- **New rule**: the bonded atoms (distance up to 1.3 times the sum of the covalent radii), at least the three nearest atoms together with all atoms at the same distance as the third one, at most 8 atoms.

Both programs were built from the same CP2K master of 28 December 2026 (commit 302ae76d1), without and with the pull request. The references without RI and the runs with 12 grid points per atomic orbital and the old rule used the CP2K master of 27 December 2026 (commit bd889df7c), which gives the same energies for these systems. All runs: one node with two AMD EPYC 7763 (128 cores), several calculations at the same time on separate cores.

## Molecules, Hartree-Fock

![Molecules](molecules.png)

8 MPI ranks x 8 threads, cc-pVTZ-GTH-HF basis sets (Pt and Br: ccGRB-T), default number of grid points. (a) Time of the grid optimization. (b) Total run time. (c) Error of the total energy with respect to Hartree-Fock with four-centre integrals (`results/molecules/exact`).

The grid optimization is faster for the systems with water, where the old rule gave clusters of 8 atoms. It is slower for CHFClBr, 1-fluoro-4-nitrobenzene and benzene: a hydrogen atom bonded to carbon had one neighbour in its cluster with the old rule and has three with the new rule.

Calculations for 49 crystals and G₀W₀ calculations of molecules are running and will be added.

## Silicon cluster Si₄₅H₅₆, G₀W₀@PBE

Both rules give the same G₀W₀ gap, 5.813 eV (reference with 20 grid points per atomic orbital: 5.816 eV).

## Files

- `inputs/molecules/`, `inputs/crystals/`, `inputs/Si45H56/`
- `results/molecules/`, `results/Si45H56/`: CP2K outputs of the old and the new rule and of the references without RI. `_r7`: default number of grid points (7 per atomic orbital), `_r12`: 12 per atomic orbital
- `scripts/`: `figure_molecules.py`
