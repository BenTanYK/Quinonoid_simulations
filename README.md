# Quinonoid simulations

Input files and scripts to reproduce the molecular dynamics simulations
reported in the supporting information of *"Discovery of cryptic C-C bond forming activity within the pyridoxal-5’-phosphate (PLP) transaminase biocatalyst family"*.

The simulations model the PLP-derived **quinonoid intermediate** bound in the
active site of two transaminases:

| key | enzyme | PDB |
|------|------------------------------------------------------|------|
| `arr`  | *Arthrobacter* sp. (R)-selective transaminase (fold type IV) | 5FR9 |
| `cvta` | *Chromobacterium violaceum* ω-transaminase (fold type I)     | 4A6T |

The ligand is modelled as the ketoenamine tautomer of the quinonoid: the
Schiff-base nitrogen is protonated, the C3 oxygen is the phenolate, and the
5'-phosphate is the dianion, giving a net ligand charge of **-2**.

## Requirements

* [BioSimSpace](https://biosimspace.openbiosim.org/) with AmberTools
  (system preparation and equilibration)
* [OpenMM](https://openmm.org/) (production MD)
* An NVIDIA GPU with CUDA

A working environment can be created with:

```bash
conda create -n quinonoid -c conda-forge -c openbiosim biosimspace openmm ambertools
conda activate quinonoid
```

## Repository layout

```
inputs/arr/        ligand.sdf, protein.pdb   -- starting structures for ArR
inputs/cvta/       ligand.sdf, protein.pdb   -- starting structures for CvTA
scripts/           equilibration.py, productionMD.py
```

`protein.pdb` is the crystallographic dimer with hydrogens added, stripped of
waters and of the crystallographic cofactor. `ligand.sdf` is the docked
quinonoid, in the same coordinate frame as the protein.

## Running

**Run both scripts from the base directory of this repository**, not from
`scripts/`. All paths are relative to the repository root.

### 1. Equilibration

```bash
python scripts/equilibration.py arr      # or: cvta
```

This parameterises the ligand with GAFF2 and the protein with ff14SB,
solvates the complex in a cubic TIP3P box with 12 A padding and 0.15 M NaCl,
then equilibrates it in four stages:

1. 10,000 steps of energy minimisation
2. 200 ps heating from 1 K to 300 K, backbone restrained
3. 200 ps NVT at 300 K
4. 500 ps NPT at 300 K and 1 atm

It writes the equilibrated system to `inputs/<system>/complex_equil.prm7`
and `.rst7`, which the production script reads. Expect a few hours on one
GPU.

### 2. Production MD

```bash
python scripts/productionMD.py 1 arr     # replicate number, then system
```

Each call runs **1 us** of unrestrained MD at 300 K with a 4 fs timestep
(hydrogen mass repartitioning, constrained X-H bonds, PME electrostatics with
a 1 nm cutoff), writing to `results/<system>/run<n>/`:

* `traj.dcd`  -- coordinates every 400 ps (2500 frames)
* `system.csv` -- energies, temperature, volume and density every 200 ps

Five independent replicates were run per enzyme, so the results in the paper
come from:

```bash
for n in 1 2 3 4 5; do
    python scripts/productionMD.py $n arr
    python scripts/productionMD.py $n cvta
done
```

Each replicate takes roughly a day on a modern GPU. The replicates are
independent and can be run in parallel.
