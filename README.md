# MDPreflight: OpenMM & MDAnalysis Structure Preflight Validator

A lightweight, zero-dependency preflight validator for PDB structures used in **OpenMM** simulations and **MDAnalysis** workflows.

## Features
- **Clash Detection:** Identifies atom pairs with interatomic distance $d < 0.8\text{ \AA}$ using spatial grid binning ($O(N)$ complexity) to prevent OpenMM CUDA/OpenCL `NaN` integrator crashes.
- **PBC Box Check:** Validates `CRYST1` unit cell dimensions.
- **Radius of Gyration ($R_g$):** Computes system compactness.

## Running Tests
```bash
python -m unittest test_md_preflight.py
```
