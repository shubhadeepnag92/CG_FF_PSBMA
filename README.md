# PSBMA Refined CG force field

## Parameters

- `bonded.prm`: bonded parameters.
- `refined_CG.prm`: Refined CG nonbonded parameters, including NBFIX.

Use `bonded.prm` together with `refined_CG.prm` for the Refined CG model.

## Generate a structure

Run the appropriate Python 3 program:

```text
python linear_generator.py
python bottlebrush_generator.py
python dendrimer_generator.py
```

The linear program asks for backbone length (DP). Set `Nbb` and `Nsc` in the bottlebrush program. The dendrimer program generates G1-G5. All bead charges are zero.

## Generate PDB and PSF

1. Rename the selected generated PDB to `output.pdb`.
2. Rename its matching `.top` file to `topology` (no extension).
3. Place both files with `relaxmonomer.pgn` in the same directory.
4. Run `relaxmonomer.pgn` with NAMD where psfgen is available.

The PGN generates angles and writes `relaxafterpgn.pdb` and `relaxafterpgn.psf`.
