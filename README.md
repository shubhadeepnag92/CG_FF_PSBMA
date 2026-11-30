# PSBMA coarse-grained force field

## Parameters

- `bonded.prm`: bonded parameters.
- `ff_seta.prm`: nonbonded set A, including NBFIX.
- `ff_setb.prm`: nonbonded set B, including NBFIX.

Use the bonded parameters with one nonbonded set.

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
