# 08-bs

Broken-symmetry torsion profile (requested by the supervisor, 2026-12-07): UKS single points with
`BrokenSym 1,1` on every point of both torsion branches of `03-scan` (`torsion`: 37 points, 180° → 0°;
`torsion_from75`: 4 points, 80–95°), ωB97X-D3/def2-TZVP, `DefGrid3 VeryTightSCF`, ORCA 6.1.1, 4 cores each.
Each job gives the triplet and the broken-symmetry (BS) singlet with their ⟨S²⟩. The geometries are the RKS-relaxed
scan points, not reoptimized.

Status: inputs generated, **not run yet** (ORCA is not available in the cloud session where they were prepared).
At 90° the same job took 10 min on 4 cores (`07-ts/torsion90/uks_bs.out`); points far from 90° should be
faster because the BS solution collapses to the closed-shell one.

## Procedure

```
python scripts/bs_inputs.py        # from the repo root -> 08-bs/{torsion,torsion_from75}/pNNN.xyz, pNNN.inp
cd 08-bs/torsion
for f in p*.inp; do /usr/local/bin/orca_6_1_1/orca $f > ${f%.inp}.out; done
cd ../torsion_from75                # same loop
cd ../..; python scripts/bs_plot.py # -> 08-bs/torsion_bs.dat, torsion_bs.png
```

Input (`p018.inp` = torsion 90°):
```
! UKS wB97X-D3 def2-TZVP DefGrid3 VeryTightSCF
%pal nprocs 4 end
%scf BrokenSym 1,1 end
* xyzfile 0 1 p018.xyz
```

`bs_plot.py` reads from each output:

- BS singlet: `FINAL SINGLE POINT ENERGY` (includes D3), last `Expectation value of <S**2>`;
- triplet: `E(High-Spin)` (SCF only) + `Dispersion correction` (same geometry), first `<S**2>`;
- projected singlet (Yamaguchi): E(S) = E(BS) + ⟨S²⟩BS / (⟨S²⟩T − ⟨S²⟩BS) · (E(BS) − E(T)).

Points without a finished output are left empty (NaN). Check: with `07-ts/torsion90/uks_bs.out` copied to
`torsion_from75/p002.out` (the 90° envelope geometry, identical to `07-ts/torsion90/torsion90.xyz`) the script gives
BS 151.54, triplet 132.82 kJ/mol (as in `07-ts`) and projected singlet 171.58 kJ/mol, ⟨S²⟩ 1.071 / 2.072.

## What to look at

- Where ⟨S²⟩BS becomes non-zero = where the RKS solution becomes unstable; outside that region BS = RKS.
- Whether the BS curve removes the cusp of the RKS envelope at 90° (crossing of the `torsion` and `torsion_from75`
  branches, `03-scan/NOTES.md`).
- The jump between 80° and 75° on the `torsion` branch (phenyl flip, −96 kJ/mol in RKS): does it persist in BS?
  It is a change of geometry (branch), so it should stay in all curves, since they share the RKS geometries.
