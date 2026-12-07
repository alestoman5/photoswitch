# 05-zindo

ZINDO/S + CIS (2 singlet roots) single points on the lower-envelope geometries of `03-scan`
(37 torsion points, 25 inversion points), ORCA 6.1.1, 1 core, < 1 s per point.

## Procedure

Run from `05-zindo/`:
```
for d in torsion inversion; do
  mkdir -p $d
  awk -v d=$d 'NR%26==1{n++; f=sprintf("%s/p%03d.xyz", d, n-1)} {print > f}' ../03-scan/${d}_envelope.xyz
  (cd $d && for x in p*.xyz; do
    printf '! ZINDO/S\n%%cis nroots 2 end\n* xyzfile 0 1 %s\n' $x > ${x%.xyz}.inp
    /usr/local/bin/orca_6_1_1/orca ${x%.xyz}.inp > ${x%.xyz}.out
  done)
done
python ../scripts/zindo_plot.py     # -> torsion_zindo.dat, inversion_zindo.dat, zindo_states.png
```

Input (`p000.inp`):
```
! ZINDO/S
%cis nroots 2 end
* xyzfile 0 1 p000.xyz
```

In the output: `Total Energy` in the SCF section (ZINDO/S S0; `FINAL SINGLE POINT ENERGY` is E(SCF) + ΔE(S1)
after CIS), `CIS-EXCITED STATES (SINGLETS)` (excitation energies and
weights of i → a excitations), `ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS` (oscillator strengths).

## Notes

- Valence electrons only: 68 electrons, 66 basis functions; HOMO = 33, LUMO = 34 (0-based).
- The ZINDO/S ground-state energy changes by tens to hundreds of eV along the path (cis 157 eV above trans);
  the nuclear repulsion grows faster than the electronic energy compensates
  (`torsion/p000.out` vs `p036.out`: nuclear repulsion 375.5 vs 397.3 Eh).
- The energy does not depend on molecular orientation (four rotated copies of trans agree within 3·10⁻⁷ Eh).
- ZINDO/1 on the same geometries (test, not tracked): trans −105.616235, 90° −105.551483, cis −105.623746 Eh
  (cis − trans = −19.7 kJ/mol); not used further.
- Plotted states (changed 2026-12-07 on the supervisor's advice): S0 = ωB97X-D3/def2-TZVP energy of the envelope point
  (`03-scan/*_envelope.dat`, relative to trans), S1 = S0 + ΔE1, S2 = S0 + ΔE2 with ΔE from ZINDO/S at the same geometry.
  ZINDO/S is parametrized for excitation energies (spectroscopy), not for ground-state energies, so its S0 is not used;
  it is kept as the last column of `*_zindo.dat` for reference. The bottom panels show the ZINDO/S excitation energies alone.
- Limitations of the combination: S0 and ΔE come from different methods; ΔE is vertical, from a closed-shell
  reference (CIS on the ZINDO/S RHF determinant), on geometries optimized for S0 only. Around torsion 90° the
  closed-shell S0 itself is unstable (`07-ts`), so S0 there is too high and ΔE1 (0.08 eV) only qualitative.
- Inversion: ΔE2 jumps from 3.81 to 4.33 eV between 140° and 145°, where the envelope switches from the
  planar branch to the branch with the inverting phenyl perpendicular (`03-scan/NOTES.md`).
