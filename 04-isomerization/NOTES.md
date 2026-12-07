# 04-isomerization

Trans → cis isomerization energies with different methods, compared with experiment.

## B3LYP/6-31G* (`b3lyp/`)

`! B3LYP 6-31G* DefGrid3 TightOpt Freq`, 8 cores, start from the ωB97X-D3/def2-TZVP minima (`01-opt`).
`Freq` in the same job keeps the optimization SCF thresholds (TolE 1e-9).

```
cp trans_start.xyz trans.xyz
nohup /usr/local/bin/orca_6_1_1/orca trans.inp > trans.out &
grep -A6 "Geometry convergence" trans.out | tail -4
grep "imaginary mode" trans.out
grep -E "FINAL SINGLE POINT ENERGY|Zero point energy|Total enthalpy  |Final Gibbs free energy" trans.out
```

| Isomer | Imaginary modes | Lowest frequency / cm⁻¹ | E / Eh | E + ZPE / Eh | H / Eh | G / Eh | Wall time |
|---|---|---|---|---|---|---|---|
| trans | 0 | 26.37 | −572.395665696 | −572.204443256 | −572.19267056 | −572.2404526 | 6.1 min |
| cis | 0 | 44.90 | −572.371481458 | −572.180852258 | −572.16910897 | −572.21655021 | 8.7 min |

trans: optimization stopped on "step convergence overachieved" with MAX gradient 2.9·10⁻⁴ Eh/bohr
(TightOpt limit 1·10⁻⁴); last energy change −6·10⁻⁶ Eh.

## PM6 (`pm6/`)

MOPAC 23.2.5 (conda env `mopac`). Final settings, identical for both isomers:

- optimization: `PM6 PRECISE BFGS GNORM=0.001 LET SCFCRT=1.D-9`
- frequencies: `PM6 PRECISE FORCE THERMO(298) SCFCRT=1.D-9`

```
mopac trans_rot0.03_opt.mop    # mopac env -> .out, .arc
grep "FINAL HEAT OF FORMATION" trans_rot0.03_opt.out
grep -E "^\s+FREQUENCY" trans_rot0.03_freq.out | head -3
```

The result is the heat of formation at 298 K (ΔH_f); ZPE and thermal terms are part of the PM6
parametrization, so ΔH(cis − trans) = ΔH_f(cis) − ΔH_f(trans).

| Isomer | Files | ΔH_f / kcal·mol⁻¹ | ΔH_f / kJ·mol⁻¹ | Gradient norm | Lowest frequency / cm⁻¹ | CNNC / ° | C–C–N=N / ° |
|---|---|---|---|---|---|---|---|
| trans | `trans_rot0.03_*` | 95.88429 | 401.17986 | 0.00096 | 10.41 | 179.2 | 163.4, −18.7 |
| cis | `cis_bfgs_*` | 91.94097 | 384.68104 | 0.00063 | 16.52 | 1.6 | 51.0, −134.3 |

ΔH(cis − trans) = −16.50 kJ/mol.

History (all runs kept in `pm6/`):

- Default EF optimizer (`*_opt`, `*_scf_*`, `*_tight_*`, `*_ddmin_*`) stopped on "heat of formation is
  essentially stationary" above `GNORM`; the lowest frequency of one isomer was always −8 to −12 cm⁻¹.
- `BFGS` reached `GNORM=0.001` for both (Peters test satisfied; the output also prints "essentially
  stationary"). trans stayed planar (C2h start) with −7.75 cm⁻¹.
- MOPAC reorients the molecule for `FORCE`; `scripts/displace_mopac.py` now rotates the normal mode
  back into the input frame. Runs `cis_displaced_*`, `cis_disp04_*` and `trans_bfgs_disp_*` used the
  unrotated mode (wrong direction).
- Energy profile along the lowest trans mode of the planar structure (`mode_profile/trans_rot_*`) is
  almost purely quartic. Displacing by ±0.03 and ±0.10 Å and reoptimizing gave the same non-planar
  minimum (ΔH_f 95.88429 kcal/mol, 0.0245 kcal/mol below planar) with all frequencies positive.
- Final PM6 geometries (N=N, CNN, CNNC): trans 1.254 Å, 117.8°, 179.2°; cis 1.220 Å, 128.6°, 1.6°
  (ωB97X-D3/def2-TZVP: trans 1.235 Å, 115.1°, 180.0°; cis 1.231 Å, 122.6°, 5.8°). Both isomers use the same
  keywords, so the sign of ΔH(cis − trans) does not come from different settings.

## PM3 (`pm3/`)

For comparison with PM6 (suggested by the supervisor, 2026-12-07). MOPAC 23.2.5 (GitHub release binary
`mopac-23.2.5-linux`, same version as the conda build). Same keywords as the final PM6 runs with `PM3` instead of `PM6`:

- optimization: `PM3 PRECISE BFGS GNORM=0.001 LET SCFCRT=1.D-9`
- frequencies: `PM3 PRECISE FORCE THERMO(298) SCFCRT=1.D-9` at the final geometry of the `.arc` file

```
mopac trans_opt.mop                                          # start: 01-opt/trans.xyz, cis likewise
mopac trans_freq.mop                                         # geometry from trans_opt.arc
python ../../scripts/displace_mopac.py trans_freq.out trans_freq.mop 0.10 trans_disp0.10_opt.mop
# then keyword line -> opt keywords, mopac, freq input from the new .arc as above (same for -0.10 and for cis)
```

- Start from the ωB97X-D3/def2-TZVP minima converged to symmetric saddle points: trans planar (lowest frequency
  −4.31 cm⁻¹), cis with both phenyls at 93° (−16.24 and −13.72 cm⁻¹).
- Displacing by ±0.10 Å along the lowest mode and reoptimizing gave minima with all frequencies positive.
  `trans_disp-0.10` stopped on "heat of formation is essentially stationary" with gradient norm 0.030 (not used);
  `cis_disp0.10` and `cis_disp-0.10` agree to 1·10⁻⁵ kcal/mol.

| Isomer | Files | ΔH_f / kcal·mol⁻¹ | ΔH_f / kJ·mol⁻¹ | Gradient norm | Lowest frequency / cm⁻¹ | N=N / Å | CNN / ° | CNNC / ° | C–C–N=N / ° |
|---|---|---|---|---|---|---|---|---|---|
| trans | `trans_disp0.10_*` | 90.54446 | 378.83800 | 0.00094 | 6.51 | 1.231 | 119.8 | 179.9 | 167.8, −13.4 |
| cis | `cis_disp-0.10_*` | 92.75213 | 388.07490 | 0.00061 | 5.12 | 1.216 | 126.9 | 0.0 | 83.0, −82.9 |

ΔH(cis − trans) = +9.24 kJ/mol: correct sign (trans more stable), but about 38 kJ/mol below experiment.

## Comparison (cis − trans, kJ/mol, gas phase, 298.15 K)

| Method | ΔE | ΔE + ZPE | ΔH | ΔG |
|---|---|---|---|---|
| ωB97X-D3/def2-TZVP (`02-freq`) | 50.92 | 50.44 | 49.98 | 52.42 |
| B3LYP/6-31G* | 63.50 | 61.94 | 61.86 | 62.76 |
| PM6 (ΔH_f) | – | – | −16.50 | – |
| PM3 (ΔH_f) | – | – | +9.24 | – |

Experiment: 47.0 ± 1.3 kJ/mol, heat of isomerization measured by calorimetry in the liquid state
(o-terphenyl matrix); M. Zhu, L. Yu, Trans–cis isomerization energies of azopyridines: a calorimetric and
computational study, J. Therm. Anal. Calorim. 132, 463, doi:10.1007/s10973-017-6913-0
(accepted manuscript: https://par.nsf.gov/servlets/purl/10133412). Bibliographic data from a citing reference;
the full text could not be downloaded here and was not checked.
