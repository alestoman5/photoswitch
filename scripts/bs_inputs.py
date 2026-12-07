from pathlib import Path

# UKS broken-symmetry single points on every point of both torsion branches (03-scan/torsion, torsion_from75)
R = Path(__file__).resolve().parents[1]  # repo root
INP = """! UKS wB97X-D3 def2-TZVP DefGrid3 VeryTightSCF
%pal nprocs 4 end
%scf BrokenSym 1,1 end
* xyzfile 0 1 {xyz}
"""

for name in ['torsion', 'torsion_from75']:
    out = R / '08-bs' / name
    out.mkdir(parents=True, exist_ok=True)
    frames = open(R / '03-scan' / name / f'{name}.allxyz').read().split('>')  # frames are separated by '>'
    for k, block in enumerate(frames):
        lines = block.strip().split('\n')
        n = int(lines[0])
        xyz = f'p{k:03d}.xyz'
        (out / xyz).write_text(f'{n}\n{name} frame {k} E(RKS) {lines[1].split()[-1]}\n' + '\n'.join(lines[2:2 + n]) + '\n')
        (out / f'p{k:03d}.inp').write_text(INP.format(xyz=xyz))
    print(name, len(frames))
