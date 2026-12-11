"""pt mirror 검사 (example/ 데이터, 1분 안). 실행: python tests/check_mirror.py"""
import os
import tempfile
from argparse import Namespace
from pathlib import Path

import numpy as np
import phonopy
from phonopy.structure.atoms import PhonopyAtoms

from phtopo import mirror
from phtopo import nphe_vec as nv
from phtopo.cli import main
from phtopo.core import load

ex = Path(__file__).resolve().parent.parent / "example"  # HfO2 Pca2_1, 극성축 = Cartesian y, 격자 행이 축 순서가 아님
ph = load(Namespace(cell=str(ex / "POSCAR"), dim=[2, 2, 2], fs=str(ex / "FORCE_SETS"), born=str(ex / "BORN")))

# 1) 네 연산 모두 Ω' = det(R) R Ω(R⁻¹q), 진동수 같음
for op, R in mirror.OPS.items():
    im, worst = mirror.image(ph, R)
    dw, rows = mirror.compare(ph, im, R, mirror.GENERIC, 0.08)
    dev = np.nanmax(np.abs(np.array([r for *_, r in rows]) - np.linalg.det(R) * np.diag(R)))
    assert worst < 1e-8 and dw < 1e-6 and dev < 1e-4, (op, worst, dw, dev)
    print(f"op {op} OK  원자 {worst:.0e} Å, Δω {dw:.0e} THz, Ω 비 편차 {dev:.0e}")

# 2) 극성축 거울 = −P: 비선형 P 가 부호만 바뀜
im, _ = mirror.image(ph, mirror.OPS["y"])
TS = np.array([80.0])
P, Pm = (nv.P_oneshift_ibz(nv.Lattice(x), 8, np.zeros(3), [0.08], TS, 2000)[0] for x in (ph, im))
assert np.abs(P).max() > 1e-6 and np.abs(P + Pm).max() < 1e-6 * np.abs(P).max(), (P, Pm)
print(f"P  OK  |P(+)+P(-)|/|P| = {np.abs(P + Pm).max() / np.abs(P).max():.0e}")

# 3) 비직교 격자 (a1' = a1 + a2): 분수좌표 연산 행렬이 대각이 아님
N = np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]])
uc = ph.unitcell
sk = phonopy.Phonopy(PhonopyAtoms(numbers=uc.numbers, cell=N @ uc.cell, scaled_positions=(uc.scaled_positions @ np.linalg.inv(N)) % 1),
                     supercell_matrix=[2, 2, 2], primitive_matrix="P", calculator="vasp", log_level=0)
d = sk.supercell.positions[:, None] - ph.supercell.positions[None]  # 같은 슈퍼셀 격자, 원자 순서만 다름
f = d @ np.linalg.inv(ph.supercell.cell)
perm = np.linalg.norm((f - np.rint(f)) @ ph.supercell.cell, axis=2).argmin(1)
sk.force_constants, sk.nac_params = ph.force_constants[np.ix_(perm, perm)], ph.nac_params
R = next(R for op, R in mirror.OPS.items() if op != "i" and np.count_nonzero(mirror.frac_op(R, np.array(sk.unitcell.cell))) > 3)
dw, rows = mirror.compare(sk, mirror.image(sk, R)[0], R, mirror.GENERIC, 0.08)
dev = np.nanmax(np.abs(np.array([r for *_, r in rows]) - np.linalg.det(R) * np.diag(R)))
assert dw < 1e-6 and dev < 1e-4, (dw, dev)
print(f"비직교 OK  Δω {dw:.0e}, Ω 비 편차 {dev:.0e}")

# 4) 격자 대칭이 아닌 거울은 거절
try:
    mirror.frac_op(mirror.OPS["x"], np.array([[1.0, 0.3, 0.1], [0, 1, 0.2], [0, 0, 1]]))
    raise AssertionError("거절했어야 함")
except SystemExit:
    print("거절 OK")

# 5) 명령 전체: 파일 쓰기 → 다시 읽기, 기존 폴더는 덮어쓰지 않음
with tempfile.TemporaryDirectory() as t:
    out = os.path.join(t, "m")
    main(["mirror", "--dir", str(ex), "--op", "y", "-o", out])
    assert sorted(os.listdir(out)) == ["BORN", "POSCAR", "fc2.hdf5"]
    before = Path(out, "POSCAR").read_bytes()
    try:
        main(["mirror", "--dir", str(ex), "--op", "y", "-o", out])
        raise AssertionError("덮어쓰기를 막았어야 함")
    except SystemExit:
        assert Path(out, "POSCAR").read_bytes() == before
print("CLI OK")
