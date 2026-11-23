"""example/ 데이터로 phtopo 가 README 의 검증 숫자를 재현하는지 확인 (약 2분). 실행: python tests/check_example.py"""
from argparse import Namespace
from pathlib import Path

import numpy as np

from phtopo import box, chi, hr
from phtopo.core import load, rec_rows

ex = Path(__file__).resolve().parent.parent / "example"
a = Namespace(cell=str(ex / "POSCAR"), dim=[2, 2, 2], fs=str(ex / "FORCE_SETS"), born=str(ex / "BORN"))
node = [0.146493, 0.070849, 0.0]  # pt nodes 결과 (원본 1.find_nodes.py 와 같음)

rpts, mat, ph_sr, _ = hr.make_sr(a)
err = hr.max_error(rpts, mat, ph_sr)
assert mat.shape[1] == 36 and len(rpts) == 27 and err < 1e-10, (mat.shape, len(rpts), err)
print(f"hr  OK  36 x 27 R, roundtrip {err:.1e} THz")

ph = load(a)
c = chi.chirality(ph, node, 17, 0.002, 48, 96)[0]
assert abs(c + 1) < 1e-3, c
print(f"chi OK  FHS sphere r=0.002 -> {c:+.3f} (기대 -1)")

h = 0.02 / np.linalg.norm(rec_rows(ph), axis=1)  # ±0.02 Å⁻¹ 를 rlu 로 (box 는 분수좌표 상자)
c, _ = box.box_chi(ph, node, -h, h, 40, 16)
assert abs(c - 1) < 1e-3, c
print(f"box OK  FHS box +-0.02 1/A (rlu) -> {c:+.3f} (기대 +1, 세 노드 합)")

from phtopo import scan
from phtopo.line import seekpath_segments

m = scan.Model(ph)
assert len(m.ops) == 8 and len(m.orbit([0.1, 0.2, 0.3])[0]) == 8 and len(m.orbit(node)[0]) == 4
assert np.allclose(m.rep([-0.1, 0.2, -0.3]), [0.1, 0.2, 0.3])
assert m.is_point(np.array(node), 17) and not m.is_point(np.array([0.0, 0.371912, 0.001359]), 6)  # Weyl vs 글라이드 면 nodal line
found, forced = scan.search(m, [17], 16, Namespace(gmax=0.3, ncand=60), log=lambda s: None)
got = sorted(tuple(np.round(x, 4)) for x in found[17])
assert got == [(0.1464, 0.071, 0.0049), (0.1465, 0.0708, 0.0)] and forced[17] == [(2, 0.5)], (got, forced)
_, _, _, lp = next(scan.search_iter(m, [6], 16, Namespace(gmax=0.3, ncand=60), log=lambda s: None))
assert any(abs(x[0]) < 1e-4 for x in lp), lp  # band 6 글라이드 면 q1=0 위 nodal line 표본
print("scan OK  band 17, 16^3 -> q3=0 노드 + 면 밖 짝 (q3=±0.0049), 강제 축퇴 k3=½")

segs = {(s, e): (qs, qe) for s, qs, e, qe in seekpath_segments(ph)}
assert np.allclose(segs[("GAMMA", "Z")][1], [0, 0, 0.5]), segs[("GAMMA", "Z")]
print("line OK  seekpath 좌표 = 이 POSCAR 역격자 (Γ–Z = 극성축 c)")

# 비직교 기저 (a1' = a1 + a2, 격자각 46°) 로 같은 결정 → rlu 도구가 같은 물리
import phonopy

M = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 1]])
phs = phonopy.load(unitcell_filename=a.cell, supercell_matrix=a.dim, primitive_matrix=M, force_sets_filename=a.fs,
                   born_filename=a.born, is_nac=True, calculator="vasp", symmetrize_fc=True, is_compact_fc=False, log_level=0)
phs.nac_params = dict(phs.nac_params, method="gonze")
ns = np.array(node) @ M  # q' = q M
ms = scan.Model(phs)
assert len(ms.ops) == 8 and len(ms.orbit(ns)[0]) == 4  # primitive 기준 대칭 (ph.symmetry 는 슈퍼셀 기준이라 틀림)
cs = chi.chirality(phs, ns, 17, 0.002, 48, 96)[0]
cb, _ = box.box_chi(phs, ns, (-0.016,) * 3, (0.016,) * 3, 40, 16)
assert abs(cs + 1) < 1e-3 and abs(cb - 1) < 1e-2, (cs, cb)
print(f"rlu OK  비직교 기저 46°: chi {cs:+.3f}, 기울어진 상자 {cb:+.3f}")

# 입력 처리: --born 없는 파일·없는 --dir 는 바로 에러, BORN 없으면 NAC 끔, hr 은 BORN 필수
from phtopo.cli import main

for bad in (["hr", "--dir", str(ex), "--born", "nope"], ["hr", "--dir", "nope"]):
    try:
        main(bad)
        raise AssertionError(bad)
    except SystemExit as e:
        assert e.code == 2, (bad, e.code)
nb = Namespace(**{**vars(a), "born": None})
assert load(nb).nac_params is None
try:
    hr.make_sr(nb)
    raise AssertionError("hr without BORN")
except SystemExit:
    pass
from phtopo.core import all_bands

assert all_bands(Namespace(band=None), ph) == list(range(1, 36))
try:
    all_bands(Namespace(band=[36]), ph)
    raise AssertionError("--band 36")
except SystemExit:
    pass
assert load(Namespace(**vars(a), loto="F")).nac_params is None and load(Namespace(**vars(a), loto="T")).nac_params is not None
print("cli OK  --dir·--born 에러, BORN 없으면 NAC 끔, 기본 전체 밴드쌍")

# band: 경로 안쪽은 Model.freqs 와 같고, Γ 는 LO-TO 가 경로 방향으로 이어짐 (run_qpoints 면 끊김)
from phtopo import band

gs = [s for s in seekpath_segments(ph) if s[0] == "GAMMA"][:1]
xb, Qb, fb_, _ = band.compute(ph, gs, 51)
assert np.abs(fb_[0][25] - m.freqs(Qb[0][25])).max() < 1e-6, "band != freqs"  # THZ 상수 반올림 차 2e-8 배
assert np.abs(fb_[0][0] - fb_[0][1]).max() < 0.5, ("Γ 끊김", np.abs(fb_[0][0] - fb_[0][1]).max())
from phtopo.line import parse_path

named = parse_path("G X | z q 0.1 0.2 0", ph)
assert np.allclose(named[0][3], segs[("GAMMA", "X")][1]) and np.allclose(named[1][1], [0, 0, 0.5]) and np.allclose(named[1][3], [0.1, 0.2, 0])
try:
    parse_path("M G", ph)
    raise AssertionError("M 은 직방정에 없음")
except SystemExit:
    pass
print(f"band OK  경로 안쪽 = freqs, Γ 이웃 차 {np.abs(fb_[0][0] - fb_[0][1]).max():.3f} THz")

# pprime: τ 를 모든 모드 5 ps 로 둔 가짜 tau 파일 → P′ = 5 P (펼치기·보간·음향 Γ/ω²·조립 검사)
import os
import tempfile

import spglib

from phtopo import pprime

m5 = 11
pr = ph.primitive
mp, addr = spglib.get_ir_reciprocal_mesh([m5] * 3, (pr.cell, pr.scaled_positions, pr.numbers), is_shift=[0, 0, 0])
qir = addr[np.unique(mp)] / m5
fq = np.array([m.freqs(x) for x in qir])
TS = np.array([80.0, 300.0])
gam = np.full((2,) + fq.shape, 1 / (4 * np.pi * 5.0))
tmp = tempfile.mkdtemp()
tf, of = os.path.join(tmp, "tau.npz"), os.path.join(tmp, "pp.npz")
np.savez(tf, freq=fq, gamma=gam, qpoints=qir, TS=TS, mesh=m5, ctr=np.array([0.0, 30.0]), tau_bin=np.full((2, 2), 5.0))
pprime.run(Namespace(**vars(a), tau_file=tf, nq=8, eta=[0.08], seed=0, block=2000, boundary=None, out=of))
d = np.load(of)
r = d["P"][0, 0][:, [0, 2], [2, 0]] / d["P_notau"][0, 0][:, [0, 2], [2, 0]]  # Γ 칸 음향만 Γ ∝ ω² 가정 → 거기 몫만큼 어긋남
assert np.allclose(d["P_bin"], 5 * d["P_notau"], rtol=1e-9) and np.abs(r / 5 - 1).max() < 0.03, r
assert np.allclose(d["spec"][1].sum(2), d["P"][0])
print(f"pprime OK  τ=5 ps 고정 → P′_bin = 5 P 정확, P′ = {r.min():.3f}..{r.max():.3f} P (Γ 칸 음향 ω² 가정 몫)")
