"""정확한 분극 반전 짝 (거울상·반전상) 만들기 + Berry 곡률이 대칭대로 뒤집히는지 검사.

따로 이완한 ±P 두 구조는 Ω 가 20–30 % 어긋나 부호 판정이 묻힌다. 힘상수를 직접 변환한 짝은 구조 차이가 0 이라
남는 것은 대칭뿐이다 (R = 거울 또는 반전):
    위치 r → R r     힘상수 Φ'_ij = R Φ_{π(i)π(j)} Rᵀ     Z*' = R Z* Rᵀ     ε' = R ε Rᵀ
π = R 이 보내는 슈퍼셀 원자 대응. 격자가 R 로 자기 자신에 겹쳐야 한다 (아니면 에러).
--op x/y/z: 그 Cartesian 축에 수직인 거울 (극성축을 주면 −P 도메인).  --op i: 공간반전.

출력 폴더 (기본 mirror_<op>/): POSCAR, fc2.hdf5, BORN — 그대로 다른 명령에:  pt nlhall --dir mirror_y
검사: 쓴 파일을 다시 읽어 Ω'(q) 와 원본 Ω(R⁻¹q) 의 성분별 비를 비축퇴 밴드에서 비교.
    예측 Ω'(q) = det(R) R Ω(R⁻¹q).  거울이면 수직 성분 +1, 면 안 성분 −1.  x = 그 점에서 대칭으로 0.
"""
import argparse
import os

import numpy as np
import phonopy
from phonopy.file_IO import write_BORN, write_force_constants_to_hdf5
from phonopy.interface.vasp import write_vasp
from phonopy.structure.atoms import PhonopyAtoms

from . import nphe_vec as nv
from .core import load

NAME, HELP = "mirror", "정확한 ±P 짝 (거울상·반전상) 만들기 + Ω 부호 검사 → mirror_<op>/"
OPS = {"x": np.diag([-1.0, 1, 1]), "y": np.diag([1.0, -1, 1]), "z": np.diag([1.0, 1, -1]), "i": -np.eye(3)}
GENERIC = [[0, 0.183, 0.137], [0.221, 0, 0.137], [0.221, 0.183, 0], [0.221, 0.183, 0.137]]  # 면마다 한 점 + 일반점
GAP, NBAND = 0.15, 2  # 비축퇴로 볼 이웃 밴드 간격 [THz], 점마다 볼 밴드 수


def add_args(p):
    p.add_argument("--op", required=True, choices=list(OPS), help="x/y/z = 그 축에 수직인 거울, i = 공간반전")
    p.add_argument("--q", type=float, nargs=3, action="append", help="검사할 점 (분수좌표, 여러 번 가능). 기본: 면 위 세 점 + 일반점")
    p.add_argument("--eta", type=float, default=0.08, help="Kubo 정규화 η (THz). 기본 0.08")
    p.add_argument("-o", "--out", help="출력 폴더. 기본 mirror_<op>")


def frac_op(R, A):
    """분수좌표 행벡터에 걸리는 R (f' = f M). 격자 대칭이 아니면 에러."""
    M = A @ R.T @ np.linalg.inv(A)
    if np.abs(M - np.rint(M)).max() > 1e-5:
        raise SystemExit("이 연산은 격자를 자기 자신에 겹치지 않음 — 다른 --op 을 쓰거나 축을 확인")
    return np.rint(M)


def image(ph, R):
    """ph 를 R 로 정확히 변환한 Phonopy. -> (Phonopy, 원자 대응 최대 오차 [Å])"""
    uc, A = ph.unitcell, np.array(ph.unitcell.cell)
    new = PhonopyAtoms(numbers=uc.numbers, masses=uc.masses, cell=A, scaled_positions=(uc.scaled_positions @ frac_op(R, A)) % 1.0)
    im = phonopy.Phonopy(new, supercell_matrix=ph.supercell_matrix, primitive_matrix="P", calculator="vasp", log_level=0)
    so, sn = ph.supercell, im.supercell
    As = np.array(so.cell)
    d = sn.scaled_positions[:, None] - (so.scaled_positions @ frac_op(R, As))[None]
    dist = np.linalg.norm((d - np.rint(d)) @ As, axis=2)
    dist[sn.numbers[:, None] != so.numbers[None]] = np.inf
    perm = dist.argmin(1)
    worst = dist[np.arange(len(perm)), perm].max()
    if worst > 1e-4 or len(set(perm)) != len(perm):
        raise SystemExit(f"슈퍼셀 원자 대응 실패 (최대 {worst:.1e} Å, 서로 다른 짝 {len(set(perm))}/{len(perm)})")
    fc = ph.force_constants
    assert fc.shape[0] == fc.shape[1], "full 힘상수 필요 (core.load 가 보장)"
    im.force_constants = np.einsum("ab,ijbc,dc->ijad", R, fc[np.ix_(perm, perm)], R, optimize=True)
    if ph.nac_params is not None:
        im.nac_params = dict(ph.nac_params, born=np.einsum("ab,pbc,dc->pad", R, ph.nac_params["born"], R),
                             dielectric=R @ ph.nac_params["dielectric"] @ R.T)
    return im, worst


def compare(ph, im, R, K, eta):
    """-> (|Δω| 최대 [THz], [(q, 밴드, ν, 비[3])]).  비 = Ω'(q) / Ω(R⁻¹q), 대칭으로 0 인 성분은 nan."""
    Lo, Li = nv.Lattice(ph), nv.Lattice(im)
    K = np.asarray(K, float)
    wi, _, (Oi,) = nv.modes(Li, K, [eta])
    wo, _, (Oo,) = nv.modes(Lo, K @ Li.Brec @ R @ Lo.Binv, [eta])
    rows = []
    for q, w, o, i in zip(K, wo, Oo, Oi):
        g = np.diff(w)
        gap = np.minimum(np.r_[np.inf, g], np.r_[g, np.inf])
        ok = np.where((gap > GAP) & (w > 0.1))[0]
        for b in sorted(ok[np.argsort(-np.abs(o[ok]).max(1))][:NBAND]):
            zero = np.abs(o[b]) < 1e-5 * np.abs(o[b]).max()
            rows.append((q, b + 1, w[b], np.where(zero, np.nan, i[b] / np.where(zero, 1, o[b]))))
    return np.abs(wi - wo).max(), rows


def run(a):
    R, out = OPS[a.op], a.out or f"mirror_{a.op}"
    if any(os.path.exists(os.path.join(out, f)) for f in ("POSCAR", "fc2.hdf5", "BORN", "FORCE_SETS")):
        raise SystemExit(f"{out}/ 에 입력 파일이 이미 있음 — 덮어쓰지 않음. -o 로 다른 폴더를 줄 것")
    ph = load(a)
    im, worst = image(ph, R)
    os.makedirs(out, exist_ok=True)
    f = {n: os.path.join(out, n) for n in ("POSCAR", "fc2.hdf5", "BORN")}
    write_vasp(f["POSCAR"], im.unitcell)
    write_force_constants_to_hdf5(im.force_constants, f["fc2.hdf5"])
    if im.nac_params is not None:
        write_BORN(im.primitive, im.nac_params["born"], im.nac_params["dielectric"], f["BORN"])
    print(f"-> {out}/  (원자 대응 오차 {worst:.1e} Å, NAC {'on' if im.nac_params is not None else 'off'})")

    back = load(argparse.Namespace(**{**vars(a), "cell": f["POSCAR"], "fc": f["fc2.hdf5"],
                                      "born": f["BORN"] if im.nac_params is not None else None}), nac=im.nac_params is not None)
    dw, rows = compare(ph, back, R, a.q or GENERIC, a.eta)
    if not rows:
        raise SystemExit(f"비축퇴 밴드 (간격 > {GAP} THz) 가 없음 — --q 로 다른 점을 줄 것")
    pred = np.linalg.det(R) * np.diag(R)
    print(f"\nΩ'(q) / Ω(R⁻¹q)   예측 x {pred[0]:+.0f}  y {pred[1]:+.0f}  z {pred[2]:+.0f}   (η {a.eta} THz)")
    print(f"{'q (rlu)':>24} {'band':>5} {'ν THz':>8} {'x':>10} {'y':>10} {'z':>10}")
    for q, b, v, r in rows:
        print(f"{'({:.3f} {:.3f} {:.3f})'.format(*q):>24} {b:>5} {v:>8.3f} " + " ".join(f"{'x' if np.isnan(c) else f'{c:+.6f}':>10}" for c in r))
    dev = np.nanmax(np.abs(np.array([r for *_, r in rows]) - pred))
    print(f"\n최대 편차: Ω 비 {dev:.1e},  진동수 {dw:.1e} THz")
    if dev > 1e-3 or dw > 1e-4:
        raise SystemExit("예측과 어긋남 — 이 짝을 쓰지 말 것")
