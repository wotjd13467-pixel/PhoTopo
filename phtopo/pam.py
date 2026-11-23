r"""포논 각운동량 / 원편광 S_n(q) (phonon angular momentum, PAM).

    S^a_n(q) = 2 Im Σ_κ ε*_{κb} ε_{κc}        (a,b,c 순환, 단위 ħ)

동역학 행렬을 한 번 대각화하면 끝이다 — 자기장도 점유도 들어가지 않는다.
문헌의 원편광 연산자 S_a = ħ⟨ψ| Σ_κ (|R^a_κ⟩⟨R^a_κ| − |L^a_κ⟩⟨L^a_κ|) |ψ⟩ 와 같은 양이고
(|R⟩ = (e_b + i e_c)/√2 를 넣으면 대각항이 상쇄되고 위 식이 남는다), 각운동량 연산자
l^a = ħ ε† M_a ε, M_a = i[ê_a]× 표현과도 같다. 고유벡터가 정규화돼 있으므로 |S| ≤ 1 ħ
(1 = 완전 원편광, 0 = 선편광).

**S^a 는 'a 축에 수직한 평면에서 원자가 얼마나 원을 그리는가' 다.** a 방향 변위 크기가 아니다.

대칭 선택 규칙 (S 는 축벡터라 S → det(R) R S, q → R q)
    거울 m_i (det −1)   q_i ∈ {0, 1/2} 고정 → S^i 살고 나머지 둘 죽음
    T·C2_i (det +1)     q_i = 0 고정        → S^i 죽고 나머지 둘 삶
거울은 법선과 나란한 성분을 보존하고 T·C2 는 회전축과 나란한 성분을 죽인다 — 직관과 정반대다.

지킬 것 (전부 한 번씩 데인 것, 원본 `4_Archives\HfO2_shear_Weyl_PHE\1.PAM.py`)
 1. 좌표는 분수좌표(rlu). 대칭 조건이 0, ±1/2 이라 눈금과 금지선이 맞는다.
 2. 금지선을 **보려면** q = 0, ±1/2 를 밟아야 한다(기본값). 평면 평균을 **재려면** `--shift` 로 피한다 —
    q = ±1/2 는 Kramers 축퇴면이라 eigh 가 고유벡터를 임의로 섞는다
    (120×120 에서 경계선 1.66 % 의 점이 |S^y| 합의 100 % 를 차지한 적이 있다).
    실측 예 (HfO2 parent, q3 = 0 면): 격자가 ±0.5 를 밟으면 S^y 평균이 5.7e-3 으로 '살아 있는 것처럼' 보이고,
    `--shift` 면 8.6e-8 (수치 바닥) 로 떨어진다. 대칭 금지가 맞다 — 경계선 인공물에 속지 말 것.
 3. 축퇴점에서는 `--pairsum`. 개별 S 는 게이지 의존(같은 q 를 +0.155/+0.157/−0.368 로 다르게 준다),
    쌍합은 1e-8 수준으로 불변이다.
 4. 금지→허용을 **배수로 인용하지 않는다.** 금지 성분은 수치 바닥(~1e-6) 이라 분모가 잡음이다.
    "대칭 금지 → 허용, 4자릿수 이상" 이 정확한 표현이다.
 5. **"총 각운동량" 이라고 쓰지 않는다.** TRS 때문에 BZ 합이 정확히 0 이다(`--verify` 가 확인).
    인용할 수 있는 것은 q 분해 지도와 평면 평균 |S| 다.

    pt pam                                  q3 = 0 면 지도 → pam.npz / pam.png
    pt pam --axis 2 --kfix 0.05 --band 11-12   밴드 11, 12 만 (pam 의 --band 는 밴드 번호 그대로)
    pt pam --shift --n 120                  평면 평균 재기 (금지선 피함)
    pt pam --pairsum                        축퇴쌍 합 (게이지 무관)
    pt pam --q 0.3 0 0.42                   그 q 점의 밴드별 S 표 (지도 안 그림)
    pt pam --verify                          자체 검사 3종
출력: pam.npz, pam.png  (또는 --q 면 화면 표)
"""
import numpy as np

from .core import load

NAME, HELP = "pam", "포논 각운동량 S_n(q) 지도 (원편광) → pam.npz/.png"
CYC = ((1, 2), (2, 0), (0, 1))  # S^x ~ (y,z), S^y ~ (z,x), S^z ~ (x,y)


def add_args(p):
    p.add_argument("--axis", type=int, default=3, choices=(1, 2, 3), help="면 q[axis] = --kfix 를 훑는다. 기본 3")
    p.add_argument("--kfix", type=float, default=0.0, help="그 면의 위치 (rlu). 기본 0 (금지선이 보이는 자리)")
    p.add_argument("--n", type=int, default=81, help="면 격자 n x n. 기본 81 (시간 ∝ n²)")
    p.add_argument("--qmax", type=float, default=0.5, help="훑는 범위 −qmax..qmax (rlu). 기본 0.5 (BZ 경계까지)")
    p.add_argument("--shift", action="store_true",
                   help="격자를 반칸 밀어 q = 0, ±1/2 를 피한다. 평면 평균·통계를 낼 때 (금지선은 안 보임)")
    p.add_argument("--pairsum", action="store_true", help="축퇴쌍 (n, n+1) 합 — 게이지 무관량")
    p.add_argument("--q", type=float, nargs=3, default=None, metavar=("Q1", "Q2", "Q3"),
                   help="이 q 점의 밴드별 S 만 표로 출력 (지도 계산 안 함)")
    p.add_argument("--verify", action="store_true", help="자체 검사: |S| ≤ 1, S(−q) = −S(q) (TRS), Σ_n S_n(q) = 0")
    p.add_argument("--out", default="pam", help="출력 이름머리. 기본 pam")


class PAM:
    """D(q) 대각화 → 주파수 [THz] 와 S [3, nb] (ħ)."""

    def __init__(self, ph):
        self.dm = ph.dynamical_matrix
        self.nat = len(ph.primitive)
        self.nb = 3 * self.nat
        self.factor = ph.unit_conversion_factor

    def S(self, q_frac):
        self.dm.run(np.asarray(q_frac, dtype=float))
        W, V = np.linalg.eigh(np.array(self.dm.dynamical_matrix))
        e = V.reshape(self.nat, 3, self.nb)            # [원자, 데카르트 성분, 밴드]
        S = np.empty((3, self.nb))
        for a, (b, c) in enumerate(CYC):
            S[a] = 2.0 * np.sum(np.imag(e[:, b, :].conj() * e[:, c, :]), axis=0)
        return np.sign(W) * np.sqrt(np.abs(W)) * self.factor, S


def _pair(S):
    """축퇴쌍 (0,1), (2,3), ... 합으로 바꿈 — 게이지 무관."""
    out = S.copy()
    out[:, 0::2] = out[:, 1::2] = S[:, 0::2] + S[:, 1::2]
    return out


def verify(pm):
    rng = np.random.default_rng(0)
    bad = 0
    for q in rng.uniform(-0.45, 0.45, size=(5, 3)):
        _, Sp = pm.S(q)
        _, Sm = pm.S(-q)
        m1 = np.abs(Sp).max()
        m2 = np.abs(Sp + Sm).max()                       # TRS: S_n(−q) = −S_n(q)
        m3 = np.abs(Sp.sum(axis=1)).max()                # 완비성 + tr M_a = 0: Σ_n S_n = 0
        ok = (m1 <= 1 + 1e-9) and (m2 < 1e-6) and (m3 < 1e-9)
        bad += not ok
        print(f"  q = ({q[0]:+.3f},{q[1]:+.3f},{q[2]:+.3f})  max|S| = {m1:.6f} (≤1)   "
              f"|S(q)+S(−q)| = {m2:.2e} (TRS)   |Σ_n S_n| = {m3:.2e} (완비성)   {'OK' if ok else 'FAIL'}")
    print("\nverify:", "통과" if bad == 0 else f"{bad}/5 실패")
    return bad == 0


def run(a):
    ph = load(a)
    pm = PAM(ph)

    if a.verify:
        if not verify(pm):
            raise SystemExit(1)
        if a.q is None:
            return

    # --band 는 밴드 번호 그대로 (pam 은 쌍이 아니라 밴드 하나씩). 쌍합은 전체 밴드로 낸 뒤 고른다
    sel = [b - 1 for b in a.band if b <= pm.nb] if a.band else list(range(pm.nb))
    bl = f"밴드 {','.join(str(b + 1) for b in sel)}" if a.band else "전 밴드"

    if a.q is not None:
        f, S = pm.S(a.q)
        if a.pairsum:
            S = _pair(S)
        print(f"q = ({a.q[0]:.4f}, {a.q[1]:.4f}, {a.q[2]:.4f}) rlu"
              f"{'   (축퇴쌍 합)' if a.pairsum else ''}\n")
        print(" band   ν (THz)        S^x        S^y        S^z        |S|")
        for n in sel:
            print(f" {n + 1:4d}  {f[n]:9.4f}  {S[0, n]:+9.5f}  {S[1, n]:+9.5f}  {S[2, n]:+9.5f}  "
                  f"{np.linalg.norm(S[:, n]):8.5f}")
        return

    ax = a.axis - 1
    iu, iv = [i for i in range(3) if i != ax]
    if a.shift:                       # 반칸 이동 — 0, ±1/2 를 안 밟음 (평균용)
        g = (np.arange(a.n) + 0.5) / a.n * 2 * a.qmax - a.qmax
    else:                             # 0 과 ±qmax 를 정확히 밟음 (금지선 보기용)
        g = np.linspace(-a.qmax, a.qmax, a.n)
    us = vs = g

    S = np.zeros((3, len(sel), a.n, a.n))
    F = np.zeros((len(sel), a.n, a.n))
    for j, v in enumerate(vs):
        for i, u in enumerate(us):
            q = np.zeros(3)
            q[ax], q[iu], q[iv] = a.kfix, u, v
            f, s = pm.S(q)
            F[:, j, i] = f[sel]
            S[:, :, j, i] = (_pair(s) if a.pairsum else s)[:, sel]
        if j % 20 == 0:
            print(f"  row {j + 1}/{a.n}", flush=True)

    out = f"{a.out}.npz"
    np.savez_compressed(out, us=us, vs=vs, axis=a.axis, kfix=a.kfix, S=S, freq=F, bands=np.array(sel) + 1,
                        pairsum=a.pairsum, shift=a.shift)
    print(f"-> {out}   S[성분, 밴드, v, u] (ħ), freq[밴드, v, u] (THz)")

    print(f"\n면 q{a.axis} = {a.kfix} 평균 |S^a| ({bl}):")
    for a_i, nm in enumerate("xyz"):
        m = np.abs(S[a_i]).mean()
        print(f"  S^{nm}: 평균 |S| = {m:.3e},  최대 = {np.abs(S[a_i]).max():.3e}"
              f"{'   <- 수치 바닥 (대칭 금지로 보임)' if m < 1e-5 else ''}")
    tot = S.sum(axis=(1, 2, 3))
    print(f"면 합 Σ S = ({tot[0]:+.2e}, {tot[1]:+.2e}, {tot[2]:+.2e})"
          f"  — TRS 면 0. '총 각운동량' 으로 인용하지 말 것")
    if not a.shift and abs(abs(a.qmax) - 0.5) < 1e-9:
        print("주의: q = ±0.5 (Kramers 축퇴면) 을 밟았다 — 거기서 eigh 가 고유벡터를 임의로 섞어")
        print("      대칭 금지 성분이 '살아 있는 것처럼' 보인다. 금지 판정·평균은 --shift 로 다시 돌릴 것")
        print("      (실측: parent q3=0 에서 S^y 평균 5.7e-3 → --shift 면 8.6e-8)")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    tot_b = np.abs(S).sum(axis=1)                         # 밴드 |S| 합 — 성분별 세기 지도
    for a_i, (axp, nm) in enumerate(zip(axes, "xyz")):
        vmax = np.abs(tot_b[a_i]).max() or 1.0
        im = axp.pcolormesh(us, vs, tot_b[a_i], shading="auto", cmap="magma", vmin=0, vmax=vmax)
        fig.colorbar(im, ax=axp, label=r"$\sum_n |S^%s_n|$  ($\hbar$)" % nm)
        axp.set_xlabel(f"q{iu + 1} (rlu)")
        axp.set_ylabel(f"q{iv + 1} (rlu)")
        axp.set_aspect("equal")
        axp.set_title(f"$S^{nm}$   (max {vmax:.2e})")
    fig.suptitle(f"PAM, q{a.axis} = {a.kfix}, {bl}" + ("  (축퇴쌍 합)" if a.pairsum else ""))
    fig.tight_layout()
    fig.savefig(f"{a.out}.png", dpi=200, bbox_inches="tight")
    print(f"-> {a.out}.png")
