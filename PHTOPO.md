# PhoTopo — pt 사용법  (명령 `pt`, 파이썬 패키지 `phtopo`)

POSCAR, FORCE_SETS, BORN 이 있는 폴더에서 phonopy 처럼 쓴다. `pt` (또는 `pt -h`) = 번호 목록 → 번호 Enter 로 그 명령 자세히,
`pt <명령> -h` = 바로 자세히. 슈퍼셀은 힘 파일 원자 수에서 자동 (`--d` 로 지정).
Windows 앱 제어가 `pt.exe` 를 막으면: `python -m phtopo <명령>` (같음).

```bash
pt band                                  # 포논 분산, k 경로 자동 (--path 직접, --unit cm, --nodes 표시) → band.dat, band.png
pt hr       --dim "2 2 2" -c POSCAR      # SR TB 해밀토니안 → phonon_hr_SR.dat  (--full: phonon_hr.dat 도)
pt nodes    --band 11-18 --axis 3        # 면 q3=0 위 노드 탐색 + 묶음 FHS χ → nodes.txt (band 열 포함)
pt scan     --verify                     # BZ 전체 탐색 (기본 전체 밴드쌍 — 몇 시간, --band 11-18 로 줄임) (대칭 기약 격자 → 좁히기 → 궤도 중복 제거 → FHS χ) → nodes.txt
pt line                                  # 전체 밴드쌍, 고대칭 경로 (seekpath 자동 / --path) 위 교차, 고유벡터 추적 → line.txt
pt chi      --radius 0.002               # 묶음 FHS 구면 χ, nodes.txt 의 band 마다 → chirality.txt
pt box      --node 1                     # 묶음 FHS 상자 χ (노드가 몰려 있을 때), 그 줄의 band 로
pt berry    --band 17 --n 81             # Kubo Ω 지도 → berry_band17.npz / .png (밴드마다)
pt simphony --band 11-18                 # Simphony hr/ + band_loto/ + findnodes_<b>/ + chirality_<b>/ + run_pn.sh
pt simphony --band 17 --nodes findnodes_17/Nodes.dat   # chirality_17/pn.in 에 노드 좌표 채움
pt nlhall   --nq 100 --ibz --eta 0.08 0.04 -T 10:300:10  # 비선형 포논 홀 P_ab(T) → nphe_*.npz
pt kappa    --P nphe_*.npz --tau 5 --direction x -T 30,80,300  # 비선형 열홀 κ_H, j, ΔT⊥ (NPHE 식8)
pt kappa    --linear --B 10 --axis z --nq 16 -T 5:300:5   # 자기장 선형 열홀 κ_xy(B)
pt pam      --shift --n 81                                # 포논 각운동량 S_n(q) (원편광) — 금지 판정은 --shift
pt pam      --q 0.3 0 0.42                               # 그 q 점의 밴드별 S 표
pt pam      --verify                                     # |S|<=1, S(-q)=-S(q), sum_n S_n=0
pt mirror   --op y                                       # 정확한 ±P 짝 (힘상수·Z*·ε 를 거울 변환) → mirror_y/ + Ω 부호 검사
pt nlhall   --dir mirror_y --nq 100 --ibz                # 그 짝으로 다른 명령 그대로
# τ(ω,T) 로 κ_H:  spectral → tau → kappa --tau omega  (같은 폴더에서)
pt spectral --nq 60 --ibz                         # P(ν) 주파수 분해 → spectral_P_nq60.npz
pt tau      --fc3 fc3.hdf5 --mesh 11 --spec spectral_P_nq60.npz   # phono3py τ(ω,T), κ → tau_parent.npz
pt kappa    --tau omega --direction x             # 두 파일을 현재 폴더 (--data) 에서 읽음 (또는 --spec, --tau-file)
# P′ (모드별 τ 를 응답 안에): tau → pprime → kappa
pt pprime   --tau-file tau_parent.npz --nq 100     # P, P′(모드 τ), P′(bin τ) → pprime.npz
pt kappa    --P pprime.npz --tau 1 --tau-file tau_parent.npz   # P′ 로 κ_H
# 유효 fc2(T) (TDEP 등): --fc fc2.hdf5 를 주면 FORCE_SETS 대신 — 모든 명령
```
입력: 현재 폴더 또는 `--dir 폴더` (출력은 현재 폴더). BORN 은 있으면 자동으로 읽고, 없으면 경고 후 NAC 끔 (`hr`, `simphony` 는 BORN 필수). `--loto F` 로 일부러 끔, `--loto T` 는 BORN 없으면 에러 (모든 명령. `hr`, `simphony` 는 F 불가).
공통 옵션: `--dir`, `-c` (POSCAR), `--d` / `-d` / `--dim` (슈퍼셀, 기본 2 2 2. `--d 3 3 3` 또는 `--dim "3 3 3"`, 9개면 행렬),
`--fs` (FORCE_SETS), `--fc` (FORCE_CONSTANTS / fc2.hdf5 — 주면 --fs 대신), `--born` (BORN), `--band`. 모든 명령이 같은 슈퍼셀을 씀 (nlhall·spectral·kappa·tau 본체 포함).
슈퍼셀이 FORCE_SETS 와 안 맞으면 바로 알려 줌: `FORCE_SETS: 슈퍼셀 원자 324 개인데 --d [2, 2, 2] 는 12×8 = 96 개 — 아마 --d 3 3 3`.

## --band
- `--band N` = 아래 밴드 N, 밴드쌍 N/N+1. `11-18` = 11/12 … 18/19, `11,13` 도 됨.
- 기본: `scan`, `line` 은 전체 밴드쌍 1..3N−1. `chi`, `box` 는 노드 파일의 band 열 (없으면 필수). `nodes`, `berry`, `simphony` 는 필수.
- `scan` 은 밴드 하나 끝날 때마다 출력 파일 저장. `--verify` 불일치·검사 불가 밴드는 끝에 ⚠ 와 파일의 `# 경고` 줄로 남음. Γ (음향이 붙는 점) 은 노드에서 제외.
- ponytail: 음향 1/2 은 후보가 글라이드 면 nodal line 으로 빨려 들어가 놓칠 수 있음 (example: 상자 flux +2, 찾은 노드 0, 48³ 까지 그대로) → 경고로만 표시.
- 밴드 번호 = 주파수 오름차순. `nodes` 는 정렬된 n, n+1 이 닿는 점을 찾는다 (노드의 정의라 추적 불필요).
- `chi`, `box` 는 **묶음(누적) FHS**: det⟨u_i|u_j⟩ (i, j = 1..n). 아래 밴드끼리 교차해도 불변, 곡면 위 n/n+1 갭만 열려 있으면 정수.
  고유벡터 추적은 라벨링(분산 그림, type-I/II)용이지 위상 계산용이 아님 —
  `C:\Users\techw\Desktop\cjs\4_Archives\HfO2_weyl_phonon.wiki\methods\eigenvector-tracking.md`
- `nodes`, `scan`, `chi`, `box` 모두 묶음 FHS χ (예전 `nodes` 의 단일 밴드 Kubo 는 납작한 노드에서 −0.19 같은 값이 나와 바꿈, 11-03).
- `berry` 는 묶음 Ω = Σ_{n'≤n} Ω_n' 을 그림 (단일 Ω_n 은 n−1/n 근접 축퇴에서도 터져서 n/n+1 노드와 헷갈림).
  범위는 노드가 다 들어오게 자동 확장 (`--qmax` 로 고정 가능), 격자는 짝수라 Γ 를 안 밟음, χ≈0 노드는 회색.

## nodes / scan / line — 무엇을 쓰나
- `nodes`: 면 q[axis]=0 하나 (빠름). 면 전체를 훑고 대칭 궤도로 중복 제거, 점 판정은 scan 과 같음 (공간군 가정 없음). 면 밖 노드는 못 찾음.
- `scan`: **BZ 전체**. 점군 + 시간반전으로 기약 격자만 계산 (Pca2₁ 은 1/8), 한 격자로 모든 밴드쌍.
  강제 축퇴 면 (Pca2₁ k3=½ 홀수 밴드) 자동 감지·제외, nodal line (글라이드 면) 은 작은 구 갭 검사로 제외,
  찾은 노드 둘레를 다시 훑어 몰린 노드까지. 출력은 궤도 대표만 (Pca2₁ 은 |q1|, |q2|, |q3|).
  `--verify`: 대칭으로 정한 rlu 상자의 FHS flux 와 그 안 찾은 χ 합 비교, 다르면 격자 2배로 다시.
  상자: 거울·글라이드 면 k_a=0 이나 강제 축퇴 면 k_a=0 이 있는 축은 [ε, ½−ε], 없으면 [−½+ε, ½−ε] (Pca2₁ → 예전 1/4 상자와 같음).
  거울면이 축에 비스듬하면 (육방 등, 또는 비직교로 잡은 셀) 상자 면이 nodal line 을 밟아 '검사 불가' 로 나옴.
  슬라이스 Chern 은 안 씀 — 거울/글라이드가 있으면 C(k_a) ≡ 0 이라 정보가 없음 (KPS 는 P2₁ 이라 썼음).
- `line`: 고대칭선 위 교차. Pca2₁ 에서는 전부 nodal line 이 지나가는 점 또는 강제 축퇴 —
  선 위 Weyl 금지 논증 (`C:\Users\techw\Desktop\cjs\4_Archives\06_HfO2\_studies\HfO2_highsym_Weyl_phonon\process\`) 과 일치. 다른 공간군 확인용.
- 원본 생각: `C:\Users\techw\Desktop\cjs\4_Archives\KPS\scripts\core\full_node_census.py`, `slice_chern_count.py`, `targeted_search.py`

## nlhall / kappa (포논 홀)
- 본체 `phtopo\nphe_vec.py` = `C:\Users\techw\Desktop\cjs\1_Projects\NPHE_HfO2\nphe\scripts\nphe_vec.py` 사본 (2026-11-03, 수정 없음).
  `pt nlhall` 은 입력만 공통 옵션으로 받아 그대로 부름 — 원본 스크립트와 P 차이 2e-12 (example, nq12 IBZ η0.08).
- 숫자·함정은 NPHE 프로젝트 메모리 (`C:\Users\techw\Desktop\cjs\1_Projects\NPHE_HfO2\nphe\memory\wiki\01_current.md`):
  η=0 은 NAC 로 폭주 → 쓰지 말 것, HfO₂ 수렴 nq200–300, 남은 불확실성은 슈퍼셀 (2×2×2 vs 3×3×3).
- `pt kappa` (기본) 계산·표는 `phtopo\kappa.py` 가 직접 (본체 `phtopo\kappa_nphe.py` = `...\NPHE_HfO2\nphe\scripts\40_kappa_nphe.py` 사본 의
  current / tau_interp / VOIGT 만 씀 — 본체 main 은 xz/zx 성분·파일 이름 고정). P 는 Cartesian 3×3 전 성분이라 셀 방향·공간군 무관.
  `--tau omega` 는 `--spec` (기본 `<data>\spectral_P_nq60.npz`), `--tau-file` (기본 `<data>\tau_parent.npz`).
  옛 2성분 spectral 파일은 그 `comps` 자리에 넣음. 원본 40 과 xz/zx 셀에서 표 숫자 완전히 같음 (11-03).
- `pt spectral` 은 3×3 전 성분을 `H9` 로 저장 (본체는 계산은 다 하고 `--comps` 두 개만 저장 — 가로채서 저장). `--comps` 는 화면 요약용.
- `pt kappa --linear` 본체 `phtopo\aphe.py` = `C:\Users\techw\Desktop\cjs\4_Archives\06_HfO2\_studies\HfO2_shear_Weyl_PHE\aphe.py` 사본
  (이름은 "anomalous" 지만 실제는 자기장 유도 선형 열홀, B 홀수 부분). 새 구조는 `--verify` 먼저.
- `pt spectral` 본체 `phtopo\spec_vec.py` = `...\nphe\scripts\46_spec_vec.py` 사본, `pt tau` 본체 `phtopo\tau_omega.py` = `...\39_tau_omega.py` 사본.
  `pt tau`: fc2 는 공통 입력 (`--d`), fc3 슈퍼셀은 `--fc3-dim` (기본 = `--d`) — 예 fc2 3×3×3 + fc3 2×2×2.
  본체 run() 은 2×2×2·파일 이름 고정이라 같은 phono3py 호출을 `phtopo\tau.py` 에서 다시 함 (bin_tau 는 본체 것).
- **원본 46 버그**: `Hs` 를 [성분, shift, …] 로 저장 (40·41 은 [shift, 성분, …] 로 읽음). `pt spectral` 은 저장 직후 고쳐 씀.
  NPHE `results\` 의 기존 spectral 파일은 46 이 만든 게 아니라 (delta 키 없음) 영향 없음. 클러스터에서 46 으로 만든 파일을 41 로 그렸다면 xz/zx 가 shift 로 섞였을 수 있음.
- 원본을 고치면 여기 사본도 같이 (0_Inbox 라 일단 사본. 프로젝트 끝나고 허락 나면 하나로).

## 좌표계 — rlu 와 Cartesian (11-03)
- 위상 쪽 (`nodes` `scan` `line` `chi` `box` `berry` `simphony`): q = 분수좌표 (rlu), q = q1 b1 + q2 b2 + q3 b3, b_i 는 **이 POSCAR primitive** 의 역격자.
  노드 파일 머리줄에 b_i 의 Cartesian 성분을 적음 → 수송 쪽 x y z 와 대응. 구 반지름 (`--radius`) 만 Å⁻¹ (Cartesian 구).
- `box --lo/--hi` 는 rlu (11-03 전에는 Å⁻¹ 이었음: example ±0.02 Å⁻¹ ≈ ±0.016 rlu). 상자는 b_i 방향 평행육면체라 비직교 격자에서도 닫힘.
- `berry` 저장·그림 성분은 rlu flux 밀도 F^i = Ω·(b_j × b_k) — Σ F Δq Δq = 2π C 가 비직교에서도 그대로 (직교면 Ω_i |b_j||b_k|).
- 대칭 연산은 `primitive_symmetry` (primitive 기저). 예전 `ph.symmetry` 는 슈퍼셀 기저라 대각 아닌 슈퍼셀·primitive 행렬에서 틀렸음.
- 수송 쪽 (`nlhall` `spectral` `pprime` `kappa` `tau`): Cartesian x y z (POSCAR 그대로). P 는 3×3 전부 → 셀을 어떻게 돌려 잡아도 됨.
- 검산: 같은 결정을 비직교 기저 (a1' = a1 + a2, 46°) 로 → χ −1, 상자 +1, scan 이 같은 두 노드 (tests). Cartesian 틀을 Rx 90° 돌린 셀 →
  kappa --tau omega 전류가 정확히 R·j (j_y −34.64 → j_z −34.64).
- ponytail: `scan` 의 대칭 면 2D 격자와 `nlhall/spectral/pprime --ibz` 는 축에 나란한 대칭 (분수좌표 연산이 대각 ±1) 만. 육방·삼방은 3D 격자 / --ibz 없이.

## P′ — 수명을 응답 안에 (`pt pprime`, 11-03)
- P′_ab(T) = 1/(V T²) Σ_{n,k} τ_nk(T) E³ (∂ρ₀/∂k_a) Ω_{n,b}  [meV·kB²·ps].  j = (1/(Vħ²)) ∇T × (P′ᵀ∇T). 상수 τ 면 P′ = τP.
- τ_nk: `pt tau` (phono3py RTA) 의 Γ_n(q) 기약점 (phono3py 의 `qpoints` 를 같이 저장) → 대칭 궤도로 거친 격자 전체 →
  밀집 격자에 주기 삼선형 보간 (정렬 밴드). Γ 점에 닿는 칸의 음향만 Γ/ω² 보간 × ω² (Γ_ac(Γ)=0). 같은 패스에서
  P (τ 없음), P′_bin (40 의 bin 평균 τ(ω)), 0.25 THz 주파수 분해 `spec` 도.
- 산란: `pt tau --isotope` (phono3py 자연 존재비, Γ 에 더함), `pt pprime --boundary L[μm]` (1/τ += |v_nk|/L, 밀집 격자 v 로 모드마다 — phono3py 와 같은 식).
  3-포논만이면 저주파 음향 τ ~ 1000 ps 라 P′ 가 2 THz 아래에 몰림 → 저온 P′ 는 동위원소·경계를 넣고 볼 것.
- 검산: τ 고정 5 ps → P′_bin = 5P 정확, P′ = 5.01–5.12 P (Γ 칸 ω² 가정 몫, tests). 보간 방식 (삼선형 / 최근접 / log) 바꿔도 80 K P′_zx −10.7 / −12.9 / −10.9.
  nphe_vec 유한차분 ∂D (h=1e-4) vs phonopy 해석 미분 `DerivativeOfDynamicalMatrix` (Gonze NAC): v·Ω 상대차 1e-7 (Γ 근처 2e-5).
- RTA τ(T) 는 phono3py 가 온도별로 줌 (MD 불필요). MD/TDEP 이 필요한 건 E·v·Ω 자체를 바꾸는 유효 fc2(T) → `--fc`.
- Luo SM Fig. S9 (PTO 232 K 누적 P(ω)) 는 τ 없는 P 의 주파수 누적 — P′ 와 다른 양.

## 폴더
| 위치 | 내용 |
|---|---|
| `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\phtopo\` | 코드 (원본 `2_Areas\code\phonon_topology` 스크립트를 하위명령으로 묶은 것) |
| `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\example\` | 예제 입력 (pristine HfO₂ Pca2₁) + 기준 결과 `nodes_scan_11-18.txt` |
| `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\simphony\` | Simphony 예시: `3_findnodes\pn.in` (노드 정밀화), `4_chirality\pn.in` (천넘버), 실행 결과 포함 |
| `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\tests\check_example.py` | 예제로 검증 숫자 재현 확인 (`python tests\check_example.py`, 약 4분) |

설치 (Windows Python 3.13 에 됨): 이 폴더에서 `pip install -e .` → 명령 `pt`  (WSL 은 아직 안 함)

## 예제 검증 (2026-11-02, scan/line/nlhall 11-03)
| 명령 | 결과 | 원본 스크립트 |
|---|---|---|
| hr | phonon_hr_SR.dat 숫자 완전히 같음 (차이 0.0), 오차 1.6e-13 THz | 같음 |
| nodes 17 | (0.146493, 0.070849, 0), 10.087 THz, Kubo χ = −0.19 → 11-03 부터 FHS | 같음 |
| chi r=0.002 (묶음 FHS) | χ = −1, "고립 아님 의심" 경고 | 같음 (단일 밴드였음) |
| box ±0.02 (묶음 FHS) | χ = +1 | 같음 |
| nodes 11-18 → chi r=0.002 | 11/12 (0.0401, 0.4247, 0) +1 · 12/13 (0.1420, 0.0178, 0) +1 · 17/18 (0.1465, 0.0708, 0) −1 (고립 아님) · 18/19 (0.3014, 0.0217, 0) −1, (0.1151, 0.3321, 0) +1 | 새로 계산. q1=0 면 위 교차는 이제 걸러짐 (원본은 q2=0 만 거름) |
| berry 17 | q3=0 면 수직/면 안 Ω = 2e−12 | ~1e−12 |
| scan 11-18 --verify (2026-11-03) | 8 밴드쌍 모두 1/4 상자 flux 와 일치 (18/19 는 24³ 에서 하나 놓쳐 48³ 로 자동 재시도). 궤도 대표 10개 — `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\example\nodes_scan_11-18.txt`. 위 nodes 의 5개 모두 포함 + **면 밖 노드 5개 새로**: 11/12 (0.3866, 0.3788, ±0.1402) −1, 17/18 (0.1464, 0.0710, ±0.0049) +1, 18/19 (0.3968, 0.3428, ±0.3476) −1 · (0.3334, 0.1736, ±0.3303) +1 · (0.3189, 0.1276, ±0.3248) −1. 40분 | 새로 계산 |
| line 11-18 | 교차는 전부 nodal line 이 지나가는 점 또는 선 전체 강제 축퇴 (k3=½), 선 위 Weyl 0 개 | 새로 계산 |
| nlhall nq12 IBZ η0.08 | 원본 nphe_vec.py 와 P 차이 2e-12 | 같음 |
| kappa (NPHE, τ 5 ps, ∇T∥x) | 80 K κ_H 4.987e-07, 300 K 2.239e-06 W/mK (nq12 라 값 자체는 미수렴) | 같음 (40_kappa_nphe.py) |
| spectral nq12 IBZ η0.08 | 원본 46 과 H 차이 4e-12, bin 합 = nlhall P (0.03632) | 같음 |
| tau mesh5 (NPHE isochoric/0 + 0_fc3) | 원본 39 run() 과 κ·τ 차이 0.0. 80 K κ = 54, 66, 60 W/mK (mesh5 미수렴) | 같음 |
| spectral → tau → kappa --tau omega (isochoric/0, nq12, mesh5) | 80 K κ_H 2.3e-5 W/mK, τ_eff 85 ps, ΔT⊥ 3.6e-6 K (거친 격자, 흐름 확인용) | 새로 (원본은 46 출력으로 IndexError) |
| tau 2×2×2 vs 원본 39 (mesh5) | 80 K 이상 상대차 ≤ 2e-4, 저온 κ_yy 최대 0.27 % (20 K) — fc2 full/compact 대칭화 1e-14 차이를 mesh5 저온이 키움 | 거의 같음 |
| `--d 3 3 3` (NPHE isochoric/0/333_supercell) | hr 36 × 115 R, 오차 1.3e-13 THz · nlhall nq8 원본 `--supercell 3 3 3` 과 차이 4e-12 · kappa --linear 동작 · tau fc2 3×3×3 + fc3 2×2×2 동작. ⚠ 이 폴더는 **mirror(−P)** 의 FORCE_SETS·BORN 이고 POSCAR 가 없어 parent POSCAR 와 섞어 돌렸음 → 코드 경로 검증만 유효, 그때 나온 숫자 (80 K κ 13 W/mK 등) 는 물리값 아님 (arange.md §2) | 같음 (코드만) |
| kappa --linear (B 10 T, nq4) | κ_xy 50 K +7.03742e-08, 100 K +1.68030e-07 W/mK | 같음 (aphe.py) |
| Simphony 3→4 | 노드 (0.19434, 0.00484, −0.01841) χ = +1, (0.20622, −0.02103, 0.06697) χ = −1 (Simphony 부호) | 새로 계산 |
| 일반화 (11-03) | 비직교 기저 46°: χ −1, 상자 +1, scan 같은 두 노드 · Cartesian Rx90° 셀: kappa --tau omega 전류 = R·j · nodes band 6 예전과 같은 두 Weyl, 글라이드 선 점은 이제 버림 · scan --verify 새 rlu 상자 OK | 새로 |
| kappa (11-03 재작성) | 옛 2성분 spectral + tau_parent 로 원본 40 과 표 숫자 완전히 같음 (omega, 상수 τ 둘 다) | 같음 |
| pprime (NPHE isochoric/0, nq100, η0.08) | 80 K P′_xz +30.7 / P′_zx −13.0 (bin 평균 τ 면 +10.6 / +5.0), 차이는 <2 THz 음향. 경계 10 μm: +12.4 / +4.9. nq140 과 1.5 % | 새로 (기록: NPHE log 2026-11-03 23:30) |
| TDEP 300 K fc2 (3rd_topology oIII dV_0) | 300 K P_xz +0.182, P_zx −0.118 vs 0 K fc2 +0.070, +0.025 — joint 피팅 변형 5개에서 견고 | 새로 |
