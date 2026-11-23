# PhoTopo 작업 메모 (개발 기록·결정·함정)

> 사용법은 `README.md`(영문, 단계별 레시피)와 `PHTOPO.md`(한글 사용법·검증표). 이 파일은 **왜 이렇게 됐는지**와 **무엇을 확인했는지**를 남기는 곳.
> 최종 갱신 2026-11-23.

---

## 1. 정체

- **PhoTopo** = phonopy 결과(POSCAR, FORCE_SETS 또는 fc2.hdf5, BORN)로 포논 위상(Weyl 노드·χ·Berry·각운동량)과 포논 홀(NPHE P, P′, κ_H), 격자 열전도도를 계산하는 CLI.
- 명령은 **`pt`**, 파이썬 import 이름은 **`phtopo`** (바꾸지 않음 — 밖의 스크립트 10여 개가 `import phtopo` / `python -m phtopo` 를 씀).
- 처음엔 `C:\Users\techw\Desktop\cjs\0_Inbox\2026_11_weyl` 에서 즉흥으로 시작 → 2026-11-23 재사용 코드 원본 자리인 `C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo` 로 승격.
  (3_Resources 는 개념·사용법 정리본 자리라 코드 원본에는 맞지 않음.)

## 2. 폴더·git·설치

```
C:\Users\techw\Desktop\cjs\2_Areas\01_code\PhoTopo\     ← 이 폴더 자체가 git 저장소
├─ pyproject.toml        배포 이름 PhoTopo, 명령 pt = phtopo.cli:main, 선택 의존성 [tau] = phono3py
├─ README.md             영문 사용법 (AI 에이전트용 레시피 포함)
├─ PHTOPO.md             한글 사용법·검증표
├─ NOTES.md              이 파일
├─ topology_설명.md, 1_SR_해밀토니안.md … 4_천넘버.md   개념 설명 (SR TB, LO-TO, 노드 정밀화, 천넘버)
├─ phtopo\               코드
├─ tests\check_example.py   회귀 테스트 (example\ 데이터 필요 — 이 PC 에만 있음)
└─ example\ runs\ simphony\ phtopo_1114\   ← .gitignore (저장소에 안 올림)
```

- **GitHub**: `https://github.com/wotjd13467-pixel/PhoTopo` (2026-11-23 `phtopo` 에서 이름 변경).
  예제 데이터(HfO₂ FORCE_SETS·BORN)는 올리지 않기로 함. **private** (2026-11-23 전환) — 다른 PC 에서 설치하려면 GitHub 로그인 필요.
- **커밋·push 는 WSL 에서** (`/mnt/c/Users/techw/Desktop/cjs/2_Areas/01_code/PhoTopo`). Windows 에는 GitHub SSH 키가 없음.
  CRLF 경고는 정상 (`.gitattributes` 가 LF 로 맞춤), `core.fileMode false`.
- WSL `gh` 토큰은 범위 제한 토큰(fine-grained PAT)이라 **저장소 설정 변경(이름·공개 여부)은 403** → 웹에서 직접.
- **이 PC (WSL)**: venv `~/.venvs/pt` 에 editable 설치 (phonopy 4.8.1, phono3py 4.8.2). `pt` = `~/.local/bin/pt`.
  Windows 에서는 앱 제어 정책이 `pt.exe`·spglib DLL 을 막으므로 **WSL 에서 실행**.
- **다른 컴퓨터**:
  ```
  pip install -U pip          # 꼭 먼저 — Ubuntu 기본 pip 22.0 은 오류 없이 설치를 건너뜀 (실제 확인)
  pip install git+https://github.com/wotjd13467-pixel/PhoTopo.git
  pip install phono3py        # tau / kl / pprime / 3rd 쓸 때
  pt -h
  ```

## 3. 명령 한눈에

| 분야 | 명령 | 하는 일 |
|---|---|---|
| 준비 | `pt relax`, `pt 2nd`, `pt 3rd` | MLIP 구조 완화, fc2·fc3 (phonopy/phono3py + MACE/ORB/SevenNet) |
| 위상 | `pt band` | 포논 분산 — k 경로는 **seekpath 자동** (c2db 사이트와 같은 seekpath 라이브러리, 좌표를 이 POSCAR 역격자로 변환·검산), 직접은 `--path "G X S \| Z U"` |
| | `pt hr` | 단거리 TB 해밀토니안 `phonon_hr_SR.dat` |
| | `pt scan`, `pt nodes`, `pt line` | Weyl 노드 찾기 (BZ 전체 / 면 하나 / 고대칭선) |
| | `pt chi`, `pt box`, `pt berry` | χ (구·상자 FHS), Berry 곡률 지도 |
| | `pt pam` | 포논 각운동량 S_n(q) (원편광). `--band 11-12` = **그 밴드 번호 그대로**, `--shift`, `--pairsum`, `--verify` |
| | `pt simphony` | Simphony 교차검증 입력 |
| 포논 홀 | `pt nlhall`, `pt spectral` | NPHE 응답 P_ab(T), 주파수 분해 P(ν) |
| | `pt tau`, `pt pprime` | phono3py 수명 τ(ω,T), 모드별 수명을 넣은 P′ |
| | `pt kappa` | 열홀 κ_H (NPHE), `--linear --B 10` 이면 자기장 선형 κ_xy(B) |
| 열전도 | `pt kl` | 격자 열전도도 κ_L(T), phono3py RTA |
| 그림 | `pt plot` | nlhall·pprime npz → png 또는 csv (계산 없음) |

## 4. 이번에 만든 것·고친 것 (2026-11-16 ~ 11-23)

| 날짜 | 내용 | 커밋 |
|---|---|---|
| 11-16 | **`pt plot`** 신설: `--nlhall [npz]` / `--pprime [npz]` (이름 없으면 `--dir` 의 최근 파일), `--comp xz zx`, `--csv`, `--temp`. shift 여러 개면 평균 ± std 띠 | 8809891 |
| 11-16 | **`pt kl`** 신설: fc2 = FORCE_SETS 또는 fc2.hdf5 (FORCE_SETS 없으면 fc2.hdf5 자동), fc3 = `--fc3` (기본 fc3.hdf5), `--mesh` 기본 11, `-T 100:800:100`, **동위원소 기본 켬** (`--isotope F` 로 끔), `--boundary`, 출력 kl.csv | 1e8e93f |
| 11-16 | **음수 κ 버그 수정**: phono3py API 의 cutoff_frequency 기본 1e-4 가 Γ 근처 0 모드를 넣어 κ_zz = −1.66 W/mK. CLI 기본과 같은 **1e-2** 로 고정 (`tau.py` 의 rta → tau·kl·pprime 공통) | 1e8e93f |
| 11-16 | `-T 300` 처럼 온도 하나도 받게 (`nlhall.t_arg`). README 에 η 외삽 절차 | 1e8e93f |
| 11-20 | **η→0 외삽**: `pt plot` 이 η>0 값 2개 이상이면 선형 외삽선·`*_eta0fit` 열. 3개 이상이면 가장 작은 η 가 큰 η 둘의 추세에서 10% 넘게 벗어날 때 "`--nq` 키우기" 경고. 범례는 그림 밖으로 | 0e3a6a2 |
| 11-20 | WSL venv 고침: phonors·phonopy 버전 불일치 (`grid_index_from_address` 없음) → phonopy·phono3py 4.8 로 올림 | — |
| 11-20 | 이름 **PhoTopo** (README 제목, 설명, pyproject) | 0e3a6a2 |
| 11-22 | **`pt pam`** 커밋 + `--band` 가 무시되던 버그 수정 (쌍합은 전체로 낸 뒤 고름, npz 에 bands 저장). `pt pprime` 요약표 중복 줄 수정 | d330750 |
| 11-23 | 폴더 승격 `0_Inbox\2026_11_weyl` → `2_Areas\code\PhoTopo`, GitHub 이름 변경, **저장소를 pip 설치 가능 구조로** (pyproject 루트, 코드 `phtopo\`, 예제 제외) | 8700902 |

같이 만든 것 (PhoTopo 밖):
- **C2DB MCP 서버** `C:\Users\techw\Desktop\cjs\2_Areas\04_tools\research_tools\c2db_mcp.py` (Claude 에 user 범위 등록, 이름 c2db).
  도구 `c2db_search`(웹 필터 문법), `c2db_material`(물성 표, `contains` 로 줄 거르기), `c2db_poscar`(POSCAR 저장).
  C2DB 는 공식 API 가 없고 db 파일은 요청제라 웹 화면을 파싱 — 사이트 구조가 바뀌면 표 파싱만 고치면 됨. 데이터 CC BY-NC.

## 5. 확인한 숫자 (검증 근거)

- **pt kl = phono3py CLI 일치**: `C:\Users\techw\Desktop\cjs\4_Archives\06_HfO2\_studies\HfO2_hydrostatic_NPHE\dV_0\fc3`, mesh 5, 300 K, 동위원소 끔 →
  κ_xx, yy, zz = **7.652 / 10.307 / 9.034 W/mK** (CLI 와 같음, phonopy 4.8 venv 에서도 같음). fc2·NAC·primitive 는 원인이 아니었고 cutoff_frequency 가 원인.
- **mesh 수렴** (`C:\Users\techw\Desktop\cjs\1_Projects\NPHE_HfO2\nphe\lifetime_convergence\tau\`): 300 K κ_xx mesh 11 = 12.30, mesh 19 = 13.36 W/mK, 아직 한 단계에 ~1% 씩 오름. **mesh 5 는 ~20% 작게 나옴.**
- **η 외삽 예** (`C:\Users\techw\Desktop\cjs\1_Projects\NPHE_HfO2\nphe\results\nphe_parent_nq60.npz`, 300 K P_xz): η 0.08 → 0.115, 0.04 → 0.155, 외삽 → 0.195 meV·kB². (η = 0 직접값 0.41 은 NAC 발산이라 안 씀)
- **회귀 테스트** `tests\check_example.py` (phonopy 4.8): hr, chi(−1), box(+1), scan, line, 비직교 rlu, cli, band, pprime 전부 통과.
- `pt pam --verify` 통과: |S| ≤ 1, S(−q) = −S(q) (TRS, ~1e-14), Σ_n S_n = 0.

## 6. 규칙·함정 (다시 데이지 않게)

- **원본 사본은 수정 금지**: `nphe_vec.py`, `kappa_nphe.py`(40), `spec_vec.py`(46), `tau_omega.py`(39), `aphe.py` 는 원본 스크립트 사본.
  "프로젝트 끝나고 교수님 허락 떨어지면 그때 수정" (사용자 결정). 고칠 게 있으면 감싸는 쪽(`kappa.py`, `spectral.py`, `tau.py` …)에서.
- **η (Kubo 정규화)**: NAC 가 있으면 η = 0 은 발산. **η = 0.08, 0.04, 0.02 로 돌려 η → 0 외삽**. 0.02 가 추세에서 벗어나면 `--nq` 를 키울 것.
  기본값: nlhall·spectral 0, 0.08, 0.04 / pprime 0.08 / kappa (NPHE) 0.08 / kappa `--linear` 0.
- **κ_L 은 mesh 수렴 필수** — 11, 13, 15 … 로 확인. 동위원소는 실제 시료에 맞게 기본 켬.
- **phonopy 를 직접 구현으로 대체하지 않기로 함** (11-22 검토): D(q) 는 쉽지만 FORCE_SETS → fc2 대칭 피팅, Gonze NAC, 3-포논 τ 는 다시 짜면 검증 비용만 크고 얻는 게 없음. 원본 사본도 phonopy 전제. 버전 문제는 버전 고정으로 푸는 게 맞음.
- phonopy·phonors·phono3py 버전이 어긋나면 import 단계에서 깨짐 → 같이 올릴 것.
- `pt pam` 의 `--pairsum` 은 번호로 (1,2), (3,4) … 를 묶음 — 실제 축퇴쌍이 그렇게 놓이는 곳(q = ±1/2 면 등)에서만 의미.
- 패키지 폴더 `phtopo\` 이름 바꾸면 import 깨짐. 저장소 이름만 PhoTopo.

## 7. 물리 메모 (발표 준비하며 정리한 것)

- 선형 열홀: 포논계의 시간 역전 대칭 때문에 Ω(−k) = −Ω(k) → BZ 합에서 0. 비선형(Berry 곡률 쌍극자)은 TRS 에서 짝수라 살아남음.
- 전류: j_a ∝ ε_abc (∇T)_b (Pᵀ∇T)_c. 성분으로 κ^nl_ab = −(τ/ħ²) ε_abc Σ_d P_dc ∂_dT (슬라이드 유도 부호).
  a, b 가 정해지면 c 는 하나뿐이고, **Σ_d** 가 남음 — ∇T 가 b 방향뿐이면 κ^nl_ab = −(τ/ħ²) ε_abc P_bc ∂_bT.
- P 의 대각 성분은 차이로만 들어감 (예: P_xx − P_zz) — 등방 부분은 상쇄.
- y 방향 열 전류 전개 (P′ = 모드 수명 넣은 응답):
  j_y = κ_yy ∂_yT + (1/ħ²)[P′_xz(∂_xT)² − P′_zx(∂_zT)² + (P′_zz − P′_xx)∂_xT∂_zT + P′_yz∂_xT∂_yT − P′_yx∂_yT∂_zT],
  κ^nl_yx = +(1/ħ²)Σ_d P′_dz ∂_dT, κ^nl_yz = −(1/ħ²)Σ_d P′_dx ∂_dT.
- 대칭: P 는 유사텐서, P_ab → det(R) R R P. mm2 (극성축 z) 에서는 P_xy, P_yx 만 허용.
  **pt 계산 좌표에서는 극성축이 y** 라 살아남는 성분이 P_xz, P_zx (사용자 확인 사항 — 다시 따지지 않음).

## 8. 열린 것

1. **κ_H 부호 결정**: `pt kappa` 는 Luo 2023 식 8 의 j = +(τ/Vħ²)… 부호, 슬라이드 유도는 −. 크기는 같고 j·ΔT⊥ 방향만 반대. 정하면 `kappa.py` 에 반영.
2. ✅ GitHub private 전환 (2026-11-23).
3. pyproject 에 검증된 버전 고정 (`phonopy==4.8.*`, `phono3py==4.8.*`) — 한 줄.
4. 회귀 테스트가 example\ 데이터를 요구 → 다른 PC 에서는 안 돌아감 (데이터를 안 올리기로 했으므로 그대로 둠).
5. 빈 옛 폴더 `C:\Users\techw\Desktop\cjs\0_Inbox\2026_11_weyl` 삭제 (세션이 그 경로에서 열려 있는 동안은 잠김).
6. 예전부터: LBTE 미지원, FC4 모듈 없음 (phono3py 미지원 → symfc/hiphive), `PHTOPO.md` 의 `--path` 설명 갱신, parent 3×3×3 nlhall shift 2, NPHE_HfO2 의 `01_current.md`·`POSTER.md` 에 남은 2×2×2 숫자.
