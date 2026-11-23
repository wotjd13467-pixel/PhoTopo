# ① 장거리 쌍극자 항 빼고 SR TB 해밀토니안 만들기

코드: `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\1_hamiltonian\sr_phonon_hr.py` (POSCAR, FORCE_SETS, BORN 있는 폴더에서 실행)

## 왜
극성 결정은 Born 전하 Z* 때문에 원자 사이에 쌍극자–쌍극자 힘이 ~1/r³로 길게 남는다.
2×2×2 슈퍼셀 힘상수를 그대로 실공간 hr로 쓰면 이 꼬리가 잘려서 Γ 근처(LO–TO)가 틀린다.

## 어떻게 (Gonze 방식)
```
(1) phonopy로 Φ 생성 (FORCE_SETS + BORN, is_nac=True, method="gonze")
(2) 슈퍼셀 commensurate q (2×2×2 → 8개)에서
      D_sr(q_c) = D_full(q_c) − D_dd(q_c)       ← D_dd: 역공간 Ewald 합
    역푸리에 → Φ_sr                             (phonopy dm.make_Gonze_nac_dataset())
(3) H_{ia,jb}(R) = Φ_sr(0,R) / ( m_R √(m_i m_j) ) × f²
      f = VaspToTHz = 15.6333  → H(k) 고유값 = ω² [THz²]   (QE면 f = 108.97, 틀리면 주파수 7배 오차)
      m_R = 최소 이미지 다중도 → ndegen 전부 1
```
출력: `phonon_hr_SR.dat` (wannier90 hr 형식, 36 orbital × 27 R, ~2.8 MB)

## 검증
스크립트가 마지막에 hr 대각화 주파수와 phonopy SR 주파수를 9개 q에서 비교.
예제 데이터: **Max Frequency Error 1.3e-13 THz** — 이 숫자가 안 나오면 멈춘다.

## 주의
- `primitive_matrix = "P"` (auto면 축이 재배열돼 극성축이 바뀜)
- 슈퍼셀 2×2×2 고정 (`SUPERCELL_MATRIX`)
- 원본: Simphony 유틸 QE2TBDAT(QE용)를 phonopy(VASP)용으로 수정
