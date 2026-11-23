# 포논 Weyl 토폴로지 계산 — 설명용 정리

남에게 설명할 때 보는 문서. 코드는 이 폴더 `phtopo\` (CLI `pt`, 사용법 `README.md`·`PHTOPO.md`).
옛 단일 스크립트판: `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology`

## 한 장 흐름

```
POSCAR + FORCE_SETS + BORN   (VASP 유한변위 2×2×2 + Born 전하 Z*, ε∞)
        │
        ▼  ① 장거리 쌍극자 항 빼기 (역공간 Ewald, Gonze)        → 1_SR_해밀토니안.md
SR 힘상수 Φ_sr  →  실공간 TB 해밀토니안 phonon_hr_SR.dat
        │
        ▼  ② LO–TO 보정: 매 q마다 D_LR(q)를 다시 더함          → 2_LOTO_보정.md
D(q) = D_sr(q) + D_LR(q)   (Simphony LOTO_correction = T)
        │
        ▼  ③ 노드 정밀화: 갭 최소점 → 갭 ≈ 0                    → 3_노드_정밀화.md
Weyl 노드 좌표 (분수좌표)
        │
        ▼  ④ Chern number (chirality χ = ±1)                    → 4_천넘버.md
Wilson loop (Simphony)  /  FHS·Kubo (파이썬)  — 두 길 교차검증
```

## 파일 지도

| 단계 | 코드 (원본) |
|---|---|
| 예제 입력 | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\0_example_data\` (pristine HfO₂ Pca2₁, 12원자) |
| ① SR hr | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\1_hamiltonian\sr_phonon_hr.py` |
| ② LO–TO + Simphony 입력 | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\2_simphony\build_inputs.py`, `run_pn.sh` |
| ③ 노드 | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\2_simphony\example_findnodes\` / `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\3_python\1.find_nodes.py` |
| ④ χ | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\2_simphony\example_chirality\` / `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\3_python\2.chirality_phonopy.py`, `3.fhs_box_chi.py` |
| 코드 검증 | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\3_python\5.chirality_unittest.py` (답 아는 장난감 모형) |
| 함정 목록 | `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\2_simphony\HANDOFF_WEYL_함정목록.md` |

## 설명할 때 핵심 세 줄
1. 극성 결정은 Born 전하 때문에 힘상수가 장거리(~1/r³) 꼬리를 끈다 → 그대로 실공간 TB로 자르면 Γ 근처(LO–TO)가 틀린다.
2. 그래서 쌍극자 항을 역공간 Ewald로 빼서 짧은 실공간 hr을 만들고, 대각화할 때 q마다 해석적으로 다시 더한다.
3. 노드는 글라이드면 **밖** 일반점에서 찾고, χ는 감싸는 곡면의 Berry flux / 2π — 반지름 plateau와 ∑χ = 0으로 검산.
