# ② LO–TO 보정 (Simphony)

코드: `C:\Users\techw\Desktop\cjs\2_Areas\01_code\phonon_topology\2_simphony\build_inputs.py` → `run_pn.sh` (WSL, `~/simphony/bin/pn.x`)

## 왜
①에서 뺀 쌍극자 항을 대각화 때 **q마다 해석적으로 다시 더해야** LO–TO 분리가 맞다.
Simphony는 `LOTO_correction = T`이면 D_LR(q)를 Ewald로 더한다 (arXiv:2507.15413 Eq.15–16).

## 조합 검증 (phonopy Gonze 대비 mean / max 오차)
| 조합 | 오차 [THz] | 판정 |
|---|---|---|
| **SR hr + LOTO_correction=T** | **0.106 / 1.749** | ✅ 이것만 |
| full hr + LOTO_correction=T | 0.765 / 4.399 | ❌ 이중계산 (Γ LO +2.47) |
| full hr + added_LR_in_Real_Space=T | 0.211 / 5.283 | ❌ Γ 음향 −4.74 |
| WannierTools | 98 THz 폭주 / 패치해도 2.85 | ❌ 장거리 항 처리 불가 → Simphony 쓰는 이유 |

## 입력 카드
- `LOTO_DT`: ε∞, `LOTO_BC`: **원자당 하나씩 12개(36줄)** Z*
  - BORN에는 대칭독립 원자만 있음 → `phonopy.load(..., is_nac=True)` 후 `ph.nac_params["born"]` (12,3,3) 사용
- 실행: `build_inputs.py --band 17` → `run_pn.sh band_loto` → `band_loto/bulkek.dat`

## 검산 숫자 (예제)
Γ 음향모드 −0.29 / −0.24 / −0.15 THz (−0.3 근처면 정상), 최고 23.7 THz.
