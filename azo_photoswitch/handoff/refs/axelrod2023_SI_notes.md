# Axelrod, Shakhnovich, Gómez-Bombarelli, ACS Cent. Sci. 2023 (SI 정리)

Thermal half-lives of azobenzene derivatives: virtual screening based on intersystem crossing using a machine learning potential. DOI 10.1021/acscentsci.2c00897 (open access, PMC9951306; arXiv 2207.11592). 아래는 사용자가 제공한 SI(20쪽)에서 이 프로젝트에 필요한 내용만 옮긴 것이다. 괄호 안은 SI 절 번호. 본문 PDF는 제공되지 않았으므로 본문 수치(Fig. 4 등)는 확인하지 않았다.

## 모델과 데이터 (S1, S8)

- 구조: PaiNN (convolution 5회), PyTorch. 에너지에 D3BJ를 해석적으로 더함 (E = E_model + E_D3).
- 라벨: SF-TDDFT, BHHLYP/6-31G*, Q-Chem 5.3. Pretraining은 gas phase 680,736개(Axelrod 2022 Nat. Commun. 13, 3440 데이터), fine-tuning은 C-PCM(water) 42,938개.
- Active learning 15 rounds, 합계 43,938 계산. 각 round에서 1,000개 (SMILES, mechanism) 쌍으로 TS workflow를 돌리고 3,000 geometry를 골라 DFT. 선택 비율: force 분산(3-model committee) 기준 50 %, 에너지 Boltzmann 기준 30 %, 무작위 20 %.
- S0 판별: 가장 낮은 3개 SF root 중 ⟨S²⟩가 낮은 2개를 singlet으로 보고, 그중 낮은 쪽을 S0로 지정. S0의 ⟨S²⟩ > 1이면 버림. Training set 평균 ⟨S²⟩ = 0.16.
- Triplet 모델은 S0/T1 gap과 그 gradient로 학습. ⟨S²⟩가 2.0-2.4 범위를 벗어나면 버림. Ms=0 excited triplet 에너지를 사용함. azobenzene E_X를 SF-EOM과 비교하면 reference triplet과 excited triplet이 각각 약 5 kcal/mol씩 반대 방향으로 어긋났다.
- Loss: energy MAE와 force MAE의 가중합 (ρE 0.2, ρF 1.0), Adam, V100 1장에서 모델당 약 2일.
- 공개: github.com/learningmatter-mit/azo_barriers (MIT). models/에 singlet, triplet, s0_s1 모델(seed별 0, 1, ...)과 exclude_specs_w_exp(실험값이 있는 species를 뺀 학습) 변형이 있다고 README에 적혀 있음. Barrier 데이터 DOI 10.18126/unc8-336t (내용은 미확인).

## Workflow (S3)

- Relaxed scan 4종(rotation 2, inversion 2), 20 step, ASE에서 내부좌표를 조정. Restraint: E_α = k(α − α_n)², E_ω = −k cos(ω − ω_n), k = 1 Ha.
- Inversion: CNN 또는 NNC를 179.5°까지 (180°는 Cartesian derivative가 정의되지 않음).
- Rotation: CNNC ±90°까지. CNN과 NNC를 122°로 고정함. 이 제약이 없으면 scan이 inversion TS로 무너지는 경우가 있었다.
- Conformer: CREST 방식을 NN으로 재구현함 (MTD 1회/stage, energy window 15 → 8 → 2.5 kcal/mol). TS는 CNNC 원자를 고정한 채 탐색. CREST 대비 TS 에너지 차 평균 0.28 kcal/mol.
- TS: eigenvector following (Baker RFO), 수치 Hessian. 허수 진동수 1개, 크기 200 cm⁻¹ 이상이어야 TS로 인정.
- MECP: S0 IRC를 따라가며 E_T1 − E_S0의 부호가 바뀌는 점을 찾고, F' = P F̄ + (1/α) ΔE ΔF로 최적화 (α = 12.55 kcal/mol, 결과는 α에 둔감). 이 프로젝트의 orca_parse.mecp_forces가 같은 식이다.
- Free energy: mRRHO(rotor cutoff 50 cm⁻¹) + conformer 항 (E_conf, S_conf). ISC의 G_X, H_X, S_X는 rotational TS의 thermostatistics를 대신 사용 (crossing에서 평균 Hessian을 쓰면 α 의존이 커져서).
- 필터 9개 (S9). 그중 7, 8번: MECP가 cis 쪽에 하나, trans 쪽에 하나 있어야 하고 각 rotational TS가 IRC로 cis와 trans에 연결되어야 함. 25,000개 중 18,877개가 통과.

## 속도식 (S4, S5)

- NA-TST: k = k_ISC exp(−β ΔG_X). WKB 식(S18)에서 H_SO를 상수 20 cm⁻¹(CASPT2 값)로 두었다. TDDFT로 계산한 H_SO는 약 40 cm⁻¹이고 유도체 간 범위가 25 %였다.
- t_ISC: S→T 5.7 ps, T→S 4.2 ps. 유도체 간 4.8-5.8 ps로 거의 일정.
- 유효 활성화 엔트로피 (S28): ΔS_eff = k_B[ln(h k_ISC / k_B T) − 1/2] + ΔS_X. 이 프로젝트의 계산으로는 298 K에서 −31 ~ −34 J/mol·K, 333 K에서 −32 ~ −35 J/mol·K (t_ISC 4.2-5.8 ps, ΔS_X = 0).
- 실험 ΔG‡ 변환: τ = (e/2) τ½이라고 적혀 있다. 일반적인 관계는 τ = τ½/ln 2 = 1.443 τ½이고 e/2 = 1.359이므로 약 6 % 다르다 (ΔG로 0.04 kcal/mol). 오타로 보이지만 확인하지 않았다. 이 프로젝트는 τ = 1/k, t½ = ln2/k를 쓴다.

## 전자구조 벤치마크 (S11, S12, Table S3; azobenzene, gas phase, kcal/mol)

| method | basis | ΔE† (rot TS) | ΔE_X (S0/T1 crossing) |
|---|---|---|---|
| B3LYP-D3BJ (restricted) | cc-pVDZ | 35.6 (90°에서 cusp) | n/a |
| DLPNO-UCCSD(T) | F12 D/T extrap. | 42.1 | n/a (triplet 미수렴) |
| SF-TDDFT BHHLYP | 6-31G* | 31.5 | 27.8 |
| SF-TDDFT BHHLYP-D3BJ | 6-31G* | 32.6 | 28.9 |
| CASPT2(14,12) | cc-pVDZ | 25.4 | 18.7 |
| SF-EOM-CCSD(dT) | 6-31G* | 28.7 | 23.5 |

- Restricted DFT와 UCCSD(T)는 90°에서 cusp를 보여 rotational TS를 최적화할 수 없다. UCCSD(T)는 restricted로 붕괴했고(⟨S²⟩ = 0), T1 diagnostic은 최대 0.013이어서 multireference 성격을 탐지하지 못했다.
- SF-TDDFT는 정성적으로 맞다 (매끄러운 최대점, 양쪽의 S/T crossing). 정량적으로는 SF-EOM 대비 TS +3.9, MECP +5.4 kcal/mol 높다. 따라서 ΔG_eff − ΔG†가 약 1.5 kcal/mol 과대평가된다 (S6).
- SF-EOM 기준 ΔH_X ≈ 21.0 kcal/mol이 실험 ΔH‡ 21.1 kcal/mol(Asano 1981)과 맞는다.
- Concerted inversion은 허수 진동수가 2개라 true TS가 아니다. Inversion-assisted rotation은 inversion과 같은 그룹으로 묶었다 (S11).

## 스크리닝 결과와 한계 (S6, S7)

- SF-TDDFT 수준에서 ΔG_eff < ΔG†인 경우가 65 %, 1.5 kcal/mol 보정 후 88 %였다. 본문은 모든 유도체가 ISC로 이성질화한다고 가정했다.
- TST에서 rotation과 inversion의 비율은 55:45로, 뚜렷한 선호가 없었다.
- 실험 수명 대비 절대값은 TST, ISC, inversion-only 각각 10⁴, 10⁵, 10⁷배 과대평가되었다. 오차가 계통적이어서 Spearman 순위 상관은 높다.

## 이 프로젝트에 주는 함의 (해석, 원문 아님)

1. H_SO와 k_ISC가 상수이면 k_ISC는 I(이중 차분)에서 정확히 상쇄된다. 네 corner가 모두 ISC 채널이면 I는 ΔΔΔG_X에서만 온다.
2. 반대로 한 corner만 adiabatic S0 채널(push-pull의 closed-shell polar rotation)로 바뀌면, 같은 ΔG에서도 ln k가 ln(k_BT/h k_ISC) ≈ 3.4만큼 커진다. 이것이 I에 그대로 더해진다. 실험 C04의 I = 7.41 중 약 절반 규모다.
3. Axelrod 필터 7, 8은 S/T crossing이 없는 species(우리 가설의 polar 채널)를 걸러낸다. 따라서 19k 스크리닝은 이 경로를 체계적으로 보지 못했을 가능성이 있다. 이것은 추론이며, Stage 1에서 1-pyr, 1-dma가 필터에서 탈락하는지로 확인할 수 있다.
4. Ahmed 2017의 Eyring fit ΔS‡ (1-F −35.4, 2,2′-diF −37.5, 2-pyr1 −35.6, 1-pip −36.5 J/mol·K)는 ISC 예측 ΔS_eff(−31 ~ −35)와 수치상 일치한다. 다만 음의 ΔS‡는 용매 정렬 등 다른 원인으로도 생길 수 있으므로 ISC의 증거가 아니라 정합성 확인으로만 쓴다.
