# 연구 계획 (초안 v0.2, 2026-12-09)

상태:
- 사용자 동의: 중심 질문, "C04 family부터 단계 확장".
- 사용자 확정 (2026-12-09): 라벨 레벨 L_SF는 Axelrod 호환으로 한다. 환경 구성과 Stage 일정은 사무실 Claude Code가 하드웨어를 확인한 뒤 직접 계획한다.
- 미확정: 파일럿 분자 목록, 판정 기준 (8절). 확정되면 버전을 올리고 날짜를 적는다.

## 1. 질문

같은 고리의 ortho 두 자리에서 F → amine 치환 효과가 다른 쪽 ortho의 F/H에 따라 크게 달라진다 (Ahmed 2017, Kuntze 2022, 아세토나이트릴, 25 °C). 이것을 interaction I로 정량했다.

| cycle | I (ln k) | ΔΔΔG (kJ/mol) | amine 효과, 다른 쪽 H | amine 효과, 다른 쪽 F |
|---|---|---|---|---|
| C04 (pyr) | +7.41 | −18.4 | 9.20 | 1.79 |
| dma | +6.12 | −15.2 | 6.53 | 0.41 |
| pip | +1.56 | −3.9 | 1.52 | −0.03 |

I = Σ c_i ln k_i, c = (+1, −1, −1, +1), 멤버 순서 (2-F, 2-x1, 1-F, 1-x). I > 0이면 F가 amine의 가속 효과를 가린다(masking).

가설(pathway switch): masking이 큰 이유는 barrier가 비가산적이어서만이 아니다. 치환 조합이 반응 채널 자체를 바꾸기 때문이다. 구체적으로, F만 있거나 F와 amine이 함께 있는 corner는 S0 → T1 → S0 ISC 채널(Axelrod 2023의 기본 경로)로 반응한다. 반면 다른 쪽 ortho가 H이고 강한 공여성 amine(pyr, dma)이 있는 corner는 closed-shell polar(push-pull) rotation TS를 지나는 adiabatic S0 채널로 바뀐다.

정량적 형태:

ln k = ln A_channel − ΔG_channel / RT,  A_ISC = k_ISC ≈ 1/(5 ps),  A_S0 = k_BT/h

I = I_barrier + I_switch

k_ISC가 상수이면 모든 corner가 같은 채널일 때 I_switch = 0이다. 한 corner만 채널이 바뀌면 I_switch = ±ln(k_BT/h k_ISC) ≈ ±3.4 (298 K, t_ISC 5 ps; 4.2-5.8 ps에서 3.3-3.4). 1-pyr만 바뀌면 C04 I의 약 3.4가 switch 몫이고 나머지 약 4.0(약 10 kJ/mol)이 barrier 몫이 된다.

이 분해는 Axelrod의 H_SO 상수 근사와 NA-TST 식에 기대고 있다. 그 근사가 틀리면 숫자는 바뀌지만, "채널이 바뀌면 prefactor 차이가 I에 남는다"는 구조는 남는다.

## 2. Axelrod 2023에서 가져오는 것과 가져오지 않는 것

자세한 내용은 refs/axelrod2023_SI_notes.md에 있다.

가져오는 것:
- 경로 정의: rotation 2, inversion 2, ISC (MECP 양쪽).
- Scan 제약: rotation 시 CNN 122°, inversion 상한 179.5°.
- S0/T1 판별 규칙: ⟨S²⟩ 기준.
- MECP 식 (S6-S10).
- NA-TST와 상수 k_ISC.
- mRRHO (cutoff 50 cm⁻¹).
- Active learning 비율 (50/30/20).
- Pretrained 모델 (azo_barriers, MIT).

라벨 레벨은 SF-TDA BHHLYP-D3BJ/6-31G*로 맞춘다. 그래야 우리 ORCA 라벨로 그들의 PaiNN을 fine-tune할 수 있다. Solvent는 C-PCM 아세토나이트릴로 바꾼다. C-PCM의 유전 인자 f(ε) = (ε−1)/ε는 water 0.987, MeCN 0.972로 약 2 % 차이이므로 라벨 호환성에 큰 문제는 없다고 본다. 다만 이것은 추정이다.

가져오지 않는 것:
- "모든 유도체가 ISC"라는 가정. 이 가정을 검증하는 것이 이 연구의 질문이다.
- 필터 7, 8 (MECP 양쪽 존재 요구). polar 채널 후보를 걸러내므로, 우리는 필터 대신 "MECP 없음"을 하나의 결과로 기록한다.
- 절대 수명 예측. 그들 결과에서 절대값은 10⁴-10⁵배 과대평가였다. 우리는 이중 차분 I와 채널 분류만 비교 대상으로 삼는다.

## 3. 이미 있는 실험 근거와 corner별 사전 예측

| corner | τ (25 °C) | ΔG‡ (kJ/mol) | ΔS‡ (J/mol·K) | 예측 채널 |
|---|---|---|---|---|
| 1-F | 41.8 h | 102.6 | −35.4 | ISC |
| 2-F (2,6-diF) | 430 h | 108.4 | −59.9 (60-70 °C, 외삽 4배, 신뢰 낮음) | ISC |
| 2-pyr1 | 72 h | 103.9 | −35.6 | ISC |
| 1-pip | 9.1 h | 98.8 | −36.5 (raster 판독) | ISC |
| 2-pip1 | 445 h | 108.4 | 없음 | ISC |
| 2-dma1 | 286 h | 107.3 | 없음 | ISC |
| 1-pyr | 15.2 s | 79.8 | 없음 | polar S0 |
| 1-dma | 219 s | 86.4 | 없음 | polar S0 |

ISC 예측값 ΔS_eff는 −31 ~ −35 J/mol·K (ΔS_X = 0 가정)이고, 측정된 네 화합물(2,6-diF 제외)이 이 범위와 맞는다. 1-pyr와 1-dma는 25 °C 한 온도에서만 측정되어 ΔS‡가 없다. 따라서 polar 채널 예측은 아직 실험적으로 검증되지 않았다.

이 가설은 실험으로 반증할 수 있다. 1-pyr의 ΔS‡가 −30 J/mol·K 근처로 나오면 polar 채널 가설이 약해진다. 실험은 이 프로젝트 범위 밖이므로 논문에서 제안으로만 쓴다.

Pip와 pyr의 대비는 1-pip(9.1 h)와 1-pyr(15 s)의 차이다. Kuntze 2022 DFT에서 trans 구조의 ring-azo 비틀림은 1-pyr 2°, 2-pyr1 23°였다. pip는 고리 크기 때문에 N lone pair가 덜 공액된다고 보는 것이 자연스럽다. 이것이 pip가 polar 채널로 넘어가지 못하는 이유라는 예측이며, amine twist와 N angle sum을 descriptor로 기록해 검증한다.

## 4. 사전 등록 가설과 판정 기준

생산 계산 전에 고정한다. 바꿔야 하면 이 절에 날짜와 이유를 남긴다.

- H1: 1-F, 2-F, 2-pyr1, 1-pip, 2-pip1, 2-dma1의 rotation barrier top은 diradicaloid다. 조건은 BS-UKS ⟨S²⟩ ≥ 0.5, 또는 SF-TDA |E_T1 − E_S0| ≤ 3 kcal/mol이면서 양쪽에 S/T crossing 존재.
- H2: 1-pyr, 1-dma의 barrier top은 closed-shell polar다. 조건은 ⟨S²⟩ < 0.2, gap ≥ 5 kcal/mol, crossing 없음. 추가로 cis 대비 dipole 증가가 1-F보다 크다.
- H3: 채널 합 속도식으로 계산한 I_dft의 부호가 C04와 dma에서 맞고, |I_dft(pip)|가 셋 중 가장 작다 (analyze.gate_G2).

임계값(0.5, 0.2, 3, 5 kcal/mol)은 판단으로 정한 값이다. 근거는 다음과 같다. ⟨S²⟩ 1은 완전 diradical, 0은 closed shell이다. 3 kcal/mol은 SF-TDDFT의 MECP 오차(약 5 kcal/mol)보다 작게 잡았다.

판정 gate:

| gate | 내용 | 통과 조건 |
|---|---|---|
| G0 | 환경과 레벨 재현 | smoke test S1-S7 통과. azobenzene gas phase SF-TDA BHHLYP-D3BJ/6-31G*의 ΔE†, ΔE_X가 Table S3의 32.6, 28.9 kcal/mol과 각각 1.5 kcal/mol 이내 (geometry 출처와 프로그램이 다르므로 여유를 둠). |
| G1 | 채널 분류 | 8개 중 6개 이상이 "ambiguous"가 아님. H1, H2 각각 맞은 개수 보고. |
| G2 | I 정성 재현 | H3. 기준 설정 (t_ISC 5 ps, shift 0)에서 판정하고, 민감도 격자(t_ISC 4.2/5.8 ps, ISC shift −1.5 kcal/mol)에서도 유지되는지 보고. |
| G3 | 엔트로피 정합 | ISC로 분류된 corner의 ΔS_eff 예측이 Ahmed fit (1-F, 2-pyr1, 1-pip, 3-F)과 ±10 J/mol·K 이내. 2,6-diF는 제외 (fit 신뢰 낮음). |

H2가 틀리는 경우(1-pyr도 ISC)에는 I가 전부 barrier 몫이 된다. 그러면 질문은 "F가 amine의 charge-transfer 안정화를 막는 기하/전자 요인"으로 바뀌고, 4절의 descriptor로 barrier를 분해한다. 이 경우도 결과로 쓸 수 있으므로 계산은 낭비되지 않는다.

## 5. 단계

### Stage 0: 환경과 smoke test (사무실 PC, WSL2)

env/SETUP_WSL.md를 따른다. azobenzene(24 atoms)으로 확인할 항목:

- S1: ORCA 병렬 실행 (12 core, %pal), CPCM(Acetonitrile).
- S2: SF-TDA 단일점. Root 출력 형식을 확인하고 orca_parse.RX["state"]를 맞춘다. S0/T1 판별이 Axelrod 규칙대로 되는지 본다.
- S3: SF-TDA EnGrad (IRoot 지정 gradient). BHANDHLYP에 D3BJ 파라미터가 있는지 확인한다.
- S4: BS-UKS (BrokenSym 1,1) 수렴과 ⟨S²⟩, STABPerform.
- S5: Relaxed scan과 Constraints 구문 (0-based index).
- S6: SurfCrossOpt로 BS singlet/triplet MECP. 안 되면 ASE와 orca_parse.mecp_forces로 SF-TDA MECP를 구현하고, 이를 기본 경로로 삼는다.
- S7: orca_parse summary/dataset이 실제 출력에서 맞게 동작하는지. 테스트에 실제 출력 조각을 추가한다.
- 타이밍: 2-pyr1(44 atoms)의 SF-TDA EnGrad 1회 시간을 재고, Stage 2 전체 비용을 추정해 보고한다.
- G0: azobenzene gas phase rotation scan(SF-TDA)으로 Table S3을 재현한다.

### Stage 1: zero-shot data-driven 기준선 (azo_barriers)

mlip/README_ko.md 참조. 파일럿 8개와 benchmark 2개를 pretrained 모델로 돌린다. 기본 모델과 exclude_specs_w_exp 모델 두 가지로 돌린다.

출력:
- 각 채널의 ΔG
- 필터 통과 여부, 특히 MECP 탐색 실패 여부
- I_zero-shot 두 가지: ISC-only, 그리고 채널 합

사전 예측: H2가 맞다면 ISC-only I는 C04와 dma에서 실험보다 약 3.4 작다. 1-pyr, 1-dma에서는 MECP 탐색 실패나 필터 탈락이 나타날 수 있다.

이 단계는 GPU가 있으면 짧고, CPU만 있으면 conformer MTD가 병목이다 (SI S3.2). 소요 시간은 Stage 0에서 잰다.

### Stage 2: ORCA 검증 (파일럿 8개)

분자마다 다음 순서로 진행한다. Stage 1의 NN geometry(scan, TS, MECP)가 있으면 시작점으로 쓴다.

a. cis/trans conformer: CREST (GFN2-xTB, ALPB MeCN) 상위 5개를 opt_gs + freq로 최적화하고, sf_sp로 S0 에너지를 얻는다. ensemble_G로 G를 계산한다.
b. Rotation: scan_rot_bs (CNNC 10 → 170°, 17점) 후 각 점에서 sf_sp (S0, T1, ⟨S²⟩)를 계산한다. 이것으로 profile, crossing 위치, classify_rotation 입력을 얻는다.
c. ISC 채널: cis 쪽과 trans 쪽 MECP를 찾는다. ΔG_X는 SF-TDA E_X − G(cis ensemble)에 rotational TS의 thermal 항을 더해 구한다 (Axelrod S3.6).
d. Polar 후보(⟨S²⟩ < 0.2): RKS로 rotational TS를 OptTS로 찾고, freq, stability, sf_sp를 계산한다.
e. Inversion 양쪽: scan_inv, optts_inv, freq, irc.
f. 모든 EnGrad 결과를 orca_parse dataset으로 mlip/dataset/에 쌓는다 (MLIP seed data). Scan 점도 모두 포함한다.
g. channels.csv와 rotation.csv를 채워 analyze.py로 G1-G3를 판정한다.

선택 항목 (비용 확인 후): 1-F와 1-pyr의 barrier top 두 점에서 CASSCF/NEVPT2 단일점을 계산해 SF-TDA의 채널 간 오차가 다른지 본다. DLPNO-CCSD(T)는 이 점에서 믿을 수 없다 (Axelrod S12: restricted로 붕괴).

### Stage 3: cross-ring 확장

3-F, 3-pyr1, 3-pip1, 3-dma1을 같은 pipeline으로 계산한다. 실험 I는 pyr +2.47, pip −0.96, dma −0.65로, 같은 고리일 때와 부호와 크기가 다르다.

예측: 3-pyr1(258 s)과 3-dma1(165 s)도 polar 채널이면 cross-ring cycle에서 switch 몫이 상쇄된다. 그러면 I는 barrier 몫만 남아야 한다. 이것은 1절 가설의 독립적인 내부 검증이다.

### Stage 4: MLIP fine-tune과 interaction map (조건부)

세 조건이 모두 맞을 때만 진행한다.
1. G1, G2 통과.
2. Stage 1의 zero-shot이 파일럿 corner 중 1개 이상을 잘못 분류했거나, |I 오차|가 2 ln unit을 넘음.
3. GPU가 있거나, CPU 학습 시간이 감당 가능함.

방법: Stage 2-3의 ORCA 라벨(MeCN)로 PaiNN을 fine-tune한다. Active learning은 Axelrod 방식(committee 3개, 50/30/20)을 따른다. 그다음 측정되지 않은 position × group 조합(amine 종류 × 다른 쪽 ortho 치환기, 같은 고리와 다른 고리)에 대해 I와 채널 map을 예측한다.

검증: 측정된 cycle을 hold out하고 예측한다. 후보 실험 데이터는 Kuntze Table 2 나머지(41개 중 16개만 전사됨), Gaur, Knie, Averdunk이다.

## 6. 계산 레벨

| 이름 | 레벨 | 용도 |
|---|---|---|
| L_SF | UKS BHANDHLYP D3BJ 6-31G* CPCM(Acetonitrile), SF-TDA, triplet reference | 모든 채널의 에너지, MLIP 라벨 (Axelrod 호환, 2026-12-09 확정) |
| L_GS | B3LYP D3BJ def2-SVP CPCM(Acetonitrile) | 최소점 opt/freq, BS-UKS scan, inversion TS, thermal 항 |
| L_SP | B3LYP D3BJ def2-TZVP CPCM(Acetonitrile) | closed-shell 점 교차 확인 (선택) |

L_SF와 L_GS를 섞는 것은 geometry와 thermal 항까지만 허용한다. 채널 간 에너지 비교는 모두 L_SF로 한다. Axelrod Table S3에 따르면 restricted B3LYP는 rotation top에서 cusp가 생겨 채널 비교에 쓸 수 없다.

## 7. 위험과 대응

- SF-TDA 오차가 채널별로 다르다. diradical TS와 polar TS의 오차가 같다는 보장이 없으므로, 채널이 바뀌는 곳에서는 오차가 상쇄되지 않는다. 대응: ISC shift −1.5 kcal/mol 민감도 분석, 선택적 NEVPT2 두 점, 결론을 "부호와 순서"로 제한.
- C-PCM은 polar TS의 용매화를 과소 또는 과대 평가할 수 있다. 대응: 1-pyr에 대해 SMD와 C-PCM을 비교하고, 필요하면 MeCN cluster를 몇 개 추가한다 (비용 확인 후 결정).
- Amine 고리의 conformer (pyr envelope, pip chair, N inversion)가 TS 에너지를 바꿀 수 있다. 대응: TS conformer 탐색 시 CNNC 원자를 고정하고 CREST를 돌린다 (Axelrod 방식).
- SurfCrossOpt와 BS singlet의 조합은 미확인이다. 대응: S6 smoke test, 안 되면 ASE fallback.
- azo_barriers 환경이 오래되었다 (python 3.9, PyTorch 1.11, CUDA 11.3). NeuralForceField를 SSH URL로 clone한다. 대응: HTTPS로 바꾸고 별도 conda env를 쓴다 (env/SETUP_WSL.md).
- 실험 측의 한계: Ahmed 값은 반복 측정이 없고, 2,6-diF는 외삽이 4배다 (results/ahmed_arrhenius_refit.csv). Fixed-Ea 대안을 써도 C04 I는 7.32로 결론이 바뀌지 않는다.

## 8. 사용자 결정이 필요한 항목

남은 항목:

1. 파일럿 분자 8개 (+ azobenzene, 4,4′-dimethoxyazobenzene benchmark)를 확정할지.
2. 4절 임계값과 gate를 이대로 사전 등록할지.

결정됨 (2026-12-09):

- L_SF는 Axelrod 호환 레벨(SF-TDA BHHLYP-D3BJ/6-31G*, C-PCM MeCN)로 한다. 이유는 pretrained 모델 재사용과 fine-tune이다. 레벨을 바꾸려면 사용자 승인이 필요하다.
- 환경 구성(GPU/CPU 경로, 메모리, conda env, 병렬 설정)과 Stage별 일정은 사무실 Claude Code가 하드웨어를 확인하고 계획한다. 그 계획을 사용자에게 보고한 뒤 실행한다. env/SETUP_WSL.md는 참고안이다.
- 주 계산은 WSL의 ORCA + MLIP로 한다. Gaussian 16(Windows)은 교차 확인용이다.
