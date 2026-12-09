# 세션 2b: 원문 대조 결과 (C01~C07)

작성 2026-12-09. 입력은 사용자가 제공한 PDF 9개이다: Byadi 2025, Kuntze 2022 본문과 ESM, Averdunk 2026 본문과 SI, Bléger 2012 본문과 SI, Gaur 2022 본문과 SI. 원문 값은 `data/primary/*.csv`에 표·쪽 번호와 함께 전사했다(PDF는 커밋하지 않음). 계산은 `primary_audit.py`, 테스트 27개 통과. 세션 2의 `session2_audit_ko.md`는 원문 없이 한 판정이며, 아래 내용이 이를 대체한다.

## 0. 판정 요약

| cycle | 판정 | 원문 | 조건 (원문 표기) | 결정적 사유 |
|---|---|---|---|---|
| C01 | **T1 confirmed** | Averdunk 2026 Table 1, SI Table S3 | MeCN, **20 °C 명시**(4n·4o·4q는 40 °C 각주) | 키트 값과 동일하다. ±는 3회 반복의 population SD이다(§3). |
| C02 | T2 unresolved | Kuntze 2022 Table 2 (Ahmed 2017 data) | MeCN, 25 °C 명시 | base 3-F 행은 λ·ε가 4-F 행과 똑같이 인쇄되어 있고, τ(430 h)는 큐레이션 표가 2,6-diF에 준 값이다. Ahmed 2017만이 결정할 수 있다. |
| C03 | **excluded** | Kuntze 2022 Table 2 | MeCN, 25 °C | 큐레이션 B052의 구조(2-pyrrolidinyl/2′-piperidinyl)는 원문에 없다. 그 값(488 nm, 1.2 s)은 3-pyr2(2,2′-dipyrrolidinyl)의 것이다. |
| C04 | **T1 confirmed** | Kuntze 2022 Table 2 (Ahmed 2017 data) | MeCN, 25 °C 명시(느린 모서리는 50~70 °C에서 Arrhenius 외삽) | AB 모서리에 단위 오류가 없다. base 값 차이(60 h 대 430 h)가 있어도 부호와 크기가 유지된다(§1). |
| C05 | T2 unresolved | 미제공 | MeCN 60 °C (2022 표 필드만) | Bléger 2012에는 MeCN 60 °C kinetics가 없다. 후보는 Knie et al. Chem. Eur. J. 2014(미확인)이다. |
| C06 | T2 unresolved | 미제공 (광학만 Bléger 2012 Table S1과 일치) | 위와 같음 | C05와 같다. |
| C07 | **T1 confirmed** | Gaur 2022 Table 1 (Byadi Ref 23) | DMSO, 25 °C 명시(3a·3b 측정, 3c·3d Arrhenius 추정) | 네 모서리가 모두 일치한다(≤ 0.4%). 단, 원문 3a의 k 열은 자기 t½와 10배 어긋난다(§2). |

Byadi Refs도 확인했다. **Ref 5 = Lameijer 2020 (tetra-ortho-chloro), Ref 22 = Ahmed, Siiskonen, Virkki, Priimagi, Chem. Commun. 2017, 53, 12520 (DOI 10.1039/C7CC07308A), Ref 23 = Gaur 2022 J. Org. Chem.**이다. Kuntze 2022는 Byadi의 출처가 아니다. 다만 Ahmed 2017 화합물을 Table 2에 "previously published [42]"(각주 f)로 다시 싣고 있어서, 같은 연구실의 후속 표로서 대조에 썼다.

온도 표기도 확인했다. Byadi 본문은 "All data in the sources is annotated by room temperature or explicitly 25 ℃"라고 쓴다. 그러나 같은 데이터셋의 subset 5에는 Griffiths 2022가 "MeCN at 60C"로 표기한 행(C05, C06의 모든 모서리)이 들어 있다. 이 일괄 서술은 적어도 이 행들에서는 틀리다. 원문 대조 결과 C04(Kuntze)와 C07(Gaur)은 표 각주에 25 °C가 명시되어 있다. 다만 Gaur 본문 서술에는 3a가 "5 min at rt"로 적혀 있다(표 각주 e는 "Measured at 25 °C").

## 1. C04: 원값 네 개 추적

| corner | 큐레이션 행 | 원문 화합물 (Scheme 1) | primary | table/page | 원문 값 | 큐레이션 값 | 비율 | temperature | solvent | k = 1/τ (s⁻¹) | unit conflict 7건 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| base | B250 | 2-F (2,6-diF) | Kuntze 2022 (f, Ahmed 2017) | Table 2, p. 162 | 350/432 nm; τ **60 h** | 350 nm; **430 h** | **7.17** | 25 °C (외삽) | MeCN | 4.63×10⁻⁶ | 아님 |
| A | B046 | 2-pyr1 | 같음 | 같음 | 335/411/454 nm; τ 72 h | 335 nm; 72 h | 1.000 | 25 °C (외삽) | MeCN | 3.86×10⁻⁶ | 아님 |
| B | B539 | 1-F | 같음 | 같음 | 357/432 nm; τ 42 h | 357 nm; 41.8 h | 0.995 | 25 °C (외삽) | MeCN | 6.61×10⁻⁶ | 아님 |
| AB | B532 | 1-pyr | 같음 | 같음; ESM Table S6 τ_exp 0.0042 h | 340/430/462 nm; τ **15 s** | 340 nm; 15.192 s | 1.013 | 25 °C (직접) | MeCN | 6.67×10⁻² | 아님 |

원문 각주 c는 "Thermal lifetime of the cis-isomer at 25 °C, determined as an inverse of the rate constant"라고 쓴다. 즉 τ = 1/k이며 반감기가 아니다. 큐레이션 표의 `t12`는 이 τ를 반감기로 표기했다. 사이클 안에서는 ln 2가 상쇄되지만, 출처가 다른 행과 섞으면 ln k에 −0.37의 offset이 생긴다. Sect. 4.3에 따르면 빠른 반응은 25 °C에서 한 번 측정했고, 느린 반응은 50/60/70 °C에서 측정해 25 °C로 Arrhenius 외삽했다. 원문 불확실성은 미기재이다.

**단위 오류 질문에 대한 답.** AB(1-pyr)는 원문에 15 s(ESM Table S6에서는 0.0042 h)로 실려 있다. 60배나 3,600배 오류는 없다. 세션 2에서 이상치로 표시했던 B532/B540 비(2,156)도 원문 그대로이다(1-pyr 15 s, 1-pip 9.1 h). Kuntze는 lifetime 순서를 piperidine > dimethylamine > pyrrolidine으로 서술하며, 같은 표 안에서도 이 비는 치환 패턴에 따라 6(2-x1), 70(3-x1), 2,184(1-x)로 달라진다. 이 차이가 바로 상호작용이다.

실제로 어긋난 모서리는 **base**였다. 큐레이션 값 430 h는 원문에서 3-F(2,2′-diF)의 τ이고, 원문 2-F(2,6-diF)는 60 h이다. 비율 7.17은 단위 환산계수가 아니므로 7건 screen에는 원리적으로 잡히지 않는다. 반대로 큐레이션 B119(2,2′-diF)는 60.2 h로, 원문 2-F 값과 같다. 즉 두 행의 τ가 서로 뒤바뀐 형태이다.

**원문 기준 재계산.**

- I_ln k = ln(τ_A·τ_B / (τ_AB·τ_base)) = ln(72 h · 42 h / (15 s · 60 h)) = **+9.40**. 큐레이션 값으로는 +7.41이었다. base를 큐레이션 값(430 h)으로 두어도 +7.43이므로 어느 쪽이든 강한 양의 비가산성이다. 인쇄 자릿수에서 오는 반올림 하한은 sd 0.02이다.
- I_abs (첫 번째 band) = **+0.0150 eV**로, 네 λ 모두 큐레이션 값과 같다.
  - 정수 nm 반올림 하한에서 90% upper bound는 0.0249 eV이다. 0.02 eV 허용폭에 대한 equivalence는 여전히 보일 수 없다.
  - band 선택에 민감하다. 가장 긴 파장 band를 쓰면 −0.047 eV이다. 불소체는 두 band(ππ*, nπ*)이고 아민체는 세 band이므로 band 대응은 원문만으로 확정되지 않는다.
  - 원문 불확실성이 미기재이므로 측정 불확실성 안인지는 판정하지 않는다.

**같은 scaffold의 다른 아민.** 원문 Table 2만으로 같은 설계(같은 고리 2,6 위치의 F→amine × F→H)를 pyrrolidine, piperidine, dimethylamine 세 아민에 대해 닫을 수 있다(`results/primary_cycles.csv`).

| design | I_abs (eV, 첫 band) | I_ln k | base를 430 h로 바꿀 때 |
|---|---|---|---|
| F→pyr × F→H (C04) | +0.015 | +9.40 | +7.43 |
| F→pip × F→H | +0.026 | +3.53 | +1.56 |
| F→dma × F→H | +0.026 | +8.10 | +6.13 |

세 사이클 모두 |I_abs| ≤ 0.026 eV이고 I_ln k는 +1.6~+9.4이다. 광학은 거의 가산적이고 열적으로는 강한 비가산성이라는 분리가 세 아민에서 반복된다. 다만 세 사이클은 base(2-F)와 B(1-F) 모서리를 공유한다. 그래서 2-F 값 하나의 문제(60 h 대 430 h)가 세 사이클을 똑같이 옮기므로, 독립 확인 세 번으로 세면 안 된다.

## 2. C02, C03, C07

**C02 (cross-ring, base 3-F).** 원문 3-F 행은 λ 343/435, ε 27,815/3086으로 4-F(tetrafluoro) 행과 완전히 같게 인쇄되어 있다(p. 162). PSS와 τ만 다르다. 원문 편집 오류일 가능성이 높아 3-F의 λ를 믿을 수 없다. τ도 큐레이션 표와 뒤바뀐 형태이다.

| 기준 | I_ln k | I_abs |
|---|---|---|
| 원문 (3-F = 343 nm, 430 h) | +0.52 | +0.184 eV |
| 큐레이션 (359 nm, 60.2 h) | +2.46 | +0.023 eV |

두 값이 크게 갈리므로 Ahmed 2017 원표 없이는 판정할 수 없다. 같은 이유로 원문 Table 2의 cross-ring 사이클 6개(3-F base)는 모두 판정을 보류한다.

**C03.** 큐레이션 B052의 SMILES는 한 고리에 pyrrolidinyl, 다른 고리에 piperidinyl을 갖는다. 원문 Scheme 1과 Table 2에는 이런 화합물이 없다. 488/514 nm와 1.2 s는 3-pyr2(양쪽 고리 pyrrolidinyl, 각주 f)의 값이다. 구조를 고쳐도 C03의 설계(site 1 F→pip, site 2 pyr→H)에 필요한 혼합 아민 화합물은 존재하지 않으므로 **제외**한다.

**C07 (N-methyl arylazopyrrole, DMSO).** Gaur 2022 Scheme 1에서 3a = 2-pyrrolidinyl, 3b = 2-piperidinyl, 3c = 2-F-6-pyrrolidinyl, 3d = 2-F-6-piperidinyl이다. Table 1의 t½(5 min, 161 min, 56 min, 14.6 h)는 큐레이션 값과 0.4% 이내로 같다.

- I_ln k = ln(t_A·t_B / (t_AB·t_base)) = ln(5 min · 14.6 h / (161 min · 56 min)) = **−0.722**.
- I_abs = **−0.118 eV**이다. λ1은 각주에서 π-π*로 배정되어 있다.
- 원문 내부 불일치가 하나 있다. 3a의 k = 13,000×10⁻⁴ min⁻¹은 t½ = 0.53 min을 뜻해 인쇄된 5 min과 10배 어긋난다. 3b~3d는 k와 t½가 맞는다. 본문이 "5 min"을 두 번 서술하므로 t½를 썼다. k 열을 쓰면 I_ln k = −2.99이다.
- 측정 방식이 모서리마다 다르다. 3a·3b(F 없음)는 25 °C 직접 측정이고, 3c·3d(F 있음)는 Arrhenius 추정이다. 이 구분은 사이클의 한 축(F→H)과 정렬되어 있어서, 방식 간 공통 편향은 이중차에서 상쇄된다.
- 반올림 하한은 sd 0.058이다("5 min"이 유효숫자 1자리).

추가로 Gaur Table 1에서 같은 조건(DMSO, 25 °C, 모두 Arrhenius 추정)의 isoxazole 사이클 하나가 닫힌다: 1b, 1c, 1e, 1f (pip→mor × H→F). I_ln k = −0.27, I_abs = +0.116 eV이다. pyrazole 계열은 2a·2b가 "Reported in acetonitrile in ref 15"(각주 g)여서 용매가 섞이므로 쓰지 않았다.

## 3. C01 (Averdunk) 독립 대조

- Table 1 값 18개는 키트 사본과 같다. 반감기 조건은 caption에 "thermal half-life in ACN at 20 °C"로 **명시**되어 있다(RT 아님). 각주 a "Thermal half-life at 40 °C"는 4n, 4o, 4q에 붙어 있다. λ는 SI §5에 따라 MeCN, 5×10⁻⁵ M에서 쟀다.
- **± 정의.** SI §6과 Table S3에 따르면 각 화합물을 세 번 측정했고(ExpDec1 fit, t½ = ln2·t1), σ는 세 반복값의 **population SD(ddof = 0)**이다. 18개 모두 재현된다.
- **I_ln k.** Table 1 평균으로는 ln(101.8²/(74.8·77.8)) = **+0.577**이다. 반복값 ln t½의 평균으로는 +0.575이고, k 반복값(Table S2)으로도 +0.575이다.
- **오차 전파.**
  - 세션 1의 ±0.084는 population SD를 각 평균값의 sd로 보고 (+1, −2, +1)로 선형 전파한 값이다.
  - 반복값에서 평균의 표준오차를 쓰면(sample SD/√3, 세 화합물 독립, ln t 기준) **SE = 0.060**이다.
  - Welch–Satterthwaite 자유도가 **2.3**에 불과하므로 95% CI는 ±0.226, 즉 **[0.35, 0.80]**이다. t = 9.6, p = 0.006이다.
  - 따라서 0이 아니라는 결론은 유지되지만, 세션 1의 z = 6.9 표현보다 불확실성이 크다. 분산의 대부분은 4f(반복값 96.7~106.8 h)에서 온다.
- **반복 SD가 잡지 못하는 계통오차.** 측정 창은 "60 min intervals at 20 °C for 60 h"로 세 화합물의 t½(74.8~101.8 h)보다 짧다. ExpDec1의 y0를 자유롭게 두면 t1이 y0와 강하게 상관된다. 세 반복이 같은 설계라면 이 편향은 반복 SD에 나타나지 않는다.
- **Table 1과 SI 사이의 불일치.** C01과는 무관하다.
  - 4e: 평균 85.2 대 84.24.
  - 4g: ± 0.1 대 0.98.
  - 4j: ± 1.0 대 0.91.
  - 4q: 113.1 ± 3.0 대 **153.83 ± 6.16**. Table S2의 k로 계산하면 153.5 h이다.
  - 4e·4g는 세션 1 square에 쓰였지만 영향은 I에서 ≤ 0.011, sd에서 ≤ 0.002이다.

## 4. 종료 기준 적용

원문 확인 후 T1 열적 사이클의 출처는 다음과 같다.

| 출처 | scaffold | T1 열적 사이클 |
|---|---|---|
| Averdunk | 4-hexyloxy azobenzene, MeCN 20 °C | C01 대칭과 세션 1 square들 |
| Kuntze/Ahmed | 4,4′-diOMe azobenzene, MeCN 25 °C | same-ring distinct 3개와 대칭 2개 (cross-ring 6개는 3-F 문제로 보류) |
| Gaur | arylazopyrrole, arylazoisoxazole, DMSO 25 °C | distinct 2개 |

세 출처, 네 scaffold이다. 그러나 세션 1의 기준(최소 3개 scaffold에서 각각 독립 열적 사이클 5개 이상)에는 못 미친다. Kuntze의 사이클들은 같은 모서리를 공유하므로 독립성이 낮다. 따라서 **ML은 여전히 근거가 없고**, 세션 1의 optical residual model 음성 결과는 그대로 둔다(ridge MAE 0.057~0.070 eV, additive 0.053 eV).

단일 scaffold case study는 두 scaffold로 넓힐 수 있다(제안이며 범위 결정은 사용자 몫이다).

- **Averdunk alkyl 계열.** 20 °C 일치 조건 사이클 19개(대칭 3,5-diMe 포함)에서 열적 I는 −0.61~+0.58, 광학 |I| ≤ 0.082 eV이다. 2,6-diMe 대칭 사이클의 광학 +0.277 eV는 열적 축이 40 °C 혼합이라 빠진다.
- **Kuntze ortho-F/amine 계열.** 같은 고리 F→amine × F→H에서 광학 |I| ≤ 0.026 eV, 열적 I = +1.6~+9.4이다.

두 계열 모두 "광학은 가산적에 가깝고, 열적 비가산성은 관측 가능하다"는 방향이다. 크기는 1~2 자릿수 다르다.

## 5. 남은 가설을 가르는 최소 조합

1. **문헌 하나: Ahmed 2017 Chem. Commun. 53, 12520 (DOI 10.1039/C7CC07308A) 본문과 ESI.**
   - 2-F와 3-F의 τ·λ 배정을 확정한다.
   - 이것으로 C02, 그리고 C04를 포함한 Kuntze same-ring 사이클 세 개의 크기가 결정된다.
   - C05/C06에는 Knie et al. Chem. Eur. J. 2014가 필요하다(DOI는 원문에서 확인 필요).
2. **1-F, 2-F, 3-F, 2-pyr1을 MeCN, 25.0 °C에서 직접 측정한다(n = 3).**
   - τ가 42~430 h라 직접 측정이 가능하다.
   - 느린 모서리의 Arrhenius 외삽과 2-F/3-F 모호성을 함께 없앤다.
   - 1-pyr(이미 25 °C 직접 측정)과 합쳐 C04에 처음으로 실제 불확실성을 붙인다.
   - 같은 1-F·2-F 측정이 pip·dma same-ring 사이클에도 그대로 쓰인다.
3. **Averdunk 4a, 4f, 4p를 측정 창 ≥ 3 t½로 다시 측정하거나, 완전 이완 스펙트럼으로 A∞를 고정해 다시 fit한다.**
   - C01이 창 제한 fit의 계통오차를 견디는지 확인한다.
4. **4a, 4b, 4j를 40 °C에서 측정한다.**
   - 2,6-pair 사이클 두 개를 온도 artifact 없이 닫는다(세션 2와 같음).

세션 2에서 제안한 2,4-diMe 합성은 우선순위를 낮췄다. Kuntze 표가 이미 distinct two-site 사이클을 주기 때문이다.

## 재현

```
python primary_audit.py      # primary_corner_audit.csv, primary_cycles.csv, averdunk_replicates.csv, source_verdicts_session2b.csv
python -m pytest -q          # 27 passed
```
