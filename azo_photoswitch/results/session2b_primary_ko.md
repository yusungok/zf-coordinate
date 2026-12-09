# 세션 2b/2c: 원문 대조 결과 (C01~C07)

작성 2026-12-09. 입력은 사용자가 제공한 PDF이다: Byadi 2025, Kuntze 2022 본문과 ESM, Averdunk 2026 본문과 SI, Bléger 2012 본문과 SI, Gaur 2022 본문과 SI, 그리고 2c에서 추가된 **Ahmed 2017**(Chem. Commun. 53, 12520, 본문과 ESI), **Knie 2014**(Chem. Eur. J. 20, 16492, 본문만), Griffiths 2022 본문과 SI. 원문 값은 `data/primary/*.csv`에 표·쪽 번호와 함께 전사했다(PDF는 커밋하지 않음). 계산은 `primary_audit.py`, 테스트 33개 통과. 세션 2의 `session2_audit_ko.md`는 원문 없이 한 판정이며, 아래 내용이 이를 대체한다.

> **2c 정정.** 2b판은 Kuntze 2022 Table 2를 기준으로 삼아 "큐레이션(Byadi) 표가 2-F와 3-F의 τ를 뒤바꿨다"고 썼다. 원 출처인 Ahmed 2017 Table 1을 보니 **반대이다. Byadi 값이 원문과 같고, Kuntze Table 2가 두 행의 PSS·τ 열을 뒤바꿔 실었다.** 이에 따라 C04의 원문 기준 I_ln k는 +9.40이 아니라 **+7.41**이고, C02는 T1으로 올라간다(§1, §2).

## 0. 판정 요약

| cycle | 판정 | 원문 | 조건 (원문 표기) | 결정적 사유 |
|---|---|---|---|---|
| C01 | **T1 confirmed** | Averdunk 2026 Table 1, SI Table S3 | MeCN, **20 °C 명시**(4n·4o·4q는 40 °C 각주) | 키트 값과 동일하다. ±는 3회 반복의 population SD이다(§4). |
| C02 | **T1 confirmed** | Ahmed 2017 Table 1 (cpd 2, 6, 1, 4) | MeCN, **25 °C 명시**(2·1은 50/60/70 °C에서 Arrhenius 외삽) | 네 모서리가 큐레이션 값과 ≤ 1% 일치. I_ln k = +2.47 ± 0.12. |
| C03 | **excluded** | Ahmed 2017 / Kuntze 2022 | MeCN, 25 °C | 큐레이션 B052 구조(2-pyrrolidinyl/2′-piperidinyl)는 두 원문 어디에도 없다. 그 값(488 nm, 1.2 s)은 Ahmed 7(2,2′-dipyrrolidinyl)의 것이다. |
| C04 | **T1 confirmed** | Ahmed 2017 Table 1 (cpd 3, 9, 1, 4) | MeCN, **25 °C 명시**(3·9·1은 Arrhenius 외삽) | 네 모서리 일치, AB는 원문 15.2 ± 0.1 s로 단위 오류 없음. I_ln k = +7.41 ± 0.37. |
| C05 | **T1 confirmed (60 °C)** | Knie 2014 Table 4 (t½) + Table 1 (λ) | MeCN, **60 °C 명시** | 네 모서리 일치. Griffiths k = ln2/(t½[h]·3600)이 정확히 성립. ± 미기재. |
| C06 | **T1 confirmed (60 °C)** | 같음 | 같음 | 세 구조 일치. ± 미기재. |
| C07 | **T1 confirmed** | Gaur 2022 Table 1 (Byadi Ref 23) | DMSO, 25 °C 명시(3a·3b 측정, 3c·3d Arrhenius 추정) | 네 모서리 일치(≤ 0.4%). 원문 3a의 k 열은 자기 t½와 10배 어긋난다(§3). |

**Byadi Refs.** Ref 5 = Lameijer 2020 (tetra-ortho-chloro), **Ref 22 = Ahmed, Siiskonen, Virkki, Priimagi, Chem. Commun. 2017, 53, 12520 (DOI 10.1039/C7CC07308A)**, Ref 23 = Gaur 2022 J. Org. Chem. 87, 6541이다. C02~C04의 원 출처는 Ref 22이고, Kuntze 2022는 같은 화합물을 Table 2에 "previously published [42]"(각주 f)로 다시 실은 후속 논문이다.

**온도 표기.** Byadi 본문은 "All data in the sources is annotated by room temperature or explicitly 25 ℃"라고 쓴다. 원문을 보면 Ahmed 2017(caption "cis lifetimes τ at 25 °C")과 Gaur 2022(각주 d·e)는 **25 °C 명시**이다. 반면 C05/C06의 출처인 Knie 2014 Table 4는 **60 °C 명시**("in ACN at 60 °C")이므로, Byadi의 일괄 서술은 Griffiths 유래 행(subset 5)에서는 틀리다. 25 °C라고 적혀 있어도 느린 모서리는 직접 측정이 아니라 고온 측정의 Arrhenius 외삽이다(Ahmed 각주 a, Gaur 각주 d).

## 1. Kuntze 2022 Table 2 대 Ahmed 2017 Table 1 (`results/kuntze_vs_ahmed.csv`)

| Kuntze 표기 | Ahmed cpd | 구조 | Kuntze λ / τ | Ahmed λ / τ | 판단 |
|---|---|---|---|---|---|
| 1-F | 1 | 2-F 한 개 | 357/432; 42 h | 357/432; 41.8 ± 1.3 h | 일치 |
| 2-F | 3 | 한 고리 2,6-diF | 350/432; **60 h** | 350/432; **430 ± 150 h** (a, b) | τ 뒤바뀜 |
| 3-F | 2 | 2,2′-diF (고리마다 1개) | **343/435**; **430 h** | **359/432**; **60.2 ± 0.5 h** (a) | τ 뒤바뀜, λ는 4-F 행 복사 |
| 1-pyr, 1-pip, 2-pyr1, 3-pyr1, 3-pyr2 | 4, 5, 9, 6, 7 | | | | 일치(유효숫자 차이만) |

판단 근거는 세 가지이다.

1. 구조 대응은 합성 경로로 확인된다. Kuntze Table 1의 "2-F + pyrrolidine, MeCN, rt → 2-pyr1 (92%)"은 Ahmed의 "3 → 9 (92%)"이고, "3-F + pyrrolidine neat → 3-pyr1 (81%), 3-pyr2 (15%)"는 Ahmed의 "2 → 6 (81%), 7 (15%)"이다. 즉 Kuntze 2-F = Ahmed 3 (2,6-diF), Kuntze 3-F = Ahmed 2 (2,2′-diF).
2. Kuntze 2-F 행은 ε(24,652/2286)가 Ahmed 3과 같지만 PSS(93)와 τ(60 h)는 Ahmed 2의 것이다. Kuntze 3-F 행은 PSS(94)와 τ(430 h)가 Ahmed 3의 것이고, λ·ε(343/435, 27,815/3086)는 같은 표 4-F 행과 똑같다. **PSS·τ 열이 두 행 사이에서 뒤바뀌고 3-F의 광학 값이 4-F에서 복사된 편집 오류**로 읽힌다.
3. Byadi B250(2,6-diF) = 430 h, B119(2,2′-diF) = 60.2 h로 Ahmed와 같다.

부수 관찰: Byadi의 빠른 모서리 값(15.192 s, 255.6 s, 1.224 s)은 시간 단위 2자리 값(0.00422, 0.071, 0.00034 h)을 초로 바꾼 것으로 보인다. Ahmed와의 차이는 ≤ 1.2%이고 사이클에서 |ΔI_ln k| < 0.01이다.

`primary_audit.kuntze_corrected()`는 Kuntze Table 2의 각주 f 행 여덟 개를 Ahmed 값(λ, τ, ±)으로 바꾸고, Kuntze에만 있는 행(2-pip1 445 h, 2-dma1 286 h, 1-dma 219 s, 3-pip1 5 h, 3-dma1 165 s, 2-pip2, 2-dma2, 3-pip2)은 Kuntze 값으로 둔다. 이 행들은 같은 연구실·같은 방법의 측정이지만 ±가 인쇄되어 있지 않다.

## 2. C04와 C02: 원값 네 개씩

**C04** (같은 고리; base 2,6-diF, A F→pyr, B 2-F→H, AB):

| corner | 큐레이션 행 | Ahmed cpd (Kuntze 표기) | table/page | 원문 값·단위 | temperature | solvent | k = 1/τ (s⁻¹) | 큐레이션/원문 | unit conflict 7건 |
|---|---|---|---|---|---|---|---|---|---|
| base | B250 | 3 (2-F) | Table 1, p. 12521 | 350/432 nm; τ = 430 ± 150 h (a, b) | 25 °C (외삽) | MeCN | 6.46×10⁻⁷ | 1.000 | 아님 |
| A | B046 | 9 (2-pyr1) | 같음 | 335/411/454 nm; 72 ± 8 h (a) | 25 °C (외삽) | MeCN | 3.86×10⁻⁶ | 1.000 | 아님 |
| B | B539 | 1 (1-F) | 같음 | 357/432 nm; 41.8 ± 1.3 h (a) | 25 °C (외삽) | MeCN | 6.65×10⁻⁶ | 1.000 | 아님 |
| AB | B532 | 4 (1-pyr) | 같음 | 340/462 nm; 15.2 ± 0.1 s | 25 °C (직접) | MeCN | 6.58×10⁻² | 0.999 | 아님 |

- τ는 "cis lifetime"이고 Kuntze 각주 c가 "inverse of the rate constant"로 정의한다. 큐레이션 `t12` 열은 이 τ를 반감기로 표기했다. 사이클 안에서 ln 2는 상쇄된다.
- **I_ln k = ln(τ_A·τ_B / (τ_AB·τ_base)) = ln(72 h · 41.8 h / (15.2 s · 430 h)) = +7.41.** 큐레이션 값(+7.41)과 같다.
- ±의 정의는 ESI §7에 있다. 외삽 화합물(1, 2, 3, 5, 9)은 "Arrhenius 오차 한계로 얻은 τ의 (최댓값 − 최솟값)/2"이고, 신뢰 수준은 적혀 있지 않다. 25 °C 직접 측정 화합물(4, 6, 7)은 지수 fit 한 번의 standard error이다. 반복 측정은 없고, 인쇄된 ±는 ESI 값을 모두 올림한 것이다(`results/ahmed_esi_check.csv`). 인쇄된 ±를 1 sd로 읽고 선형 전파하면 **sd = 0.37**(ESI 값으로는 0.35)이고, 대부분이 base 하나(430.75 ± 142.75 h)에서 온다. 각주 b는 "slight solvent evaporation … increased the error margin"이다. ESI Fig. S26에서 base의 Arrhenius 점은 1/T로 보아 70/65/60 °C에 있다. 본문의 50/60/70 °C와 다르며, 외삽 거리가 데이터 폭의 약 4배이다. base를 ±1 범위(280~580 h)에서 움직이면 I = 7.11~7.84이다.
- **단위 오류 질문의 답.** AB는 원문에 15.2 ± 0.1 s(Kuntze ESM Table S6에서는 0.0042 h)이다. 60배나 3,600배 오류는 없다. AB에 ×3600이 들어갔다면 I는 +7.41이 아니라 −0.78이었을 것이다.
- **I_abs (첫 band) = +0.0150 eV.** 원문 λ는 정수 nm이고 ±가 없다. 반올림 하한(모서리당 sd 0.29 nm)만 넣으면 90% upper bound가 0.0249 eV여서 0.02 eV 허용폭 안이라는 equivalence는 보일 수 없다. 측정 불확실성이 미기재이므로 그 이상은 판정하지 않는다. 가장 긴 파장 band로 바꾸면 값이 달라진다(불소체 2 band, 아민체 2~3 band라 band 대응은 원문만으로 확정되지 않음).

**C02** (교차 고리; base 2,2′-diF): 2 (60.2 ± 0.5 h), 6 (258 ± 30 s), 1 (41.8 ± 1.3 h), 4 (15.2 ± 0.1 s).

- **I_ln k = ln(258 s · 41.8 h / (15.2 s · 60.2 h)) = +2.47 ± 0.12**(± 1 sd 가정, 주로 6의 12%. ESI 값으로는 0.10). 큐레이션 +2.46과 같다. 모서리 6(258.8 ± 24.7 s)은 25 °C 단일 측정의 fit SE이다. ESI는 몇 달 뒤 다시 쟀을 때 "notably shorter" 값을 얻었다고 쓰는데(습도 의심), 수치는 주지 않는다. τ_6이 짧을수록 I는 작아진다. 부호가 바뀌려면 τ_6이 22 s 아래로 내려가야 한다.
- **I_abs = +0.023 eV** (359, 344, 357, 340 nm). 반올림 하한 90% upper bound 0.033 eV.
- 2b판의 "원문 기준 +0.52, +0.184 eV"는 Kuntze의 잘못 실린 3-F 행에서 나온 값이므로 폐기한다.

**같은 scaffold의 다른 설계** (`results/primary_cycles.csv`, 보정 표 기준).

| design | I_abs (eV, 첫 band) | I_ln k | ± 전파 sd (± 있는 모서리 수) | Kuntze 인쇄값 그대로일 때 |
|---|---|---|---|---|
| same-ring F→pyr × F→H (C04) | +0.015 | **+7.41** | 0.37 (4/4) | +9.40 |
| same-ring F→pip × F→H | +0.026 | +1.56 | 0.35 (3/4) | +3.53 |
| same-ring F→dma × F→H | +0.026 | +6.12 | 0.35 (2/4) | +8.10 |
| cross-ring F→pyr × F→H (C02) | +0.023 | **+2.47** | 0.12 (4/4) | +0.52 |
| cross-ring F→pip × F→H | +0.064 | −0.96 | 0.05 (3/4); 반올림 0.058 ("5 h") | −2.93 |
| cross-ring F→dma × F→H | +0.033 | −0.65 | 0.03 (2/4) | −2.61 |

- 같은 고리 세 사이클은 모두 양수(+1.6~+7.4)이고 |I_abs| ≤ 0.026 eV이다. 단 base(2,6-diF)와 B(1-F)를 공유하므로 2,6-diF 값 하나의 오차가 세 사이클을 같이 움직인다. 독립 확인 세 번으로 세면 안 된다.
- 교차 고리에서는 **아민에 따라 부호가 바뀐다**: pyr +2.47, pip −0.96, dma −0.65. pip·dma 값은 ±가 없는 Kuntze 단독 모서리(3-pip1 "5 h", 3-dma1 165 s)에 걸려 있다.
- 대칭 3구조 사이클(same-ring pip·dma, cross-ring pyr·pip)은 CSV에 남겼다. 2-pip2·2-dma2·3-pyr2는 band 수와 위치가 달라 첫 band I_abs(−0.55 ~ −1.21 eV)를 비가산성으로 읽을 수 없다. 열적 값은 same-ring pip +7.9, dma +14.4, cross-ring pyr −1.37 ± 0.23(모두 Ahmed), pip −0.86이다.

## 3. C03, C05/C06, C07

**C03.** 큐레이션 B052의 SMILES는 한 고리에 pyrrolidinyl, 다른 고리에 piperidinyl을 갖는다. Ahmed와 Kuntze 어디에도 이 화합물은 없다. 488/514 nm와 1.21 s는 Ahmed 7(양쪽 pyrrolidinyl)의 값이다. C03 설계에 필요한 혼합 아민 화합물이 존재하지 않으므로 **제외**한다.

**C05/C06 (Knie 2014).** Table 1(MeCN, 25 °C, λ)과 Table 4(실험 t½, "in ACN at 60 °C", 정수 h)에서 일곱 구조가 Griffiths 행과 InChIKey로 일치한다. Griffiths k는 모두 ln2/(t½·3600)과 상대 오차 ≤ 10⁻⁵로 같다. Griffiths SI의 문헌 목록에도 Knie 2014가 있다.

| corner | Griffiths | Knie 명칭 | λ π-π*/n-π* (nm) | t½ (h, 60 °C) |
|---|---|---|---|---|
| C05 base | G031 | F2-asym (한 고리 2,6-diF) | 309/451 | 25 |
| C05 A | G040 | F2-ester-1 (F 고리에 CO₂Et) | 316/456 | 7 |
| C05 B | G036 | F2-ester-2 (H 고리에 CO₂Et) | 316/453 | 21 |
| C05 AB | G039 | F2-diester | 320/460 | 8 |
| C06 base | G032 | F4 | 305/456 | 92 |
| C06 A | G038 | F4-ester | 310/460 | 30 |
| C06 AB | G037 | F4-diester | 314/469 | 15 |

- C05: I_ln k = ln(7·21/(25·8)) = **−0.308**, 반올림 하한 sd 0.058. I_abs(π-π*) = +0.040 eV.
- C06: I_ln k = ln(30²/(92·15)) = **−0.427**, sd 0.027. I_abs = +0.015 eV.
- 반복 ±는 인쇄되지 않았다. 원문 안의 재현성 단서로 F8이 Table 4와 본문 서술에서 27 h, 용매 비교 문단에서 28 h로 실려 있다(약 4%). 이 수준이면 C05·C06의 부호는 유지된다.
- 60 °C 측정이므로 25 °C 사이클과 크기를 직접 비교하지 않는다.

**C07 (Gaur 2022, DMSO).** 3a = 2-pyrrolidinyl, 3b = 2-piperidinyl, 3c = 2-F-6-pyrrolidinyl, 3d = 2-F-6-piperidinyl이다.

- I_ln k = ln(5 min · 14.6 h / (161 min · 56 min)) = **−0.722**, 반올림 하한 sd 0.058. I_abs = **−0.118 eV**(λ1 = π-π*).
- 3a의 k = 13,000×10⁻⁴ min⁻¹은 t½ = 0.53 min을 뜻해 인쇄된 5 min과 10배 어긋난다. 본문도 "5 min"을 두 번 쓰므로 t½를 썼다. k 열을 쓰면 −2.99이다.
- 3a·3b는 25 °C 직접 측정, 3c·3d는 Arrhenius 추정이다. 이 구분은 F→H 축과 정렬되어 공통 편향은 이중차에서 상쇄된다.
- 같은 표에서 isoxazole 사이클(1b, 1c, 1e, 1f; pip→mor × H→F, 모두 Arrhenius)도 닫힌다: I_ln k = −0.27, I_abs = +0.116 eV.

## 4. C01 (Averdunk) 독립 대조

- Table 1 값 18개는 키트와 같다. caption이 "thermal half-life in ACN at 20 °C"로 **명시**하고, 각주 a "Thermal half-life at 40 °C"가 4n, 4o, 4q에 붙어 있다.
- **± 정의.** SI §6·Table S3: 세 번 측정, ExpDec1 fit, t½ = ln2·t1. σ는 세 반복의 **population SD(ddof = 0)**이며 18개 모두 재현된다.
- **I_ln k.** Table 1 평균으로 ln(101.8²/(74.8·77.8)) = **+0.577**, 반복값 ln t½ 평균으로 +0.575.
- **오차 전파.** 세션 1의 ±0.084는 population SD를 평균의 sd로 보고 (+1, −2, +1)로 선형 전파한 값이다. 반복값에서 평균의 표준오차(sample SD/√3, 세 화합물 독립, ln t 기준)를 쓰면 **SE = 0.060**, Welch–Satterthwaite **df = 2.3**, 95% CI **[0.35, 0.80]**, t = 9.6, p = 0.006이다. 분산 대부분은 4f에서 온다.
- **계통오차.** 측정 창 60 h가 t½(74.8~101.8 h)보다 짧다. ExpDec1의 y0를 자유롭게 두면 t1과 y0가 강하게 상관되고, 이 편향은 반복 SD에 나타나지 않는다.
- **Table 1과 SI 불일치**(C01과 무관): 4e 평균 85.2 대 84.24, 4g ± 0.1 대 0.98, 4j ± 1.0 대 0.91, 4q 113.1 ± 3.0 대 153.83 ± 6.16.

## 5. 종료 기준 적용

| 출처 | scaffold | 조건 | T1 열적 사이클 (서로 독립인 것) |
|---|---|---|---|
| Averdunk 2026 | 4-alkoxy azobenzene, ortho/meta alkyl | MeCN 20 °C | C01과 20 °C 일치 사이클 19개 |
| Ahmed 2017 (+ Kuntze 2022) | 4,4′-diOMe, ortho-F/amine | MeCN 25 °C | 비대칭 6개(C02, C04 포함). 모서리 공유 때문에 독립 단위는 2~3개 |
| Knie 2014 | ortho-F, para-CO₂Et | MeCN **60 °C** | C05, C06 |
| Gaur 2022 | arylazopyrrole / arylazoisoxazole | DMSO 25 °C | C07, isoxazole 1개 |

원문이 막힌 항목은 이제 없다(`blocked_sources.csv`는 기록용). 그러나 세션 1 기준(scaffold 3개 이상, 각 독립 열적 사이클 5개 이상)은 Averdunk 하나만 충족한다. Ahmed/Kuntze는 모서리 공유로 독립 단위가 부족하고, Knie와 Gaur는 scaffold당 2개이다. **ML은 여전히 근거가 없다.** 세션 1의 optical residual model 음성 결과(ridge MAE 0.057~0.070 eV, additive baseline 0.053 eV)는 그대로 둔다.

종료 규칙대로 **Averdunk 단일 scaffold case study**로 닫되, Ahmed/Kuntze를 두 번째 사례로 붙일지는 사용자가 정한다. 관측의 방향은 다음과 같다.

- Averdunk: 열적 I −0.61~+0.58, 광학 |I| ≤ 0.082 eV.
- Ahmed/Kuntze same-ring: 열적 +1.6~+7.4, 광학 |I| ≤ 0.026 eV. cross-ring: 열적 부호가 아민에 따라 다르고(pyr +2.47, pip −0.96, dma −0.65), 광학 ≤ 0.064 eV.
- Knie(60 °C) −0.31, −0.43; Gaur −0.72, −0.27. 이 두 출처는 광학 |I|가 0.015~0.118 eV이다.

"광학은 가산에 가깝고 열적 비가산성은 관측 가능하다"는 진술은 Averdunk와 Ahmed same-ring에서 성립한다. Gaur에서는 광학 |I|가 0.12 eV로 그만큼 작지 않다.

## 6. 남은 가설을 가르는 최소 측정 조합

남은 가설은 두 가지이다. (H1) Ahmed/Kuntze 열적 비가산성의 크기와 부호가 실제인가, 아니면 Arrhenius 외삽·증발 오차·단일 측정의 산물인가. (H2) Averdunk C01이 창 제한 fit의 계통오차를 견디는가.

1. **Ahmed 3 (2,6-diF)을 밀봉 cuvette, MeCN에서 직접 측정한다(n = 3, 25 °C 또는 30~45 °C 다온도).** C04와 same-ring 세 사이클 불확실성의 대부분(0.37 중 0.35)이 이 한 모서리(430 ± 150 h, 각주 b 증발)에서 온다. 같은 세트에 1-F(41.8 h)와 2-pyr1(72 h)을 넣으면 C04의 외삽 모서리 세 개가 모두 직접 값이 된다.
2. **3-pip1과 3-dma1을 25 °C에서 n = 3으로 측정한다.** cross-ring 사이클의 아민 의존 부호(pyr +2.47 대 pip −0.96, dma −0.65)가 ± 없는 Kuntze 단독 값("5 h"는 유효숫자 1자리)에 걸려 있다. 두 화합물 모두 τ가 분~시간 단위라 측정이 짧다.
3. **Averdunk 4a, 4f, 4p를 측정 창 ≥ 3 t½로 다시 측정하거나, 완전 이완 스펙트럼으로 A∞를 고정해 다시 fit한다**(H2).
4. 선택: 4a, 4b, 4j를 40 °C에서 측정해 2,6-pair 사이클 두 개를 온도 혼합 없이 닫는다. Knie 일곱 구조의 60 °C 반복 측정은 C05/C06에 ±를 붙이는 용도이며 우선순위는 낮다.

문헌 쪽으로 남은 항목은 없다. Ahmed 2017 ESI로 ±의 정의와 측정 경로를 확인했다. 화합물 5(1-pip)는 Table 1에 각주 a가 없지만 ESI에서는 50/60/70 °C 외삽이다. 따라서 Kuntze 계열 pip 사이클의 AB 모서리도 외삽값이다.

## 재현

```
python primary_audit.py      # primary_corner_audit.csv, primary_cycles.csv, kuntze_vs_ahmed.csv,
                             # averdunk_replicates.csv, source_verdicts_session2b.csv
python source_audit.py       # 세션 2 산출물과 blocked_sources.csv (접근 기록)
python -m pytest -q          # 33 passed
```
