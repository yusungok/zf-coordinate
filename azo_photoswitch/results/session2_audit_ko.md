# 세션 2: C02~C07 primary-source audit와 Averdunk 대조

> **2026-12-09 갱신:** 사용자가 제공한 원문으로 다시 판정했다. 최종 판정은 `session2b_primary_ko.md`를 본다(C01, C02, C04, C07 T1 confirmed; C05, C06 T1 confirmed at 60 °C; C03 excluded). 아래는 원문 없이 한 1차 판정의 기록이다.

작성 2026-12-08. 입력은 세션 1과 같다(Griffiths e30d682, Byadi 44c0d59 "Full set", 키트 `averdunk_table1.csv`). 계산은 `source_audit.py`가 정규화 열이 아니라 `value_orig`/`unit_orig`에서 다시 한다. 산출물: `c04_corner_audit.csv`, `source_audit_session2.csv`, `averdunk_crosscheck.csv`, `blocked_sources.csv`. 테스트 23개 통과.

## 0. 결론

이 환경에서는 원문을 한 편도 읽지 못했다. doi.org, Wiley, Springer, ACS, PMC, Europe PMC, PubMed, JYX, chemrxiv, Semantic Scholar 모두 proxy 403 또는 DNS 실패였고 web search snippet만 사용할 수 있었다. 그래서 C02~C07 여섯 개는 모두 **T2 unresolved**이고 T1 confirmed와 excluded는 0개다. 독립 source·scaffold가 여전히 부족하므로 종료 기준에 따라 **Averdunk 단일 scaffold case study로 마무리**한다(§5). 세션 1의 optical residual model 음성 결과는 그대로 둔다.

원문 없이도 확인한 것은 세 가지다. (1) C04 네 모서리는 7건의 unit conflict와 겹치지 않는다. 다만 네 분자 모두 Byadi에만 있어 이 screen이 원리적으로 볼 수 없는 행이다(§1 후속). 같은 source 안에서는 AB 모서리 B532가 pyrrolidinyl/piperidinyl 비 비교에서 이상치이다. 저장된 t½ 값은 모두 "시간 단위 3 significant figures × 3600"의 격자 위에 있어서 curator가 h 값을 s로 환산한 흔적과 맞는다. (2) C05와 C06은 Griffiths 표에 열적 조건이 "MeCN at 60C"로 명시되어 있다. Byadi subset 5의 해당 행은 같은 k를 다시 실은 것(|Δln k| ≤ 2.1×10⁻⁴)이라 독립 source가 아니다. (3) Averdunk DOI `10.1002/anie.8543657`은 실재한다. 세션 1 `decision_ko.md`의 "형식이 특이하고 찾지 못함" 서술은 틀렸고 정정했다.

## 1. C04

사이클: 4,4′-diOMe azobenzene의 한 고리에서 두 ortho 자리(2, 6)를 바꾼다. base = 2,6-diF, A = 2-pyrrolidinyl-6-F, B = 2-F(6-H), AB = 2-pyrrolidinyl(6-H). 계수는 (+1, −1, −1, +1)이다.

| corner | compound (Byadi Full set row / mol_id) | primary DOI | table/page | 원문 값·단위 (Byadi 저장값) | temperature | solvent | k = ln2/t½ (s⁻¹) | unit conflict 7건 |
|---|---|---|---|---|---|---|---|---|
| base | B250 (sheet row 252) / M0139 | 미확인 | 미확인 | λ 350 nm; t½ 1,548,000 s (= 430 h) | 미기재 | acetonitrile | 4.478×10⁻⁷ | 아님 |
| A | B046 (48) / M0697 | 미확인 | 미확인 | λ 335 nm; t½ 259,200 s (= 72.0 h) | 미기재 | acetonitrile | 2.674×10⁻⁶ | 아님 |
| B | B539 (541) / M0268 | 미확인 | 미확인 | λ 357 nm; t½ 150,480 s (= 41.8 h) | 미기재 | acetonitrile | 4.606×10⁻⁶ | 아님 |
| AB | B532 (534) / M0291 | 미확인 | 미확인 | λ 340 nm; t½ 15.192 s (= 0.00422 h) | 미기재 | acetonitrile | 4.563×10⁻² | 아님 |

primary DOI 칸 설명. Byadi subset 4(79행, 모두 λ와 t½를 함께 가짐)는 논문이 "두 물성 동시 측정 80종, Refs. 5, 22, 23"이라고 한 집합과 크기가 맞는다. 그러나 reference list를 열지 못해 번호와 문헌을 대응시키지 못했다. 구조(ortho-F와 ortho-cyclic amine, 4,4′-diOMe, MeCN)와 abstract("lifetimes from milliseconds to months")로 보아 가장 유력한 후보는 Kuntze et al., *Photochem. Photobiol. Sci.* 2022, 21, 159–173, DOI 10.1007/s43630-021-00145-4이다. 다만 이는 **미검증 후보**이다. snippet에는 이 논문이 Eyring TST로 속도를 *계산*했다는 서술도 있어서, Byadi가 실험값을 옮겼는지 계산값을 옮겼는지도 원문으로 확인해야 한다. temperature는 Byadi 표에 온도 열이 없어 "미기재"이다. 원문의 room temperature와 명시적 25 °C를 구분할 근거가 없다.

**단위 충돌 7건 대조의 한계 (세션 2 후속).** C04 네 모서리가 7건과 "겹치지 않는다"는 결과는 단위가 확인됐다는 뜻이 아니다. 7건은 같은 분자가 Griffiths와 Byadi 두 표에 모두 있을 때만 검출된다. 그런데 C04의 네 분자(M0139, M0697, M0268, M0291)는 t½가 Byadi에만 있다(`results/c04_unit_plausibility.csv`). 이 screen으로는 원리적으로 오류를 볼 수 없다. ortho-pyrrolidinyl·piperidinyl을 가진 열적 행 18개도 모두 Byadi subset 4에만 있다. 따라서 C02, C03, C04, C07 어느 것도 dataset 간 대조로 단위를 검증할 수 없다. Byadi의 세 버전(commit fafe284, 44c0d59 Full set, HEAD 0b0f7ec 분할본)은 네 값이 모두 같고 `logt12` = log10(`t12`)이다. 이는 같은 source 안의 일관성일 뿐 단위에 대한 독립 증거가 아니다.

모서리별 단위 오류가 I_ln k에 주는 영향은 다음과 같다(이중차에서 공통 환산계수는 상쇄되고 단일 모서리 오류만 남는다).

| 오류 위치 | 저장값이 실제보다 ×60 작음 | ×3600 작음 |
|---|---|---|
| base (B250) 또는 AB (B532), 계수 +1 | I_ln k = 3.32 | −0.77 |
| A (B046) 또는 B (B539), 계수 −1 | 11.51 | 15.60 |

부호가 뒤집히거나 0 근처로 가는 경우는 계수 +1 모서리(base, AB)의 ×3600 오류뿐이다.

**같은 source 안의 정합성 신호 (증거 아님).** Byadi subset 4에는 ortho 고리 아민만 pyrrolidinyl ↔ piperidinyl로 다른 쌍이 6개 있다. piperidinyl/pyrrolidinyl t½ 비는 다섯 쌍에서 2.3~32이다(arylazopyrrole 32, 6-F arylazopyrrole 15.7, isoxazole 2.3, pyrazole 14.5, 양쪽 고리 bis-amide 8.7). 그런데 4,4′-diOMe MeCN 쌍(B532/B540)만 2,156으로 67~940배 크다. 가능한 설명은 다음과 같다.

- B532(15.192 s)가 ×60 작게 저장됐다면 비는 36이 되어 다른 쌍의 범위 근처로 온다. 이때 C04 I_ln k = 3.32, C02 = −1.63이다.
- ×3600이라면 비는 0.6이 되어 다른 다섯 쌍과 방향이 반대가 된다.
- B540(C03의 AB)이 반대로 틀렸을 수도 있다.
- 4,4′-diOMe benzene 계에서 pyrrolidinyl의 공액(push-pull)이 실제로 더 강하게 작용했을 수도 있다.

scaffold와 용매가 다르므로 이 비교는 B532와 B540을 원문 대조의 **최우선 행**으로 지정하는 근거이지, 오류의 증거는 아니다.

**재계산** (원 저장값 기준, 세션 1 값과 소수 4자리까지 일치).

- I_ln k = ln(259200 · 150480 / (15.192 · 1548000)) = **+7.414**. AB의 relaxation이 가산 예측보다 1.66×10³배 빠르다.
- I_abs = 1239.842 · (1/340 − 1/335 − 1/357 + 1/350) = **+0.0150 eV**. λ band는 Byadi에 표기가 없다(`lambda` 단일 열).

**+0.015 eV에 대해.** 원 불확실성은 미기재이다. 그래서 측정 불확실성 안인지는 판정하지 않고 수치만 보고한다.

- 모서리마다 독립적으로 1 nm 오차가 있으면 sd(I_abs) = 0.0208 eV/nm이다.
- 가정 없이 말할 수 있는 하한도 있다. 값이 정수 nm로 보고되었으므로 반올림만으로 ±0.5 nm 균등 오차, sd = 0.289 nm가 생긴다. 이때 sd(I_abs) = 0.0060 eV이고 90% upper bound는 0.015 + 1.645 · 0.0060 = **0.0249 eV**이다. 실용 허용폭 0.02 eV 안에 든다는 equivalence는 이 반올림 하한에서도 성립하지 않는다.
- equivalence가 성립하려면 모서리당 σ_λ ≤ 0.145 nm여야 하는데, 정수 nm 보고로는 이를 보일 수 없다. 점추정만 허용폭 안이다.

**두 효과의 분리 주장에 대해.** 비대칭이다.

- 열적 비가산성은 잡음에 강하다. 2σ 안으로 들어오려면 모서리당 ln t½ 오차가 1.85(인자 6.4)여야 하고, 공통 온도 오차는 계수 합이 0이라 상쇄된다.
- 크기를 바꿀 수 있는 것은 모서리 하나의 단위·전사 오류뿐이다. AB의 t½가 실제로 15.192 h라면(×3600) I_ln k = −0.77, 15.192 min이라면(×60) I_ln k = +3.32이다.
- AB 값 0.00422 h는 다른 subset 4 값과 같은 h→s 환산 격자 위에 있어서 그 자체로는 오류 징후가 아니다. 다만 원문 대조 없이는 배제하지 못한다.
- 광학 쪽은 "가산성과 모순되지 않음"까지만 말할 수 있다. "가산적임"은 보이지 못했다.
- 따라서 C04는 "열적 비가산성 큼, 광학 비가산성 작음"의 후보로 남지만 분리를 *주장*할 근거는 아직 없다.

## 2. C02~C07 판정

| cycle | 판정 | I_abs (eV) | I_ln k | 조건 | 결정적 사유 |
|---|---|---|---|---|---|
| C02 | T2 unresolved | +0.023 | +2.46 | MeCN, 온도 미기재 | Byadi subset 4(Refs 5/22/23 군) 행이다. 원문 표를 읽지 못해 temperature(RT vs 25 °C)와 λ band가 미확인이다. |
| C03 | T2 unresolved | +1.226 | −3.82 | MeCN, 온도 미기재 | A 모서리 B052(488 nm, bis-ortho-amino)만 나머지(341~357 nm)와 140 nm 떨어져 있다. band 혼합 여부가 I_abs를 지배하는데 band 표기가 없다. |
| C04 | T2 unresolved | +0.015 | +7.41 | MeCN, 온도 미기재 | unit conflict와 무관하고 환산 격자도 정상이다. 원문 표·온도·band(그리고 실험값 여부)가 미확인이다. |
| C05 | T2 unresolved | +0.040 (ππ*) / −0.012 (nπ*) | −0.31 | MeCN, **60 °C 명시**(Griffiths) | 단일 source(Byadi subset 5는 같은 k의 재수록)이고 원문 표가 미확인이다. 후보는 Bléger et al. JACS 2012, 10.1021/ja310323y(미검증). |
| C06 | T2 unresolved | +0.015 (ππ*) / −0.028 (nπ*) | −0.43 | MeCN, **60 °C 명시** | C05와 같은 source의 symmetric 3-structure cycle이다. 원문 표가 미확인이다. |
| C07 | T2 unresolved | −0.118 | −0.72 | DMSO, 온도 미기재 | 유일한 arylazopyrrole 사이클이다. 원문 표·온도·band가 미확인이다. 후보는 J. Org. Chem. 2022, 10.1021/acs.joc.2c00088(미검증). |

추가로 확인한 점.

- **독립성.** C02·C03·C04는 서로 독립이 아니다.
  - C02와 C04는 B(B539)와 AB(B532)를 공유한다. B532 하나의 전사 오류는 두 사이클을 같은 양만큼 옮긴다.
  - C02와 C03은 B050과 B539를 공유한다.
  - 열적 축의 "세 개 후보"는 사실상 한 문헌, 한 화합물 계열에 속한다.
- **C05/C06의 band 민감도.** Griffiths는 ππ*와 nπ* 양쪽을 준다. I_abs의 부호가 어느 band를 쓰느냐에 따라 바뀐다(C05 +0.040 대 −0.012, C06 +0.015 대 −0.028). Byadi의 단일 `lambda`는 이 두 사이클에서 ππ* 값과 같다.
- **C05/C06의 온도.** 60 °C는 데이터셋 수준의 명시이다. 원문에 "60 °C에서 측정"이라고 쓰여 있는지, 아니면 25 °C로 외삽한 값인지는 미확인이다.
- **환산 격자.** Byadi subset 4 t½ 79개 중 72개는 시간 단위 3 significant figures 값의 ×3600이다. 남은 7개 중 6개는 일 단위 3 s.f.(예: 1,261,440 s = 14.6 d)이고, B550 72,684 s는 20.19 h이다. subset 5는 55개 중 1개만 격자 위에 있어 Griffiths k(s⁻¹)에서 유도된 값과 맞는다. 이 패턴은 subset 4의 원 단위가 h 또는 d였음을 시사한다. "s" 라벨 자체는 세션 1의 Griffiths 겹침 추론과 모순되지 않는다.

## 3. Averdunk 대조 (C01)

- I_ln k = ln(t_4f² / (t_4a · t_4p)) = ln(101.8² / (74.8 · 77.8)) = **+0.5771**. 세 행 모두 키트 사본에서 thermal_C = 20이다. 원문이 "20 °C"인지 "RT"인지는 원문을 열지 못해 미확인이다.
- ±0.084의 정의. 원문의 ± 정의(standard deviation, replicate 수, 또는 fit error)는 **원문을 읽지 못해 미확인**이다. 0.0838은 다음 가정에서 나온다.
  1. 원문 ±를 t½의 1 sd로 본다.
  2. 세 화합물의 오차는 서로 독립이다.
  3. 1차 지수 감쇠이므로 ln k = ln ln2 − ln t½이고, 선형화 σ(ln t½) = σ_t/t를 쓴다.
  4. 대칭 사이클이라 계수가 (+1, −2, +1)이므로 Var(I) = (1.6/77.8)² + 4(4.1/101.8)² + (0.8/74.8)²이다.
- 분산 기여는 4f 92.4%, 4p 6.0%, 4a 1.6%이다. ±가 95% half-width라면 sd = 0.043이다. z = 6.9(±=1 sd 가정).
- 세 화합물이 같은 run에서 측정되어 공통 온도 오차가 있으면, 계수 합 0이므로 Ea가 같은 부분은 상쇄된다. 남는 것은 (Ea_4a − 2Ea_4f + Ea_4p)에 비례하는 항뿐이다.
- I = 0이 되려면 t_4f = √(74.8 · 77.8) = 76.3 h이어야 한다. 이는 보고값보다 25% 낮고, 보고된 ±의 6.2배이다.
- 독립 대조로 얻은 것은 snippet 수준의 정성 일치뿐이다. 원문 서술 "ortho/meta 평균 약 100 h, para 약 50 h, 2,6-치환 4n·4o·4q는 크게 증가, 40 °C 각주"는 키트 값(ortho+meta mono 평균 100.3 h, para 평균 50.8 h, 40 °C 행 = 4n, 4o, 4q)과 맞는다. 값 단위 대조는 하지 못했다.
- 같은 사이클의 I_abs = −0.031 eV이다(347, 347, 350 nm).

## 4. 확보하지 못한 자료 (한 번에)

| DOI | 필요한 부분 | 막힌 판정 |
|---|---|---|
| 10.1186/s13321-025-00993-7 (Byadi 2025; PMC11963326) | "Data collection and curation" 문단과 reference list의 5, 22, 23번 | C02, C03, C04, C07의 primary 식별 |
| 10.1007/s43630-021-00145-4 (Kuntze 2022) | t½·λ_max 표, 실험 온도 문구, SI kinetics; 실험값/계산값 구분 | C02~C04 T1 (Ref 5/22/23 중 하나로 확인될 경우) |
| 10.1021/acs.joc.2c00088 (J. Org. Chem. 2022) | DMSO t½ 표와 온도 | C07 T1 (후보일 뿐) |
| 10.1021/ja310323y (Bléger 2012) | SI kinetics 표(60 °C MeCN 측정 여부), ππ*/nπ* λ | C05, C06 T1 (후보일 뿐) |
| 10.1002/anie.8543657 (Averdunk 2026; PMC13749359) | Table 1과 각주: ± 정의, replicate 수, 20 °C 대 RT 표기, SI kinetics | C01 값 단위 대조와 ± 정의 |

이 다섯 편이 열리면 바로 다시 돌릴 수 있도록 `results/blocked_sources.csv`에 시도한 host 목록을 남겼다.

## 5. 마무리: Averdunk 단일 scaffold case study

**남는 주장.** 4-hexyloxy azobenzene 한 scaffold, MeCN, 20 °C(키트 사본 기준)에서 3,5-diMe 대칭 사이클의 열적 비가산성 +0.577이 측정 가능한 크기이고, 같은 사이클의 광학 I(−0.031 eV)는 0과 구별되지 않는다. 다른 scaffold에서 같은 분리(열적 큼, 광학 작음)가 재현되는지는 C04가 가장 강한 후보이다. 그러나 primary 미확인, 온도 미기재, band 미배정 때문에 일반화 근거로 쓰지 않는다.

**보존하는 음성 결과.** 광학 축 T2 사이클 166개의 leave-one-source-out 평가에서 ridge residual model(pooled MAE 0.057~0.070 eV)은 additive baseline I = 0(0.053 eV)과 train mean(0.058 eV)을 넘지 못했다(`optical_residual_cv.csv`, 세션 1과 같음). 열적 축은 모델링하지 않았다.

**남은 가설을 가장 잘 가르는 최소 측정 조합.**

1. **4a, 4f, 4p의 t½를 20.0 °C, MeCN, 같은 run에서 n ≥ 3으로 반복 측정한다.** C01이 4f 단일 값(분산의 92%)에 기대는지, 그리고 원문 ±의 정의를 실험적으로 대체한다. 판별 기준은 t_4f가 76 h 근처로 내려오는지이다.
2. **4a, 4b, 4j의 t½를 40.0 °C에서 측정한다.** 이미 있는 4n, 4o(40 °C)와 합쳐 2,6-diMe 대칭 사이클과 para-Me × 2,6-pair 사이클을 온도 artifact 없이 닫는다. 화합물은 모두 보유 중이다.
3. **2,4-diMe 유도체 하나를 합성하고 λ와 t½(20 °C)를 측정한다.** 4a, 4b, 4j와 함께 같은 scaffold의 첫 distinct two-site(ortho × para) 사이클을 두 축 모두 T1으로 만든다.
4. (scaffold 일반화가 목표라면) **C04 네 화합물의 t½를 MeCN, 25.0 °C, replicate로 재측정하고 전체 UV-vis spectrum으로 band를 배정한다.** B050과 B119를 더해 여섯 개를 재면 C02도 함께 닫히지만, 공유 모서리 때문에 독립 증거는 하나로 센다.

1~3은 새 합성 1개와 kinetics run 두 번(20 °C, 40 °C)으로 끝나며, 단일 scaffold 안의 세 가설(C01 robustness, ortho-pair 온도 artifact, distinct two-site 재현)을 각각 가른다.

## 재현

```
python source_audit.py        # 4개 CSV 작성, 콘솔에 C04 표와 판정 출력
python -m pytest -q           # 23 passed
```
