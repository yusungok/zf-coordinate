# Case study: 두 scaffold에서 본 광학·열적 비가산성 (Averdunk 2026, Ahmed 2017)

작성 2026-12-09. 세션 2c에서 원문으로 확정한 T1 자료 중 두 계열을 사례로 정리한다. 계산은 `case_study.py`(산출물 `results/case_study_cycles.csv`)이고, 입력은 `data/primary/`의 전사 표뿐이다. 테스트 32개 통과.

## 요약

두 scaffold 모두 MeCN이고, 같은 고리의 두 자리를 바꾸는 two-site cycle이 원문 값만으로 닫힌다. 열적 축에서는 비가산성이 0과 구별된다. Averdunk의 meta/meta′ 사이클(C01)은 I_ln k = +0.575(95% CI 0.35~0.80)이고, Ahmed의 ortho/ortho′ 사이클(C04)은 +7.41 ± 0.37로 열세 배 크다. 같은 두 사이클의 광학 I_abs는 −0.031 eV와 +0.015 eV이다. 다만 두 원문 모두 λ를 정수 nm로만 주고 불확실성을 쓰지 않았으므로, 광학이 가산적이라는 equivalence는 보일 수 없고 수치만 보고한다. 광학 비가산성이 언제나 작은 것은 아니다. Averdunk 2,6-diMe 대칭 사이클은 I_abs = +0.277 eV이다. C04의 큰 열적 I는 대부분 하나의 masking 구조로 설명된다. 같은 고리의 다른 ortho 자리가 H이면 아민이 cis 복귀를 수천 배 빠르게 하는데, 그 자리가 F이면 이 가속이 거의 사라진다. 세션 1의 음성 결과, 즉 optical residual model이 additive baseline을 이기지 못했다는 결과는 그대로 유지한다.

## 1. 범위

| | Case A: Averdunk 2026 | Case B: Ahmed 2017 (+ Kuntze 2022) |
|---|---|---|
| scaffold | 4-hexyloxy azobenzene, 한쪽 고리에 alkyl | 4,4′-dimethoxy azobenzene, 한쪽 고리 ortho에 F/amine |
| 조건 | MeCN, t½ 20 °C 명시(4n·4o·4q는 40 °C), λ는 MeCN 5×10⁻⁵ M | MeCN, τ 25 °C 명시, 느린 화합물은 50/60/70 °C Arrhenius 외삽 |
| 열적 양 | t½ (k = ln2/t½), 3회 반복값 공개(SI Table S3) | τ = 1/k, ± 인쇄(정의 미기재) |
| two-site cycle (열적) | C01 하나 (3,5-diMe) | C04 하나는 네 모서리 모두 Ahmed. pip·dma 두 개는 Kuntze 단독 모서리를 포함하고 base·B를 C04와 공유 |
| two-site cycle (광학만) | 2,6-diMe (열적은 20/40 °C 혼합이라 제외) | 없음 |
| 보조 설계 | 위치×치환기 사각형 18개 (rank 6) | 없음 |

case study 밖으로 둔 것도 있다. C02(Ahmed cross-ring)는 T1이지만 same-ring과 설계가 다르고, C05/C06(Knie, 60 °C)과 C07(Gaur, DMSO)은 scaffold당 사이클이 1~2개뿐이다. 이들은 `session2b_primary_ko.md`에 판정과 함께 남겨 두었다.

## 2. Case A: Averdunk, meta/meta′와 ortho/ortho′

**C01 (3,5-diMe; 4a, 4f×2, 4p).** 반복값 ln t½의 평균으로 I_ln k = +0.575이다. 표준오차는 평균의 SE(sample SD/√3)를 계수 (+1, −2, +1)로 전파해 0.060이다. Welch–Satterthwaite 자유도가 2.3밖에 안 되어 95% CI는 [0.35, 0.80]으로 넓다(p = 0.006). 두 번째 meta-Me는 가산 예상보다 Z→E 복귀를 e^0.575 = 1.78배 빠르게 한다. 분산의 대부분은 4f(반복 96.7~106.8 h)에서 온다.

이 SE가 잡지 못하는 계통오차가 하나 있다. SI의 측정 창은 60 h(20 °C, 60 min 간격)로 세 화합물의 t½(74.8~101.8 h)보다 짧다. ExpDec1에서 y0를 자유롭게 두면 t1과 y0가 강하게 상관된다. 이 편향이 t½에 따라 다르게 걸리면 이중차에서 상쇄된다는 보장이 없다. 원시 감쇠 곡선 없이는 크기를 정할 수 없다.

광학 I_abs는 −0.031 eV이다. 정수 nm 반올림만 넣은 90% upper bound가 0.043 eV이므로, 0과 구별할 수도 0.02 eV 안이라고 말할 수도 없다.

**2,6-diMe (4a, 4b×2, 4n).** 광학 I_abs = +0.277 eV로, 이 계열에서 가장 큰 광학 비가산성이다. 4n의 π-π*(329 nm)는 4a(347 nm)와 4b(351 nm)에서 가산 예측한 값보다 크게 청색 이동한다. ortho,ortho′ 이중 치환에 따른 고리 비틀림과 공액 감소 방향으로 해석할 수 있지만, 이 해석은 원문에서 검증된 것이 아니다. 열적 값은 4n이 40 °C 측정이라 비워 둔다. 세션 1에서 Ea를 가정해 보정한 값(−3.4~−3.9)은 가정에 의존하므로 결과로 쓰지 않는다.

**위치×치환기 사각형 18개.** 각 분자에 alkyl이 하나뿐이므로 two-site 비가산성이 아니다. "Me→Et 같은 치환기 교체 효과가 o/m/p 위치에 따라 달라지는가"를 묻는 대비이다. 반복값 기반으로 다시 계산하면 열적 I는 −0.62~+0.45이고, 18개 중 14개의 95% CI가 0을 포함하지 않는다. 그러나 12개 분자의 재조합이라 rank가 6이므로 14개의 독립 증거로 세지 않는다. 광학 |I|는 ≤ 0.082 eV이다. 세션 1의 4번째 모서리 비교에서는 "같은 위치의 나머지 평균"(LOO MAE 0.015 eV, 0.15 ln)이 위치+치환기 2원 가산 모델(0.023 eV, 0.22 ln)을 이겼다. 이 계열에서는 위치 효과가 지배하고, alkyl 효과가 위치 사이에서 옮겨 가지 않는다는 뜻이다.

## 3. Case B: Ahmed same-ring, ortho/ortho′의 masking

**C04 (2,6-diF → 2-pyr-6-F, 2-F → 2-pyr).** 네 모서리는 Ahmed 2017 Table 1(p. 12521)의 화합물 3, 9, 1, 4이다. Kuntze 2022 Table 2는 이 중 2-F 행을 잘못 실었으므로 쓰지 않는다(`results/kuntze_vs_ahmed.csv`).

| corner | Ahmed | 구조 (4,4′-diOMe 위) | τ (25 °C) | 측정 | λ (nm) |
|---|---|---|---|---|---|
| base | 3 | 2,6-diF | 430 ± 150 h | Arrhenius (a), 증발 (b) | 350/432 |
| A | 9 | 2-pyrrolidinyl-6-F | 72 ± 8 h | Arrhenius (a) | 335/411/454 |
| B | 1 | 2-F | 41.8 ± 1.3 h | Arrhenius (a) | 357/432 |
| AB | 4 | 2-pyrrolidinyl | 15.2 ± 0.1 s | 25 °C 직접 | 340/462 |

I_ln k = +7.41이다. ±를 1 sd로 읽고 선형 전파하면 0.37이고, 그중 0.35가 base 하나에서 온다. base만 ±1 범위(280~580 h)로 움직이면 I = 7.11~7.84이다. I_abs(첫 band)는 +0.015 eV이고 반올림 upper bound는 0.025 eV이다.

이 값은 두 주효과의 차로 읽는 것이 가장 직접적이다. 같은 고리 다른 ortho가 H일 때 F→pyrrolidinyl 교체는 τ를 41.8 h에서 15.2 s로 줄인다(ln 비 9.20, 약 9,900배). 다른 ortho가 F이면 430 h에서 72 h로 줄일 뿐이다(ln 비 1.79, 6배). I는 이 둘의 차 9.20 − 1.79 = 7.41이다. 같은 분해를 Kuntze 단독 모서리가 들어간 pip·dma 사이클에도 적용할 수 있다.

| amine x | 다른 ortho = H: ln(τ_1-F/τ_1-x) | 다른 ortho = F: ln(τ_2-F/τ_2-x1) | I_ln k | ± 전파 sd (± 있는 모서리) |
|---|---|---|---|---|
| pyrrolidinyl (C04) | 9.20 (≈ 9,900×) | 1.79 (6.0×) | **+7.41** | 0.37 (4/4) |
| dimethylamino | 6.53 (≈ 690×) | 0.41 (1.5×) | +6.12 | 0.35 (2/4) |
| piperidinyl | 1.53 (4.6×) | −0.03 (0.97×) | +1.56 | 0.35 (3/4) |

세 아민 모두 다른 ortho가 F이면 아민 효과가 ln 0~1.8로 줄고, I는 사실상 "H 고리에서의 아민 효과"를 따라간다. I의 순서 pyr > dma > pip는 Kuntze가 서술한 π-donation 세기 순서와 같다(1-x 계열 cis lifetime 순서 piperidine > dimethylamine > pyrrolidine). 다만 세 사이클은 base(Ahmed 3)와 B(Ahmed 1)를 공유하므로, 이 표는 독립 반복 세 번이 아니라 한 계열 안의 일관성 확인이다. 광학 I_abs는 세 사이클 모두 ≤ 0.026 eV(반올림 upper bound ≤ 0.036)이다. 아민체는 band가 2~3개여서 가장 긴 파장 band로 바꾸면 값이 달라진다(C04는 −0.047 eV).

**메커니즘 단서(가설).** Kuntze Table 3(B3LYP-D3/6-31G*/PCM(ACN), trans 이성질체)에서 아민이 붙은 고리와 azo 사이의 이면각 ω_CCNN은 1-pyr 2°에서 2-pyr1 23°로, 1-pip 16°에서 2-pip1 29°로 커진다. 반면 아민 C–N 결합 길이는 1.368 Å과 1.369 Å으로 거의 같다. 아민 자체의 공액은 유지되지만, 6-F가 아민 고리를 azo 평면 밖으로 비틀어 push-pull 경로를 약하게 만든다는 해석이 가능하다. Kuntze는 계산상 열적 복귀가 rotation 경로로 진행한다고 결론지었다. 이 단서는 trans 구조의 계산값이고 cis나 전이상태의 값이 아니므로 가설로만 둔다. 같은 표에서 masking이 불완전한 예도 있다. proline ester·amide 유도체는 2-x1에서도 τ가 8.5 h와 6.9 h로 2-F(430 h)보다 50~60배 짧다. 대응하는 1-x 화합물이 없어 사이클은 닫히지 않는다.

**외삽 편향이 C04를 지울 수 있는가.** base, A, B는 Arrhenius 외삽이고 AB만 직접 측정이다. 세 외삽 모서리에 공통 편향 b(ln k 단위)가 있으면 I는 −b만큼 움직인다. I를 지우려면 b ≈ 7.4(1,650배)가 필요하다. Ea 오차 10 kJ/mol은 333 K → 298 K 외삽에서 ln k를 0.42 움직이는 수준이다. 따라서 외삽은 크기를 수십 % 바꿀 수는 있어도 부호와 자릿수를 바꾸지는 못한다. 세션 2에서 따졌던 단위 오류도 원문으로 배제했다. AB는 15.2 s로 인쇄되어 있다.

## 4. 두 사례를 나란히 놓으면

| | C01 (Averdunk) | C04 (Ahmed) |
|---|---|---|
| 두 자리 | 같은 고리 meta, meta′ | 같은 고리 ortho, ortho′ (azo 양옆) |
| 교체 | H→Me, H→Me | F→pyrrolidinyl, F→H |
| I_ln k | +0.575 (SE 0.060, df 2.3) | +7.41 (sd 0.37, ± 정의 미기재) |
| I_abs (eV) | −0.031 (upper90 0.043) | +0.015 (upper90 0.025) |
| 불확실성 근거 | 3회 반복값 | 인쇄된 ±, 외삽 3모서리 |

두 사례 모두 "열적 비가산성은 측정 가능하고 같은 사이클의 광학 I는 반올림 하한 수준"이라는 방향을 보인다. 크기는 열세 배 다르다. 그러나 이 차이를 scaffold 효과로 읽으면 안 된다. 자리(meta 대 ortho), 치환기(alkyl 대 F/amine), 온도(20 대 25 °C)가 모두 다르기 때문이다. 두 사례에서 함께 나오는 패턴은 azo 양옆 ortho 두 자리가 함께 바뀔 때 비가산성이 크다는 것이다. Averdunk 2,6-diMe의 광학 +0.277 eV와 C04의 열적 +7.41이 그 예이다. 이 패턴은 아직 같은 scaffold 안에서 확인된 적이 없다. Averdunk 2,6-diMe의 열적 값이 없고, Ahmed 계열에는 meta/meta′ 사이클이 없다.

## 5. 유지하는 음성 결과와 한계

- **ML.** 열적 축 학습은 하지 않았다. 독립 T1 사이클이 scaffold 3개 이상에서 각 5개 이상이라는 기준을 충족하는 것은 Averdunk 하나뿐이다. 광학 축의 ridge 잔차 모델은 출처 통째 제외 평가에서 MAE 0.057~0.070 eV로, additive baseline(I = 0) 0.053 eV를 이기지 못했다(세션 1). 이 결과를 그대로 둔다.
- **광학 불확실성.** 두 원문 모두 λ의 측정 불확실성이 없다. 반올림 하한은 하한일 뿐이다. 따라서 "광학이 가산적"이라는 결론은 내리지 않는다. 보고할 수 있는 것은 "|I_abs|가 반올림 하한 수준"까지이다.
- **± 정의.** Averdunk는 SI로 확정했다(population SD). Ahmed는 본문에 정의가 없으므로 1 sd 가정을 적어 둔다.
- **표본 수.** 열적 two-site cycle은 사례마다 하나(C01, C04)가 독립 불확실성을 갖는다. Ahmed의 나머지 두 개는 모서리를 공유하고 ±가 없는 Kuntze 값을 포함한다.

## 6. 남은 가설을 가르는 최소 측정 조합

case study가 남긴 질문은 세 가지이다. (H1) ortho/ortho′ 비가산성이 큰 것은 자리 때문인가, 치환기 화학(F/amine) 때문인가. (H2) C04의 크기가 외삽과 증발 오차를 견디는가. (H3) C01이 창 제한 fit의 계통오차를 견디는가.

1. **4a와 4b를 MeCN, 40 °C에서 n = 3으로 측정한다**(합성 없음). 4n(40 °C)과 합쳐 Averdunk 2,6-diMe 대칭 사이클의 열적 I가 처음으로 생긴다. 같은 scaffold 안에서 ortho/ortho′(2,6-diMe)와 meta/meta′(C01, 0.575)를 비교할 수 있어, H1을 가르는 가장 싼 측정이다. 4j를 더하면 para × 2,6-pair 사이클도 닫힌다.
2. **Ahmed 3(2,6-diF), 9, 1을 밀봉 cuvette에서 n = 3으로 측정한다.** 25 °C 직접 측정이 이상적이지만 3은 τ ≈ 430 h라 3τ에 두 달 가까이 걸린다. 현실적으로는 30~45 °C 다온도 측정으로 외삽 거리를 줄인다(H2). C04 불확실성의 대부분인 base(± 35%, 각주 b 증발)가 여기서 결정된다.
3. **Averdunk 4a, 4f, 4p를 측정 창 ≥ 3 t½로 다시 측정하거나, 완전 이완 스펙트럼으로 A∞를 고정해 다시 fit한다**(H3).
4. 선택: masking 가설의 예측력을 보려면 τ가 알려진 2-x1의 짝 1-x를 하나 만든다. 1-pram(2-pram1 6.9 h의 짝) 같은 경우이다. masking이 불완전한 아민에서도 I > 0이 유지되는지가 시험 대상이다. Ahmed ESI는 ± 정의 확인용이며 판정을 막지 않는다.

## 재현

```
python case_study.py         # results/case_study_cycles.csv
python -m pytest -q          # 32 passed
```
