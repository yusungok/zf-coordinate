# HANDOFF: 사무실 PC의 Claude Code에게

작성: 2026-12-09, 클라우드 세션 (계획, 데이터 전사, 코드). 수신: 사무실 PC(Windows + WSL2, 12 core)에서 이 저장소를 여는 Claude Code. 사용자는 계산 열역학 연구자다. 사용자에게는 한국어로 답하고, 용어는 영어로 쓴다.

## 0. 읽는 순서

1. 이 파일
2. PLAN_ko.md: 질문, 사전 등록 가설과 gate, 단계. 초안 v0.2이며 8절에 남은 결정(분자 목록, 판정 기준)이 있다.
3. refs/axelrod2023_SI_notes.md: 방법론의 근거.
4. env/SETUP_WSL.md: 환경 구성 참고안과 smoke test. 실제 구성은 직접 계획한다.
5. ../results/case_study_ko.md, ../results/session2b_primary_ko.md: 실험 데이터 감사 결과.
6. ../CLAUDE.md: 저장소 규칙. 재현 코드와 정규화 표를 바꾸면 테스트를 같이 바꾼다. 합성 예시는 테스트에만 쓴다.

## 1. 목표

실험 없이 data-driven 분석과 DFT로 답한다. 질문은 "azobenzene thermal Z→E 속도에서 ortho 치환기 짝의 비가산성(interaction I)이 어디서 오는가"다.

사용자가 동의한 중심 가설은 pathway switch다. 치환 조합이 반응 채널(ISC 대 closed-shell polar S0 rotation)을 바꾸면, 채널 prefactor 차이가 I에 남는다.

시작은 C04 family(같은 고리의 F/pyr, pip, dma)이고, 단계적으로 확장한다.

## 2. 데이터 현황 (사실)

### 실험 cycle (T1 = 1차 출처, 온도, 용매 확인됨)

- C01, C02, C04, C07: T1.
- C05, C06: T1, 60 °C 조건.
- C03: 제외.

### Ahmed 2017 (C04 계열, MeCN)

- τ와 ±를 Table 1과 ESI에서 전사했다.
- ±의 정의: Arrhenius 화합물은 외삽 τ의 error-limit 반폭, 25 °C 화합물은 단일 fit의 SE. 반복 측정은 없다.
- ESI Arrhenius plot을 디지타이즈하고 다시 fit했다. 결과는 ../results/ahmed_arrhenius_refit.csv에 있다.
  - Ea: 1-F 94.8, 2,2′-diF 95.1, 2,6-diF 93.3 ± 6.7 (외삽 4배), 2-pyr1 96.1, 1-pip 90.6 (raster) kJ/mol.
  - ΔS‡: 약 −35 ~ −37 J/mol·K. 단, 2,6-diF는 −60.

### Kuntze 2022 Table 2

- 41개 중 16개를 전사했다.
- 2-F/3-F 행은 Kuntze의 오식이다 (PSS와 τ가 뒤바뀌었고, 3-F 광학값은 4-F 행의 값이다). Ahmed 값으로 대체했다.

### 실험 I (handoff/dft/cycles.csv)

| cycle | I (ln k) |
|---|---|
| C04 | +7.41 |
| 같은 고리 dma | +6.12 |
| 같은 고리 pip | +1.56 |
| 다른 고리 pyr | +2.47 |
| 다른 고리 pip | −0.96 |
| 다른 고리 dma | −0.65 |

- Fixed-Ea로 바꿔도 C04는 7.32다.
- DFT로 구분 가능한 크기는 약 0.5 kcal/mol(약 0.85 ln unit) 이상으로 본다. C01(0.33)은 대상이 아니다.

## 3. 결정 기록

| 날짜 | 결정 | 근거 |
|---|---|---|
| 2026-12 | 실험은 하지 않음. data-driven + DFT | 사용자 |
| 2026-12 | 중심 질문 = pathway switch. C04 family부터 단계 확장 | 사용자 동의 |
| 2026-12 | I를 실험값으로 직접 ML 학습하지 않음. DFT 라벨 geometry(경로 스냅샷)로 MLIP를 학습하는 방향 | cycle 약 10개로는 interaction 항을 학습할 수 없음 |
| 2026-12-09 | 주 계산은 WSL2 Linux에서 ORCA + MLIP. Gaussian은 교차 확인용 | 사용자 제안. Linux Gaussian은 별도 라이선스 |
| 2026-12-09 | 라벨 레벨 = SF-TDA BHHLYP-D3BJ/6-31G*, C-PCM MeCN (Axelrod 호환) | 사용자 확정. pretrained 모델 재사용, fine-tune |
| 2026-12-09 | 환경 구성과 Stage 일정은 사무실 Claude Code가 직접 계획 | 사용자. env/SETUP_WSL.md는 참고안 |

## 4. 하지 말 것

- 논문 PDF를 git에 커밋하지 않는다 (handoff/papers/는 .gitignore 처리됨).
- ORCA의 큰 출력 파일을 커밋하지 않는다.
- PLAN 4절의 임계값과 gate를 결과를 본 뒤에 바꾸지 않는다. 바꿔야 하면 PLAN에 날짜와 이유를 남기고 사용자에게 알린다.
- 실험값을 바꾸거나 새 실험값을 추가할 때는 1차 출처의 표, 쪽, 조건을 data/primary/README.md 형식으로 남긴다. 기억에 의존한 인용을 만들지 않는다.
- 커밋 메시지, PR, 코드 주석에 모델 이름을 넣지 않는다. PR을 merge하거나 approve하지 않는다.
- Restricted DFT로 rotation barrier top의 에너지를 채널 비교에 쓰지 않는다 (cusp; Axelrod S12).

## 5. 첫 세션 할 일

1. 하드웨어를 확인한다: core, RAM, GPU와 WSL에서의 GPU 사용 가능 여부, 디스크 여유.
2. 환경 계획을 세워 사용자에게 보고한다. 내용은 ORCA/OpenMPI 버전, conda env 구성, azo_barriers를 GPU로 돌릴지 CPU로 돌릴지, 메모리와 병렬 설정이다. env/SETUP_WSL.md는 참고안이다. 사용자는 환경과 일정의 계획을 이 세션에 맡겼다. 다만 무엇을 설치할지는 실행 전에 보고한다.
3. 환경을 만들고 테스트를 통과시킨다: `python -m pytest -q handoff/test_handoff.py test_normalize_match.py`.
4. Smoke test S1-S7을 azobenzene으로 돌리고, 템플릿과 정규식을 실제 출력에 맞춘다. 실제 출력 조각으로 테스트를 추가한다.
5. 2-pyr1의 SF-TDA EnGrad 1회 시간을 잰다. Stage 1과 Stage 2의 일정을 직접 계획해 표로 보고한다.
6. G0: azobenzene gas phase SF-TDA rotation profile의 ΔE†와 ΔE_X를 Table S3(32.6, 28.9 kcal/mol)과 비교한다.
7. 사용자에게 PLAN 8절의 남은 결정 항목(분자 목록, 판정 기준)을 묻는다. 확정 전에는 Stage 2 production을 시작하지 않는다. Stage 1(zero-shot)은 비용이 작으므로 사용자가 허락하면 먼저 돌려도 된다.

## 6. 패키지 구성

```
handoff/
  HANDOFF.md            이 파일
  PLAN_ko.md            계획, 가설, gate (초안)
  refs/                 Axelrod SI 정리, 논문 목록
  env/SETUP_WSL.md      환경과 smoke test
  dft/
    molecules.py        → molecules.csv, cycles.csv (1차 데이터에서 생성; 직접 편집 금지)
    make_inputs.py      RDKit seed, ORCA 템플릿 (미검증 구문, smoke test로 확정)
    geometry.py         azo core index, CNNC, CNN, ω_CCNN, amine twist, N angle sum
    orca_parse.py       ORCA 출력 요약, S0/T1 root 판별, engrad → extxyz, MECP force (Axelrod S6)
    rates.py            Eyring, NA-TST(상수 k_ISC), 채널 합, quasi-RRHO G, ensemble G, 경로 분류, I
    analyze.py          channels.csv → I_dft, ISC-only 반사실, 민감도 격자, gate G2
  mlip/
    make_job_info.py    azo_barriers zero-shot 입력 (trans SMILES)
    README_ko.md        Stage 1, Stage 4 절차
  test_handoff.py       테스트 (16개)
  papers/               (git 제외) PDF
```

## 7. 과학적으로 아직 풀리지 않은 것

PLAN의 단계가 직접 다루지 않는 것도 포함했다. 논문의 limitation 절 후보다.

1. 일반화: 실험 cycle이 두 scaffold(Averdunk 알킬, Ahmed/Kuntze 4,4′-dimethoxy)에 몰려 있다.
2. 광학 축: I_abs는 rounding 수준이다. 띠 귀속(π-π*와 n-π* 겹침)도 불확실하다. 이 계획은 열 축만 다룬다.
3. Averdunk의 측정 시간 창 편향 가능성.
4. Ahmed 측정의 한계: 반복 측정이 없고, 2,6-diF는 외삽이 크다.
5. Masking의 메커니즘. 이 계획의 중심 질문이다.
6. 다른 고리에서 amine에 따라 I의 부호가 달라지는 현상: Stage 3에서 다룬다.
7. 자리 근접성(site proximity) 효과와 치환기 화학 효과의 분리.
8. DFT의 한계: rotation TS의 multireference 성격, spin contamination, conformer, 용매 모델.
