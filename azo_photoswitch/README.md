# 아조 광스위치의 치환 효과
**연구 질문**  같은 두 구조 변경이 함께 일어날 때 광흡수 에너지와 열적 복귀 속도에서 나타나는 비가산성이 골격을 바꾸어도 재현되는가?

## Claude Code Cloud에서 시작
ZIP을 풀어 이 문서와 CLAUDE.md, 두 Python 분석 스크립트, data 폴더 등이 보이는 디렉터리의 **내용**을 연구용 GitHub 저장소에 넣는다. Claude Code Cloud에서 해당 저장소를 선택하고 아래 문장을 보낸다. 이미 다른 연구를 진행 중인 저장소라면 별도 디렉터리를 사용한다. [Claude Code Cloud 안내](https://code.claude.com/docs/en/claude-code-on-the-web)

> START_HERE.md를 읽고 파일럿 재현부터 독립 표본 수 점검까지 실행해줘. 접근 가능한 자료 범위에서 완료하고, 실제 연구 결과와 판정을 한국어로 보고해줘.

## 오프라인 재현
프로젝트 폴더에서 Python 3.9 이상으로 실행한다. 첫 실험은 표준 라이브러리만 사용한다.

    python3 -m unittest discover -v
    python3 run_pilot.py
    python3 enumerate_cycles.py data/panel_template.csv --out results/distinct_cycles.csv

마지막 명령의 입력은 빈 스키마이므로 결과는 0건이다. 실제 주석 파일을 넣으면 엄격한 네 분자 사이클을 열거한다. results/contrasts.csv에는 위치×알킬기 비교 18개와 사전 지정한 비교 3개가 기록된다. 비교 21개는 단일 골격에서 나왔으며 2개는 반감기 측정 온도 불일치로 열적 결과가 비어 있다. 예제 출력은 함께 제공한다. optical_interaction_eV는 AB−A−B+0, interaction_ln_k는 같은 순서의 로그 속도 이중차다. 로그 반감기 이중차는 부호가 반대다.

## 확대 조사
    python3 fetch_sources.py all

저자의 GitHub 저장소에서 데이터 표만 내려받아 당시 커밋과 SHA-256을 저장한다. 네트워크가 허용되지 않는 환경에서는 아래 저장소에서 자료를 받아 data/raw/에 넣고 사용한 버전을 기록한다. 오프라인 파일럿과 배경 강의는 계속 진행할 수 있다. 공개 원본 전체는 이 패키지에 포함되지 않았다.

- 2022년 405개 데이터와 CSV 정의. [저자 저장소](https://github.com/Ryan-Rhys/The-Photoswitch-Dataset/tree/master/dataset) · [원 논문](https://doi.org/10.1039/D2SC04306H)
- 2025년 통합표. 이전 자료를 일부 포함한다. 798개와 134개는 각각 흡수와 반감기 보유 수다. [저자 저장소](https://github.com/icredd-cheminfo/Photoswitches) · [원 논문](https://doi.org/10.1186/s13321-025-00993-7)
- 2026년 재현에 사용한 단일 골격 실측 자료. [Table 1](https://doi.org/10.1002/anie.8543657)

## 확장 입력의 의미
data/panel_template.csv는 큐레이션이 끝난 두 물성 공통 실측 표의 열 이름이다. source에는 원 실험 DOI와 실험 시리즈, panel_id에는 골격·고정 치환·두 원자 위치·조건 묶음을 지정한다. 각 행은 이 두 위치에서 H 또는 명시한 치환기를 가진 고유 분자다. 용매(혼합비 포함), 온도, 전이/이성질체, 복귀 방향을 기록한다. 광학과 열적 측정이 서로 다른 매질이면 이 기본 분석에 넣지 않는다. 광학 측정 온도, pH, 염 형태 등 추가 조건은 원 측정표에 보관하고 panel_id로 일관성을 보장한다. ID는 정규화된 동일 분자에 하나만 부여한다. 구조/측정 조건이 불명확하면 별도 보류표로 보낸다. 열거기는 동일 위치쌍의 네 실측 행을 대조하며 구조 매핑 자체는 입력 단계에서 검증해야 한다.

## 학습
BACKGROUND_KO.md에 6강, 실제 계산 문제, 해설, 최근 논문 읽는 순서가 있다. “배경 1강부터” 또는 “4강 실습”으로 시작할 수 있다.

## 세션 1 파이프라인 (2026-12)
판정과 해석은 `results/decision_ko.md`에 있다. api.github.com이 막힌 환경에서는 저장소를 익명 clone한 뒤 `fetch_sources.py <source> --clone DIR --commit SHA --path PATH`로 정확한 commit의 표를 추출한다(해시는 `source.json`). 원표 자체는 커밋하지 않는다.

    python3 normalize_sources.py      # raw -> data/normalized/measurements.csv, molecules.csv
    python3 match_cycles.py           # 설계 열거, 조건 tier, coverage/exclusions/missing_corners
    python3 pilot_stats.py            # 불확도(-2 계수), rank, 40 °C 편향, 4번째 모서리 기준
    python3 build_cycle_table.py      # results/distinct_cycles.csv, 엄격 열거기, 산점도
    python3 optical_residual_model.py # 광학 잔차 ridge, 출처 단위 교차검증

`azo_map.py`는 RDKit azo 매핑(azo 결합, 양쪽 고리계, 자리 라벨, 구조 플래그, 대칭 흡수 문맥)을 담당한다. 분자 ID는 azo E/Z 표기를 제거한 InChIKey다.

## 세션 2 (primary-source audit)

`python source_audit.py`는 C02~C07과 Averdunk C01을 원 저장값(`value_orig`, `unit_orig`)에서 다시 계산하고 `results/c04_corner_audit.csv`, `source_audit_session2.csv`, `averdunk_crosscheck.csv`, `blocked_sources.csv`를 쓴다. 해석과 판정은 `results/session2_audit_ko.md`에 있다. 이 환경에서는 원문 접근이 막혀 여섯 후보 모두 T2 unresolved로 남았다.

## 세션 2b (원문 대조)

사용자가 제공한 PDF에서 필요한 표를 `data/primary/`에 전사했다(출처와 쪽은 그 폴더의 README). `python primary_audit.py`는 C02~C04, C07의 모서리를 원문 값과 대조하고, 원문 표 안에서 닫히는 사이클과 Averdunk 반복값 기반 C01 불확실성을 계산한다. 판정과 해석은 `results/session2b_primary_ko.md`에 있다.

세션 2c에서 Ahmed 2017(Byadi Ref 22)과 Knie 2014를 추가했다. Ahmed 원표에서 Kuntze 2022 Table 2의 2-F/3-F 행이 잘못 실린 것으로 확인되어(`results/kuntze_vs_ahmed.csv`), Kuntze 계열 사이클은 `primary_audit.kuntze_corrected()`의 보정 표로 계산한다. 최종 판정: C01, C02, C04, C07 T1 confirmed; C05, C06 T1 confirmed (60 °C); C03 excluded.
## 세션 3 (case study)

`python case_study.py`는 Averdunk(반복값 기반 SE와 Welch df)와 Ahmed/Kuntze same-ring 사이클(주효과 분해 포함)을 원문 전사 표에서 계산해 `results/case_study_cycles.csv`를 쓴다. 정리와 최소 측정 제안은 `results/case_study_ko.md`에 있다.

## 세션 4 (DFT/MLIP hand-off 패키지)

`digitize_ahmed_arrhenius.py`는 Ahmed 2017 ESI의 Arrhenius plot을 PDF에서 읽어 다시 fit한다 (`results/ahmed_arrhenius_refit.csv`). 사무실 PC(WSL2, ORCA + MLIP)로 넘기는 계획, 코드, 템플릿은 `handoff/`에 있다. 시작점은 `handoff/HANDOFF.md`이고, 계획(초안)은 `handoff/PLAN_ko.md`, 테스트는 `python -m pytest -q handoff/test_handoff.py`다.
