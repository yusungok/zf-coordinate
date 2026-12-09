# MLIP: Stage 1 zero-shot과 Stage 4 fine-tune

## Stage 1: azo_barriers pretrained 모델로 zero-shot

```bash
conda activate azo-dft
cd ~/azo/zf-coordinate/azo_photoswitch/handoff/mlip
python make_job_info.py --device cpu > job_info.json     # GPU가 있으면 --device 0
conda activate barriers
cp job_info.json ~/azo/azo_barriers/examples/job_info.json
cd ~/azo/azo_barriers/examples && ./run.sh               # 결과: summary.pickle
```

- smiles_labels.csv가 SMILES와 라벨의 대응표다. 순서는 job_info.json의 smiles_list와 같다.
- 두 번 돌린다. 한 번은 기본 모델로, 한 번은 models/ 아래 exclude_specs_w_exp 모델(weightpath, triplet_weightpath 지정)로. 우리 분자(Ahmed 2017, Kuntze 2022)가 그들의 실험 비교 세트에 들어 있었는지는 확인하지 않았다. 들어 있었다면 exclude 모델 결과를 주 결과로 쓴다.
- summary.pickle의 구조는 확인하지 않았다. 열어서 구조를 본 다음 `zero_shot_to_channels.py`를 작성한다. 이 스크립트는 dft/analyze.py가 읽는 channels.csv 형식(label, channel, dG_kJ, method, note)을 만든다. channel은 S0_rot, S0_inv_a, S0_inv_b, ISC 중 하나다. 테스트도 함께 작성한다.
- 기록할 것:
  - 각 분자의 필터 통과 여부, 특히 MECP를 양쪽에서 찾았는지.
  - 채널별 ΔG.
  - ISC-only I와 채널 합 I. analyze.py가 둘 다 계산한다.
- 단위 확인: 그들의 에너지는 kcal/mol일 가능성이 높다. analyze.py는 kJ/mol을 쓰므로 변환한다.

## Stage 4: fine-tune (조건부, PLAN_ko.md 5절)

- 데이터: dft 단계에서 `orca_parse.py dataset`으로 쌓은 mlip/dataset/*.extxyz (energy eV, forces eV/Å, info에 label, state, level, s2).
- S0 모델은 state=S0인 frame으로 학습한다. Triplet 모델은 Axelrod처럼 S0/T1 gap과 그 gradient로 학습한다. 그러려면 같은 geometry에서 S0와 T1 EnGrad가 둘 다 있어야 한다 (sf_sp를 IRoot 2개로 두 번 돌림).
- ⟨S²⟩ 필터: S0는 1 이하, T1은 2.0-2.4 (Axelrod S8).
- Active learning: committee 3개의 force 분산 기준 50 %, 에너지 Boltzmann 기준 30 %, 무작위 20 %.
- 평가: 측정된 cycle을 hold out하고, 그 I와 채널 분류를 예측한다.
