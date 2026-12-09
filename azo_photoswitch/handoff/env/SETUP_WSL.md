# 사무실 PC 환경 참고안 (Windows + WSL2, 12 core)

사용자 결정 (2026-12-09): 환경 구성은 사무실 Claude Code가 하드웨어를 확인하고 직접 계획한다. 이 문서는 클라우드 세션이 정리한 참고안과 주의점일 뿐이며, 그대로 따를 의무는 없다. 다만 다음은 고정이다.
- 라벨 레벨 L_SF는 Axelrod 호환이다.
- 주 계산은 WSL의 ORCA + MLIP다.
- 큰 파일은 커밋하지 않는다.

원칙: 주 계산은 WSL2 Linux에서 ORCA, xTB/CREST, MLIP로 통일한다. Windows의 Gaussian 16은 교차 확인용으로만 쓴다 (Linux용 Gaussian은 라이선스가 별도라 WSL에서 쓰지 않는다).

아래 명령 중 버전과 경로는 설치 시점에 확인해야 한다. 이 문서는 클라우드 세션에서 사무실 PC 없이 작성되었다.

## 1. WSL2 기본

- Windows 쪽 `%UserProfile%\.wslconfig`에 메모리와 core를 지정한다. 기본값은 호스트 RAM의 50 %다. 예:
  ```
  [wsl2]
  processors=12
  memory=<RAM의 75 % 정도>GB
  swap=16GB
  ```
  적용하려면 PowerShell에서 `wsl --shutdown` 후 다시 연다.
- 작업 폴더는 Linux 파일시스템(`~/azo/...`)에 둔다. `/mnt/c/...`는 I/O가 느려서 ORCA의 임시 파일과 충돌한다.
- `nproc`, `free -g`, `nvidia-smi`(GPU가 있고 Windows 드라이버가 WSL을 지원할 때)로 자원을 확인하고 HANDOFF 보고에 적는다.

## 2. Python 환경 (azo-dft)

```bash
# Miniforge 설치 후
conda create -n azo-dft -c conda-forge python=3.11 numpy scipy pandas rdkit ase pytest xtb crest
conda activate azo-dft
git clone <이 저장소 URL> ~/azo/zf-coordinate && cd ~/azo/zf-coordinate/azo_photoswitch
python -m pytest -q handoff/test_handoff.py test_normalize_match.py   # 모두 통과해야 함
```

conda-forge에 crest 패키지가 있는지는 확인하지 않았다. 없으면 GitHub release의 정적 바이너리를 받는다.

## 3. ORCA

- ORCA는 무료 학술 라이선스로 ORCA forum(등록 필요)에서 받는다. 사용자가 직접 Linux x86-64 shared-library 판을 내려받아야 한다. 설치 시점의 최신 6.x를 쓰고, 버전을 HANDOFF 보고에 적는다.
- 병렬 실행에는 ORCA 릴리스 노트가 지정한 OpenMPI 버전이 필요하다. 해당 버전을 설치하거나 conda-forge의 openmpi 버전을 맞춘다.
- 병렬 실행 시 ORCA는 전체 경로로 호출해야 한다:
  ```bash
  export PATH=$HOME/opt/orca:$PATH; export LD_LIBRARY_PATH=$HOME/opt/orca:$LD_LIBRARY_PATH
  $HOME/opt/orca/orca job.inp > job.out
  ```
- `%maxcore`는 core당 MB다. 12 core × maxcore가 WSL 메모리의 약 75 %를 넘지 않게 잡는다.

## 4. azo_barriers (Stage 1, 별도 env)

```bash
git clone https://github.com/learningmatter-mit/azo_barriers.git ~/azo/azo_barriers
cd ~/azo/azo_barriers
# setup.sh 안의 NeuralForceField clone은 SSH URL(git@github.com:...)이다. SSH 키가 없으면 HTTPS로 바꾼다:
sed -i 's#git@github.com:learningmatter-mit/NeuralForceField.git#https://github.com/learningmatter-mit/NeuralForceField.git#' setup.sh
conda env create -f environment.yml      # env 이름 barriers, python 3.9, pytorch 1.11 (cuda 11.3)
./setup.sh && source ~/.bashrc
```

- GPU가 없으면 job_info.json에서 `"device": "cpu"`로 둔다 (README가 지원한다고 명시함).
- environment.yml이 오래된 CUDA build를 고정하고 있다. 최신 드라이버에서 CUDA 11.3 build가 도는지는 확인하지 않았다. 실패하면 CPU로 먼저 결과를 얻고, PyTorch만 올리는 방안을 따로 검토한다.

## 5. Smoke test 순서

PLAN_ko.md 5절 Stage 0의 S1-S7을 azobenzene으로 돌린다.

```bash
cd ~/azo/zf-coordinate/azo_photoswitch/handoff/dft
python molecules.py                      # molecules.csv, cycles.csv 재생성 (커밋된 파일과 같아야 함)
python make_inputs.py seeds --labels azobenzene 2-pyr1 --nconf 5
python make_inputs.py inputs --job sf_sp --xyz jobs/azobenzene/trans/seed_00.xyz --nprocs 12 --maxcore 3000
# jobs/azobenzene/trans/sf_sp.inp 를 실행하고, 출력에 맞춰 orca_parse.py의 정규식과 make_inputs.py의 템플릿을 고친다.
```

템플릿이나 정규식을 고칠 때는 실제 출력 조각으로 test_handoff.py에 테스트를 추가한다.

큰 출력(.gbw, .hess, .tmp, scan의 개별 파일)은 git에 넣지 않는다. 요약 CSV와 extxyz dataset만 커밋한다. dataset이 커지면(대략 수십 MB 이상) 커밋 대신 압축해 따로 보관한다.
