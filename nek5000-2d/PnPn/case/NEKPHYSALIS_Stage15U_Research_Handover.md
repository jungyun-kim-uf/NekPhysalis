# NEKPHYSALIS — Stage15U 연구 인수인계 및 Native PNPN 전환 계획

**작성 기준: 2026-12-06 / Stage15U P8 fast 실행 중 (사용자 보고: 여전히 느림)**  
**용도:** 다음 ChatGPT 채팅에 이 Markdown과 실제 소스/결과 archive를 첨부하여 연구를 연속적으로 수행한다.  
**범위:** Stage15U 및 Stage15U-fast에 집중한다. Stage15Z22 등 다른 연구 트랙은 이 문서의 구현 대상으로 삼지 않는다.

## 0. 다음 채팅에 전달할 최우선 지시

- 연구 목표는 **Original Physalis의 물리적 정확도를 보존하면서 계산 속도를 기존 U20 수준으로 회복하고, native Nek5000 PNPN 기반 P3–P24 전체 case를 완성하는 것**이다. 최종 비교 대상은 body-fitted (BF) 및 NekIBM이다.
- Stage15U는 실제 물리 trajectory와 surface 조건의 regression oracle로 보존한다. 기존 standalone monolithic solver를 최종 제품으로 생각하지 않는다.
- Stage15U fast 버전도 사용자가 실제 계산 중 여전히 느리다고 보고했다. **fast라는 파일명 또는 manufactured test PASS를 성능 성공으로 해석하지 않는다.** 최신 fast 결과 archive/selection.json/timing_profile.csv가 아직 이 인수인계 문서 작성 시점에 전달되지 않았다.
- 단순히 기존 전역 FGMRES에 작은 최적화를 계속 추가하거나 residual을 1e-15 이하로 낮추는 작업을 반복하지 않는다. 주요 비용은 전역 nested solve 구조일 가능성이 높다. 실제 profiling을 통해 확인하고 native SEM/elliptic solver를 활용할 구조를 우선 연구한다.
- Original Lamb closed-form Stokes solution, actual-field scalar-product coefficient extraction, coefficient-dependent analytical cage, analytical enrichment와 reaction, composite temporal history, uniform background SEM을 유지한다. 속도를 위해 이를 IBM forcing, 독립 inner NS, 단순 velocity overwrite, 임의의 coefficient/reference forcing 또는 후처리 correction으로 대체하지 않는다.
- 사용자는 불필요한 중간 HPC job 반복을 원하지 않는다. 코드가 충분히 준비된 후 단일 제출 내 검증 및 실행을 하도록 설계한다. 실행 준비용 skeleton이나 abort guard만 들어 있는 case를 FULL run 코드라고 제공하지 않는다.
- 최종 코드의 case 구조는 사용자 GitHub U20 및 첨부 사진과 동일한 **실제 native** `set.usr`, `set.par`, `set.box`, `SIZE`, `set.slurm`, `makenek`, `prepare_mesh.sh`, mesh/mapping 파일 구조이다. 단순 이름 변경은 불충분하다.
- P=3,5,6,8,10,12는 32 MPI ranks, P=14,16,18,20,22,24는 64 MPI ranks; 각 job walltime 4일; 전체 12개 job 독립 동시 제출. CFL 목표 0.15, 권장 0.1–0.2. 지나치게 작은 dt를 사용하지 않는다. 공통 physical end time 0.8 s.
- P별 raw velocity A–Z, near-field profiles, slip/penetration, pressure/traction distributions 및 BF L2 errors, drag, performance를 모두 확보한다. 물리량을 실행 중 직접 저장하고 BF 오차 및 그림은 후처리할 수 있도록 한다.
- 현재 단계에서 native PNPN이 완성되었다는 주장은 금지한다. 실제 소스와 데이터, MPI 계산으로 입증된 것과 설계/후보/단위시험을 구분한다.

## 1. 근거 자료와 재현성

이 문서는 실제 P8 interim tar.gz, fast ZIP, 기존 P8 source/README, 사용자 피드백 및 앞선 대화의 요구조건을 기반으로 작성했다. 아래 주요 archive의 SHA256을 작성 시점에 직접 계산했다. 첫 두 archive는 사용자 제공 checksum과 일치했다.

| Archive | SHA256 |
|---|---|
| `NekPhysalis_BACKEND_20261206_110628.tar.gz` | `7a80307a563c65359ee9b2e0fc7655d9507be5667ca26cacf3124fe57cca00b1` |
| `P8_INTERIM_ANALYSIS_54440861_20261206_160500.tar.gz` | `81c9ecdcba74feb17a722e87dfe75940a2f873c703b147aff0932b11402c2f1f` |
| `NekPhysalis_P8_fullrun_candidate.zip` | `6a161298314e595cf4bc5f410e931b69a5a3b37b27faee4c7a8aef3251e3677b` |
| `NekPhysalis_Stage15U_P8_fast.zip` | `0ed9e77525ecd6836aa4b042c84e937fd5842e7701279ee442e3f91cc8885e37` |

### 다음 채팅에 함께 첨부할 우선순위

1. 이 Markdown.
2. `NekPhysalis_Stage15U_P8_fast.zip` (실제 수정 Fortran, selection gate, profiling, 후처리).
3. 최신 fast 실행 결과 `P8_FAST_ANALYSIS_*.tar.gz`와 `.sha256` (아직 미확보).
4. `P8_INTERIM_ANALYSIS_54440861_20261206_160500.tar.gz` 및 checksum (기존 P8 regression 실제 결과).
5. `NekPhysalis_BACKEND_20261206_110628.tar.gz` 및 checksum (사용자 수정 native core + 기존 연구 source, 약 274 MB). 크기 제한이 있으면 필요한 core, Physalis modules, U20 case source를 선별하되 어떤 파일을 생략했는지 명시.
6. 가능하면 기존 U20 `2d-pnpn2-baseline` 브랜치의 실제 source snapshot 및 P8 결과 로그.
7. 기존 diagnostic 준비 패키지 `NekPhysalis_Ptest_v2.zip` (표면/near-field output formula 및 BF 비교 참고용; solver 아님).

다음 채팅에서 파일이 자동으로 접근 가능하다고 가정하지 말고 실제 첨부 및 checksum을 검사할 것. 이 문서 자체에는 Fortran 소스 전체나 restart binary가 포함되지 않는다.

사용자 GitHub 참고 구조:
https://github.com/jungyun-kim-uf/NekPhysalis/tree/2d-pnpn2-baseline/verification/U20_spectral_convergence

과거 직접 접근 시도는 성공하지 못했다. U20의 P8 2시간 완료는 사용자 보고이며, 동일 timestep/mesh/rank/hardware 비교는 아직 미검증이다. 기존 archive에 U20이라는 이름의 정확한 snapshot이 있다는 근거도 없다.

## 2. 연구의 진짜 목표와 금지되는 지름길

NEKPHYSALIS는 fixed sphere 및 향후 particle-resolved simulation에서 기존 NekIBM보다 높은 정확도와 계산 효율을 동시에 달성하기 위한 연구이다. 새로운 일반 Navier–Stokes solver 전체를 독자 구현하는 것이 주목적이 아니다.

Original Physalis의 Stokes/Lamb analytical solution은 입자 인접 영역의 해석적 표현이다. 전체 Re=100 외부 유동을 Stokes flow로 바꾸는 것이 아니다. 실제 유동장에서 scalar product로 coefficient를 추출하고, analytical cage matching과 SEM enriched representation을 coupled equation 안에서 만족시켜야 한다. 추출과 traction/반력, mass/convection history를 일관되게 유지한다.

다음은 금지:
- surface velocity를 강제로 0으로 overwrite하고 no-slip 성공으로 보고;
- BF reference 또는 알려진 Cd를 coefficient에 forcing;
- SEM component만 출력하여 physical composite velocity라고 주장;
- local Stokes basis 정확도 또는 manufactured solution만으로 전체 Re100 nonlinear solver 정확도 주장;
- `.par`/`.rea`에 공식 문서에 없는 key 임의 추가;
- native PLAN4 후 velocity correction만 적용하고 pressure/divergence/history consistency 미검증;
- P8/P6 continuous pressure operator를 native PNPN−2 discontinuous pressure 또는 PNPN equal-order space와 동일시;
- MPI stub/serial compilation을 실제 32/64-rank 실행 검증이라 주장.

## 3. 물리 조건과 discretization

| 항목 | Stage15U 실제 continuation | 최종 native PNPN P-test 목표 |
|---|---|---|
| Sphere radius a | 0.005 m | 동일 |
| Uref | 1 m/s | 동일 |
| Re (diameter 기준으로 확인 필요) | 100 | 동일한 Re 정의 및 물성 |
| Geometry | axisymmetric fixed sphere | 동일 |
| Background mesh | 160 × 40 = 6400 elements | 동일 h |
| Axial domain | -0.36 ~ 0.44 m | 동일 |
| Radial domain | 0 ~ 0.20 m | 동일 |
| Element width | 0.005 m | 동일 |
| Patch/exterior | 기존 P8 fixture: 18/6382 elements (기존 연구 기록) | 같은 physical cage, P-dependent regeneration |
| Velocity/pressure | continuous mixed P8/P6 | equal order P/P, native PLAN4 |
| Harmonics | HN8 | HN8 고정 P-test |
| Time stepping | fixed dt=2e-5 s; BDF2/EXT2 continuation | BDF1 startup → BDF2/EXT2; 적절한 variable/fixed dt |
| Initial condition | S32/Stokes-type checkpoint | 공통 quiescent fluid, physical inlet ramp |
| Ramp | 기존 S32 history와 혼동 금지 | 0.002 s quintic smooth ramp |
| End | 40000 step, t=0.8 s | t=0.8 s, step은 dt에 따라 달라짐 |

물성값/pressure scaling/경계조건은 실제 fixture와 BF case에서 확인한다. Re=Uref·2a/ν 정의라면 ν=1e-4 m²/s이다. 밀도와 dimensional pressure normalization은 소스 확인 없이 지정하지 않는다.

**S32 restart와 quiescent physical startup을 혼용하지 않는다.** P8/P6 oracle과 새 PNPN 사이에 discretization 및 초기조건 차이가 있으면 raw coefficient의 일치가 아니라 공통 physical coordinates, matched IC/BC 및 물리 오차로 비교한다.

## 4. Stage15U 실제 MPI 계산 이력

- 기존 Stage15Q physical audit: 103 states (1–100 실제 32-rank MPI, 101–103 serial continuation). 이전 연구 기록상 maximum normal RMS 1.323e-7, tangential RMS 9.064e-8, max penetration 1.134e-6, max slip 1.054e-6 m/s. dense sampled maximum은 rigorous continuous maximum 아님.
- Stage15U/V 기존 124-step trajectory: Job 54382981의 Step 122–124 restart 세트 사용. 기존 단기 실제 MPI 성공. 이 이전의 일부 수치는 과거 연구 기록이며 이번 문서에서 모든 원본 job 로그를 재검증한 것은 아니다.
- 40,000-step 후보 driver `NekPhysalis_P8_fullrun_candidate.zip`은 실제 Stage15ST solver를 복구하고 output/restart를 확장한 코드이다. Frozen P8/P6 operator는 유지.
- 처음 `Invalid account or account/partition combination specified` 오류는 Slurm 환경 설정 문제였다. `SLURM_ACCOUNT=YOUR_ACCOUNT` 등의 placeholder를 제거한 후 실제 Job 54440861 실행 성공.
- `Job 54440861`은 2026-12-06 16:05 snapshot 기준 Step 891까지 정상 진행. 이 결과는 파일에서 직접 확인했다.
- 그 후의 checkpoint 완료, job cancellation, 최종 step은 이 문서에서 확인되지 않았다. Step1000 존재를 가정하지 말 것.
- 현재 fast 버전은 사용자가 실행 중이고 여전히 느리다고 보고. fast의 job ID, 최신 step, selection 결과, 함수별 시간은 아직 확인하지 못했다.

### 실제 snapshot의 성능

| 항목 | 값 |
|---|---:|
| Job | 54440861 |
| Account / partition | bala1s / hpg-turin |
| MPI ranks | 32 |
| Snapshot state | RUNNING |
| ElapsedRaw | 15593 s = 4h 19m 53s |
| Restart step | 124 |
| 완료 범위 | 125–891 (767 steps) |
| Physical time | 0.01782 s |
| 전체 step 기준 진행률 | 2.2275% |
| 평균 elapsed/new step | 20.3299 s/step |
| Allocated CPU-hours | 138.60 |
| 40,000까지 동일 속도 continuation 추정 | 약 225.2 h (9.38일, restart 124 기준) |
| 4일 walltime에서 도달 가능 step (추정) | 약 17,124 |
| 실제 full-run 완료 | 미입증 |

Allocated CPU-hours는 32×elapsed의 할당량이며 실제 CPU utilization이 아니다. RUNNING 상태 `sacct TotalCPU` 값으로 CPU 효율을 단정하지 않는다. Snapshot average에는 초기화 및 일부 진행 중 timestep도 포함될 수 있다.

4일/40,000 step을 만족하려면 평균 약 8.64 s/step 이하가 필요하다. 기존 U20이 같은 40,000 step을 2h에 완료했다고 가정하면 0.18 s/step, 약 113배 격차이다. 동일 조건이 아직 검증되지 않았으므로 조건부 비교.

### 실제 물리 결과 (interim `physical_history.csv`, `physical_summary.txt`)

| Quantity | Step 125 | Step 891 | 전체 767-step 최대 |
|---|---:|---:|---:|
| Normal RMS [m/s] | 7.42144112e-08 | 8.5093766e-07 | 8.5093766e-07 |
| Slip RMS [m/s] | 6.87241153e-08 | 9.24385911e-07 | 9.24385911e-07 |
| Max penetration [m/s] | 5.62717332e-07 | 5.60740345e-06 | 5.60740345e-06 |
| Max slip [m/s] | 8.54199915e-07 | 9.73723527e-06 | 9.73723527e-06 |
| Absolute leakage [m³/s] | 1.77365418e-11 | 2.11642182e-10 | 2.11642182e-10 |
| Penetration L2 [m²/s] | 1.31541619e-09 | 1.50824773e-08 | 1.50824773e-08 |
| Slip L2 [m²/s] | 1.21810323e-09 | 1.63843137e-08 | 1.63843137e-08 |
| Composite pressure Cd | 0.114375174 | 0.280732566 | 0.280732566 |
| Composite viscous Cd | 0.165761915 | 0.267493273 | 0.267493273 |
| Composite total Cd | 0.280137089 | 0.54822584 | 0.54822584 |
| Lamb total Cd | 0.280135429 | 0.548240166 | 0.548240166 |
| Coefficient closure | 3.31235477e-12 | 1.57597722e-11 | 1.57603355e-11 |
| Pressure map RMS | 0.0433485425 | 0.0887762736 | 0.0887762736 |
| Traction map RMS | 0.051039774 | 0.102780575 | 0.102780575 |
| Exterior CFL bound | 0.0925155692 | 0.092519848 | 0.092519848 |

- 기존 gates: normal/tangential RMS ≤1e-4 m/s; sampled max ≤1e-3 m/s; coefficient closure ≤1e-8. Step891까지 모두 통과. RMS 및 maxima는 허용오차의 약 1% 미만.
- Step125→891 normal RMS 약 11.5배, slip RMS 약 13.5배 증가. 아직 아주 작지만 장시간 포화/안정성은 미검증. 증가 자체를 numerical instability로 단정하지 않는다.
- Cd 0.280137→0.548226 증가 중. Steady drag가 아니다.
- Step891 Lamb–composite Cd 절대차 약 1.43266e-5, 상대차 2.6132e-5 = 0.0026132%. 동일 solution 내부의 force consistency이지 BF drag accuracy는 아니다.
- Global relative residual 최대 약 1.172e-15, patch residual 최대 약 2.491e-13, incremental residual 최대 약 9.995e-11. Solver/inner failure=0. 기준은 기존 solver scaling의 global≤1e-11, patch≤1e-8, incremental target 1e-10. 각 residual normalization은 다르다.
- `PATCH_MASS_REPLAY` defect 최대 약 7.086e-15. 이는 `norm2(mc-m)/max(norm2(m),tiny(...))`로 mass operator replay consistency를 검사한다. **Global incompressibility 및 net mass flux의 직접 측정값이 아니다.**
- `stage15_monitor.f90`의 `pressure_map_rms=sqrt(sum(w*p**2))`와 `traction_map_rms=sqrt(sum(w*(tz**2+tr**2)))`는 map magnitude이다. BF error가 아니다. Surface-mean gauge 및 기존 normalization이므로 Pa 단위 dimensional pressure라고 가정 금지.
- Step200–800의 100-step 간격 7개 1024-point surface CSV가 snapshot에 포함된다. Step800 적분: signed leakage 1.008111e-12 m³/s, normal L2 1.124424e-8 m²/s, slip L2 1.346742e-8 m²/s. 이전 분석에서 sampled max slip 위치 upstream 약 3.12°, max penetration equator 약 89.91°. 원인은 추가 확인 필요.
- A–Z raw near-field velocity, BF pressure/traction/velocity L2, wake field, actual global divergence, BF Cd accuracy는 이번 snapshot에서 미확보.
- 원본 `trajectory.log`에서 STEP, EXACT_WALL_FORCE_CLOSURE, EXTERIOR_NODAL_CFL_BOUND 등이 모두 완료된 step을 대상으로 분석한다.

## 5. 기존 solver architecture와 병목

Stage15U는 native Nek5000 PLAN3/PLAN4가 아니라 별도의 continuous mixed P8/P6 analytical/enriched patch + exterior monolithic solver이다. 기존 physical formulation과 전역 solver architecture를 분리해 생각한다.

개념적으로 coupled residual:
```
J_pp x + J_pe e = f_p
J_ep x + J_ee e = f_e
```
x = analytical/enriched patch coefficients/state, e = exterior velocity/pressure. 원래 trial/test port maps T/S, multiplicity weighting, scaling, constrained DOFs, gauge와 history가 포함된다. T와 S를 서로 바꾸거나 압력공간을 단순 보간하여 동등한 operator로 주장하지 않는다.

기존 `solver_session.f90` (old snapshot src) `advance_session` → global FGMRES → `precondition`:
```
outer_pre(...)    # 4 inner iterative solves (bh, bm, bk, bh)
patch_lu_solve(...)
patch_lu_solve(...)
outer_pre(...)    # 4 more inner solves
```
각 inner solve는 다시 CG, local Schwarz, gather-scatter, coarse correction 및 global inner products를 수행한다. 1 timestep에 40여 회 전역 preconditioner가 실행되는 것은 매우 비싼 구조이다.

### 실제 iteration 집계

| FGMRES iterations / step | Step 수 |
|---:|---:|
| 39 | 13 |
| 40 | 104 |
| 42 | 1 |
| 43 | 62 |
| 44 | 587 |

총 33,203 outer iterations, 평균 43.2894/step. 기존 호출 구조로 계산한 265,624 inner iterative solver calls (약 346.3/step), 66,406 patch LU calls (약 86.6/step). 이는 호출 수이지 해당 함수의 실제 시간 비율이 아니다.

병목 후보:
- 전역 nested preconditioner의 중첩 solve 횟수.
- FGMRES double orthogonalization 및 MPI global dot reductions (restart=20).
- Dense local matrices/inverses와 element별 matvec (native sum-factorization의 장점 미활용).
- `stage14p_coarse.f90` replicated coarse LU 및 reductions.
- `stage14q_history.f90` rank0 dense analytical history; 실제 비용은 profiling 필요.
- `stage15_monitor.f90` rank0에서 매 step 1024 quadrature + 20001 dense surface samples.
- 기존 build에서 bounds checking 및 많은 log writes.
- 느슨한 tolerance가 정확도를 훼손하지 않는지 검증되지 않음. 단순 tolerance 완화만으로 문제를 숨기지 않는다.

## 6. Fast 버전의 실제 변경 사항과 한계

`NekPhysalis_Stage15U_P8_fast.zip`은 Stage15U 동일 fixed operator의 개선 후보이며 native PNPN이 아니다. ZIP 내부 `README.md`, `source_changes.diff`, `NATIVE_PNPN_PORT.md`, `tests.log`를 확인했다.

| 변경 | 의미 |
|---|---|
| `patch_to_outer` | Trace injection element만 계산; original GS 및 masks 유지 |
| Batched CGS2 | 두 번의 classical Gram-Schmidt pass에서 inner products를 묶어 collective 호출. legacy double MGS 유지 |
| Warm start + recycling | fixed BDF2 operator에서 이전 increment 및 최대 8개 image-space directions 재활용; true residual이 개선될 때만 초기값 사용 |
| Grouped matrix multiplication | 같은 local matrix bank를 쓰는 elements 묶음 |
| Schwarz weight cache | 초기화 시 반복 계산 값 준비 |
| Triangular mode | 두 번째 outer_pre 생략, 8→4 inner solves/outer iteration. 전체 operator와 true residual은 그대로 |
| Build | `-O3 -march=native -fno-fast-math -ffree-line-length-none`, `CHECK_BOUNDS=1` 옵션 |
| Profiling | step, FGMRES, preconditioner, port, block/coarse/GS, history, monitor, checkpoint 시간/호출 수 |
| Physical gates | 기존 exact monitor 및 기준 유지 |

세 modes:
- `legacy`: 기존 알고리즘 + 새 build flags/profiling.
- `exact`: sparse port, grouping, batched CGS2, recycling + 기존 8-solve preconditioner.
- `triangular`: exact 계열 + 4-solve preconditioner.

**legacy는 기존 Job 54440861과 동일 compilation flags가 아니므로 같은 fast job의 legacy 대비 ratio와 옛 20.33 s/step 대비 ratio를 구분한다.** Triangular 호출 50% 감소는 walltime 50% 감소를 보장하지 않는다. Iteration 증가 가능.

### Local verification (ZIP tests.log, 직접 열어 확인)

- `PATCH_TO_OUTER_20_CASES_PASS`: velocity/pressure action difference 0.
- `BATCH_WEIGHTED_DOT_PASS`.
- `FIXED_OPERATOR_RECYCLE_PASS`: relative residual 3.5829715949499481e-16.
- `BATCH_FGMRES_TRUE_RESIDUAL_PASS`: 15 iterations, residual 1.9899255245051921e-12, solution difference 0.
- `GROUPED_APPLY_PRE_PCG_30_CASES_PASS`: 세 차이 모두 0.
- `MANUFACTURED_SELECTION_PARSER_AND_REJECTION_TESTS_PASS`.
- `SHELL_AND_PYTHON_SYNTAX_PASS`.
- `MANUFACTURED_POSTPROCESSING_PASS 24 plots`.
- 시험용 callback executable-stack linker warning과 로컬 Python spreadsheet warmup warning 기록.
- 위는 serial stub/manufactured tests이며 실제 MPI compile/physical timestep/speedup proof가 아니다. 사용자가 fast를 HPC에서 실행했다고 보고했지만 최신 실제 로그 미확보.

### 실제 fast 코드 위치 (ZIP 안 src 기준, 이 버전 line anchors)

| 파일 | 함수/위치 |
|---|---|
| `solver_session.f90` | initialize_session L68; advance_session L268; FGMRES L307/309; PERF_ADVANCE/BLOCK L354/357 |
| 동일 | `initial_increment_guess` L552; `recycle_insert` L570; `wdots` L597 |
| 동일 | `raw_action` L610; `homogeneous_mass` L615; `raw_stress_action` L636; `scaled_action` L672 |
| 동일 | `outer_pre` L683; `precondition` L699, outer calls L707/732, patch LU L712/716 |
| `stage14_coupled_gs.f90` | `coupled_apply` L17; `setup_port_elements` L48; `patch_to_outer` L62 |
| `stage14_fgmres.f90` | `fgmres` L25, optional dots callback |
| `stage14o_pre.f90` | `init_groups` L29; `grouped_matmul` L60; `apply` L99; `pre` L117; `solve` L175 |
| `stage14p_coarse.f90` | `coarse_solve` L24 |
| `stage14_tensor.f90` | continuous mixed tensor weak action, axis terms, stress/grad-div |
| `stage14q_history.f90` | nonlinear/composite time history |
| `stage15_monitor.f90` | `load_monitor` L27; `csr_max` L52; `monitor_values` L67; `report_monitor` L83 |
| `full_p8.f90` | exterior CFL L45; checkpoint milestone L68; PERF_STEP L75 |
| `select_candidate.py` | physical + raw checkpoint regression, timing decision |
| `set.slurm` | 32 ranks, 4-day, all three modes sequentially, conditional full continuation |

### Fast job actual workflow

`set.slurm` starts each mode from same checkpoint (default step124) and advances 12 steps per mode; `BENCH_STEPS=6..50` supported. Therefore during initial benchmarks slow legacy calculation is deliberately included. If user observes slow walltime, first distinguish whether still in legacy, exact, triangular or selected `full/`. Do not assume all benchmark modes finished.

Every mode must complete its actual MPI run, print `STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS`, write and audit final three states, then create `RUN_OK`. Legacy failure aborts; optimized candidate failure rejected.

`select_candidate.py` verifies every expected step, finite metrics/timings, old residual/surface acceptance, exterior CFL≤0.2 and common physical time. It compares legacy with old historical monitor CSV for overlapping times. Optimized modes compare to legacy at matching steps and final 3 raw states.

Monitor absolute regression thresholds (not BF tolerances): normal/slip RMS 1e-8; max normal/slip 1e-7; absolute leakage 1e-11; four force components each 1e-7; closure 1e-8; pressure/traction map RMS 1e-7. Exterior CFL difference≤1e-6.
Raw checkpoint comparisons: patch/pressure relative>1e-6 AND raw RMS>1e-9 rejected; velocity RMS>1e-8 rejected. Patch replica counted once, exterior raw coordinate norm is not physical volume L2. These thresholds are candidate engineering choices, not proven physical accuracy bounds.

Timing median/mean over last 2/3 of benchmark; selected optimized mode must satisfy:
```
speedup = legacy_median / candidate_median >= 1.10
projected_remaining_s =
    1.2 * max(candidate_median, candidate_mean) * (40000-end) + 1800
projected_remaining_s <= 345600 - elapsed
```
Fastest eligible exact/triangular chosen. Otherwise exit code 2, `PERFORMANCE_OR_REGRESSION_GATE_BLOCKED_FULL_RUN`, no long run. `BENCH_ONLY=1` disables continuation even on PASS. After selection reinitialization may lose recycled Krylov vectors (inspect implementation), and short benchmark may not represent long-time cost.

**Even passing this gate is only 4-day feasibility, not U20-level efficiency.** The new objective is substantially stricter than merely finishing within 4 days. Do not relax it by allowing expensive 12-case runs.

### Profiling interpretation

`PERF_STEP`: total measured step time. `PERF_ADVANCE`: advance_s, fgmres_s, precondition_s, port_action_s, monitor_s, history_s, checkpoint_s, inner_solve_calls, patch_lu_calls.
`PERF_BLOCK`: local_apply_s, apply_gs_s, local_schwarz_s, coarse_reduce_s, coarse_lu_s, schwarz_gs_s, weighted_inner_s, pcg_apply_calls, schwarz_calls, inner_dot_calls.

Times are reported as rank maxima; parent/child timing may overlap and maxima may originate from different ranks. Do not sum them as an exclusive walltime breakdown. Extract per-mode per-step mean/median/percentile, call counts, variation and time per call. Compare legacy/exact/triangular under same MPI allocation. Also compare actual elapsed to sum of step times and identify setup/checkpoint/output overhead. If still slow, stop micro-optimization and prioritize native architecture.

## 7. HPC paths, commands, checkpoint preservation

```
NEK_ROOT=/blue/bala1s/jungyun.kim/Nek5000_physalis_2d
BASE=$NEK_ROOT/run/2d-pnpn2-stage1-Temporal_constraint_preservation
ST=$BASE/Stage15ST
GATE_DIR=$BASE/Stage14Q_MPI_trajectory_gate
GS_LIB=$NEK_ROOT/3rd_party/gslib/lib/libgs.a
CHECKPOINT_DIR=$ST/results_stage15u_54382981
START_STEP=124
```

Actual input dependencies:
- `$GATE_DIR/{mpi_fixture,pre_compact,history_exterior,patch_history}.bin`
- `$ST/{initial_s32,exact_monitor,graddiv,factor4}.bin`
- `$ST/data_SHA256.txt`, `$ST/fixture_SHA256.txt`
- original GSLIB actual MPI library with `fgslib_gs_setup_` and `fgslib_gs_op_` symbols
- 32 rank state files for each restart step (`s32.step122.rank0.bin` through 124.rank31 etc).
- `surface_gl1024_mu.txt` from package.

Source-only backend archive is not complete runtime input. Preserve all original binaries, manifests and checkpoints on HPC. The original P8 Job 54440861 input SHA and checkpoint audit passed.

### Current running fast job: gather results, no new submission

```bash
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation/NekPhysalis_Stage15U_P8_fast
JOB_ID=$(cut -d';' -f1 submitted_job.txt)
squeue -j "$JOB_ID"
sacct -j "$JOB_ID" --format=JobID,JobName,State,Elapsed,Timelimit,AllocCPUS,TotalCPU,MaxRSS,ExitCode
tail -n 60 "full_p8_${JOB_ID}.out"
for MODE in legacy exact triangular; do
    LOG="results_p8_${JOB_ID}/benchmark/${MODE}/trajectory.log"
    if [ -f "$LOG" ]; then
        echo "===== $MODE ====="
        grep -E '^[[:space:]]*(STEP |PERF_STEP |PERF_ADVANCE |PERF_BLOCK )' "$LOG" | tail -12
    fi
done
if [ -f "results_p8_${JOB_ID}/benchmark/selection.json" ]; then
    cat "results_p8_${JOB_ID}/benchmark/selection.json"
fi
if [ -f "results_p8_${JOB_ID}/full/trajectory.log" ]; then
    tail -n 30 "results_p8_${JOB_ID}/full/trajectory.log"
fi
python3 postprocess_all.py "$JOB_ID"
bash collect_p8.sh "$JOB_ID"
ls -lh P8_FAST_ANALYSIS_*.tar.gz*
```
Upload the archive + checksum. This is the most useful next evidence. Does not cancel/resubmit job. `--full` optional only when checkpoint binaries necessary.

### Old P8 checkpoint (if still available)

```bash
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation/NekPhysalis_P8_fullrun_candidate
JOB_ID=54440861
squeue -j "$JOB_ID"
grep " STEP " "full_p8_${JOB_ID}.out" | tail -5
grep "CHECKPOINT_WRITES_COMPLETED" "full_p8_${JOB_ID}.out" | tail -5
# Only if 1000 milestone confirmed:
python3 audit_mpi_gate.py results_p8_54440861 998 999 1000
```
Audit verifies header, byte count, finite payload, replicated patch agreement; actual restart also requires equation replay. Checkpoint at step1000 not present in uploaded step891 snapshot. Do not claim it exists. Preserve last valid triple. Cancellation only after user chooses and checkpoint verification; no automatic cancellation of older job.

### Existing fast submit command (reference only; do not repeat if running)

```bash
cd "$BASE/NekPhysalis_Stage15U_P8_fast"
unset SLURM_ACCOUNT SBATCH_ACCOUNT SBATCH_PARTITION SBATCH_QOS
bash submit_p8.sh
# Alternative valid Step1000 restart, if audited:
# bash submit_p8.sh ../NekPhysalis_P8_fullrun_candidate/results_p8_54440861 1000
```
Do not submit both. Script prevents duplicate submitted_job.txt. Actual account bala1s/hpg-turin confirmed for old job; do not use placeholder account. 4-day walltime. Modules in fast `set.slurm`: ufrc, gcc/14.2 (fallback 14.2.0), openmpi/5.0.10; MPI launch srun pmix_v4/pmix or mpiexec. Build on compute node; check versions for future native run.

## 8. CFL and temporal accuracy

Current frozen P8 driver uses dt=2e-5 s; exterior estimate `max(|uz|+|ur|)*Uref*dt/hmin`, hmin=0.0002259596719746948 m. Step125–891 min/mean/max approx 0.0925156/0.0925177/0.0925198. **Exterior nodal bound only, excludes analytical patch and is not native Nek CFL**. Actual full composite CFL may differ.

Target CFL 0.15, desired 0.1–0.2. Startup from rest naturally CFL<0.1. Do not force lower bound with excessive dt. At fixed velocity, dt=3e-5 predicts exterior 0.1388; dt=4e-5 predicts 0.1850. This is a planning estimate, not a stable dt proof. Changing frozen dt requires rebuilding BDF mass operator, preconditioner and consistent history. Cannot edit dt literal alone.

Earlier P-specific screening used uniform 5mm GLL/GLJ min spacing and assumed |uz|+|ur|≤1.5m/s. Preserve as provisional estimates only:

```csv
P,ranks,hmin_m,cfl_at_old_dt_est,planned_dt_s,planned_steps,end_time_s,walltime,status
3,32,0.0011327045983049323,0.02648528137423857,0.0001,8000,0.8,4-00:00:00,planning_not_validated
5,32,0.0005067593164995413,0.059199700968945404,5.067460568822449e-05,15787,0.8,4-00:00:00,planning_not_validated
6,32,0.0003728835756955462,0.08045406651135138,3.7287345607084594e-05,21455,0.8,4-00:00:00,planning_not_validated
8,32,0.0002259596719746948,0.1327670541288434,2.259567857647225e-05,35405,0.8,4-00:00:00,planning_not_validated
10,32,0.00015139642451376362,0.1981552741179345,1.513947238938723e-05,52842,0.8,4-00:00:00,planning_not_validated
12,32,0.00010845205797228585,0.27661992368707555,1.0845104790825042e-05,73766,0.8,4-00:00:00,planning_not_validated
14,64,8.148599391438582e-05,0.3681614294539972,8.148548030597798e-06,98177,0.8,4-00:00:00,planning_not_validated
16,64,6.34544641143478e-05,0.4727799756678845,6.345429307951616e-06,126075,0.8,4-00:00:00,planning_not_validated
18,64,5.0806497874361646e-05,0.5904756528227234,5.080623138427929e-06,157461,0.8,4-00:00:00,planning_not_validated
20,64,4.159454001886664e-05,0.7212485096936393,4.15945261603573e-06,192333,0.8,4-00:00:00,planning_not_validated
22,64,3.467812904153822e-05,0.8650985744953353,3.467812200630275e-06,230693,0.8,4-00:00:00,planning_not_validated
24,64,2.9353464567283827e-05,1.0220258644847253,2.9353381693029675e-06,272541,0.8,4-00:00:00,planning_not_validated
```

For final native `.par`, consult NekDoc appendix first for version-specific `variableDt`, `targetCFL`, `stopAt`, `endTime`, `timeStepper`, `dt`, output controls. Check actual fork parser and controller. Target t=0.8 s all P. Compare at physical times 0.1/0.2/0.4/0.6/0.8 s, not equal step indices when dt differs. Ramp duration fixed in physical seconds. Temporal errors must be below spatial errors before interpreting P-convergence; use dt refinement or matched dt checks on selected P. High-P may encounter HN8 truncation, interface regularity, BF reference error and temporal error floors; do not force monotone curves.

## 9. Required physical diagnostics (user's photo + requested P-test)

Original handwritten photo: (1) `u·n & u·τ`; (2) integral `(u·n)^2 dθ dφ`; (3) `p-p_ref`; (4) integral `|σ·n-(σ·n)_ref|² dθ dφ`. Photo does not explicitly include surface Jacobian or square root. Preserve original angular integral if desired; primary physical L2 uses correct area weight and report squared integral separately.

Coordinates: z along flow, r radial, sphere radius a, θ measured from upstream to downstream, s=sqrt(z²+r²), n outward from particle to fluid. For fixed sphere u_particle=0. For future moving cases use relative velocity. θ definition z=-s cosθ, r=s sinθ, τ=(sinθ,cosθ) in (z,r) convention. Then u_n=u·n, u_τ=u·τ. Record sign convention explicitly.

Surface measure dS=2πa² sinθ dθ (axisymmetric azimuth integrated); area A=4πa². Volume measure dV=2πr dr dz.
```
penetration_L2 = sqrt(integral_S un² dS)
slip_L2 = sqrt(integral_S ut² dS)
normal_RMS = penetration_L2 / sqrt(A)
slip_RMS = slip_L2 / sqrt(A)
signed_leakage = integral_S un dS
absolute_leakage = integral_S |un| dS
max_penetration = max sampled |un|
max_slip = max sampled |ut|
sigma = -p I + mu (grad(u)+grad(u)^T)
traction = sigma n
pressure_L2 = sqrt(integral_S (p-pBF)² dS)
traction_L2 = sqrt(integral_S |traction-tractionBF|² dS)
Cd = F_z / (0.5 rho Uref² pi a²)
```
Axisymmetric stress/axis regularity must be implemented correctly (including hoop terms where relevant). Raw dimensional p, traction and gradients must be output. Pressure gauge common BF anchor or documented common gauge; traction must shift consistently with pressure. Do not confuse map magnitude with BF error. Report pressure and viscous force separately and analytical Lamb drag and composite traction drag. Fixed Uref denominator during startup.

Required outputs:
- A–Z actual composite raw `uz,ur,p`, at every accepted step.
- Surface normal/tangential RMS, L2, sampled maxima, leakage, Cd pressure/viscous/total, analytical Cd, coefficient closure, CFL, residual, global mass/flux and divergence metrics.
- Actual surface velocity, pressure, traction (z/r, normal/tangent) distributions; 1024 GL weighted quadrature, dense 20001 samples where appropriate. Record all diagnostics as required; expensive dense output can be periodic, with sufficiently frequent verification and explicit distinction from cheap quadrature max. Do not remove physical gates silently.
- Equatorial profile `z=0, 1<=r/a<=4` (301 points); wake centerline `r=0, 1<=z/a<=10` (451 points); angular near-surface `s/a=1.1, θ=0..180` (181 points).
- Near-field volume shell `a<=s<=2a` common quadrature (previous preparation 8192 points), plus optional exterior/wake and analytical-interface partitions for error localization.
- Actual composite field in native Nek field format for ParaView, including pressure and velocity (not correction component only). Original solver state retained separately for restart.
- BF matched common physical points and quadrature. `E_u=sqrt(integral |uP-uBF|² dV / integral |uBF|² dV)`. Point error `|uzP-uzBF|/Uref`; avoid local zero denominator. Raw `uz` in m/s plotted separately.
- Global divergence L2, near-field divergence L2, inlet/outlet flux and mass balance; verify pressure gauge/nullspace, not just mass matrix replay.
- Timing: total walltime, seconds/step, cost per simulated physical second, allocated CPU-hours, measured utilization where available, memory peak, solver calls, same hardware/rank/dt benchmark.

### A–Z fixed physical probes

Primary B = (z/a=0, r/a=1.1), axial velocity uz, 0.5mm outside surface. Actual physical coordinates fixed across P (not GLL index). Secondary shoulder/wake probes and whole-profile/volume errors reduce chance of selecting favorable point after seeing data.

| Probe | z/a | r/a |
|---|---:|---:|
| A | -0.777817459 | 0.777817459 |
| B | 0 | 1.1 |
| C | 0.777817459 | 0.777817459 |
| D | 1.5 | 0 |
| E | 2 | 0 |
| F | 3 | 0 |
| G | 5 | 0 |
| H | 0 | 1.01 |
| I | 0 | 1.025 |
| J | 0 | 1.05 |
| K | 0 | 1.2 |
| L | 0 | 1.5 |
| M | 0 | 2 |
| N | 0 | 3 |
| O | 0 | 4 |
| P | -1.1 | 0 |
| Q | -1.5 | 0 |
| R | -2 | 0 |
| S | 10 | 0 |
| T | -1.06251841 | 0.28470095 |
| U | -0.952627944 | 0.55 |
| V | -0.55 | 0.952627944 |
| W | -0.28470095 | 1.06251841 |
| X | 0.28470095 | 1.06251841 |
| Y | 0.55 | 0.952627944 |
| Z | 0.952627944 | 0.55 |

All P should use same sample plan, coordinate definitions, units, pressure gauge and time stamps. Evaluate actual composite velocity with analytical and SEM terms in their actual support; do not double count them. The schematic sum `u_SEM+u_Lamb+u_enrichment` describes required physical evaluation, not a license to add terms where basis decomposition already includes them.

### Recommended output schedule (final design)

Every accepted step: inexpensive integrated physical diagnostics, 26 raw probes, Cd, actual CFL, performance.
At physical-time intervals or every ~100 steps: detailed surface/velocity profiles.
At agreed times 0.1/0.2/0.4/0.6/0.8 s and restart/field cadence: full physical field, volume quadrature, dense surface, complete history checkpoint. Previous fixed-dt proposal uses 1000-step checkpoints. For variable dt choose physical-time cadence and maintain correct accepted BDF/EXT history. Ensure output overhead is measured.

Previous preparation packages provided manufactured test diagnostics, BF comparison, plotting, sampling. They do not include connected solver: preflight intentionally blocked missing set.re2, set.ma2, nek5000, READY.json and guard .usr. User tested on HPC: manufactured tests passed. Do not direct user to run the preparation as CFD or remove the guard to create an invalid case.

## 10. Native PNPN — key structural issue and recommended actual research

From previously reviewed user fork source (also recorded in fast ZIP `NATIVE_PNPN_PORT.md`):
- `source/core/drive2.f:708–735`: `ifsplit` calls `plan4`; old `physalis_pre_plan3_hook` and `physalis_post_plan3_hook` are only around PLAN3. Setting lx2=lx1 alone bypasses the old coupling.
- `source/core/plan4.f:41–91`: `makef`, `sumab`, `lagvel`, `crespsp`, `hsolve('PRES',...)`, `ortho`, `cresvsp`, `ophinv`.
- `source/core/navier1.f:258–292`: `cdabdtp` pressure action with `opgradt`, `ophinv`/`opbinv`, `opdiv`.
- These are prior source-review anchors; re-open actual backend before editing. Official master may differ from user's fork.
- Continuous mixed P8/P6 Stage15U is not native PNPN−2 discontinuous pressure, nor equal-order PLAN4. Direct transfer is not algebraically equivalent.

### Research plan (prioritized, not completed)

1. **Use actual fast profiling and U20 matched benchmark.** Determine legacy/exact/triangular times, residual/physical regression and where the elapsed time goes. If fast failed or remains far from target, do not keep tuning restart length or precision as primary strategy.
2. **Recover real U20 native branch** and exact source changes to core, hooks, physical definitions, `.usr`, `.par`, SIZE, run scripts and actual P8 timing. If needed `git archive --format=tar.gz --output=NekPhysalis_U20_source.tar.gz 2d-pnpn2-baseline` in user's repo (branch must exist; uncommitted changes/logs not included). Capture `git diff` separately. Do not assume archive's old 9M/9P native implementations are validated U20.
3. **Preserve Stage15U equations as a regression oracle.** Identify actual T/S, extraction, patch mass/stress/pressure reaction, port assembly, axis terms, boundary masks, gauge, stabilization and composite convection/history. Write clear discrete operator and units. Map source to mathematical terms. Do not confuse physical formulation with linear solver.
4. **Use native elliptic machinery as a preconditioner first where spaces permit.** An unchanged coupled residual with a better native preconditioner is a lower-risk bridge. Must explicitly map spaces, quadrature, masks, scaling, nullspaces, pressure modes and port reaction. Do not call Nek's discontinuous pressure solver on continuous P6 raw vector as if it were the same.
5. **Construct genuine PNPN-compatible patch/exterior discretization.** Reassemble mass, divergence/gradient, stress, extraction, traction/reaction and temporal operators in same equal-order spaces. Check pressure stabilization/splitting consistency, constant-pressure invariance, axis regularity, nonconforming interface. No post-step overwrite.
6. **Efficient coupled native solve.** Candidate approaches: localized analytical patch elimination / low-dimensional Schur coupling with native global pressure/Helmholtz solves, or mathematically consistent split/iterative interface correction. Reuse tensor-product sum-factorization, native gather-scatter, scalable p-multigrid/coarse solve. Verify both field and interface residual. A patch-only solve cannot replace global pressure coupling. Do not claim speedup before measurement.
7. **Preserve accepted composite BDF/EXT history**, update operators correctly for variable dt, consistent initial/ramp BC. Verify mass flux and no artificial force/pressure jump. If old continuous oracle and new PNPN differ, test same formulation at small resolution against independent monolithic oracle and matched BF; compare physical outputs, not raw vectors of different bases.
8. **P8 actual physical/performance gate:** surface no-slip/penetration, coefficient closure, pressure/traction, actual A–Z and near-field profile/volume L2, Cd, global divergence/flux, time dependence, same initial conditions and BC. Compare with Stage15U where matched and BF independently. Use one HPC submission with automatically staged checks when necessary. Native P8 needs demonstrated speed sufficient for final goal, not merely 4 days. Report timing including diagnostics and cost per physical time.
9. **Generalize P3–P24** only after actual P8 native path is sound. Rebuild all P-dependent operators from same formulation, rather than duplicate fixed P8 matrices. Test high-P memory, axis treatment, pressure stability, dt and MPI rank independence. P3/5 low-order and P24 high-order are not established by P8 alone.
10. **Final 12-case P-convergence and NekIBM comparison.** All physical outputs, raw values + error curves, temporal-error study, actual HN truncation plateau, matched conditions. No manufactured curve, no cherry-picking.

### Performance target estimates (old 20.33 s/step, 40,000 steps)

| Speedup vs old | s/step | Hours |
|---:|---:|---:|
| 1 | 20.33 | 225.9 |
| 3 | 6.78 | 75.3 |
| 5 | 4.07 | 45.2 |
| 10 | 2.03 | 22.6 |
| 20 | 1.02 | 11.3 |
| 50 | 0.407 | 4.52 |
| 113 | 0.180 | 2.00 |

Estimates only. U20 2h same timestep assumption. If native CFL permits larger dt, compare per simulated second and temporal accuracy, not merely seconds/step. User wants efficient, physically accurate implementation. A 20→10 s/step speedup is insufficient for 4 days, let alone U20. Even 3x is far from target. Prioritize architecture.

## 11. Final native full case structure and execution requirements

User's screenshots and U20 reference are about actual runnable case structure, not reuse of old incorrect physics. Each P folder should be buildable and runnable independently in normal Nek5000 workflow. Use genuine case files.
```
NekPhysalis_FULL_Ptest/
  P03/ ... P24/
    .nek_uniformmesh/       # if actual mesh support requires
    CASE_META.json
    SIZE
    makenek
    makefile                # generated or real build input
    prepare_mesh.sh
    set.box
    set.par
    set.slurm
    set.usr
    set.re2                 # generated mesh
    set.ma2                 # generated mapping
    SESSION.NAME
    nek5000                 # built native executable
    drag.dat
    cfl.dat
    slip_error.dat
    penetration_error.dat
    surface_L2_error.dat
    coefficient_closure.dat
    mass_conservation.dat
    velocity_probes_A_Z.dat
    computational_performance.dat
    surface_distribution/
    velocity_profiles/
    nearfield_samples/
    checkpoints/
    set0.f00001 ...
    set.nek5000
  build_all.sh
  submit_all.sh
  status_all.sh
  postprocess.sh
  compress_all.sh
  README.md
```
P denotes polynomial degree; `lx1=P+1` and `lx2=lx1` for genuine PNPN. Verify against user's actual fork. `set.par` only official supported keys; `.usr` for extra physical controls. `set.slurm`: 4-00:00:00; 32/64 ranks; actual allocation account; no dependency chain among 12 submissions. Scheduler may start at different times.

| P | lx1 | lx2 | cores | walltime |
|---:|---:|---:|---:|---|
| 3 | 4 | 4 | 32 | 4-00:00:00 |
| 5 | 6 | 6 | 32 | 4-00:00:00 |
| 6 | 7 | 7 | 32 | 4-00:00:00 |
| 8 | 9 | 9 | 32 | 4-00:00:00 |
| 10 | 11 | 11 | 32 | 4-00:00:00 |
| 12 | 13 | 13 | 32 | 4-00:00:00 |
| 14 | 15 | 15 | 64 | 4-00:00:00 |
| 16 | 17 | 17 | 64 | 4-00:00:00 |
| 18 | 19 | 19 | 64 | 4-00:00:00 |
| 20 | 21 | 21 | 64 | 4-00:00:00 |
| 22 | 23 | 23 | 64 | 4-00:00:00 |
| 24 | 25 | 25 | 64 | 4-00:00:00 |

Total 576 cores requested. Final actual end time 0.8s. P-dependent timestep may be necessary; no default 40000 steps for all P if dt differs.

Final delivery must include complete code, unambiguous commands for build/mesh/submission, progress, postprocess and compression. No additional preparation skeleton presented as working solver. Keep explicit verification report including any blockers and limitations. A single guarded submission per actual research candidate is preferred over repeated user requests for manufactured tests.

## 12. Present status checklist

| Item | Current evidence |
|---|---|
| Stage15U real MPI physical trajectory | confirmed through old Step891 |
| Surface no-slip / penetration | pass through Step891 |
| Original Lamb/composite drag consistency | pass through Step891 |
| Independent BF near-field/pressure/traction/Cd accuracy | not verified |
| Global divergence / mass flux in current snapshot | not verified |
| Steady state / 0.8s full trajectory | not verified |
| Old solver performance | measured 20.33s/step, inadequate |
| Fast source changes | implemented in supplied ZIP |
| Fast local regression | manufactured/serial PASS |
| Fast actual MPI timing/physical result | running per user, latest archive not received |
| U20 matched performance baseline | user reports 2h; source/conditions not fully verified |
| Native PNPN | design, source review; not complete |
| Actual P3–P24 full case | not complete |
| Required A–Z/BF diagnostic integration | planned / manufactured module only |
| NekIBM replacement | research goal, not established |

## 13. Sources and important reference locations

Primary source is the user's actual fork, not upstream alone. Before implementing, reopen the exact source archive and compare version.
- [NekDoc Appendix (official parameters)](https://nek5000.github.io/NekDoc/appendix.html)
- [NekDoc computational approach](https://nek5000.github.io/NekDoc/theory.html)
- [NekDoc case files](https://nek5000.github.io/NekDoc/problem_setup/case_files.html)
- [NekDoc features / History Points](https://nek5000.github.io/NekDoc/problem_setup/features.html#history-points)
- [NekDoc FAQ](https://nek5000.github.io/NekDoc/faq.html)
- [Nek5000 source repository](https://github.com/Nek5000/Nek5000)
- [PLAN4](https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f)
- [navier1.f](https://github.com/Nek5000/Nek5000/blob/master/core/navier1.f)
- [drive2.f](https://github.com/Nek5000/Nek5000/blob/master/core/drive2.f)
- [gmres.f](https://github.com/Nek5000/Nek5000/blob/master/core/gmres.f)
- [SIZE.template](https://github.com/Nek5000/Nek5000/blob/master/core/SIZE.template)
- [Nek5000 Users group](https://groups.google.com/g/nek5000)
- Prior suggested multilevel discussion: https://groups.google.com/g/nek5000/c/tE6scMiM5E4 (reconfirm before relying on precise claims).
- [U20 reference case structure](https://github.com/jungyun-kim-uf/NekPhysalis/tree/2d-pnpn2-baseline/verification/U20_spectral_convergence)
These links are source navigation for the next chat; this handover did not independently re-fetch all external pages.

## 14. Suggested opening message for the next chat

> 첨부한 NEKPHYSALIS_Stage15U_Research_Handover.md와 실제 source 및 HPC 결과를 읽어라. Stage15U에 집중하고 Stage15Z22 트랙은 무시한다. 현재 P8 fast 버전도 느리다. 이전에 입증한 physical surface accuracy와 Original Physalis formulation을 보존하되, 전역 nested FGMRES의 과도한 비용을 줄이고 native Nek5000 PNPN의 효율적인 pressure/velocity solver를 활용하는 방향으로 실제 연구 및 구현을 진행하라. 최신 fast profiling을 분석하고 동일 조건의 U20과 비교하라. 단순한 tolerance 완화, residual 정밀화, skeleton 제공에 머물지 말고 실제 구현/검증을 진행하라. 우선 실행 가능한 native P8 후보를 만들고, 검증 후 P3–P24 전체 case를 만든다. 최종 native 구조는 set.usr, set.par, set.box, SIZE, set.slurm, makenek, prepare_mesh.sh 등 U20과 동일. 모든 물리량 및 A–Z raw velocity, BF L2, Cd 및 performance 출력, 후처리/압축 스크립트를 포함하라. 32/64 cores, 4일 walltime, CFL 0.1–0.2, t=0.8s 유지. 실제로 완료하지 못한 사항을 명확히 구분하고 불필요한 중간 HPC 실행 요구를 최소화하라. /X10THINK /KILLCRITIC /IQ200

**최종 결론:** Stage15U는 버릴 코드가 아니라 accuracy oracle이다. 현재 fast는 같은 discretization 내 성능 개선 후보이며 사용자 보고상 아직 느리다. 다음 채팅은 실측 profiling을 확보한 후 효율적인 native PNPN architecture 구현에 집중해야 한다. Surface no-slip의 성공을 전체 physical accuracy로 확대 해석하거나, fixed P8 standalone을 P3–P24 native solver라고 이름만 바꾸지 않는다.
