# NEKPHYSALIS 연구 인수인계서 — Stage15Z22 종료 시점

- 기록 기준: 2026-12-06, 이전 대화 및 보존된 연구 archive 기준.
- 목적: 새로운 ChatGPT 대화에서 연구를 처음부터 반복하지 않고 Stage15Z22 이후를 이어가기 위한 기술 기록.
- 현재 판정: **Stage15 OPEN / production NEKPHYSALIS 미완성.** Z22는 연구용이며 FULL run에 사용하지 않는다.
- 다음 우선순위: **Stage15U의 실제 성능 병목을 계측하고, U20 native Nek5000 구조를 검토하여 정확도와 계산 효율을 함께 확보한다.** 기존 물리 formulation을 임의로 바꾸지 않는다.
- 이 문서는 원본 source, binary, log를 대신하지 않는다. 새로운 대화에는 아래 필수 archive도 제공한다. 수치 검증의 종류(제조해, 실제 물리해, replay, serial, MPI)를 구분한다.

## 0. 새 채팅이 가장 먼저 알아야 할 결정

1. 목표는 단순한 no-slip velocity overwrite나 improved IBM이 아니라 **Original Physalis + spectral element method = NEKPHYSALIS**, 최종적으로 NekIBM을 대체하는 것이다.
2. 사용자 지정 P 목록은 **3, 5, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24**. 특정 P, mesh spacing h, harmonic order HN, MPI rank, timestep에 묶인 production 코드 금지. P는 degree(lx1−1), node 개수와 혼동하지 않는다.
3. Stage15U는 실제 MPI physical trajectory가 있는 정확도 regression baseline이다. 단, BF reference 정확도 및 FULL trajectory가 입증된 것은 아니다. Z22는 새로운 범용 numerical infrastructure이며 신규 승인 physical timestep 0개이다.
4. Stage15U Job 54440861은 snapshot 기준 Step 891에서 4h19m53s, 평균 20.33 s/step. 40,000-step 완료에는 약 226시간이 예상되어 비효율적이다. 유효한 checkpoint 확보 후 중단을 권고했으며 실제 중단 여부는 모른다.
5. 기존 U20 P8은 사용자 경험으로 약 2시간. 정확한 조건 및 source 미확인. U20을 performance baseline 및 native architecture 후보로 보되 물리 formulation 동등성을 가정하지 않는다.
6. Stage15U를 그대로 장시간 재실행하거나 Z22의 3-step guard를 없애 FULL run을 시도하지 않는다. 먼저 같은 조건의 짧은 A/B benchmark와 물리 regression을 수행한다.
7. 지금까지의 핵심 성과(analytical cage, live Lamb extraction, composite mass/convection, canonical port, hp generation, MPI residual audit)를 보존한다. 실패한 candidate를 accepted history/checkpoint로 사용하지 않는다.
8. 다음 작업의 중심은 **계측에 기반한 성능 개선 및 native Nek5000 integration 타당성 검증**이다. residual 기준을 무단 완화하거나 새 artificial forcing을 추가해 문제를 숨기지 않는다.

## 1. 연구 목표와 물리 설정

### 1.1 최종 목표

- 고정 구 주위 axisymmetric particle-resolved flow부터 검증하고, 고차 SEM의 실제 spatial convergence를 확보한다.
- Original closed-form Stokes Lamb expansion을 near-particle representation에 사용하고 실제 계산된 velocity/pressure에서 scalar products로 coefficients를 결정한다.
- Near-field 및 exterior를 물리적으로 일관된 방식으로 결합하며 no-slip/no-penetration, continuity, pressure, traction, force, nonlinear history를 확인한다.
- Body-fitted(BF) reference 및 NekIBM과 동일한 물리 조건에서 정확도와 계산시간, CPU-hours, memory, MPI scaling을 비교한다.
- 최종적으로 native Nek5000 solver의 효율을 활용하며 특정 P/h에 종속되지 않는 재현 가능한 코드를 만든다.

### 1.2 기본 연구 조건 (모든 과거 case에 공통이라는 뜻은 아님)

| 변수 | 목표/기준 |
|---|---|
| Geometry | 2D axisymmetric no-swirl, stationary sphere |
| Particle radius a | 0.005 m |
| Reference velocity U | 1 m/s |
| Re | 100, Reynolds 정의 및 물성은 case source에서 재확인 |
| Uniform mesh h/a | 1 baseline; h는 독립적으로 변경 |
| Full box | z/a ∈ [−72,88], r/a ∈ [0,40] (Z21 generator 기준) |
| Elements | 6400 = 18 analytical patch + 6382 exterior (h=a) |
| Reference P | P8/P6; 연구용 기준일 뿐 production 제한 아님 |
| HN | 8 baseline (16 Lamb coefficients in existing axisymmetric basis); P와 독립 |
| dt | 2e−5 s baseline |
| Target physical time | 0.8 s, baseline dt이면 40000 steps |
| New trajectory startup | quiescent, quintic inlet ramp 0.002 s |
| Time scheme | BDF1/EXT1 → BDF2/EXT2 목표; variable dt 가능 구조 |
| MPI | 32 ranks 기존 U baseline; 1/2/4 replay 및 기타 ranks 시험 |
| Force normalization | reference speed 1 m/s, ramp 순간 속도와 혼동 금지 |

Quintic ramp: s=min(max(t/0.002,0),1), U_in=U*(10s³−15s⁴+6s⁵). Z4 이후 rest-ramp 계열 첫 step amplitude ≈9.8506e−6 m/s. Stage15U S32 continuation은 이 rest-ramp 초기조건과 **다르다**. 비교 시 동일 initial/history, boundary lift, grad-div, pressure space를 확인한다.

### 1.3 P/HN/h 및 시간 독립성

- P_N−P_{N−2} native Nek5000 SIZE 관계: lx1=P+1, lx2=P−1. P3에서도 pressure degree 1이 유효해야 한다.
- 현 연구 solver는 continuous GLL/GLJ base pressure와 patch pressure completion을 사용한다. Native PN−PN−2의 discontinuous pressure와 동일하지 않다. Stage15U의 localized grad-div와 native splitting까지 동등하다고 가정하지 않는다.
- h 변화 시 geometry, cut integration, labels, axis weights, derivative mapping, port, coarse space, patch support를 재생성한다. 현재 uniform rectangular axisymmetric mesh만 부분 검증; arbitrary curved mesh/local adaptivity 미완성.
- HN, enrichment order, mortar order, quadrature도 각각 제어한다. Z21은 HN6/8 일부 생성 검증, angular enrichment order 8, mortar order 12 고정. HN convergence 미검증.
- P-convergence 시 h/dt/HN/quadrature/solver error를 통제한다. h-convergence, temporal convergence도 독립적으로 수행한다. 높은 P가 모든 문제에서 단조 오차 감소를 보장하는 것은 아니며 plateau 원인을 분석한다.

## 2. 보존해야 할 mathematical formulation

### 2.1 실제 해와 Lamb field의 구분

현재 research formulation의 물리 velocity:
\[
u_h=u_L+u_{SEM}+u_E.
\]
여기서 u_L은 Original Lamb analytical field, u_SEM은 SEM residual, u_E는 solenoidal radial enrichment이다. Lamb field 단독의 표면 no-slip과 composite field의 표면 오차를 구분한다. Composite velocity를 직접 검증한다.

- HN8, inward analytical cage radius 0.999a, extraction surface 1.001a (기존 기준). h를 변경한다고 cage/extraction radius를 element width 기준으로 바꾸지 않는다.
- 72 radial enrichment modes(기존 HN8 benchmark 구성). 원래 spherical streamfunction 기반 solenoidal residual enrichment, compact support 약 1.8a; reference fit이나 wall overwrite가 아님.
- Scalar-product extraction은 actual composite pressure 및 transverse velocity를 이용하며 live Lamb coefficients를 unknown으로 결정한다.
- SEM+enrichment는 cage matching 및 PDE approximation에 참여한다. Particle surface에 별도 numerical Dirichlet trace/no-slip penalty/forcing을 새로 삽입하지 않는다.
- Original Physalis 핵심 coupling을 유지하지만 현재 enriched discrete method가 original finite-difference Physalis와 동일한 discretization이라는 의미는 아니다.
- Stage13Y enlarged patch에서는 C3 septic taper와
  `L_loc = chi*(L - I_h L) + I_h(chi L)`
  를 사용했다. 원래 patch 내부에서 Lamb field를 보존하고 새 outer boundary trace를 zero로 만드는 continuation이다. Taper 영역에서는 homogeneous Lamb solution 자체가 아니다.
- 기존 archived Stage9P/Q ghost least-squares maps에 wall trace target이 있던 점과 현재 enriched formulation을 혼동하지 않는다. U20 private source도 확인 전에는 현재 method와 동등하다고 선언하지 않는다.
- 향후 enrichment ablation은 같은 approximation, HN, h/P, dt, reference 조건에서 별도 연구로 수행할 수 있으나 사용자의 질문만으로 방향을 바꾸거나 제거하지 않는다.

### 2.2 Coupled operator

`x`: patch unknowns (SEM, analytical coefficients, enrichment, auxiliary constraints), `y_f`: exterior free unknowns, `T`: trial trace map, `S`: test/reaction map.
\[
\begin{bmatrix}
J+\alpha H+S^T A_{\Gamma\Gamma}T & S^T A_{\Gamma f}\\
A_{f\Gamma}T&A_{ff}
\end{bmatrix}
\begin{bmatrix}x\\y_f\end{bmatrix}
=\begin{bmatrix}b_A\\b_f\end{bmatrix}.
\]
J: patch stiffness/constraints; H: composite patch mass; α: time coefficient in solver normalization. Existing α=375 fixture/preconditioner is not dimensional 1/dt without checking scaling.

Exact Schur:
\[
K_A=J+\alpha H+S^T R_\Gamma T,\qquad
R_\Gamma=A_{\Gamma\Gamma}-A_{\Gamma f}A_{ff}^{-1}A_{f\Gamma}.
\]
Z17 uses localized response (14 or 54 exterior elements) to approximate only the **preconditioner**, while actual target operator uses full domain. Do not silently substitute localized equation for global equation. Trial/test maps are distinct; preserve virtual-work identity. Canonical port permutation must apply to both T/S and exterior reactions.

### 2.3 Time history

Composite mass and convection:
\[
M_i=\int v_i\cdot u_h\,r\,dr\,dz,\quad
N_i=\int v_i\cdot[(u_h\cdot\nabla)u_h]\,r\,dr\,dz.
\]
BDF2/EXT2 constant step:
\[
(3M/(2\Delta t)+K)x^{n+1}
=(4Mx^n-Mx^{n-1})/(2\Delta t)-2N(x^n)+N(x^{n-1})
\]
plus forcing, boundary lift, and algebraic constraints. With r=dt_n/dt_{n−1}, BDF2 weights `(1+2r)/(1+r), −(1+r), r²/(1+r)` divided by dt_n; EXT2 weights `(1+r), −r`. BDF1 startup uses `(1,−1)/dt`, EXT1. All history, lift and operator scaling must follow the same schedule. Current Z22 schedule guard 1–3 positive steps, ratio ≤1+sqrt(2), checkpoint schedule SHA256. No schedule retains old zero-history BDF2 mode.

### 2.4 Validation principles

- Preserve existing gates within each branch. U branch's RELRES, increment residual and Z branch's independent raw/mixed/extended norms are distinct. Do not compare without definitions. New gate proposals require documented mathematical rationale and explicit user discussion; no retroactive threshold change to claim PASS.
- Z research gate: scaled/raw/independent FP64/mixed/full extended ≤1e−11; patch residual/balance ≤1e−8; wall normal/tangential RMS ≤1e−4 m/s, sampled max ≤1e−3 m/s, coefficient closure ≤1e−8, mass replay ≤1e−9 where specified. Inspect actual script/source for exact additional criteria.
- Extended kind often selected_real_kind(18) (64-bit significand on tested host, not necessarily binary128). Mixed residual: FP64 velocity + extended pressure contribution, patch/trace/global assembly where implemented.
- A small linear residual does not imply spatial accuracy. A small wall residual does not prove drag accuracy. `PATCH_MASS_REPLAY` is agreement of mass actions, not global mass conservation.
- Surface maxima at 20,001 angles are sampled maxima, not certified continuous maxima. Report dimensional units/normalization and pressure gauge.
- `pressure_map_rms` and `traction_map_rms` are magnitudes of fields, not BF error. BF error requires matched reference and gauge alignment.
- Never promote failed candidates to history. Keep original basis identity, mesh labels, T/S ordering, matrices, histories, monitor and checkpoint schedule. Regenerating eigenvectors can rotate/sign-change pressure completion basis even if spaces are mathematically equal.

## 3. 연구 이력 — Stage13~Stage15Z22

다음은 실제 archive README 및 이전 대화의 기록을 요약한 것이다. 초기 단계의 private source 전체는 이 문서에 포함되지 않는다. Stage 번호는 당시 연구 분류이며 production release 번호가 아니다.

| 단계 | 연구 내용과 검증 범위 | 남은 문제 |
|---|---|---|
| Earlier Stage9R/9M/9P | 기존 native Nek5000/Physalis 연구; earlier implementations, archived reference inputs | 현재 Stage15 formulation과 동일한 native code 아님; private source 및 BF 일치 확인 필요 |
| Stage13X | 8-element V1 condensation, exact Schur + refinement, 500-step local nonlinear ramp, Fortran frozen replay | raw p history 9.00e−8 FAIL at 1e−8; global/MPI/native 아님 |
| Stage13Y | 18-element enlarged patch, localized Lamb taper, analytical linear frequency and continuum-forced nonlinear manufactured tests; local 100-step SDIRK2/BDF2 | nonlinear unforced Re100/BF 아님; native integration 미완료 |
| Stage14A–P | standalone full-domain operator/solver/parallel infrastructure; 14P MPI files merged | 각 substage 세부 내용 nested archive 참조; 전체 trajectory와 distinction |
| Stage14Q | frozen BDF2/EXT2 continuation from earlier Stokes initial field, serial steps 2/3 residual ~5.7e−12; startup drag impulse +35.576, −16.649, +0.530 | quiescent ramp 아님; Q research archive 자체 MPI trajectory 없음; later S32와 구분 |
| Stage15ST/U | actual 32-rank S32 trajectory 1–124; 이후 P8 FULL continuation 125–891 snapshot | 장시간 효율 부족; initial/history 및 grad-div 다름; native 아님 |
| Stage15X | P8 native bridge axis GLJ→GLL velocity mapping 방향 오류 수정; topology P4/6/8/10/12, manufactured PDE | live native MPI bridge 미검증; old bridge 재사용 금지 |
| Stage15Y | P6/8/10 local 18-element analytical patch frequency tests | high-frequency strong div plateau, pressure basis 및 memory |
| Stage15Z-pre | B32 18 patch +14 exterior coupled Stokes at ω40,1000, P6/8/10 | 실제 local spectral convergence, global nonlinear 아님 |
| Stage15Z1 | P6 full 6400-element coupled action, 563354 total unknowns; Fortran vs independent assembly max 3.409e−16 | frozen-coordinate mismatch, manufactured action only |
| Stage15Z2 | P6 full manufactured FGMRES 24+14 iterations; scaled residual ~8.60e−16 after correction | raw patch replay 4.046e−8 FAIL at 1e−8; not CFD |
| Stage15Z3 | extended correction and composite history diagnostics; full exterior quadrature | stored RHS raw patch replay FAIL; matched manufactured extended RHS not a fix for physical RHS |
| Stage15Z4 | P6 rest-to-ramp steps 1–2; step1 extended 4.537e−12, FP64 2.352e−11 FAIL | step2 used unaccepted research history (historical diagnostic only, NOT accepted trajectory) |
| Stage15Z5 | P6 research step3 31 corrections, FP64/extended ~1.26e−12; mixed first-step replay 9.631e−12 | prior first-step strict FP64 failure; no production accepted chain |
| Stage15Z6 | P8 frozen ramp Step1, 189 iter then extended correction 28; FP64 1.627e−11 vs extended 3.812e−12 | no accepted step, no step2–3 |
| Stage15Z7 | independent optimized pressure-only mixed precision verifier | FP64 gate remains FAIL; serial replay |
| Stage15Z8/B | callable mixed/extended audit integrated into serial ramp driver, inherited by Z9 | separate original archive not available here; use Z9 provenance; no assumed CFD success |
| Stage15Z9 | high/low word incidence-slot assembly, ordered extended sum | virtual partition only; extra GS calls, serial guard |
| Stage15Z10 | compact shared-label batched GS, singleton bypass; calls per field 8→1 in tests | serial stub; local storage/call count not MPI walltime |
| Stage15Z11 | unique-owner port reaction and residual norm; rank-local element eval | nproc=1 and 3-step guard; virtual 1…32 not actual MPI |
| Stage15Z12 | method audit, rank-neutral state prototype; archived P8 re-partitioned and remerged bitwise | not real MPI restart; near-field enrichment and wall interpretation |
| Stage15Z13 | 76/76 residual regression, 11 fault tests; OS-process file-backed collectives up to 32 | not actual MPI |
| Stage15Z14 | streaming rank-local assembly, actual HPC MPI/GSLIB replay with 1/2/4 ranks | actual residual replay succeeds, physical gate still FAIL; 3-step physical path unverified |
| Stage15Z15 | parametric exterior, H/M/K generation, 33/33 actual Fortran PCG block solves; full P4–P12 | serial, port order mismatch, not full coupled CFD |
| Stage15Z16 | canonical T/S mapping, same-basis J/H and convection, full P4/P6/P8 coupled action 9/9 | P4 B32 wall gate FAIL, high P/full CFD unverified |
| Stage15Z17 | localized coupled Schur + full-domain manufactured FGMRES P4/6/8 | 12/12 algebraic solves, not physical; exact full sparse LU memory failure |
| Stage15Z18 | same-basis exterior/patch nonlinear history and direct surface monitor P4/6/8 | numerical replay only, no independent global BF |
| Stage15Z19 | all five binaries generated for full P4/6/8, operator replay ≤8.435e−16 | no frozen P8 dependence for tested P; high P/HN/dt limited |
| Stage15Z20 | actual P6 full physical startup, checkpoint/history rebuild | 0 accepted new steps; P6 strict raw gate FAIL; synthetic restart only |
| Stage15Z21 | requested 12 P, uniform h geometry, P3 linear pressure fix, full hp topology, dual residual correction | P3 physical failure, P6 failure; high P dense patch |
| Stage15Z22 | compact exterior preconditioner, BDF1/variable BDF2 audit, compensated extraction, trial basis | 0 new accepted steps; performance unmeasured; no native/full P24 patch |

### 3.1 Early spatial/native bridge details

Stage15X recovered an erroneous GLJ/GLL transfer direction at axis elements. Correct native bridge contract: velocity interpolation GLJ(P8)→GLL(P8) on live axis layout, none on layout 0. Polynomial powers 0…8 verified. Old wrong mapping on saved 9R fields produced ~0.02048 m/s max nodal error, axis-exterior weighted L2 ~0.254–0.263%. Corrected emulated layout error <1e−15. The old standalone S32 trajectory did not use this bridge. The corrected wrapper is not a validated native MPI integration. General P maps and pressure layout must be retested.

Stage13 archive `Stage13X_Y_research_verified(1).zip` nests Stage13U_W and earlier archive dependencies. Z15–Z22 restore 152 source/input dependencies with hashes; it is a required generator input, not just historical reading.

### 3.2 B32 analytical benchmark (actual frequency solves; not nonlinear full-domain)

HN8, h/a=1, 32 elements, oscillatory Stokes, analytic reference used only for outer boundary and error evaluation, internal trace/Lamb unknowns solved. P6/P8/P10 spaces not necessarily strictly nested.

| ω=40 rad/s relative error | P4 (Z16) | P6 | P8 | P10 (Z-pre) |
|---|---:|---:|---:|---:|
| Global velocity | 4.459e−4 | 1.264e−5 | 3.293e−7 | 1.484e−8 |
| Surface pressure | 1.285e−3 | 3.396e−4 | 4.837e−5 | 1.426e−6 |
| Surface traction | 1.706e−3 | 3.290e−4 | 4.510e−5 | 1.633e−6 |
| Composite wall velocity RMS (combined, Z-pre P6/8/10) | — | 6.532e−6 | 2.840e−7 | 1.018e−8 |

Lamb-alone wall RMS ~1e−15; composite finite-P error is distinct. Z16 P4 normal/slip RMS 2.295e−4/1.789e−4 exceeds 1e−4. P6/P8 passed tested gates. At ω1000, Z16 P6→P8 global velocity 1.755e−4→8.406e−6; near velocity 5.064e−4→2.890e−5; pressure 2.511e−4→2.749e−5; traction 2.876e−4→2.835e−5. Z12 near-field non-Lamb residual ratio ~1.77% at ω40 and ~55% at ω1000 at r=1.1a; not necessarily error, and not evidence to remove enrichment.

### 3.3 Actual MPI replay (Z14)

Successful HPC archive `z14_replay_20261206_135813.tar.gz`: status `Z14_REPLAY_ONLY_COMPLETE_NOT_ACCEPTED`, exit 0, 27/27 manufactured MPI cases (P4/8/12, 1/2/4 ranks, 3 modes), 9/9 frozen P8 replay matches, residual vector max difference 0, relative metric differences ≤~2.12e−16.

| Mode | Ranks 1,2,4 (same value within roundoff) | Gate |
|---|---:|---|
| 5 independent FP64 | 1.62684221e−11 | FAIL |
| 4 mixed | 3.81240747e−12 | PASS |
| 3 extended | 3.81238365e−12 | PASS |

This verifies residual assembly and GSLIB ABI, not coupled nonlinear time advancement. A failed state was replayed faithfully. First attempt 134903 failed compute-node `mpifort` missing (exit 127); fix explicit module loading in SLURM. No Z14 physical Step1–3 result available in this record.

### 3.4 Z15–Z17 coupled infrastructure

Z15 general exterior H/M/K, coarse P2 Galerkin `A_c=I^T A_f I`, local Kp inverse regularization only in preconditioner (shift 0.01*trace/n). 18 small tests P4/6/8/10/12/16, 15 full tests P4/6/8/10/12, 33/33 internal PCG residual ≤0.01. Operator max diff 9.997e−16. Z16 canonical port order (P4/6/8 121/193/265 rows; old ordering differs). Full coupled Fortran 9/9 max diff 8.539e−16, patch unknowns 958/2007/3465. Mass replay ~1e−15, quadratic convection scaling/polarization passed.

Z17 exact full P4 sparse LU exceeded local 4 GiB limit (19.4M nnz), so localized response used. Actual full-domain manufactured solves:

| P | FGMRES iter | Scaled residual | Raw residual |
|---|---:|---:|---:|
| 4 | 20 | 5.440e−12 | 1.036e−13 |
| 6 | 26 | 6.743e−12 | 3.799e−13 |
| 8 | 40 | 6.969e−12 | 1.936e−12 |

All 3 passed; 12 total coupled FGMRES tests. Small 54-element exterior exact vs 14-element approx iterations 21/23,30/32,52/57 at P4/6/8. No new physical trajectory. Raw coordinate error full solves 8.48e−8,1.56e−6,4.64e−7 respectively despite small residual; conditioning remains.

### 3.5 Z18–Z20 integrated fixture / physical failure

Five files generated with common basis:
`mpi_fixture.bin`, `pre_compact.bin`, `history_exterior.bin`, `patch_history.bin`, `exact_monitor.bin`.
Full binary sizes P4 446.9 MB/P6 719.5 MB/P8 1272.4 MB. All Fortran initialization and manufactured operator action passed. Fortran nonlinear history vs reference ~1e−15. Synthetic two-state restart mass/convection max relative differences 5.292e−16/6.395e−16; canonical state difference 0, invalid masked coord rejected. Not actual MPI accepted restart.

P6 full quiescent startup attempted, 145 preconditioner calls, zero subsolve failures. No accepted step:

| Correction | Independent FP64 | Mixed | Extended |
|---|---:|---:|---:|
| 0 | 2.177e−11 | 4.138e−11 | 4.138e−11 |
| 1 | 3.279e−11 | 6.503e−12 | 6.503e−12 |
| 2 | 2.323e−11 | 5.671e−12 | 5.671e−12 |
| 3 | 1.846e−11 | 1.432e−11 | 1.432e−11 |

Final failed P6 candidate wall normal/slip RMS 9.815e−8/1.081e−7 m/s, max 8.222e−7/5.240e−7, closure 2.521e−10, mass replay 7.880e−12. These pass local physical diagnostics but not algebraic gate. No checkpoint committed.

## 4. Stage15Z21 and requested hp sweep

- P3 pressure degree 1 caused `roots_jacobi(0,...)` failure; fixed explicit endpoints [0,1]. P5 odd degree also tested.
- 192 element tests = 12 P × 4 h/a (.25,.5,1,2) × axis/off-axis × linear/nonlinear, max 3.079e−16.
- Full topology 36 cases = 12 P × h/a (.5,1,2). Full physical mesh counts 25600 / 6400 / 1600 respectively; patch 72 /18 /8. Uniform geometry only.
- Exterior quadrature floor `max(16,P+6,ceil((3P+1)/2))`; polynomial radial-weighted convection max degree 3P. Does not certify analytical/cut/rational integration.
- New full P3/HN8 and P5/HN6 fixtures initialized, reduced h=.5 P3/HN8 128-element fixture initialized; replay ≤7.435e−16.
- P3 full physical Step1: 430 preconditioner calls; scaled 1.566e−12 but raw independent FP64 1.964e−8 FAIL, mixed/extended 1.784e−8; normal/slip RMS 7.542e−4/9.858e−4 FAIL; closure 1.668e−7 FAIL. Not a converged P3 physical solution; cannot infer discretization error from this.
- P6 dual-defect correction trial λ=.5,1,1.5 failed to improve all gates; mixed-only reduction to 5.679e−12 led FP64 4.131e−11. No history commit.
- Same-basis P6 patch Jx arithmetic audit: conventional FP64 discrepancy norm 1.6871e−13 vs longdouble; 98.43% of squared discrepancy in extraction rows. Compensated FP64 diagnostic 9.630e−17. This is NOT 98.43% of global residual, and not a solution of the physical gate.

| P | lx1/lx2 (native PN−PN−2) | Exterior unique free velocity | Pressure | Ports | Full fixture cumulative status |
|---:|---|---:|---:|---:|---|
| 3 | 4/2 | 114359 | 6573 | 85 | init PASS, physical FAIL |
| 5 | 6/4 | 318239 | 58011 | 157 | init PASS (HN6) |
| 6 | 7/5 | 458471 | 102876 | 193 | init PASS, new physical FAIL |
| 8 | 9/7 | 815519 | 230898 | 265 | init PASS, new physical not verified |
| 10 | 11/9 | 1274679 | 409976 | 337 | not tested full patch |
| 12 | 13/11 | 1835951 | 640110 | 409 | same |
| 14 | 15/13 | 2499335 | 921300 | 481 | same |
| 16 | 17/15 | 3264831 | 1253546 | 553 | same |
| 18 | 19/17 | 4132439 | 1636848 | 625 | same |
| 20 | 21/19 | 5102159 | 2071206 | 697 | same |
| 22 | 23/21 | 6173991 | 2556620 | 769 | same |
| 24 | 25/23 | 7347935 | 3093090 | 841 | exterior compact export only |

All above orders pass element kernel/topology and Z22 compact blocks; this is not a full 12-order CFD readiness certificate. Counts for h=a in current standalone continuous-pressure formulation, not native Nek5000 DOF counts. P24 one dense velocity patch matrix 21170²×8 ≈3.585 GB, several such arrays and replicated factors problematic. P24 exterior unique total 10,441,025. Need memory estimates, factorization and actual coupled solve. h=.5 P24 exterior free velocity ~29.4M, pressure ~12.36M. Local runtime limit in prior experiments 4 GiB, actual MPI unavailable.

## 5. Stage15Z22 — latest source and exact verification

### 5.1 Implemented
- `src/solver_ramp.f90` and audit paths: schedule-controlled BDF1 → variable BDF2/EXT2. All three precision audits connected. 3-step manufactured schedule 20/30/15 μs: action/history max 1.303e−15, audit max 3.571e−15; invalid schedule checks 5/5. Physical P4 scheduled startup rejected; not actual temporal convergence.
- Compact H/M/K local tensor action + diagonal smoother + masked P2 coarse correction; removes dense local matrix/inverse storage, old binary format still supported. Coarse factors replicated; α=375 preconditioner not retuned with dt. Patch remains dense.
- 48/48 H/M/K solves at 16 P/h configurations, max action error 1.088e−15, max PCG relative residual 9.864e−3 vs internal limit 1e−2.
- P24 full exterior (6382 elements) compact blocks actual files total 127.846724 MB. Dense local storage estimate 2056.326520 MB → compact local data 1.601 MB (~99.92% reduction of **local data only**, not peak memory or speed). Actual H/M/K files 80.148012/25.345200/22.353512 MB.
- Full P4 manufactured coupled FGMRES 20 iter, scaled 4.97428e−12, raw 6.84965e−14. Direct compact export on 54-element exterior P4 21 iter, scaled 9.63187e−12, raw 1.52773e−13. Not actual physical timestep.
- Optional compensated extraction rows in Krylov only; original independent verifier unchanged.
- Experimental trial-coordinate map for extraction equations `E_p x_p + E_f x_f=0`, `y_p=x_p+E_p^{-1}E_f x_f`. Same test rows and physical basis, trial columns change; zeroed free extraction columns after defect measurement. Not a production basis; original-basis audit still required.

### 5.2 Actual Z22 physical failure

P6 prior same-Step1 unaccepted state used only as iterative initial guess. Compensated Krylov alone failed. Trial basis reduced residual but failed all required raw gates:

| Metric | Legacy basis | Trial basis | Gate |
|---|---:|---:|---|
| Scaled | 5.302e−13 | 4.257e−13 | PASS |
| Raw | 1.847e−11 | 1.255e−11 | FAIL |
| Independent FP64 | 1.846e−11 | 1.243e−11 | FAIL |
| Mixed | 1.432e−11 | 1.217e−11 | FAIL |
| Extended | 1.432e−11 | 1.217e−11 | FAIL |

New coordinate residual comparison is not proof of physical error reduction. Map elimination relative defect 4.555e−17, random J/mass/trace ~1e−16, physical seed mass-action difference 1.700e−12; normalized pivot condition ~6755. Exterior velocity residual also ~1e−11. 124 preconditioner calls, no accepted step; marker `Z8B_UNACCEPTED_NO_HISTORY_ADVANCEMENT 1`. P4 scheduled actual attempt raw ~9.163e−10 also failed. `results_z22.json`: `physical_accepted_steps:0`, `actual_mpi:false`, `production:false`.

### 5.3 Reproduction pointers

```bash
unzip Stage15Z22_time_and_accuracy.zip
cd Stage15Z22_time_and_accuracy
sha256sum -c SHA256SUMS.txt
bash tests/build_compact.sh
python tests/test_compact.py
python tests/export_full_compact.py 24 /new/path/p24blocks --h 1
```
These are local regression and exterior-only export, not FULL CFD. Path must be new. GNU Fortran/GCC, Bash, NumPy, SciPy, threadpoolctl. Restore original Stage13 archive in private workspace; `README_Z21.md` and `README.md` describe generator. `python fixture.py build PATCH NEW_WORK --width 0 --response 6 --compact-exterior`. `bash build.sh`; `python hpc/run_physical.py FIXTURE NEW_RUN --steps 1 --dt-schedule SCHEDULE` research attempt only. `examples/z22_schedule.txt`. Experimental transformed basis not default. Actual MPI script not executed on HPC. No new .rea/.par keys introduced.

## 6. Stage15U FULL run: actual performance and physical state (2026-12-06 snapshot)

Source: `P8_INTERIM_ANALYSIS_54440861_20261206_160500.tar(1).gz`, internal `README.md`, `sacct.txt`, `physical_summary.txt`, `solver_iterations.txt`, `full_p8_54440861.out`, `src/*`, `full_p8.slurm`; user's previous interim analysis also archived as `Pasted markdown(5).md`. SHA256 independently checked in this handoff.

**Current job status unknown after snapshot.** This is the S32 fixed-dt continuation, not new Z22 or quiescent ramp. Actual previous job 54382981 provides Step122–124. Snapshot contains logs/sources/surface CSV, not restart binaries.

| Item | Value |
|---|---|
| Job | 54440861; account bala1s; partition hpg-turin |
| Runtime | 04:19:53 = 15593 s (allocation elapsed) |
| Ranks | 32 MPI, one node, cpus-per-task=1 |
| Time limit | 4 days |
| Start/last step | 124 → 891, 767 new steps |
| t | .01782 s, 2.2275% of .8 s |
| Mean throughput | ~20.33 s/step (elapsed incl setup) |
| Allocated CPU-hours | 138.6 CPU-h at snapshot, not measured utilization |
| Expected full 40000 | ~225.9 h = 9.41 d at same rate |
| Remaining from 891 | ~220.9 h = 9.20 d at same rate |
| Continuation 125–40000 | ~9.38 d total including elapsed |
| 4-day projected last step | ~17124 (approx.) |

U20 user reported P8 ~2 h. If same 40000 steps, 0.18 s/step vs 20.33, ~113× gap. This comparison is **conditional**, not measured apples-to-apples. Hardware, ranks, physical time, dt, startup, mesh, outputs, solver tolerances and algorithm equivalence must be verified. U20 GitHub could not be read in prior turn; no U20 performance profiling or source analysis established.

### 6.1 Surface/drag data from completed steps

| Metric | Step 125 | Step 891 |
|---|---:|---:|
| Normal RMS (m/s) | 7.421441e−8 | 8.509377e−7 |
| Tangential RMS (m/s) | 6.872412e−8 | 9.243859e−7 |
| Max penetration (m/s) | 5.627173e−7 | 5.607403e−6 |
| Max slip (m/s) | 8.541999e−7 | 9.737235e−6 |
| Penetration surface L2 (m²/s) | 1.315416e−9 | 1.508248e−8 |
| Slip surface L2 (m²/s) | 1.218103e−9 | 1.638431e−8 |
| Total Cd | .2801371 | .5482258 |
| Pressure Cd | .1143752 | .2807326 |
| Viscous Cd | .1657619 | .2674933 |
| Surface pressure RMS map | .04334854 | .08877627 |
| Traction RMS map | .05103977 | .1027806 |

Step891 Lamb Cd .5482402, composite Cd .5482258; relative difference 2.613203e−5 = .002613%. This is internal consistency, not independent drag validation. Closure max 1.576034e−11 over 767 steps. Latest absolute leakage 2.116422e−10 m³/s. Surface errors <1% of respective historical wall thresholds but increased by ~11.5×/13.5×; no conclusion of instability or long-time convergence yet.

Surface distributions every 100 steps (200–800 in archive), 1024 GL samples. Step800 independent reintegration in prior analysis: normal/tangent RMS 6.343883e−7/7.598179e−7 m/s; signed/absolute leakage 1.008111e−12/1.564220e−10 m³/s. Max slip concentrated near upstream stagnation ~2.77–3.12 degrees. Cause not determined. Pressure and traction output gauge/normalization need verification before physical reference comparison. A–Z axial probes/near-field profile/BF error not yet available.

### 6.2 Numerical diagnostics and CFL

Reported maxima global RELRES ~1.172e−15, patch residual ~2.491e−13, increment residual ~9.995e−11, coefficient closure ~1.576e−11, mass replay ~7.086e−15, zero solver/preconditioner failures in snapshot. Existing U SLURM launches with incremental tolerance `1e-10` and `graddiv.bin 4 factor4.bin` (localized eta=4 path); do not equate with Z22 raw gate or different physics settings.

Exterior nodal CFL bound ~0.0925156–0.0925198. This is estimate using min nodal spacing and exterior max component sum, not exact composite/Nek CFL. Desired practical CFL range previously 0.1–0.2. At same field dt=3e−5 would scale exterior estimate to ~.139; dt=4e−5 ~.185. These are candidate values only, not validated accuracy/stability or permitted change to frozen operator. Increasing dt 1.5–2× cannot resolve 100× performance gap.

### 6.3 Source-level bottleneck hypothesis

`src/solver_session.f90:572–614`:
`outer_pre` calls solve(bh), solve(bm), solve(bk), solve(bh).
`precondition` calls `outer_pre` twice and `patch_lu_solve` twice.
767 timesteps: 33,203 FGMRES iterations, 39–44/step, mean 43.29; 33,203 preconditioner calls; 265,624 inner iterative calls (8×) and 66,406 patch LU calls (2×). ~346 inner calls +87 patch solves per timestep. Additional nested CG/coarse solve/GS/reductions.

Candidates for actual profiling:
- `stage14_fgmres.f90`: double Gram–Schmidt reductions, Krylov vector cost.
- `stage14o_pre.f90`: local dense operator/inverse; inner iteration counts.
- `stage14p_coarse.f90`: replicated coarse LU.
- `stage14_tensor_gs.f90`, `stage14_dist_assembly.f90`, `smoke_comm_mpi.f90`: tensor/dense action and communication.
- `stage14q_history.f90`: rank-0 dense analytical history, broadcast.
- `stage15_monitor.f90`: every-step 20001 sampled wall maxima, other diagnostics; output every 100 steps.
- `build_mpi.sh`: bounds checking in build, compiler and BLAS flags.
- `full_p8.f90`: timing of setup/advance/monitor/checkpoint/output.
No measured per-function time fractions. Do not claim exact speedup from call counts or memory reduction. Physalis overhead vs standalone solver overhead must be isolated by measurements.

### 6.4 Checkpoint safety and optional job termination

Original HPC directory (snapshot archive checksum path):
`/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation/NekPhysalis_P8_fullrun_candidate`

At 1000-step milestones, writes 3 consecutive rank states (998,999,1000 etc.). Validate latest complete triple before stopping if desired. Do not delete original data. Snapshot Step891 does not prove Step1000 written. Previous recommendation (user performs commands, no automatic job action):

```bash
JOB_ID=54440861
squeue -j "$JOB_ID"
grep " STEP " "full_p8_${JOB_ID}.out" | tail -5
grep "CHECKPOINT_WRITES_COMPLETED" "full_p8_${JOB_ID}.out" | tail -5
# only after confirming the step1000 marker and files:
python3 audit_mpi_gate.py results_p8_54440861 998 999 1000
# only if audit succeeds and user decides to stop:
scancel 54440861
```

If later milestone use its last three step numbers. Audit verifies rank file header/size/finite/replica consistency, not complete BDF history equation; restart driver separately checks replay. Actual stop not verified. `collect_p8.sh JOBID --full` includes checkpoints if script available; ordinary snapshot did not. Original source and frozen fixture must remain unchanged. Do not mix U checkpoint with Z fixture or native field.

## 7. 다음 연구 방향 — Stage15Z23 이후 (계획, 미완료)

### 7.1 성능 문제 우선

Target is not to refine residual below 1e−15 for its own sake. Need accurate and fast solver, preferably leverage native Nek5000 operators rather than recreating all Navier–Stokes infrastructure. Keep Stage15U as regression baseline, Z22 as generic component library/research branch, U20 as candidate native base. Do not assume U20 implements current formulation or that native PN−PN−2 automatically preserves it.

1. **Z23: profiling of actual Stage15U.** Instrument timers/counters (MPI_Wtime, min/mean/max across ranks, avoid unnecessary synchronization in production). Measure setup, per-step solve, H/M/K calls and iterations, coarse solve, patch solve, tensor/assembly, GS, global reduction/orthogonalization, history, monitor, IO. Report rank imbalance and allocated vs used CPU. Use original same-basis accepted triple and 20–100 measured steps after warm-up; exact duration chosen after cost estimate. Keep original job files read-only. Reproduce baseline before comparing.
2. **Z24: matched U20 baseline.** Obtain exact branch/source commit, case files, actual P8 log, hardware/ranks, dt, number of steps, total physical time, ramp/initial conditions, tolerances, monitor/I/O frequency. Measure plain native solver and coupling overhead under matched conditions. If P8 U20 0.18 s/step assumption verified, this is baseline target, not promised speed.
3. **Z25: architecture experiment.** Compare (A) low-risk Stage15U optimizations preserving same discrete operator (e.g., release compiler after debug verification, communication-reduction and coarse solver reuse, tensor preconditioner, better block factor reuse), (B) native Nek5000 velocity/pressure splitting or low-dimensional coupling solver with analytical patch. Profile before choosing. Use compact Z22 where equivalence and actual convergence are demonstrated; do not assume diagonal smoother improves iterations. Benchmark single change then combined changes.
4. **Z26: native coupling mathematics.** Investigate native PN−PN−2 pressure space, pressure correction/divergence compatibility, actual-field extraction and port reaction, trial/test virtual work, analytical patch/interface mass. Derive equivalence or explicitly quantify splitting error. Check axis GLJ/GLL mapping and discontinuous pressure representation. No velocity overwrite/IBM shortcut. Determine whether native coupling can be implemented in .usr or needs a versioned private-core patch; document exact source locations.
5. **Z27: temporal consistency.** Composite BDF/EXT history, boundary lift, native restart, CFL based on actual composite field. Validate BDF1 start and BDF2, timestep refinement and pressure impulse; preserve gauge and closure.
6. **Z28: physical regression.** First accepted steps 1–3, then 20/100 steps, then longer matched trajectory after gates. Compare full composite u,p, wall slip, traction, drag, near-shell div, global flux vs same-method monolithic reference and BF at matched physics; separate discrete differences from algebraic errors.
7. **Z29: performance gate.** Same P8/h/dt/mesh/32 ranks/hardware/output, walltime per accepted step and CPU-h, memory. Speedup without loss of physical accuracy. Compare to U20 and later NekIBM. Measure scaling; no speedup claim without real timing.
8. **Z30 and Stage15 closure: requested 12 P + h/HN/dt/rank.** High-P matrix-free/sparse patch and scalable Schur, verified generation and actual solve through P24. Cross-rank accepted checkpoint restart. Full nonlinear hp/time convergence and BF error, not just manufactured residuals. If native core requires later Stage16 development, record stage boundary explicitly; never mark completion based solely on numbering.

Proposed sequence can be revised by actual findings. No research step claimed complete before implementation/test. High-cost HPC jobs only after evidence. User has requested continuing research in batches; do as much real implementation and testing as feasible before reporting, no background promises.

### 7.2 Performance target arithmetic

At dt=2e−5 and 40000 steps:
| Speedup vs 20.33 s/step | Predicted total |
|---:|---:|
| 2× | 112.9 h |
| 5× | 45.2 h |
| 10× | 22.6 h |
| 20× | 11.3 h |
| 50× | 4.52 h |
| 100× | 2.26 h |
| 113× | ~2 h |

These are estimates. Amdahl's law: even removing monitor completely cannot yield 100× if other solver work dominates. Determine measured timing. Need not set rigid 2-hour threshold before matched baseline; require meaningful efficiency and accuracy comparison. P24 likely costs more than P8, target efficiency relative to same P/h/dt.

### 7.3 Final validation requirements

- Same mesh and reference condition for p-sweep: P3,5,6,8,10,12,14,16,18,20,22,24. HN and quadrature convergence at high P; separate h-sweep and dt-sweep. Do not hardcode requested list into core numerical dimension logic; validation matrix may enumerate.
- Particle surface normal/tangent RMS, L2, sampled max, signed/absolute leakage, theta distribution; pressure/traction reference L2 and pressure gauge, Cd pressure/viscous/total from composite and Lamb.
- A–Z raw axial velocity, near-field profiles and L2 vs BF, global field relative L2, near-shell/global divergence, inlet/outlet mass flux, stability and temporal error.
- Identical force normalization, pressure units, axisymmetric 2πr factor where dimensional physical integral needed; no reference coefficients fed into actual solve.
- Restart equivalence same basis, different MPI ranks, complete accepted histories and lift, robust transaction/commit marker; positive and negative tests. Compare with uninterrupted run.
- Resource scaling peak RSS, per-rank replicated data, assembly setup, accepted timestep cost. P24 support requires actual high-P analytical patch and coupled solver, not just exterior blocks.
- Only then final 40000-step FULL run at baseline dt (or validated schedule reaching 0.8s) and comparable BF/NekIBM efficiency. No global nonlinear convergence or production native release yet.

## 8. HPC context and operational instructions

User environment: UF HiPerGator, previously login9, venv `plot`, GNU Fortran 14.2.0/OpenMPI 5.0.10. Separate research jobs from active FULL run. Commands below are historical verified paths/config; test existence each new session.

```bash
export ROOT=/blue/bala1s/jungyun.kim/Nek5000_physalis_2d
export CASE="$ROOT/run/2d-pnpn2-stage1-Temporal_constraint_preservation"
module load gcc/14.2.0
module load openmpi/5.0.10
which mpifort
mpifort --version
# previously /apps/mpi/gcc/14.2.0/openmpi/5.0.10/bin/mpifort
export GSLIB_LIB="$ROOT/3rd_party/gslib/lib/libgs.a"
export MPIFC="$(command -v mpifort)"
nm -g "$GSLIB_LIB" | grep -E ' [TtWw] fgslib_gs_(setup|op|op_fields|free)_$'
```
Other library found `$ROOT/3rd_party/gslib/gslib_v1.0.9/src/libgs.a`. Verify symbols, compiler compatibility and SHA; do not overwrite active library. Module load inside SLURM script, not only on login node. Prior `submit_z14_hpg.slurm` restored modules and Python environment; 1/2/4 MPI replay succeeded. `srun --mpi=${HPC_PMIX}` if defined, otherwise inspect `srun --mpi=list` and official HPG docs before selecting supported PMIx. Thread counts OMP/OPENBLAS/MKL=1 for baseline. Record node model, MPI versions, library hash, flags, allocation; use separate build directory.

Old Z14 frozen paths (not for new basis):
```bash
export FIX="$CASE/Stage14Q_MPI_trajectory_gate"
export MON="$CASE/Stage15ST/exact_monitor.bin"
export SEED="$CASE/Stage15Z14_parallel_driver/ramp.refined.step1.rank0.bin"
```
Seed SHA256 `b0d2d47c49db81e9a0a98b7f047155cff47ee5fc68eaa8d630ba94e541ddd539`. It is unaccepted seed, not restart. All five old frozen inputs verified on HPC. New generators use original Stage13 archive instead of these five files.

Use `squeue`/`sacct` for actual job state, capture job stdout/stderr, `build.log`, inputs/manifest, run settings, timing CSV, numerical gates, postprocessing and checkpoint metadata. Archive logs even on ordinary failure; keep large generated files on HPC for exact same-basis replay. Hard kill/OOM may prevent trap/automatic collection; use manual archive after reviewing. Never submit a FULL sweep merely because dimension input accepted. User requests practical run scripts and postprocess/compression scripts when HPC needed.

Z22 optional exterior-only HPC reproduction (already tested locally; no need to resubmit now):
```bash
sbatch hpc/submit_z22_exterior.slurm 24 1 "$PWD/z22_p24_export"
```
Z22 experimental physical SLURM `hpc/submit_z22_hpg.slurm` not actually run; inspect README and arguments. Memory preflight estimates not actual resource measurements. Avoid arbitrary placeholders when providing user commands; obtain real paths.

## 9. 자료 인덱스 / 다음 채팅에 제공할 파일

### 9.1 최소 필수 세트 (성능 및 native 연구)

| 우선순위 | 파일 | 목적 |
|---:|---|---|
| 1 | 이 Markdown | 전체 handoff |
| 2 | `Stage15Z22_time_and_accuracy.zip` | 최신 소스, tests, historical metadata; 252 entries |
| 3 | `P8_INTERIM_ANALYSIS_54440861_20261206_160500.tar(1).gz` + `.sha256` | 실제 Stage15U source/SLURM/log/performance baseline |
| 4 | U20 branch source archive 및 실제 P8 job logs (아직 미확보) | native solver source와 matched benchmark |
| 5 | `Stage13X_Y_research_verified(1).zip` | original analytical dependencies, regenerate fixture |
| 6 | `Stage14Q_research_verified(4).zip` | historical frozen solver and trajectory gate provenance |
| 7 | `z14_replay_20261206_135813.tar.gz` + checksum | actual MPI/GSLIB replay |
| 8 | 최신 Stage15U accepted checkpoint triple + logs (HPC에 보존, 대형) | profiling/restart; 필요할 때 별도 수집 |

U20 source:
https://github.com/jungyun-kim-uf/NekPhysalis/tree/2d-pnpn2-baseline/verification/U20_spectral_convergence
Prior access failed; obtain exact commit and archive from user's existing repo. `git archive --format=tar.gz --output=NekPhysalis_U20_source.tar.gz 2d-pnpn2-baseline`; submodule/ignored generated files and uncommitted private-core modifications are NOT included automatically. Also record `git rev-parse 2d-pnpn2-baseline`, `git status --short`, submodule commits and actual build inputs; capture necessary diffs without exposing unrelated secrets. Include .usr/.par/SIZE/.rea/.re2 or generator, mesh, solver source, submission script, timing output. Preserve exact used commit if branch moved.

### 9.2 SHA256 (recomputed for existing container archives during handoff)

| Archive | SHA256 |
|---|---|
| Stage15Z22_time_and_accuracy.zip | a6153d0e48072dc3546fa2004c04786ffa1a9397147f909dda4475ad47118af6 |
| Stage15Z21_closure_audit.zip | 2c3bd6348e6c96276cd12b769593ed3703fb4c7c4bc7d41437493b603f8557de |
| Stage13X_Y_research_verified(1).zip | e169d54eae2cfd4c9ac1c4b7058c6a8d88d19ffe93706525d0fe6f43880ceebb |
| Stage14Q_research_verified(4).zip | 62263f4ba034bd9468c7fa4f3cb0610819d6d38eb77bdfafada887660a1dd2c2 |
| P8_INTERIM_ANALYSIS_54440861_20261206_160500.tar(1).gz | 81c9ecdcba74feb17a722e87dfe75940a2f873c703b147aff0932b11402c2f1f |
| z14_replay_20261206_135813.tar.gz | 798fe2783c41ee218b482f2367e847558727709d4131d763e292bdf38594ccb6 |

Filenames may differ in downloads (suffix `(1)`, `(4)`); use SHA rather than filename alone. Hash checks integrity of known artifact, not a digital signature or validation of physics.

### 9.3 Historical source archives

- `Stage15X_spatial_verified(1).zip` — 28 entries; `Stage15X_spatial/README.md`.
- `Stage15Y_patch_verified(1).zip` — 33 entries; `Stage15Y_patch/README.md`.
- `Stage15Z10_compact_assembly_verified(1).zip` — 42 entries; `Stage15Z10/README.md`.
- `Stage15Z11_owner_rank_residual_verified(1).zip` — 46 entries; `Stage15Z11/README.md`.
- `Stage15Z12_method_audit.zip` — 7 entries; `Stage15Z12_method_audit/README.md`.
- `Stage15Z13_parallel_verification.zip` — 75 entries; `Stage15Z13_parallel_verification/README.md`.
- `Stage15Z14_parallel_driver.zip` — 98 entries; `Stage15Z14_parallel_driver/README.md`.
- `Stage15Z15_parametric_exterior.zip` — 62 entries; `Stage15Z15_parametric_exterior/README.md`.
- `Stage15Z16_patch_integration.zip` — 51 entries; `Stage15Z16_patch_integration/README.md`.
- `Stage15Z17_coupled_schur.zip` — 69 entries; `Stage15Z17_coupled_schur/README.md`.
- `Stage15Z18_Z20_physical.zip` — 133 entries; `Stage15Z18_Z20_physical/README.md`.
- `Stage15Z1_global_verified(1).zip` — 22 entries; `Stage15Z_global_action/README.md`.
- `Stage15Z21_closure_audit.zip` — 208 entries; `Stage15Z21_closure_audit/README.md`.
- `Stage15Z22_time_and_accuracy.zip` — 252 entries; `Stage15Z22_time_and_accuracy/README.md`.
- `Stage15Z2_block_verified(1).zip` — 18 entries; `Stage15Z2_block_solver/README.md`.
- `Stage15Z3_precision_verified(1).zip` — 29 entries; `Stage15Z3_precision/README.md`.
- `Stage15Z4_physical_verified(1).zip` — 30 entries; `Stage15Z4_physical/README.md`.
- `Stage15Z5_continuation_verified(1).zip` — 41 entries; `Stage15Z5_continuation/README.md`.
- `Stage15Z6_P8_ramp_states(2).zip` — 4 entries; saved state data; not an accepted restart.
- `Stage15Z6_P8_ramp_verified(2).zip` — 44 entries; `Stage15Z6/README.md`.
- `Stage15Z7_pressure_verified(2).zip` — 30 entries; `Stage15Z7_precision/README.md`.
- `Stage15Z9_precision_assembly_verified(1).zip` — 38 entries; `Stage15Z9/README.md`.
- `Stage15Z_pre_B32_verified(1).zip` — 31 entries; `Stage15Z_coupled/README.md`.

Key latest source pointers:
- Z22 root `README.md`, `README_Z21.md`, `results_z22.json`, `integration_Z22.diff`, `basis_report.json`, `full24_compact_export.json`, `logs/z22_time_driver.log`, `logs/z22_p6_transformed_seed.log`.
- Z21 `results_z21.json`, `cancellation.json`, `src/compensated_fp64.f90`, `src/time_coefficients.f90`, `logs/z21_full3_physical.log`, `logs/z21_hp.log`, `preflight.py`, `mesh_geometry.py`, `hp_patch.py`, `apply_hp_source.py`, `topology_stream.py`.
- Z18–20 `generate_patch.py`, `fixture.py`, `checkpoint.py`, `hpc/run_physical.py`, `hpc/postprocess.py`, `logs/z20_full6_physical.log`, `logs/z20_restart_test.log`.
- Z17 `schur.py`, `export_preconditioner.py`, `pre_blocks.py`, `src/test_coupled_pre.f90` (inspect archive exact path), coupled logs.
- Z16 `integrate.py`, `validate_component.py`, `full_action.py`, `src/test_coupled.f90`.
- Z14 `hpc/run_gate.sh`, `hpc/frozen_replay.py`, `hpc/run_abi_checks.sh`, `src/solver_ramp.f90`, `src/rank_direct.f90`.
- Original nested source `radial_modes.py`, `layer_mixed.py`, `slope_candidate.py`, `interface_Y.py`, `patch_port.py`, `patch_mass.py`, `local_pressure_extended.py`; recover exact versions from provenance.
- Stage15U snapshot `src/solver_session.f90`, `src/full_p8.f90`, `src/stage14_fgmres.f90`, `src/stage14o_pre.f90`, `src/stage14p_coarse.f90`, `src/stage14q_history.f90`, `src/stage15_monitor.f90`, `src/stage14_tensor_gs.f90`, `build_mpi.sh`, `full_p8.slurm`, `audit_mpi_gate.py`.

Earlier package README names and individual actual run logs are primary sources for each stage. Reproduction scripts in many archives were syntax-checked and individual tests executed, not necessarily rerun end-to-end after packaging. Treat source modification, local compile, manufactured action, actual PDE solve, actual MPI and accepted production as distinct levels.

## 10. 공식 참고 자료 및 research discipline

Use official NekDoc, public Nek5000 source and Nek5000 Users group; private U20 modifications require user's exact source. These links are reference entry points from previous research, not proof of equivalence of new solver. For new source-dependent claims reopen exact source and cite version/line.

- NekDoc Theory: https://nek5000.github.io/NekDoc/theory.html
- Case files/SIZE: https://nek5000.github.io/NekDoc/problem_setup/case_files.html
- Parameter appendix: https://nek5000.github.io/NekDoc/appendix.html
- FAQ: https://nek5000.github.io/NekDoc/faq.html
- Nek5000 core: https://github.com/Nek5000/Nek5000/tree/master/core
- Time integration: https://github.com/Nek5000/Nek5000/blob/master/core/drive2.f ; https://github.com/Nek5000/Nek5000/blob/master/core/navier1.f
- PN−PN−2 candidate source: https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f
- Krylov: https://github.com/Nek5000/Nek5000/blob/master/core/gmres.f
- Gather-scatter: https://github.com/Nek5000/Nek5000/blob/master/core/dssum.f ; https://github.com/Nek5000/gslib/blob/master/src/gs.c
- Nek5000 Users: https://groups.google.com/g/nek5000 ; historical GS discussion https://groups.google.com/g/nek5000/c/6158dVe7x5A ; preconditioning thread https://groups.google.com/g/nek5000/c/tE6scMiM5E4/m/x-WOjmCzAwAJ
- HPG OpenMPI: https://docs.rc.ufl.edu/software/apps/openmpi/

No undocumented .rea/.par parameter additions. Use official parameter list and appropriate .usr hooks or documented core patches. Check current version and private fork. Always explain scope, tests, negative results, assumptions and blockers. Source files and results should be downloadable with checksums, run/collection instructions, clear production restrictions.

## 11. Stage15 closure checklist at handoff

| Requirement | Status |
|---|---|
| Original Lamb/actual-field extraction/cage/enrichment retained | Research implementation |
| B32 physical p-convergence | P6/8/10 benchmark evidence |
| Actual MPI/GSLIB residual replay | Z14 1/2/4 PASS |
| Exterior P3–P24 kernel/topology/compact blocks | PASS tested |
| Uniform h-dependent geometry/element test | PASS tested; complete h solver limited |
| Full fixture P3/P4/P5/P6/P8 | initialization PASS, physical limited |
| BDF1/variable BDF2/EXT2 time audit | Z22 manufactured PASS |
| Strict new physical acceptance | FAIL / 0 accepted |
| High-P full analytical patch / scalable Schur P10–P24 | OPEN |
| Accepted MPI restart across ranks | OPEN |
| Actual global nonlinear hp/time convergence | OPEN |
| Matched BF velocity/pressure/traction/drag | OPEN |
| Actual solver timing profile and matched U20 comparison | OPEN |
| Native Nek5000 coupling with same math | OPEN |
| NekIBM efficiency/accuracy and production FULL | OPEN |

**Stage15 not closed.** Stage15U establishes a limited actual MPI trajectory; Z22 establishes components. Neither is final production. The key new discovery is Stage15U's nested solver cost. This justifies shifting priorities toward performance/native architecture while preserving physical formulation, not abandoning earlier research.

## 12. 다음 채팅에 바로 붙여넣을 요청문

> 이 문서는 NEKPHYSALIS Stage15Z22까지의 연구 인수인계서다. 첨부한 최신 Z22 source, Stage15U interim archive, Stage13 original source 및 가능하면 U20 native branch source를 직접 열어 확인하라. 우리는 Original Physalis + SEM을 유지하며 정확하고 빠른 NEKPHYSALIS를 만들어 NekIBM을 대체하려 한다. P3,5,6,8,10,12,14,16,18,20,22,24 및 독립적인 h/HN/dt/MPI를 지원해야 한다. Stage15U는 Step891까지 실제 trajectory가 있지만 약 20.33 s/step으로 매우 느리다. Stage15Z22는 accepted physical step이 0개라 FULL run 불가다. 먼저 Stage15Z23: 실제 Stage15U function-level profiling 및 짧은 matched restart benchmark를 구현하고 U20의 native PN−PN−2 구조를 대조하라. 기존 physical formulation, acceptance, live extraction, cage, enrichment, composite history를 보존한다. 인위적 wall overwrite나 forcing으로 대체하지 말고 기존 basis와 checkpoint를 혼용하지 마라. 실제 소스와 tests를 작성하고 실행 가능한 범위에서 수행하라. HPC가 필요하면 정확한 실행/후처리/압축 코드와 어떤 결과를 보내야 하는지 제공하라. 미검증 결과나 예상 speedup을 실제 성과로 보고하지 마라. Stage15 종료 여부는 closure gates를 기반으로 판단하라. /X10THINK /KILLCRITIC /IQ200

---

### 작성 범위 및 한계

이 인수인계서는 기존 대화의 연구 이력과 실제 보존된 Stage13/14/15 archive README, Z21/Z22 결과 JSON, Stage15U 원본 interim tar 및 Z14 replay tar를 대조해 작성했다. 모든 과거 substage source와 모든 binary를 다시 실행하거나 검증한 것은 아니다. 이전 연구의 보고 수치는 해당 archive/log 또는 과거 기록으로 구분하며, U20 private source와 최신 HPC job 상태는 미확보이다. 이번 문서 작성 자체는 새 solver 구현이나 새 CFD/MPI 실행이 아니다. 다음 연구 우선순위는 마지막 대화에서 제안된 방향을 정리한 것으로, 실제 profile과 matched comparison 결과로 수정할 수 있다.
