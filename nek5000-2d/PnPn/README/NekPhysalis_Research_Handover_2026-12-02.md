# NekPhysalis 연구 인수인계 — 2026-12-02 (최신: Stage9M PNPN)

> **다음 채팅에서는 이 문서의 최신 섹션을 먼저 읽어라.** 이 문서는 지금까지 대화의 연구 목표, 중요한 실제 결과, 실패 원인, 소스 경로, 설계 변경, HPC 실행 절차 및 현재 코드의 검증 한계를 보존하는 기술 기록이다. 원문 채팅 전체를 자동 export한 transcript는 아니다. 과거 대화에서 이미 정리한 기술 인수인계 문서 전체를 맨 뒤 historical appendix에 원문으로 보존한다. 그 appendix의 실행 우선순위 및 자원 정책은 최신 섹션에 의해 대체된다.

## 0. 가장 중요한 최신 결정 (이전 연구 방향보다 우선함)

- 목표: NekIBM을 대체할 NekPhysalis. Original Physalis의 analytical near-field Lamb solution, spherical-harmonic scalar-product coefficient extraction, 실제 numerical field에서 계수 계산, analytical cage로 feedback, Lamb coefficient에 의한 hydrodynamic force를 유지한다. SEM의 고차 정확도와 결합해 실제 raw velocity, pressure, shear, Cd, cost를 개선해야 한다.
- **독립적으로 numerical no-slip을 강제하는 exact-trace space/projector를 주 연구 formulation에 적용하지 않는다.** 9K/9L은 별도의 constrained SEM 연구 비교 branch이며, 기존 Physalis의 성과로 포장하지 않는다.
- 이유: 9K의 F=z²+r²−1를 포함한 polynomial space는 Lamb coefficients와 무관하게 구면 velocity=0을 보장한다. NekIBM에도 원칙적으로 같은 trace constraint를 결합할 수 있다. 실제 modified NekIBM 비교 실험은 미수행이므로 어느 쪽이 우수하다고 단정하지 않는다.
- 9K V3에서 full-time actual raw SEM no-slip은 10^-16 수준이었지만 pressure mismatch, strong divergence, Cd가 악화되었다. 따라서 이 결과만으로 NekPhysalis가 성공한 것은 아니다.
- Original Physalis는 analytical near-field solution에서 정확한 no-slip을 만족한다. background SEM polynomial이 유한 p에서 machine precision no-slip이어야 한다는 것은 사용자가 추가한 더 엄격한 목표이며 original Physalis 자체의 필수 조건은 아니다. **우리의 목표는 analytical coupling을 통해 raw numerical no-slip 오차가 자연스럽게 감소하는 것**이며 별도 constraint 또는 postprocessing overwrite는 금지.
- Uniform Cartesian element grid(SEM 내부 GLL/GLJ는 비균일)를 반드시 유지한다. 앞으로 moving/dense particle로 확장하려면 particle-local mesh refinement를 해결책으로 채택하지 않는다. 현재는 stationary axisymmetric sphere에만 집중한다. Global uniform h-refinement는 나중의 독립적인 convergence test로 가치가 있으나 우선 개발 방향이 아니다.
- **p-convergence는 Cd가 아니라 실제 raw velocity**로 판정한다. 공통 물리 좌표에서 native SEM polynomial을 평가하고 실제 fluid domain(입자 내부 fictitious domain 제외)에서 BF velocity reference 대비 오차를 비교한다. Cd는 매우 중요한 별도 physical validation이며 trash가 아니다. pressure drag/viscous drag/total drag 모두 BF와 비교한다. No-slip 강제에 의한 machine zero는 p-convergence 근거가 아니다.
- 최신主 연구 코드: `NekPhysalis_stage9M_original_pnpn.py`. 9F P8_GRAD_FULL 기반 PNPN P8/P8, 기존 HN3, q/a=1.14, QE16, GRAD_MOD. **9K/9L에서 파생하지 않는다.**
- Stage9M은 실제 생성/소스 검사까지 완료한 **experimental generator**이다. 실제 HPC MPI compile/link, PLAN4 runtime stability 및 physical improvement는 미검증. 첫 실제 결과 archive는 아직 없다. 기존 성공 code처럼 단정하지 말 것.
- 현재 9L HPC 결과는 아직 제공되지 않았다. 이미 돌아갔다면 결과 보존/분석 가능하나 main branch가 아니다. 9K V3 이후 exact-trace 반복 변경을 다시 주요 계획으로 삼지 말 것.
- 사용자는 반복적인 파라미터 sweep/작은 진단 runs로 시간을 낭비하지 말 것을 강조. 서로 다른 원인에 대한 근거 있는 여러 후보가 있으면 기본 16-core로 동시에 제출하는 방식 선호. 무작정 case 수 늘리지 말 것.

## 1. 최신 고정 물리 및 수치 설정

HPC 작업 위치:
`/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation`

- Fixed stationary axisymmetric sphere, radius a=0.005 m, rho=1, mu=nu=1e-4, U_inf=1, Re=100(직경 기준).
- Uniform background mesh 160x40=6400 affine elements; near-sphere h=a. 기존 two cut elements E72 [-a,0]x[0,a], E73 [0,a]x[0,a]; extraction surface intersects 6 elements. No moving sphere, no offset study, no local refinement.
- Baseline PNPN−2, IFAXIS=T, IFSTRS=F, BDF2; P6=7x7 velocity, pressure P4=5x5; P8=9x9 velocity, pressure P6=7x7; axis GLL axial and GLJ(alpha=0,beta=1) radial.
- dt=2e-5, full physical time 0.8 s, 40000 steps; P12 baseline used dt=5e-6, 160000 steps, matched physical coefficient relaxation beta=0.0025094300663188952. P6/P8 beta=.01.
- Baseline mode1008 = Uout-S1 / Pin-S1, HN3, q/a=1.14, QE16 active extraction, QE8/16/32/64 independent checks, alpha=1.5/dt for BDF2 steps beyond startup.
- `n_phys_iter=1`, `n_phys_inner=0`, `phys_replay_enabled=0`: single-pass staggered dynamic Lamb coupling, not fully converged same-time fixed-point iteration.
- Active coefficients `/s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8` (committed and raw), NOT legacy `/phys_lamb/` when evaluating active convergence.
- Original A03, N13, D72, 8I, 9F and all previous directories immutable. New directories only; SHA256 manifest checks. No restart/frozen checkpoint as a new cold start.
- Resource rules latest: full P6 8 ccmt; P8 default16; P10/P12 default32; P16 default64. ≤1000-step P6/P8 8 ccmt; P10/P12/P16 default16. Exception 9G explicitly default8. User's latest parallel candidate request: new P8 cases all default16. No explicit account/QoS/partition on default jobs. Never `--partition=ccmt`. If ccmt requested, use account/QoS only, consistent with previous instructions. `env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch set.slurm`.
- Thread vars `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`.

## 2. Validation and scientific reporting principles

1. Actual native numerical velocity on true sphere, not analytical Lamb evaluation or fictitious target interpolation.
2. Raw velocity p-convergence on same physical coordinates, independently against BF reference when available. Successive differences decreasing are positive evidence, not proof of absolute-error monotonicity or exponential convergence. P-order changes native cage topology and pressure space; distinct dt may confound strict p-convergence.
3. Physical axisymmetric divergence `∂z uz + ∂r ur + ur/r`; on axis use `∂z uz + 2∂r ur`. Legacy `physalis_update_divergence_norm` applies bm2 weighting again after `opdiv`/`multd` already mass-weights the divergence. Do not interpret legacy scalar as pointwise physical divergence. Report physical strong divergence separately.
4. Gauge-free pressure comparison, wall shear and normal traction, independently integrated raw stress vs Lamb drag, matched physical time BF comparison.
5. Original Physalis analytical no-slip is exact; numerical trace can differ. No postsolve overwrite of vx/vy/pr to improve diagnostics. Analytical cage targets are part of solve, not numerical postprocessing.
6. Prior research gates: Un and Ut RMS each ≤1e-4 m/s, sample maxima ≤1e-3; CFL ≤.5 for acceptance, >1 termination guard, full-time steady gate, finite coefficients. These are project criteria, not official Nek tolerances. A candidate may have small slip yet inaccurate physics.
7. Never claim code generated/tested or CFD executed without actual tool result. Distinguish local algebra, syntax, object compile, MPI link, real nonlinear run, and BF validation. No promise to work in background.
8. User wants direct runnable Python/Fortran generators plus HPC commands, actual analysis of uploaded archives, careful root-cause investigation, and explicit limitations. Respond in Korean. `/X10THINK /KILLCRITIC /IQ200` means rigor rather than superficial optimism.

## 3. Earlier original Physalis and enrichment branches (historical context)

The full previous technical handover `NekPhysalis_Research_Handover_2026-12-01(1).md` is included verbatim at the end. It covers A03/N13, early Physalis cage and polynomial convergence tests, Stage2C-7C-R enriched solver, failed pressure/projection etc. Its old next-step directions are obsolete.

D72 enriched algebraic manufactured solution/pressure recovery branches were useful for operator experiments but not validated physical production CFD. Do not confuse those with original Physalis method. Earlier enlargement C2 mode1064 extended cage maximum r/a=1.19238 beyond extraction radius 1.14; C3 mode1078 diverged. Do not repeat blind cage expansion. N13 is frozen original mode1008 full t=.8, 40000 steps.

## 4. Stage8A–8I: original formulation audit and live quadrature

Relevant files:
- `NekPhysalis_stage8A_method_audit.py`, `NEKPHYSALIS_STAGE8A_METHOD_RESULTS.tar.gz`
- `NekPhysalis_stage8B_BF_wall_audit_v3.py`, `NEKPHYSALIS_STAGE8B_BF_V3_RESULTS.tar.gz`, `NEKPHYSALIS_STAGE8B_GEOMETRY_RESULTS.tar.gz`
- `NekPhysalis_stage8C_harmonic_audit.py`, `stage8C_harmonic_results`
- `NekPhysalis_stage8D_extraction_audit.py`, `NEKPHYSALIS_STAGE8D_EXTRACTION_RESULTS.tar.gz`
- `NekPhysalis_stage8E_radius_audit.py`, `stage8E_radius_results`
- `NekPhysalis_stage8F_native_quadrature_v2.py`, `NEKPHYSALIS_STAGE8F_QUADRATURE_V2_RESULTS.tar.gz`
- `NekPhysalis_stage8G_live_quadrature.py`, `NEKPHYSALIS_STAGE8G_LIVE_RESULTS.tar.gz`
- `NekPhysalis_stage8H_coupled_quadrature_v3.py`, `NEKPHYSALIS_STAGE8H_1000_V3_RESULTS.tar.gz` and other 8H variants
- `NekPhysalis_stage8I_full_quadrature_16_v2.py`, `NEKPHYSALIS_STAGE8I_FULL_16_V2_RESULTS.tar.gz`

8I archive root `ORIGINAL_PHYSALIS_8I_FULL_16_V2`, cases Q48 and QE8, both actual full t=.8. Previous conversation inspected actual archive 120306134 bytes, 871 members. Key audit `qh_audit.json`, SHA 4341ebcfd6ada12c1ffef0a3ed6b537f289d95323182668817957d2e85ea1d59. Q48 reproduces N13 exactly. Both full-run PASS but ready_for_production=false.

| 8I final | Q48 | QE8 |
|---|---:|---:|
| Un RMS | .0032138158574 | .00326423428796 |
| Ut RMS | .09887448766268 | .09967532072115 |
| Un max | .01194603 | .01241219 |
| Ut max | .20400846 | .20606164 |
| analytical Lamb max | 4.28e-17 | 8.55e-17 |
| Cd pressure | .537119741977 | .545188584965 |
| Cd viscous | .546317500132 | .548108085781 |
| Cd total | 1.083437242109 | 1.093296670746 |
| strong wall divergence | 41.37 | 41.62 |
| gauge-free SEM−Lamb p RMS | .136177 | .138810 |

Cage velocity residual ~2.31e-9 / 2.20e-8; old pressure residual .25414/.25373 is diagnostic, not exact p constraint. Tail1000 Cd changes ~5.3e-7; max CFL .1595. Final PCORR change in wall RMS ~1e-8, large startup (QE8 step1 before .002486/.013690 after .27614/.34365).

QE8 final coefficients [[-346.82402295083017,523.9705383522437],[521.8392785764798,-135.2109140057381],[-204.34097835149345,22.035490694751836]]. Q48 [[-337.64791611052760,518.23726360829824],[511.77229231570021,-133.14842655743098],[-198.51935233954282,21.329344100546383]].

Independent XUP binary field read: `set0.f00004` FP64, 7x7, 6400 E. Output both directions GLL, convert radial to native GLJ on axis elements. Actual native uz/ur matches saved wall evaluation at ~1.6–1.75e-15; inside velocity max ~5.74e-16. Pure rigid-interior zero + all exterior analytical Lamb model P6 yields Un .0026052, Ut .0992618 close to actual .0032642/.0996753; P8/P12/P16/P24 pure model Ut .03389/.02883/.02672/.02281. Thus simple rigid inside discontinuity dominates large initial wall slip and p increase alone slow/nonmonotonic.

## 5. Stage9A–9E: analytical ghost target design, P-order and startup

### 9A: `NekPhysalis_stage9A_noslip_cage_transfer.py`, `NEKPHYSALIS_STAGE9A_NOSLIP_RESULTS.tar.gz`
Lamb-dependent interior ghost transfer on two-element union, support .5<=s/a<1-1e-12, radial component zero on axis. Linear Gλ map minimizes ||W^1/2(C_I g+C_E u_L)||²+λ²||g||². Changes existing target arrays only, not actual vx/vy/pr. Call `sn_apply_ghost` immediately before `physalis_update_velocity_cage_residual` in `s35bd_direct_exterior_velocity_cage`. No new independent raw velocity constraint. At 1000 steps t=.02:
| case | Un RMS | Ut RMS | Cd | div RMS |
|---|---:|---:|---:|---:|
| Control | .001429168 | .05026256 | .605585 | 20.65 |
| L2 λ=.01 | .00236681 | .00431732 | .606198 | 37.45 |
| L3 λ=.001 | .002734948 | .00399482 | .604077 | 28.09 |
| L4 λ=.0001 | .003171034 | .00408865 | .624078 | 43.35 |
Ut reduced, Un worsened. Not success.

### 9B: `NekPhysalis_stage9B_gradient_cage_transfer.py`, `NEKPHYSALIS_STAGE9B_GRADIENT_RESULTS.tar.gz`
Add analytical radial derivative mismatch term η²||D_Ig+D_Eu_L-d_L||²; d_L=a∂s u_L. λ=.001, η WEAK=.003, MOD=.01. t=.02:
| case | Un RMS | Ut RMS | pressure mismatch | div RMS | Cd |
|---|---:|---:|---:|---:|---:|
| Control | .001429168 | .05026256 | .05544 | 20.65 | .605585 |
| GRAD_WEAK | .00176009 | .002708372 | .080812 | 14.5112 | .606085 |
| GRAD_MOD | .00120599586 | .00234223535 | .051238 | 7.13908 | .608748 |
GRAD_MOD selected. Normal/tangent derivative errors 4.9988/21.2279, improvement vs control; final PCORR pointwise changes 1.685e-7/2.648e-7. Free exterior contribution dominates trace (.00122855/.00207772) vs ghost map (<4e-5). GRAD_MOD is a **Lamb-dependent target transfer**, not the later 9K separate exact-trace solver.

### 9C: `NekPhysalis_stage9C_targeted_cage_transfer_v2.py`, `NEKPHYSALIS_STAGE9C_CAGE_RESULTS.tar.gz`
Add cage at (z/a,R/a)=(±.5,1), s/a=1.11803, inside extraction 1.14. t=.02 CAGE2 Un .00196214524, Ut .00233913419, Cd .586016, p mismatch .055267, div8.43444. GRAD_MOD/control reproduce 9B. Reject enlargement. Analyzer bug overwritten weight `w` extraction vs wall fixed in v2, repaired audit `NekPhysalis_stage9C_repaired_audit.json`.

### 9D: `NekPhysalis_stage9D_p_order_transfer.py`, `NEKPHYSALIS_STAGE9D_PORDER_RESULTS.tar.gz`
100-step P6/P8/P12, dt2e-5, all 8 ccmt.
| P | Un RMS | Ut RMS | div RMS | p mismatch | max CFL |
|---|---:|---:|---:|---:|---:|
| 6 | .013567158 | .018603339 | 70.9374 | .050384 | .15949 |
| 8 | .001416196 | .004138927 | 14.2091 | .029470 | .45107 |
| 12 | .000332935 | .001692915 | 6.3023 | .024831 | 1.50929 |
P12 startup CFL gate fails. QE16/32 errors much smaller than QE8. Pure transfer frozen c model improves with P overall, not proof of actual p-convergence. P-order changes physical cage coordinates and pressure space. Do not use Cd monotonicity for convergence.

### 9E: `NekPhysalis_stage9E_startup_quadrature.py`, `NEKPHYSALIS_STAGE9E_STARTUP_RESULTS.tar.gz`
100 steps P8 dt2e-5 vs P12/P16 dt5e-6; unequal final t=.002 vs .0005. P8 max CFL .45107, P12 .37739, P16 .34148. P12 QE8 quadrature error .0005474 fails; QE16 .00002451 passes; P16 QE16 .00005272 passes. P12 QE16 at t=.0005 Un .0043590 Ut .011488, P16 .012634/.022963; not meaningful p-convergence since startup and order behavior. Use full matching physical time.

## 6. Stage9F — main unforced Physalis reference (actual full runs)

Generator `NekPhysalis_stage9F_full_physical_time_v2.py`. Archive `NEKPHYSALIS_STAGE9F_FULL_TIME_V2_RESULTS.tar.gz` (previously inspected 371394860 bytes, 5122 members). Root `ORIGINAL_PHYSALIS_9F_FULL_TIME_V2`. Cases `P6_GRAD_FULL`, `P8_GRAD_FULL`, `P12_GRAD_FULL`; all completed t=.8. Reopened actual `sf_audit.json` in current session. All full time/steady candidate pass, no-slip gates fail, physical_improvement_proven=false.

| P | MPI | dt | steps | Un RMS | Ut RMS | Max Un | Max Ut | div RMS | p mismatch | Cd_p | Cd_v | Cd_total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 8 ccmt | 2e-5 | 40000 | .002625527382 | .004216394603 | .007309164 | .012245162 | 16.16747 | .09856849 | .526513087 | .573220936 | 1.099734023 |
| 8 | 16 default | 2e-5 | 40000 | .001749154510 | .001843680881 | .005955473 | .006948117 | 6.781676 | .07717230 | .519776657 | .561586367 | 1.081363023 |
| 12 | 32 default | 5e-6 | 160000 | .000422093603 | .001237700757 | .001567932 | .003901212 | 5.755980 | .08890690 | .546634462 | .567808441 | 1.114442903 |

P6/P8/P12 CFL maxima .159493/.451067/.377383. Tail t=.78-.8 Cd ranges 3.899e-7/4.527e-7/2.628e-7. Exterior sample velocity relative change t=.6 to .8 ~2.49e-6/2.62e-6/2.68e-6. Signed mean Un .00034277779/6.707e-6/1.704729e-5. Native node ghost map errors <4.4e-14. Final PCORR pointwise changes ~2e-8/3e-8/3e-9. Final analytical model trace Un .000426608/.0001098075/.00005660155, Ut .000801254/.0003735425/.0002298133. Free exterior trace contribution Un .00256594/.00173984/.00042223, Ut .00430034/.00174301/.00119440. Thus actual free exterior velocity mismatch dominates at full time. Extraction replay <1.91e-15. QE16 final coeff relative vs QE64 6.33e-7/1.92e-6/1.15e-6; early P8/P12 milestones fail selected quadrature gate only.

P8 source case is frozen reference for 9M. Manifest SHA256 `d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512` (165 original input files all verified this turn), set.usr SHA `0fdf8ec1c974516a8bdad25441d9b52a3faca78194994fa2664d1dc83806cf2f`. P8 binary final SHA `adb0223cfe019e24cba8533c8a4aea99073540ec0f4d9d2c6de4ff523c50ecba` (previous report).

### Raw velocity convergence findings (reported previous analyses)
At t=.8 surface vector RMS P6≈4.967e-3, P8≈2.5414e-3, P12≈1.3077e-3, all normal/tangent/max errors decrease. On common 4634 coordinates −5≤z/a≤10, 0≤r/a≤5, s/a≥1.3, r-weighted:
| comparison | axial RMS | radial RMS | vector RMS |
|---|---:|---:|---:|
| P6−P8 | 1.4894e-3 | 6.1438e-4 | 1.6111e-3 |
| P8−P12 | 2.8851e-4 | 1.8260e-4 | 3.4144e-4 |
| P6−P12 | 1.4053e-3 | 5.2613e-4 | 1.5006e-3 |
P8−P12 successive difference ~4.72 times smaller; t=.4 nearly same. Earlier reported independent binary full-domain successive RMS P6−P8/P8−P12: entire fluid 8.414e-5/2.315e-5, near particle+wake 1.878e-3/6.040e-4, wake 2.888e-3/4.600e-4, 1≤s/a≤1.3 shell 1.538e-2/7.603e-3. P12 as temporary ref radial shell errors P6−P12 5.4942e-3, P8−P12 5.5624e-3 (nonmonotone). These are successive differences, **not independent absolute error or proven exponential convergence**. No independent BF volume velocity in available archives.

### BF reference
`NEKPHYSALIS_STAGE8B_BF_V3_RESULTS.tar.gz`, P24 body-fitted, t=.4 stored geometry Cd_p=.5119577047717532, Cd_v=.5766151366409902, Cd=1.0885728414127434. Ideal geometry variant .511959847699/.576592307549/1.0885521552487. Slight pole geometry error ≈5.3e-4a, not exact native traction certification. BF wall profile CSV `wall_01_stored_matchedN13.csv`, interpolate onto common 128 GL θ, pressure gauge removed. Actual 9F t=.4 P6/P8/P12 Cd 1.099600622/1.081190391/1.114265719, relative +1.013%/−.678%/+2.360%. Lamb p vs BF RMS .01250065/.01058654/.01198599; actual SEM p vs BF .09987675/.07672426/.09034359. Lamb shear vs BF .00409374/.00467854/.00404973; SEM shear .00630173/.00504243/.00411804. Audit `NekPhysalis_stage9F_matched_BF_review.json`. Do not use BF for tuning coefficients.
BF volume checkpoint reported HPC path:
`/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24/set0.f00004`
at t=.4. Check existence and extract raw velocity at matched coordinates via curved-element physical interpolation/findpts. Current BF archive does not contain volume binary; independent BF sampler is not completed. Do not claim absolute velocity accuracy or NekIBM superiority until BF velocity and NekIBM control data available.

## 7. Stage9G, 9H, 9H2 — why not keep tuning ghost targets or local exact trace

### 9G
`NekPhysalis_stage9G_exterior_trust_transfer.py`, `NEKPHYSALIS_STAGE9G_EXTERIOR_RESULTS.tar.gz`, root `ORIGINAL_PHYSALIS_9G_EXTERIOR_1000`. Two P8 cases default8 as explicit exception. Bounded exterior-aware correction from prior actual velocity, regularization λ=.001, derivative η=.01, strong-div ζ=.02, mean leakage, trust L2=.25 ramp25. Frozen step100 predicted improvement but live coupled solution worsened. t=.02:
control Un .00045812119, Ut .00198914182, p mismatch .037860, div6.2107, Cd .591956; TRUST Un .00574728984, Ut .00642174443, p mismatch .251348, div49.9197, Cd .468571. Correction replay 2.446e-16, CFL normal, trust saturation. Reject, no regularization sweep.

### 9H
`NekPhysalis_stage9H_compatible_patch.py`, `stage9H_compatible_patch_test/sh_audit.json`. Local independent solver, not CFD. Exact trace F=z²+r²−1, uz=F qz, ur=rF qr; shared continuity, axial symmetry regularity. P8 306 unique vector DOFs →156 exact trace+axis →58 weak-div free →25 strong-div free. Cage compatibility weak-div ~4.76e-16, all exterior residual .01336, outer faces+cage .01100, rigid core+cage .004546, all interior+cage .5921. Manufactured velocity 2.215e-12, pressure modal3.056e-6, momentum residual9.794e-16; actual local surrogate correction outer face max .4691, exterior RMS .11129. Not global solver. Already executed offline, user need not rerun.

### 9H2
`NekPhysalis_stage9H2_assembled_patch.py`, `stage9H2_full_patch_test_v2/sh2_audit.json` (actual offline). Patch E71–74 and E231–234, z/a[-2,2], r/a[0,2]; 1122 unique vector DOFs, 233 fixed. Conservative outer guard r/a≤1.14 outside cut elements not production mask. Binary→native match4.55e-15. Overintegrated surrogate H and full rectangular B vs physical-exterior Be. Trace-only exact but div21.3876 vs actual6.77494, max correction .443216, extraction change RMS .0250411; preserving full B exact trace with max change36.1799, div402.399, extraction change1.8506. Zero B incompatible with fixed outer flux; exterior Be condition ~9.225e10. Reject surrogate local correction; not proof of global impossibility. Initially considered conforming tensor-strip local h-refinement (160x40→164x42=6888, six cut elements), frozen Un improved, Ut slightly worsened; user rejected particle-local refinement to preserve uniform mesh and research significance. No production mesh-refinement code delivered.

## 8. Stage9I and 9J — radius and harmonic truncation

### 9I radius
`NekPhysalis_stage9I_uniform_radius.py`, `NEKPHYSALIS_STAGE9I_RADIUS_RESULTS.tar.gz`, root `ORIGINAL_PHYSALIS_9I_RADIUS_FULL`, `P8_Q112_FULL`. Same 9F P8 all other settings, q=1.12. Actual max cage r/a=1.09852265458728; gap/hmean 1.10=.01157 fails existing .15 criterion; 1.12=.16822; 1.14=.32486. Coefficient extraction condition n1..3 at 1.14:4.03,8.90,15.06; 1.12:4.73,10.79,18.08. Lower q has Stokes model validity potential but worsens conditioning. Local convective/pressure-gradient ratio of frozen Lamb field at 1.02/.07/.14 =.03232/.27484/.66937; not actual CFD residual or full error.
9I actual completed 40000 steps, final:
| metric | 9F q1.14 | 9I q1.12 |
|---|---:|---:|
| Un RMS | .00174915 | .00178119 |
| Ut RMS | .00184368 | .00185842 |
| Un max | .00595547 | .00613804 |
| Ut max | .00694812 | .00688146 |
| strong div | 6.78168 | 6.92348 |
| pressure mismatch | .077172 | .077088 |
| Cd_p | .519777 | .496588 |
| Cd_v | .561586 | .559812 |
| Cd | 1.081363 | 1.056400 |
CFL .451067, extraction replay1.43e-15, ghost map2.34e-14, steady gate true. At t=.4 Cd1.056234 vs BF1.088573 (−2.97%). Exterior velocity difference vs 9F at t=.8 3.28619e-4. Reject radius reduction; restore 1.14. No more radius tuning.

### 9J harmonic truncation
`NekPhysalis_stage9J_uniform_HN5.py`, `NEKPHYSALIS_STAGE9J_HN5_RESULTS.tar.gz`, `ORIGINAL_PHYSALIS_9J_HN5_FULL/P8_HN5_FULL`. Actual 9F frozen extraction field HN3→HN5 reduces matching RMS at t=.8 .0134602→.0084069 (37.5%); same extraction used for fit/evaluation, not independent. Frozen analytical transfer Un .000109808→.000109886, Ut .000373546→.000377605, ghostmax .73654→.73940; no improvement in transfer itself.
9J live actual 40000 steps:
| metric | HN3 | HN5 |
|---|---:|---:|
| Un RMS | .00174915 | .00168772 |
| Ut RMS | .00184368 | .00171267 |
| vector RMS | .00254140 | .00240450 |
| max Un | .00595547 | .00671401 |
| max Ut | .00694812 | .00674631 |
| strong div | 6.78168 | 7.21313 |
| p mismatch | .077172 | .079157 |
| total Cd | 1.081363 | 1.081738 |
Signed mean Un abs 6.71e-6→1.20e-4 (~17.9x worse leakage). max CFL .451068, replay1.91e-15, ghost map1.83e-14, steady. Limited velocity RMS improvement5.39%, fails no-slip and research screen. No HN6/7/8 sweep. Same-time coupling defect in actual 9F history raw−previous committed rel at t=.002/.02/.4/.8 .48003/.04945/1.976e-5/2.718e-5. Significant startup, small steady, not a proof of converged same-time replay. Preserve as later transient/particle-motion issue.

### Key structural finding from 9J
P8 two cut elements 153 unique nodes, 96 fixed interior, 23 fixed analytical cage, 34 free exterior. Actual `physalis_inject_cage_bc_bcdirvc` fixed mask_inside OR mask_cage. SVD least-squares of free exterior velocities with existing fixed targets: bounded exterior L2=.1/.25/1/10 gave Ut RMS .0002312/.0002252/.0002111/.0002068; truncated unbounded pseudoinverse Un 5.198e-5 Ut 1.907e-4 with largest nodal correction1458 m/s, unphysical. Exact-trace polynomial space (169 dims relaxed axis derivative regularity) cage only residual2.714e-15, cage+interior residual.2909. Strong evidence old hard interior targets incompatible with exact trace at P8; not proof original Physalis + SEM can never converge.

## 9. Stage9K — independent exact-trace constraint branch, preserve only as comparison

`NekPhysalis_stage9K_constrained_sem.py` V1, `..._v2.py`, `..._v3.py`. Root `ORIGINAL_PHYSALIS_9K_CONSTRAINED_FULL_V3`. Mathematical approach: remove interior hard velocity constraints, preserve analytical exterior cage, `u_h=u_L^lift+Zy`, uz=Fqz, ur=rFqr. Constrained Helmholtz `Z(ZᵀHZ)^−1Zᵀ`, mass inverse `Z(ZᵀMZ)^−1Zᵀ`, pressure Schur `BMc^-1Bᵀ`. Main 9K code changes `planx.f` PLAN3, `navier1.f` operator, `sk_affine`, `sk_helm`, `sk_project`; no postprocessing overwrite, but exact trace independent of Lamb. This is a legitimate constrained SEM method, not literal original Physalis, and not main goal now.
- V1 link failure `undefined reference to invers_` in sk_helm. Correct core math routine `invcol1(a,n)`. V2 link fixed.
- V2 actual archive `NEKPHYSALIS_STAGE9K_CONSTRAINED_V2_RESULTS.tar.gz`: TRACE first seven steps actual wall trace 1e-16 then step8 PCORR_BEFORE max2.8276e-4/1.2708e-4; TRACE_DIV pressure iterations7629/7759/8152, coefficient step3 ~1.798e6, step4 lift >3 m/s; PFREE startup `FATAL STAGE24: pressure-cage lift inactive` plus actual axisym PCG still zeroed pressure cage unconditionally. Important code failures, do not conceal.
- V3 corrected CG norm `zᵀMz`, factored basis mass projector, true residual checks, balanced local Schur preconditioner `C+(I-CS)B0(I-SC)` from real eight-element matrix; PFREE checks/masks consistent. V3 candidates TRACE, TRACE_PFREE, TRACE_DIV_PFREE. Local manufactured tests successful, real MPI results below.
- V3 archive `NEKPHYSALIS_STAGE9K_CONSTRAINED_V3_RESULTS.tar.gz` previous inspection ~178 MB,2381 members. Reopened actual `sk_audit.json` current turn.
| case | completed steps | Un RMS | Ut RMS | strong div | p mismatch | Cd_total | Schur cond |
|---|---:|---:|---:|---:|---:|---:|---:|
| TRACE | 40000 | 1.155e-16 | 2.088e-16 | 32.65160 | .557176 | .969423993 | 789.6935 |
| TRACE_PFREE | 40000 | 1.370e-16 | 2.200e-16 | 22.90873 | .636227 | 1.300658691 | 789.6935 |
| TRACE_DIV_PFREE | 2 recorded | — | — | — | — | — | 35281.76 |
TRACE/TRACE_PFREE max CFL .09557/.09674, pressure iter median4 max809; actual full no-slip machine precision. t=.4 Cd relative BF −10.96%/+19.46%, both physically worse than 9F −.68%. TRACE_DIV_PFREE raw max266216.94, committed2689.88 triggered guard step2. Pressure cage radius .8883–.9911a (all interior), velocity cage 1.0000–1.0985a. TRACE/PFREE actual Schur both 324x324 identical because pressure cage was inside already removed region, lift changes only interior affine values; Cd very sensitive. This is the key pressure-space problem in constrained branch, not proof PNPN−2 inaccurate generally.

## 10. Stage9L — constrained mixed pressure branch (not main branch, no HPC result)

`NekPhysalis_stage9L_mixed_pressure.py`, local generated `ORIGINAL_PHYSALIS_9L_MIXED_PRESSURE_FULL`, candidates `P8_TRACE_WDIV`, `P8_TRACE_PM2`, `P8_TRACE_WDIV_PM2`. Reopened actual `sk_preflight.json` current turn. Reconstructed production V3 Schur from native GLL/GLJ and GL/GJ operators and actual basis; max difference ~1.6e-14 for TRACE/TRACE_PFREE, ~2.71e-14 for TRACE_DIV_PFREE (earlier rounded report2.29e-14; use actual JSON). All non-cage interior pressure released size380 cond234138; all pressure size392 cond103575746. New candidates: WDIV enforce first four Legendre divergence moments, PM2 add six total degree≤2 interior pressure modes per cut element (12 total), both combined. Expected local conditions779.3565/801.4688/869.9122; homogeneous velocity dimensions112/116/112, pressure sizes324/336/336. These were offline spectrum/geometry calculations, not CFD. Runtime compare predicted and measured Schur matrices. Preserve if user has results; no need to run further as main branch due latest research decision.

## 11. Why PNPN (not a guaranteed solution)

PNPN−2 P8/P6 uses discontinuous pressure on separate native GL/GJ nodes; PNPN P8/P8 uses continuous pressure on same GLL/GLJ mesh. Potential benefits: pressure geometry consistency, direct pressure interpolation, no separate pressure mappr interpolation. However larger pressure space and different time splitting can introduce issues; PNPN is not automatically accurate/stable. 9F PNPN−2 had good Cd, so pressure problems in 9K are not evidence PNPN−2 itself is intrinsically bad. Only real comparative CFD can establish relative benefit.
`SIZE lx2=lx1` selects `ifsplit` PLAN4 in `core/drive2.f`, not PLAN3. Original private code had Physalis pre/post hooks only around PLAN3, and explicit PNPN−2 guards in `es_setup`, QE16 quadrature, `sn_apply_ghost`. Changing SIZE alone would skip dynamic coefficient updates and fail initialization. `PLAN4` computes pressure residual `crespsp`, pressure Helmholtz `hsolve`, then `cresvsp` velocity Helmholtz `ophinv`. Unlike PLAN3 it does not perform the same pressure velocity correction step. Native PNPN pressure GMRES `hmh_gmres` in `core/gmres.f`, `ax` applies `pmask` to assembled operator; actual private 9F code used PCG for IFAXIS AND NOT IFSPLIT. New generator uses existing `.par` GMRES `semg_xxt`, no undocumented keys. Actual `stage31_control_check` previously required PCG P042=1; now validates GMRES=0 in PNPN.

## 12. Stage9M — latest code and execution

`NekPhysalis_stage9M_original_pnpn.py` (source appended after this section and separate file). Three P8/P8 PNPN cases:
- `P8_PNPN_FREE`: standard PLAN4 pressure solve, no internal p hard lift, still analytic p/extraction/force/velocity cage. Pressure free ablation, not selected final original Physalis.
- `P8_PNPN_PIN`: analytical inner pressure cage supplied as affine Dirichlet data before pressure residual, remaining interior pressure correction DOFs free.
- `P8_PNPN_PIN_CORE`: same pressure cage; deep interior pressure correction frozen, old pressure retained there (not all pressure overwritten with zero). This tests previous interior exclusion strategy in continuous pressure setting.
All keep 9F GRAD_MOD Lamb-dependent interior velocity targets and analytical exterior velocity cage. No 9K exact trace basis, no IBM direct forcing, no aftersolve velocity overwrite, no local mesh change. All 40000 steps t=.8 default16; 3 cases 48 ranks total. All generated from exactly immutable 9F P8 source (165 manifest files). P8 baseline re-used. Prior 9F pressure lift differs from PNPN implementations (PLAN3 Schur vs PLAN4 pressure Laplacian, pressure grid/topology/assembly changes), so do not interpret differences as p-order alone.

### Code implementation and important caveats
- Patches `SIZE`, `set.usr`, private `core/drive2.f`, `core/plan4.f`, `core/gmres.f`; no change to global installation or existing source case.
- Connect actual Physalis pre/post hooks around PLAN4 (names still `physalis_pre_plan3_hook`, `physalis_post_plan3_hook` for source compatibility; replay disabled). Restore velocity cage masks after velocity solve.
- Update PNPN geometry/quadrature/ghost guards and legacy Stage23/26/31 initial checks to actual experimental mode. All velocity cage masks/targets still original 9F. No `sk_helm`, `sk_project`, `sk_affine`, or trace space.
- In `crespsp`, apply internal analytical p data after `bcdirpr` and before `axhelm` on pressure. Continuous pressure cage union via shared-node dsop(MAX), recompute Lamb p on each copy, mass-weighted mean-free pressure shift. Mark inner cage, optionally mark inside p for frozen interior correction. Store original external pmask and `ifvcor`, temporarily suppress constant-nullspace handling if internal Dirichlet present, restore afterward. Project GMRES preconditioned direction onto active pmask. `ax` already masks assembled operator. Underlying pressure preconditioner constructed for standard geometry and not fully redesigned for internal cage, potential convergence/conditioning blocker.
- `sm_rhs_save`, `sm_lift_end`: recompute actual assembled pressure residual before accepting, using private GMRES norm (unity left scaling). Gate residual <=max(10*|param21|,1e-8*rhsnorm,1e-10), masked correction max<=1e-9. `sm_post_pressure`: actual gauge-free pressure cage mismatch, check shared-node pressure copies at first 3 and every1000 steps; gate 1e-8 relative pressure scale in PIN/PIN_CORE. FREE mismatch recorded, not constrained. `sm_velocity_check` actual fixed nodal target error <=1e-8 before coefficient refresh, not raw wall slip criterion. `sf_safety_check` finite, CFL>1 stop, raw active coefficient >1e6 or committed >1e4 stop (research guard, no clipping). Logs `sm_pressure_history.dat`, `sm_pressure_cage_history.dat`, `sm_velocity_history.dat`, `es_surface_history.dat` (P4_BEFORE_P, P4_AFTER_U, FINAL, no fake PCORR), `ne_coeff_history.dat`, native wall/node/sample output.
- `prepare` validates frozen 9F manifest (165 files) and uses 9F exterior samples at t=.4/.8 (4634 physical exterior points s/a≥1.3). Output immutable manifest per case, paired config/hash, reference samples and reference checksum. `analyze` computes actual wall RMS, strong div/p mismatch, raw numerical traction diagnostic (distinct from Lamb force), Lamb Cd via verified 9F formula, BF Cd relative t=.4, sample-grid actual velocity difference vs 9F and strong divergence. 9F comparison is sensitivity, NOT BF absolute error. `collect` includes all native field outputs automatically, plus actual patched source.
- **No full MPI compile/link or runtime tested in current environment** (gfortran available, mpifort absent). Source path and actual artifact verification done; full mathematical PNPN stability and pressure/velocity consistency still unknown. Current code may fail on HPC initialization/operator integration; inspect exact actual logs, do not relax gates blindly. Local true residual check does not prove strong physical incompressibility. The user requested parallel tests, so submitted full jobs stop on implementation/runaway checks rather than forcing 40000 steps in failed runs.
- If all PNPN cases fail, determine whether setup or native equal-order pressure/velocity operator mismatch. Do not revert to 9K just to obtain zero trace. Compare actual `plan4` pressure residual, shared mask/geometry, coefficient extraction, and pressure preconditioner. If necessary implement a coherent Lamb-dependent transfer in weak/variational operator (not a separate zero trace constraint). Need actual BF reference velocity before choosing based on physical accuracy.

### HPC commands (latest)

```bash
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 NekPhysalis_stage9M_original_pnpn.py prepare \
  --previous ORIGINAL_PHYSALIS_9F_FULL_TIME_V2 \
  --out ORIGINAL_PHYSALIS_9M_PNPN_FULL

(
  set -e
  C=ORIGINAL_PHYSALIS_9M_PNPN_FULL
  python3 NekPhysalis_stage9M_original_pnpn.py check --out "$C"
  for CASE in P8_PNPN_FREE P8_PNPN_PIN P8_PNPN_PIN_CORE; do
    (
      cd "$C/$CASE"
      env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch set.slurm
    )
  done
)

# After all jobs finish or fail, in original run directory:
python3 NekPhysalis_stage9M_original_pnpn.py analyze \
  --out ORIGINAL_PHYSALIS_9M_PNPN_FULL
cat ORIGINAL_PHYSALIS_9M_PNPN_FULL/sm_audit.json
python3 NekPhysalis_stage9M_original_pnpn.py collect \
  --out ORIGINAL_PHYSALIS_9M_PNPN_FULL \
  --archive NEKPHYSALIS_STAGE9M_PNPN_RESULTS.tar.gz
```

Latest expected uploaded archive: `NEKPHYSALIS_STAGE9M_PNPN_RESULTS.tar.gz`. `collect` automatically includes fields, no `--fields` flag. Never re-run/overwrite an existing output directory; if generator revision needed, use V2 distinct directory. If `prepare` fails after partially creating output, preserve directory or use new output name.

## 13. Source map and data layout for next analysis

Actual 9F `set.usr` routines (line numbers approximate to archived source; search names, not assume offsets after patches):
- `physalis_build_gll_cage` ~3771, `stage9_seed_velocity_bc` ~6100, `physalis_reconstruct_velocity_cage` ~9938, `s35bd_direct_exterior_velocity_cage` ~10528, `physalis_inject_cage_bc_bcdirvc` ~11030.
- `stage24_apply_target_mode` ~13158, `s35ad_y0` ~15020, `s35ad_axisym8_update` ~15166, `s35ad_axisym8_vel` ~15412, `s35ad_axisym8_press` ~15510, `es_setup` ~18360, `es_lagrange` ~18459, `es_audit` ~18487. `sn_apply_ghost`, `sn_dump_nodes`, `sp_quadrature_audit`, `sf_safety_check`.
- `physalis_pre_plan3_hook` and `physalis_post_plan3_hook` active staggered feedback, names retained by 9M around PLAN4.
- Native 9F core `induct.f`: PCORR_BEFORE/AFTER audits and mask-preserving correction. PLAN4 doesn't use this same correction path.
- Actual 9F `stage37_samples_r*_t*.dat` columns gid,step,time,z/a,R/a,Uz,Ur,p,dUz_dz,dUz_dR,dUr_dz,dUr_dR,rc. Match gid+coords, require rc valid; 4634 points at s/a≥1.3. Sample-grid r weights not exact global volume quadrature.
- Native `es_native_r*_t*.dat` columns step,id,mu,w,Un,Ut,LambUn,LambUt,p,Lambp,shear,normal_traction,div,uz,ur,gzz,gzr,grz,grr; 128 GL nodes plus 3 zero-weight endpoint/equator checks, surface RMS weights w/2.
- `es_surface_history.dat` columns phase,step,time,UnRMS,UtRMS,Unmax,Utmax,meanUn,targetUnRMS,targetUtRMS,maxnodeVsTarget,pole,eq. Target trace includes all nodes, including unconstrained stale target values; don't treat as actual.
- `ne_coeff_history.dat` columns step,n,time,beta,rawP,rawF,committedP,committedF, 3 rows per step HN3. Force from actual committed coefficients; gauge removal on p.
- Native Nek output FP64 XUP header first132 bytes, endian tag float6.54321, ID int32 from byte136, coords and velocity blocks ne*2*n*n double, reshape(ne,2,n,n) with axial-fastest, arrays `.T` for (z,r) convention. P8 9x9, 6400 elements. Native axis radial GLJ via barycentric interpolation from output GLL. For curved BF, use proper isoparametric geometry inverse mapping, not simple affine mapping.
- Real extracted data in current sandbox `/mnt/data/stage9L_validation_work/ORIGINAL_PHYSALIS_9F_FULL_TIME_V2/P8_GRAD_FULL` (165 verified inputs plus reference samples). On HPC original path relative to run directory is `ORIGINAL_PHYSALIS_9F_FULL_TIME_V2/P8_GRAD_FULL`. `ACTIVE_CORE_BK/core` is frozen private source, `.nek_qh` generated per run. Do not use arbitrary master as actual private source.
- For full source provenance, actual `QH_INPUT_SHA256.txt` and pair manifest always check. Existing source archive may lack core but HPC original case has `ACTIVE_CORE_BK/core` (prior hash-based reconstruction for local validation). Do not assume archive file reference equals sandbox path.

## 14. What to do in the next chat (priority order)

1. Read this latest record and actual uploaded 9M result archive. Verify completed vs failed jobs, compile/link/initialization, pressure true residual, pressure cage mismatch, velocity cage preservation, active coefficient growth, CFL, actual raw wall trace, steady convergence. Compare common-coordinate velocity and physical divergence, pressure/shear and Lamb vs BF Cd at matched t=.4. If incomplete, analyze last real step and precise cause, not phantom full results.
2. Select only physically justified candidates. FREE is ablation not automatically adopted, PIN/PIN_CORE differ interior pressure correction. Do not interpret fixed cage pressure matching as true wall pressure accuracy.
3. Obtain BF volume checkpoint (if exists) and sample independently matched physical coordinates; compare actual fluid velocity components and norm, not Cd as convergence surrogate. Preserve BF P24 wall reference with caveats.
4. If PNPN yields no benefit, investigate analytical–numerical boundary transfer in native SEM weak operator, pressure consistency, neglected local Stokes inertia/unsteady, same-time active coupling as warranted. No independent exact-trace solver in main branch; no direct force, no local mesh refinement; no repetitive radius/HN/ghost regularization sweeps. If original Physalis/SEM coupling cannot achieve required accuracy, report limitation honestly.
5. Once physically viable formulation exists, P6/P8/P10/P12... same physical t and appropriate dt/relaxation. Compare raw velocity errors vs BF, separate wall trace, pressure, shear, Cd. Eventually compare NekIBM at same resolution and same cost, including force prediction and moving/dense scalability; no claim of superiority yet.

### Official sources
- NekDoc Appendix (all .par/.rea keys): https://nek5000.github.io/NekDoc/appendix.html
- Case Files (SIZE lx2): https://nek5000.github.io/NekDoc/problem_setup/case_files.html
- FAQ pressure tolerance/PNPN: https://nek5000.github.io/NekDoc/faq.html
- BCs: https://nek5000.github.io/NekDoc/problem_setup/BCs.html
- Theory: https://nek5000.github.io/NekDoc/theory.html
- Official core `drive2.f`, `plan4.f`, `navier1.f`, `gmres.f`, `speclib.f`, `coef.f`, `bdry.f`, `induct.f`, `math.f`: https://github.com/Nek5000/Nek5000/tree/master/core
- Nek users discussion PNPN vs PNPN−2: https://groups.google.com/g/nek5000/c/GmOtF_1KHa0 ; https://groups.google.com/g/nek5000/c/wesr4GB1BsM
- NekIBM direct forcing source: https://github.com/YunchaoYang/NekIBM
- Physalis coefficient extraction: https://arxiv.org/abs/1109.1812 ; https://www.osti.gov/biblio/22570233
- Physalis Part II: https://www.sciencedirect.com/science/article/pii/S0021999103000779 ; Part III: https://www.sciencedirect.com/science/article/abs/pii/S0021999103002304
Official master illustrates stock behavior; real patches verified against private frozen core, not assumed master identical. Research screen thresholds are our choices, not official settings.

### Suggested first message next chat
```
첨부한 최신 NekPhysalis_Research_Handover_2026-12-02.md와 Stage9M 코드를 읽고, 마지막 원칙을 그대로 유지해라. 우리는 NekIBM을 대체할 original Physalis 기반 NekPhysalis를 만들고 있다. 별도의 exact-trace numerical no-slip constraint, IBM forcing, postsolve velocity overwrite, particle-local refinement는 주 연구에서 금지한다. 9K/9L은 비교 branch일 뿐이다. 최신 9M P8/P8 PNPN 실제 결과를 확인하고 정확히 실패/성공을 분석해서 다음 원인 기반 코드와 HPC 명령을 줘. p-convergence는 Cd가 아니라 raw velocity를 BF와 공통 물리 좌표에서 비교한다. Cd/pressure/shear는 별도로 중요한 reference validation이다. 모든 신규 P8 full case 기본16, 기존 디렉터리 immutable, account/QoS/partition 명시하지 말고, 실제 파일 및 로그 검증 범위를 명확히 밝혀라. 이미 확인한 radius/HN/ghost tuning을 반복하지 마라. /X10THINK /KILLCRITIC /IQ200
```

## 15. Latest actual validation and provenance (current turn)

```json
{
  "stage": "9M",
  "generator": "NekPhysalis_stage9M_original_pnpn.py",
  "sha256": "dfc88ae0b7404b79082e158cf0f40d48a446ed19ca985ba334469ed882cb1dd2",
  "bytes": 27778,
  "source_9F_manifest_sha256": "d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512",
  "source_inputs_verified": 165,
  "prepare_exit_code": 0,
  "local_syntax_checks": [
    {
      "case": "P8_PNPN_FREE",
      "file": "set.usr",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_FREE",
      "file": "plan4.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_FREE",
      "file": "drive2.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_FREE",
      "file": "gmres.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN",
      "file": "set.usr",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN",
      "file": "plan4.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN",
      "file": "drive2.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN",
      "file": "gmres.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN_CORE",
      "file": "set.usr",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN_CORE",
      "file": "plan4.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN_CORE",
      "file": "drive2.f",
      "exit_code": 0
    },
    {
      "case": "P8_PNPN_PIN_CORE",
      "file": "gmres.f",
      "exit_code": 0
    }
  ],
  "object_compilation_PIN": [
    {
      "file": "set.usr",
      "exit_code": 0
    },
    {
      "file": "plan4.f",
      "exit_code": 0
    },
    {
      "file": "drive2.f",
      "exit_code": 0
    },
    {
      "file": "gmres.f",
      "exit_code": 0
    }
  ],
  "new_symbol_definitions_and_calls": [
    "sm_lift_begin_",
    "sm_rhs_save_",
    "sm_lift_end_",
    "sm_post_pressure_",
    "sm_velocity_check_"
  ],
  "Bash_syntax_pass": true,
  "MPI_link_or_CFD_executed": false,
  "BF_volume_reference_available": false,
  "scope": "Actual prepare, source syntax and selected object compilation only. No nonlinear stability/physics claim."
}
```

Actual 9F audit reopened; reproduced Lamb Cd by the new analyzer's formula using archived active coefficients at t=.4 and .8: 1.081190390609893 and 1.0813630231861209, matching prior audit to numerical quadrature tolerance. Current Stage9M cases generated with correct `SIZE` and 165 input checksums. Local Python startup emitted incidental spreadsheet runtime warning while `prepare` exited 0; unrelated to CFD. No HPC MPI linking or time advancement here. User should upload actual archive even if failures. No code success guarantees. 

### Actual current 9F final audit excerpt (reopened)

```json
{
  "P6_GRAD_FULL": {
    "config": {
      "order": 6,
      "dt": 2e-05,
      "steps": 40000,
      "ranks": 8,
      "ccmt": true,
      "quadrature": 16,
      "beta": 0.01,
      "write_interval": 10000,
      "milestones": [
        1,
        2,
        3,
        10,
        25,
        100,
        1000,
        2500,
        5000,
        10000,
        20000,
        30000,
        40000
      ],
      "walltime": "1-00:00:00",
      "final_time": 0.8,
      "source_case": "P6_GRAD_MOD"
    },
    "completed": true,
    "CFL_max": 0.1594933918477,
    "Cd_final": {
      "Cd_pressure": 0.5265130866687286,
      "Cd_viscous": 0.5732209363631456,
      "Cd": 1.0997340230318744
    },
    "FINAL": {
      "Un_rms": 0.002625527382389693,
      "Ut_rms": 0.0042163946033849055,
      "Un_sample_max": 0.0073091636619199395,
      "Ut_sample_max": 0.012245161858526532,
      "signed_Un_mean": 0.00034277778997078275,
      "radial_gradient_error_per_s": [
        10.215755962253343,
        43.66031628377088
      ],
      "ghost_target_error": 4.3076653355456074e-14,
      "inside_count": 60,
      "cage_count": 18,
      "free_count": 20,
      "max_cage_radius_over_a": 1.0673924839654574,
      "free_error_trace_rms": [
        0.002565939802205585,
        0.004300336295819812
      ],
      "analytical_model_trace_rms": [
        0.00042660805561798876,
        0.0008012539146619541
      ]
    },
    "wall": {
      "SEM_minus_Lamb_pressure_gf_rms": 0.09856849028648103,
      "SEM_strong_div_rms": 16.167470299658575,
      "SEM_wall_shear_rms": 0.10853632043588898,
      "Lamb_wall_max_abs": 0.0
    },
    "steady_candidate_gate": true,
    "no_slip_gate": false
  },
  "P8_GRAD_FULL": {
    "config": {
      "order": 8,
      "dt": 2e-05,
      "steps": 40000,
      "ranks": 16,
      "ccmt": false,
      "quadrature": 16,
      "beta": 0.01,
      "write_interval": 10000,
      "milestones": [
        1,
        2,
        3,
        10,
        25,
        100,
        1000,
        2500,
        5000,
        10000,
        20000,
        30000,
        40000
      ],
      "walltime": "1-12:00:00",
      "final_time": 0.8,
      "source_case": "P8_REFERENCE"
    },
    "completed": true,
    "CFL_max": 0.451067397693311,
    "Cd_final": {
      "Cd_pressure": 0.5197766566142786,
      "Cd_viscous": 0.5615863665729401,
      "Cd": 1.0813630231872189
    },
    "FINAL": {
      "Un_rms": 0.001749154509619818,
      "Ut_rms": 0.0018436808814351875,
      "Un_sample_max": 0.005955473333996599,
      "Ut_sample_max": 0.0069481173497351395,
      "signed_Un_mean": 6.707030308455718e-06,
      "radial_gradient_error_per_s": [
        5.617111566324515,
        15.303298588355101
      ],
      "ghost_target_error": 2.0948520695895922e-14,
      "inside_count": 104,
      "cage_count": 24,
      "free_count": 34,
      "max_cage_radius_over_a": 1.0985226545872775,
      "free_error_trace_rms": [
        0.0017398419222384755,
        0.0017430085761310217
      ],
      "analytical_model_trace_rms": [
        0.00010980753912729507,
        0.00037354254576093816
      ]
    },
    "wall": {
      "SEM_minus_Lamb_pressure_gf_rms": 0.07717230045611395,
      "SEM_strong_div_rms": 6.781676416834691,
      "SEM_wall_shear_rms": 0.10953001708148725,
      "Lamb_wall_max_abs": 8.553749793032744e-17
    },
    "steady_candidate_gate": true,
    "no_slip_gate": false
  },
  "P12_GRAD_FULL": {
    "config": {
      "order": 12,
      "dt": 5e-06,
      "steps": 160000,
      "ranks": 32,
      "ccmt": false,
      "quadrature": 16,
      "beta": 0.0025094300663188952,
      "write_interval": 40000,
      "milestones": [
        1,
        2,
        3,
        10,
        100,
        400,
        1000,
        4000,
        10000,
        20000,
        40000,
        80000,
        120000,
        160000
      ],
      "walltime": "10-00:00:00",
      "final_time": 0.8,
      "source_case": "P12_QE16"
    },
    "completed": true,
    "CFL_max": 0.377383371119126,
    "Cd_final": {
      "Cd_pressure": 0.546634462037766,
      "Cd_viscous": 0.5678084407136866,
      "Cd": 1.1144429027514526
    },
    "FINAL": {
      "Un_rms": 0.000422093602999168,
      "Ut_rms": 0.0012377007571228945,
      "Un_sample_max": 0.0015679317691809408,
      "Ut_sample_max": 0.003901211798402292,
      "signed_Un_mean": 1.704728930166839e-05,
      "radial_gradient_error_per_s": [
        3.9753326078784683,
        13.56096869395066
      ],
      "ghost_target_error": 1.801293489367417e-14,
      "inside_count": 224,
      "cage_count": 34,
      "free_count": 80,
      "max_cage_radius_over_a": 1.063578414410483,
      "free_error_trace_rms": [
        0.0004222302722971064,
        0.0011944031089523121
      ],
      "analytical_model_trace_rms": [
        5.6601547808697454e-05,
        0.00022981328009336939
      ]
    },
    "wall": {
      "SEM_minus_Lamb_pressure_gf_rms": 0.08890690040481858,
      "SEM_strong_div_rms": 5.75598045360821,
      "SEM_wall_shear_rms": 0.11104378133232681,
      "Lamb_wall_max_abs": 0.0
    },
    "steady_candidate_gate": true,
    "no_slip_gate": false
  }
}
```

### Actual V3 constrained audit excerpt (reopened)

```json
{
  "P8_TRACE": {
    "completed": true,
    "config": {
      "order": 8,
      "dt": 2e-05,
      "steps": 40000,
      "ranks": 16,
      "ccmt": false,
      "quadrature": 16,
      "beta": 0.01,
      "write_interval": 10000,
      "milestones": [
        1,
        2,
        3,
        10,
        25,
        100,
        1000,
        2500,
        5000,
        10000,
        20000,
        30000,
        40000
      ],
      "walltime": "1-12:00:00",
      "final_time": 0.8,
      "source_case": "P8_REFERENCE",
      "strong": false,
      "pressure_lift": true,
      "formulation": "Stage9K_V3"
    },
    "Cd_final": {
      "Cd_pressure": 0.44195711524171133,
      "Cd_viscous": 0.5274668778908899,
      "Cd": 0.9694239931326012
    },
    "actual_local_schur": {
      "size": 324,
      "scaled_symmetry_error": 1.1102230246251565e-15,
      "scaled_eigenvalue_min": 0.005789676044767152,
      "scaled_eigenvalue_max": 4.572069720787788,
      "scaled_condition_if_positive": 789.6935312849039
    },
    "pressure_iterations_max": 809,
    "pressure_iterations_median": 4.0,
    "CFL_max": 0.0955698250832411,
    "fatal_lines": [],
    "FINAL": {
      "Un_rms": 1.1551232050978598e-16,
      "Ut_rms": 2.0881362770651545e-16,
      "Un_sample_max": 4.278824995100815e-16,
      "Ut_sample_max": 7.499249149334518e-16,
      "signed_Un_mean": 9.393702070124459e-18,
      "wall_div_rms": 32.65255156280019
    },
    "wall": {
      "SEM_minus_Lamb_pressure_gf_rms": 0.557176154611844,
      "SEM_strong_div_rms": 32.65160374189475,
      "SEM_wall_shear_rms": 0.0929001655879025,
      "Lamb_wall_max_abs": 8.553749793032744e-17
    }
  },
  "P8_TRACE_PFREE": {
    "completed": true,
    "config": {
      "order": 8,
      "dt": 2e-05,
      "steps": 40000,
      "ranks": 16,
      "ccmt": false,
      "quadrature": 16,
      "beta": 0.01,
      "write_interval": 10000,
      "milestones": [
        1,
        2,
        3,
        10,
        25,
        100,
        1000,
        2500,
        5000,
        10000,
        20000,
        30000,
        40000
      ],
      "walltime": "1-12:00:00",
      "final_time": 0.8,
      "source_case": "P8_REFERENCE",
      "strong": false,
      "pressure_lift": false,
      "formulation": "Stage9K_V3"
    },
    "Cd_final": {
      "Cd_pressure": 0.742440097179655,
      "Cd_viscous": 0.5582185936471393,
      "Cd": 1.3006586908267943
    },
    "actual_local_schur": {
      "size": 324,
      "scaled_symmetry_error": 7.771561172376096e-16,
      "scaled_eigenvalue_min": 0.005789676044767163,
      "scaled_eigenvalue_max": 4.572069720787789,
      "scaled_condition_if_positive": 789.6935312849027
    },
    "pressure_iterations_max": 809,
    "pressure_iterations_median": 4.0,
    "CFL_max": 0.0967372021568833,
    "fatal_lines": [],
    "FINAL": {
      "Un_rms": 1.3699782333043492e-16,
      "Ut_rms": 2.200335782186295e-16,
      "Un_sample_max": 3.456933838824364e-16,
      "Ut_sample_max": 7.700376020209247e-16,
      "signed_Un_mean": -2.826873737439163e-17,
      "wall_div_rms": 22.944283296712214
    },
    "wall": {
      "SEM_minus_Lamb_pressure_gf_rms": 0.6362265808664233,
      "SEM_strong_div_rms": 22.90873425299133,
      "SEM_wall_shear_rms": 0.09789122880680518,
      "Lamb_wall_max_abs": 8.553749793032744e-17
    }
  },
  "P8_TRACE_DIV_PFREE": {
    "completed": false,
    "config": {
      "order": 8,
      "dt": 2e-05,
      "steps": 40000,
      "ranks": 16,
      "ccmt": false,
      "quadrature": 16,
      "beta": 0.01,
      "write_interval": 10000,
      "milestones": [
        1,
        2,
        3,
        10,
        25,
        100,
        1000,
        2500,
        5000,
        10000,
        20000,
        30000,
        40000
      ],
      "walltime": "1-12:00:00",
      "final_time": 0.8,
      "source_case": "P8_REFERENCE",
      "strong": true,
      "pressure_lift": false,
      "formulation": "Stage9K_V3"
    },
    "actual_local_schur": {
      "size": 324,
      "scaled_symmetry_error": 3.6637359812630166e-15,
      "scaled_eigenvalue_min": 0.00013361347153089973,
      "scaled_eigenvalue_max": 4.71411882658252,
      "scaled_condition_if_positive": 35281.76292831612
    },
    "last_recorded_step": 2,
    "fatal_lines": [
      "SK FATAL coefficient envelope           2   266216.94033183827        153101.47517071932        2689.8762575162818        1548.7756570285137",
      "SF FATAL safety step/CFL           2   8.1640868452320867E-002"
    ],
    "error": "[Errno 2] No such file or directory: 'ORIGINAL_PHYSALIS_9K_CONSTRAINED_FULL_V3/P8_TRACE_DIV_PFREE/QH_COMPLETE'"
  }
}
```

### Actual 9L local preflight (historical comparison branch)

```json
{
  "v3_reconstruction": {
    "P8_TRACE": {
      "scaled_max_abs_error": 1.5987211554602254e-14,
      "relative_frobenius_error": 8.267636707812041e-15,
      "actual": {
        "size": 324,
        "scaled_min": 0.005789676044766641,
        "scaled_max": 4.572069720787792,
        "scaled_condition": 789.6935312849744,
        "scaled_symmetry_error": 1.1102230246251565e-15
      },
      "reconstructed": {
        "size": 324,
        "scaled_min": 0.005789676044765442,
        "scaled_max": 4.572069720787819,
        "scaled_condition": 789.6935312851425,
        "scaled_symmetry_error": 1.1102230246251565e-15
      }
    },
    "P8_TRACE_PFREE": {
      "scaled_max_abs_error": 1.5987211554602254e-14,
      "relative_frobenius_error": 8.295752314806523e-15,
      "actual": {
        "size": 324,
        "scaled_min": 0.005789676044768165,
        "scaled_max": 4.572069720787796,
        "scaled_condition": 789.693531284767,
        "scaled_symmetry_error": 7.771561172376096e-16
      },
      "reconstructed": {
        "size": 324,
        "scaled_min": 0.0057896760447652875,
        "scaled_max": 4.572069720787819,
        "scaled_condition": 789.6935312851635,
        "scaled_symmetry_error": 1.3322676295501878e-15
      }
    },
    "P8_TRACE_DIV_PFREE": {
      "scaled_max_abs_error": 2.708944180085382e-14,
      "relative_frobenius_error": 9.896452291726471e-15,
      "actual": {
        "size": 324,
        "scaled_min": 0.0001336134715321898,
        "scaled_max": 4.714118826582517,
        "scaled_condition": 35281.76292797545,
        "scaled_symmetry_error": 3.6637359812630166e-15
      },
      "reconstructed": {
        "size": 324,
        "scaled_min": 0.00013361347153195935,
        "scaled_max": 4.714118826582534,
        "scaled_condition": 35281.76292803643,
        "scaled_symmetry_error": 1.1997347559855598e-14
      }
    }
  },
  "interior_pressure_sensitivity": {
    "old": {
      "size": 324,
      "scaled_min": 0.005789676044765442,
      "scaled_max": 4.572069720787819,
      "scaled_condition": 789.6935312851425,
      "scaled_symmetry_error": 1.1102230246251565e-15
    },
    "all_non_cage_interior": {
      "size": 380,
      "scaled_min": 1.9572996980485346e-05,
      "scaled_max": 4.582787017183388,
      "scaled_condition": 234138.2375807095,
      "scaled_symmetry_error": 1.1102230246251565e-15
    },
    "all_pressure": {
      "size": 392,
      "scaled_min": 4.973785212598296e-08,
      "scaled_max": 5.151635140686956,
      "scaled_condition": 103575746.0462542,
      "scaled_symmetry_error": 1.1102230246251565e-15
    }
  },
  "candidates": {
    "P8_TRACE_WDIV": {
      "affine_dim": 152,
      "homogeneous_dim": 112,
      "cage_nodes": 23,
      "fixed_components": 61,
      "basis_trace_max": 3.0898150832076167e-16,
      "basis_wall_div_max_dimensionless": 8.095736411011908,
      "all_mode_cage_residual": 3.122502256758253e-17,
      "schur": {
        "size": 324,
        "scaled_min": 0.0059028293156249845,
        "scaled_max": 4.60040839633118,
        "scaled_condition": 779.3565001369338,
        "scaled_symmetry_error": 1.6653345369377348e-15
      },
      "pressure_mode_count": 0,
      "wall_divergence_moment_count": 4,
      "algebra": {
        "affine_dim": 152,
        "homogeneous_dim": 112,
        "cage_nodes": 23,
        "fixed_components": 61,
        "basis_trace_max": 2.689850092238534e-16,
        "basis_wall_div_max_dimensionless": 7.913461059110947,
        "all_mode_cage_residual": 6.938893903907228e-17,
        "projector_idempotence": 2.0209528495129803e-15,
        "inverse_symmetry": 7.993605777301127e-15,
        "inverse_min_eigenvalue": -6.7487312040096404e-15,
        "manufactured_reduced_KKT_max_error": 3.0309088572266774e-14,
        "frozen_lift_fixed_residual": 4.996003610813204e-16,
        "frozen_projection_max_change": 0.23211794967758284,
        "frozen_projection_max_velocity": 0.8628687153892576,
        "frozen_projection_wall_max": 8.604228440844963e-16,
        "frozen_projection_wall_div_rms": 21.499186635575963
      },
      "frozen_actual_mass_projection": {
        "wall_max": 9.992007221626409e-16,
        "wall_div_rms": 20.909261931148215,
        "first_four_divergence_Legendre_coefficients": [
          -1.1287628092176809e-07,
          3.3950849859854567e-07,
          -5.645948385776898e-07,
          7.926764531099051e-07
        ],
        "max_velocity_change": 0.43768359616076447,
        "scope": "kinematic projection of existing field, not a CFD prediction"
      }
    },
    "P8_TRACE_PM2": {
      "affine_dim": 156,
      "homogeneous_dim": 116,
      "cage_nodes": 23,
      "fixed_components": 61,
      "basis_trace_max": 3.8916683800747723e-16,
      "basis_wall_div_max_dimensionless": 7.586725296472287,
      "all_mode_cage_residual": 3.8163916471489756e-17,
      "schur": {
        "size": 336,
        "scaled_min": 0.00577543752481172,
        "scaled_max": 4.628833109309141,
        "scaled_condition": 801.4688219590846,
        "scaled_symmetry_error": 1.3322676295501878e-15
      },
      "pressure_mode_count": 12,
      "wall_divergence_moment_count": 0,
      "algebra": {
        "affine_dim": 156,
        "homogeneous_dim": 116,
        "cage_nodes": 23,
        "fixed_components": 61,
        "basis_trace_max": 2.573414549922044e-16,
        "basis_wall_div_max_dimensionless": 6.628643491610625,
        "all_mode_cage_residual": 2.5804011705155006e-17,
        "projector_idempotence": 1.7477339020466331e-15,
        "inverse_symmetry": 7.105427357601002e-15,
        "inverse_min_eigenvalue": -8.551024364166919e-15,
        "manufactured_reduced_KKT_max_error": 3.774758283725532e-14,
        "frozen_lift_fixed_residual": 8.326672684688674e-16,
        "frozen_projection_max_change": 0.2300834307778336,
        "frozen_projection_max_velocity": 0.8597512869580696,
        "frozen_projection_wall_max": 1.0547118733938987e-15,
        "frozen_projection_wall_div_rms": 25.80714242120456
      },
      "frozen_actual_mass_projection": {
        "wall_max": 8.326672684688674e-16,
        "wall_div_rms": 22.604636164304377,
        "first_four_divergence_Legendre_coefficients": [
          1.1326691774409037,
          -2.0775657723982675,
          -5.767973663655315,
          12.49764482021023
        ],
        "max_velocity_change": 0.43481698079978187,
        "scope": "kinematic projection of existing field, not a CFD prediction"
      }
    },
    "P8_TRACE_WDIV_PM2": {
      "affine_dim": 152,
      "homogeneous_dim": 112,
      "cage_nodes": 23,
      "fixed_components": 61,
      "basis_trace_max": 2.9150199031184455e-16,
      "basis_wall_div_max_dimensionless": 7.912709443407542,
      "all_mode_cage_residual": 2.3418766925686896e-17,
      "schur": {
        "size": 336,
        "scaled_min": 0.005898005149798201,
        "scaled_max": 5.130746758643962,
        "scaled_condition": 869.9122208836168,
        "scaled_symmetry_error": 1.6653345369377348e-15
      },
      "pressure_mode_count": 12,
      "wall_divergence_moment_count": 4,
      "algebra": {
        "affine_dim": 152,
        "homogeneous_dim": 112,
        "cage_nodes": 23,
        "fixed_components": 61,
        "basis_trace_max": 3.093981409498978e-16,
        "basis_wall_div_max_dimensionless": 8.367101299053397,
        "all_mode_cage_residual": 2.949029909160572e-17,
        "projector_idempotence": 1.9984014443252818e-15,
        "inverse_symmetry": 3.552713678800501e-15,
        "inverse_min_eigenvalue": -9.771748139187265e-15,
        "manufactured_reduced_KKT_max_error": 2.609024107869118e-14,
        "frozen_lift_fixed_residual": 6.106226635438361e-16,
        "frozen_projection_max_change": 0.23211794967758384,
        "frozen_projection_max_velocity": 0.8628687153892588,
        "frozen_projection_wall_max": 7.771561172376096e-16,
        "frozen_projection_wall_div_rms": 21.4991866355778
      },
      "frozen_actual_mass_projection": {
        "wall_max": 8.326672684688674e-16,
        "wall_div_rms": 20.90926193114941,
        "first_four_divergence_Legendre_coefficients": [
          -1.1287651675915937e-07,
          3.395083428572201e-07,
          -5.645941150104333e-07,
          7.926764509536574e-07
        ],
        "max_velocity_change": 0.43768359616076496,
        "scope": "kinematic projection of existing field, not a CFD prediction"
      }
    }
  },
  "scope": "exact reconstructed local Schur, not global spectrum or CFD prediction"
}

```

## 16. File inventory in this session

Current sandbox file names and sizes (availability in next chat is not guaranteed; reupload required files). Scripts and small audits SHA256 where feasible. Archive results are not automatically files in later sandbox. 

| file | bytes | SHA256 (script/JSON) |
|---|---:|---|
| `D72_history_audit.json` | 2223 | `b546f266de3b77070c556b8a500e1bed1e9a17745107204fdbf37ebfd09107ec` |
| `ENRICHED_PRESSURE_ACCURACY_R2_RESULTS.tar.gz` | 12047900 | `—` |
| `ENRICHED_PRESSURE_RECOVERY_RESULTS.tar.gz` | 3709002 | `—` |
| `ENRICHED_STABLE_QR_D_RESULTS.tar.gz` | 15995132 | `—` |
| `N13_D72_frozen_Lamb_coeff.dat` | 147 | `—` |
| `N13_HARMONIC_DEVELOPMENT_INPUTS.tar.gz` | 123842 | `—` |
| `NEKPHYSALIS_STAGE8A_METHOD_RESULTS.tar.gz` | 5036150 | `—` |
| `NEKPHYSALIS_STAGE8B_BF_V3_RESULTS.tar.gz` | 755712 | `—` |
| `NEKPHYSALIS_STAGE8B_GEOMETRY_RESULTS.tar.gz` | 93140 | `—` |
| `NEKPHYSALIS_STAGE8D_EXTRACTION_RESULTS.tar.gz` | 5271113 | `—` |
| `NEKPHYSALIS_STAGE8F_QUADRATURE_V2_RESULTS.tar.gz` | 196020 | `—` |
| `NEKPHYSALIS_STAGE8G_LIVE_RESULTS.tar.gz` | 308451 | `—` |
| `NEKPHYSALIS_STAGE8H_1000_V3_RESULTS.tar.gz` | 6897773 | `—` |
| `NEKPHYSALIS_STAGE8H_100_V2_RESULTS.tar.gz` | 5358786 | `—` |
| `NEKPHYSALIS_STAGE8H_10_V2_RESULTS.tar.gz` | 5115196 | `—` |
| `NEKPHYSALIS_STAGE8I_FULL_16_V2_RESULTS.tar.gz` | 120306134 | `—` |
| `NEKPHYSALIS_STAGE9A_NOSLIP_RESULTS.tar.gz` | 26746828 | `—` |
| `NEKPHYSALIS_STAGE9B_GRADIENT_RESULTS.tar.gz` | 20063456 | `—` |
| `NEKPHYSALIS_STAGE9C_CAGE_RESULTS.tar.gz` | 20063254 | `—` |
| `NEKPHYSALIS_STAGE9D_PORDER_RESULTS.tar.gz` | 18481108 | `—` |
| `NEKPHYSALIS_STAGE9E_STARTUP_RESULTS.tar.gz` | 24931650 | `—` |
| `NEKPHYSALIS_STAGE9F_FULL_TIME_V2_RESULTS.tar.gz` | 371394860 | `—` |
| `NEKPHYSALIS_STAGE9G_EXTERIOR_RESULTS.tar.gz` | 43004706 | `—` |
| `NEKPHYSALIS_STAGE9I_RADIUS_RESULTS.tar.gz` | 80165962 | `—` |
| `NEKPHYSALIS_STAGE9J_HN5_RESULTS.tar.gz` | 84244801 | `—` |
| `NEKPHYSALIS_STAGE9K_CONSTRAINED_V2_RESULTS.tar.gz` | 21769155 | `—` |
| `NEKPHYSALIS_STAGE9K_CONSTRAINED_V3_RESULTS.tar.gz` | 178239169 | `—` |
| `NekPhysalis_Research_Handover_2026-12-01(1).md` | 368955 | `91a718c249f6b14e4c5faa2f8b39880317c3da6826dc0bc63985e914223e3d32` |
| `NekPhysalis_enriched_pressure_accuracy_R2.py` | 90721 | `2de89a687d4bea9019296797b2d9fe456d21d8da5c66df0b6959355c882c453f` |
| `NekPhysalis_enriched_pressure_recovery(1).py` | 85543 | `368180026ec4ae432d4379b718b5c35d4126a8ac28715e5abc1752c6285704cb` |
| `NekPhysalis_enriched_stable_qr_D.py` | 111912 | `28d360533e324c03b2f106032260b10bb2644668307124be89778c3fb4d3f9c3` |
| `NekPhysalis_stage8A_method_audit.py` | 13549 | `e0817cd4df493f3722200995ddc9e4481061099379b5e556e7ab15aa4a095c47` |
| `NekPhysalis_stage8B_BF_wall_audit.py` | 9805 | `70a9082fbd68a980fb5745910c6585d3d43af8698d06a60507ceeb3f5a847828` |
| `NekPhysalis_stage8B_BF_wall_audit_v2.py` | 12584 | `c16abe7bcf1a427755af0f41e1567f34b8843a18d12a40bbdbb85f787eac50cc` |
| `NekPhysalis_stage8B_BF_wall_audit_v3.py` | 14770 | `904f0a69d3538413875eb644de60053fcebc4e6dbc47ad4016531a0505756808` |
| `NekPhysalis_stage8C_harmonic_audit.py` | 3686 | `418c35f0651082a7b2c83c6ad9f91c328d1f7a8c676b10fd1a87a071794bd610` |
| `NekPhysalis_stage8D_extraction_audit.py` | 6623 | `56d6b2c65b8e31cac7099a5b9c4e9e73937946eba97ac1a2a88350834974f676` |
| `NekPhysalis_stage8E_radius_audit.py` | 8096 | `14fcf393cde8f4bee911795ef48c843ae06c2d46fadb273da74dc683a95f73d1` |
| `NekPhysalis_stage8F_native_quadrature.py` | 20136 | `18207159d96fb315947a40ebda156b28c7c38a586b8a97fc0569858105faf4b7` |
| `NekPhysalis_stage8F_native_quadrature_v2.py` | 21449 | `23cf5dd47133c8527171d480ea23a23622da8d287bb9119d4aa4a02ac6b63688` |
| `NekPhysalis_stage8G_live_quadrature.py` | 28367 | `dc54e539566ef1a715d3dfddde9d244c82c68d23f448cb0daf9949eab8c9f2e0` |
| `NekPhysalis_stage8H_coupled_quadrature.py` | 33407 | `313ae52bff1436873e79459d5cdf6a173aed8222260b4ff59e61a481c3f0b2a6` |
| `NekPhysalis_stage8H_coupled_quadrature_v2.py` | 35385 | `f6b26139b44a6807e08adcb6a1fe97be27f7b6a88315130ab0a2b9cd97788c82` |
| `NekPhysalis_stage8H_coupled_quadrature_v3.py` | 35843 | `8261f90731e632eed9d030ce07fa1a7d07024865d0f8b380bd453de78c3257eb` |
| `NekPhysalis_stage8I_full_quadrature_16.py` | 39773 | `d9e103b2f9c415e478d26ffba1e1d2bd55d0008cdf7c3ecf19120f91c44369ed` |
| `NekPhysalis_stage8I_full_quadrature_16_v2.py` | 39850 | `6eac6de33eaa2a58017baff293edea0c4c7de7169601741735c1bc6a5d490279` |
| `NekPhysalis_stage9A_frozen_audit.json` | 9115 | `a7a1d1660d0dffe6a4f5f268514114be4c6236274202a62aadc03d917300326a` |
| `NekPhysalis_stage9A_noslip_cage_transfer.py` | 40261 | `2a5b35e8b1ccb5dd21f2a244e1ab8cfe84486a56e623ef815e31f0ed3da2757e` |
| `NekPhysalis_stage9A_noslip_cage_transfer_v2.py` | 41761 | `d3218ca37a712d0e26c9af5e88d80621ee0af68caed8f9a75238816cde271230` |
| `NekPhysalis_stage9B_gradient_cage_transfer.py` | 43880 | `c822c3e40fd77af617855425361ffd17453444b5d662e92c93dfbc284eb72259` |
| `NekPhysalis_stage9C_repaired_audit.json` | 88309 | `5ab41070566604e9f57cba9448b9983daa28e1f1326997c36ee4299bf5da5ee5` |
| `NekPhysalis_stage9C_targeted_cage_transfer.py` | 51517 | `d479cd0417d44c42f2235cdaf234609e962c42c7c42d470fa31c10663914a850` |
| `NekPhysalis_stage9C_targeted_cage_transfer_v2.py` | 51521 | `134fec027a38e2df950a200efaa51124c0f91ba0ef7f45c0efaf7bc4d4329a0f` |
| `NekPhysalis_stage9D_p_order_transfer.py` | 33461 | `fa215a25dec5a5fc48f3a9fbc74ed2a2a0124c569b94d8e14ac8b9aa3a1e8313` |
| `NekPhysalis_stage9E_startup_quadrature.py` | 34316 | `2cc30497f98cc4ffeb5933317f1359c4220918c1b19ffcd52e36b12e810d1a06` |
| `NekPhysalis_stage9F_full_physical_time.py` | 40582 | `af34485672f8c60ca0c1ea8a71e4afaededf9ab033fe9f3dc2ac8eaab37a82ae` |
| `NekPhysalis_stage9F_full_physical_time_v2.py` | 40765 | `38198bb77a54edb38a7d01210c26627695bf7329bd0485a968651ef918b6e814` |
| `NekPhysalis_stage9F_matched_BF_review.json` | 2419 | `185881ec73053811f1771f081a7f6fadc6630ec4b6d1320097c361b25ce90fc0` |
| `NekPhysalis_stage9G_exterior_trust_transfer.py` | 58567 | `6592b1ab064cc4fdc7072047eb4f80671bf6cbf5d8e5b2c97b0d8329f9081fcb` |
| `NekPhysalis_stage9G_preflight.json` | 6105 | `b19c991390d009d0b2dc715051559c18ae2a749a175e0839522e5039a933ada1` |
| `NekPhysalis_stage9H2_assembled_patch.py` | 17843 | `091e98451dceec71cfeb45968efc88cfe32ac4d778a7b52c8abeb3eeb11aafe4` |
| `NekPhysalis_stage9H_compatible_patch.py` | 16158 | `8f3dcb6b14ef7e13993ff2aad5345255bf62686079c1aee3525dfdcb14260f9d` |
| `NekPhysalis_stage9I_uniform_radius.py` | 36439 | `6664a12e3a338284c64910f1d19e46fe6107ef22831e37ad8253accf10dc824b` |
| `NekPhysalis_stage9J_uniform_HN5.py` | 42679 | `1803cbdd9788e24840794d8d2c0d72a9a0ea218558bf63fa52aadafbfe4a8159` |
| `NekPhysalis_stage9K_constrained_sem.py` | 50683 | `01ac4e939430ab5c791531b3963120a36d9439680124bfff9688e1da3a282b52` |
| `NekPhysalis_stage9K_constrained_sem_v2.py` | 50684 | `d4a00aca312001f05764c8c602f656e3b170b6ba73e0318a38e6dc9f27a4ceba` |
| `NekPhysalis_stage9K_constrained_sem_v3.py` | 67873 | `15bd17c607e28318cd640489bae3f64bbd53f245c2d5f7346d894027530df1b2` |
| `NekPhysalis_stage9K_preflight.json` | 3029 | `1618b9d95225764c6bdb56b6809aec29a91b9dba2fef61a0450685656e00ceae` |
| `NekPhysalis_stage9K_v3_validation.json` | 1774 | `13808fe3d86dcd0e9524a0fcc1ea56e5514c504db5ca6eb601af5c7e6bc977df` |
| `NekPhysalis_stage9L_mixed_pressure.py` | 92109 | `884f2255c3e8df0d0e1db8979e41179b5ff2e0c108fdcc986ec072eab5ece3a9` |
| `NekPhysalis_stage9M_original_pnpn.py` | 27778 | `dfc88ae0b7404b79082e158cf0f40d48a446ed19ca985ba334469ed882cb1dd2` |
| `NekPhysalis_stage9M_validation.json` | 2100 | `a47e9e7a5bd2326d681c1c40f550abc8f1dc7bb60f7806eb8de95c408ab67039` |
| `STAGE8H_CORE_FIX_INPUTS.tar.gz` | 3342647 | `—` |
| `slurm_53789528.out` | 104729 | `—` |

## 17. Exact latest generator source (backup; separate .py file preferable)

```python
#!/usr/bin/env python3
"""Stage9M: experimental original-coupling P8/P8 PLAN4 port.
No exact trace projector, IBM force, or post-solve velocity overwrite.
Requires immutable Stage9F P8_GRAD_FULL input manifest (165 files).
Three cases: free pressure, analytical inner pressure cage, cage+deep
interior pressure correction frozen. Full CFD is NOT validated locally.
"""
import argparse, hashlib, json, os, re, shutil, tarfile
from pathlib import Path

BASE_MANIFEST="d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512"
CASES={"P8_PNPN_FREE":0,"P8_PNPN_PIN":1,"P8_PNPN_PIN_CORE":2}
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
def readmanifest(p):
    rows=[]
    for line in p.read_text().splitlines():
        h,s=line.split("  ",1)
        q=Path(s)
        require(not q.is_absolute() and ".." not in q.parts,"unsafe path "+s)
        rows.append((h,s))
    require(len({s for h,s in rows})==len(rows),"duplicate input")
    return rows
def verify(d):
    rows=readmanifest(d/"QH_INPUT_SHA256.txt")
    for h,s in rows:
        require((d/s).is_file() and sha(d/s)==h,"input hash mismatch: "+str(d/s))
    return rows
def once(s,a,b):
    require(s.count(a)==1,"expected one match: "+a[:100])
    return s.replace(a,b,1)
def patchfile(p,a,b):
    p.write_text(once(p.read_text(),a,b))
# Static work arrays, deliberately independent of Nek scratch commons.
F90=r"""
c-----------------------------------------------------------------------
      subroutine sm_lift_begin(pp)
c     Apply inhomogeneous analytical pressure data BEFORE the PLAN4
c     pressure residual is formed.  No post-solve field replacement.
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real pp(lx1,ly1,lz1,lelv)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      logical oldvc
      integer active
      common /sm_flags/ oldvc,active
      integer mi(lx2,ly2,lz2,lelv),mc(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ mi,mc
      real xp,yp,zp,up,vp,wp,ox,oy,oz,aa,rhop
      common /physalis_particle/ xp,yp,zp,up,vp,wp,
     $ ox,oy,oz,aa,rhop
      integer n,e,i,j,k,h,cnt
      real xx,yy,zz,rr,pt,ps,sw,sd,shift,sm_min,sm_max
      if (.not.ifsplit.or..not.ifaxis.or.ifstrs.or.
     $ lx2.ne.lx1.or.ly2.ne.ly1.or.param(42).ne.0.0) then
         if (nid.eq.0) write(6,*) 'SM FATAL formulation/GMRES'
         call exitt
      endif
      n=lx1*ly1*lz1*nelv
      call copy(base,pmask,n)
      call rzero(mark,n)
      call rzero(sel,n)
      call rzero(tar,n)
      oldvc=ifvcor
      active=1
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (mc(i,j,k,e).eq.1) sel(h)=1.0
         if (mm.eq.2.and.mi(i,j,k,e).eq.1) mark(h)=1.0
      enddo
      enddo
      enddo
      enddo
c     Union over shared pressure nodes. Re-evaluate Lamb at all copies.
      call dsop(sel,'MAX',lx1,ly1,lz1)
      call dsop(mark,'MAX',lx1,ly1,lz1)
      sw=0.0
      sd=0.0
      cnt=0
      sm_min=1.0d30
      sm_max=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         xx=ym1(i,j,k,e)-xp
         yy=-yp
         zz=xm1(i,j,k,e)-zp
         rr=sqrt(xx*xx+yy*yy+zz*zz)
         call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)
         call physalis_sp_pressure_frame_shift(xx,yy,zz,ps)
         tar(h)=pt+ps
         sw=sw+bm1(i,j,k,e)
         sd=sd+bm1(i,j,k,e)*(tar(h)-pp(i,j,k,e))
         cnt=cnt+1
         sm_min=min(sm_min,rr/aa)
         sm_max=max(sm_max,rr/aa)
      enddo
      enddo
      enddo
      enddo
      sw=glsum(sw,1)
      sd=glsum(sd,1)
      cnt=iglsum(cnt,1)
      sm_min=glmin(sm_min,1)
      sm_max=glmax(sm_max,1)
      if (cnt.le.0.or.sw.le.0.0.or.sm_max.ge.1.0.or.
     $ sm_min.le.0.0) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure geometry',
     $       cnt,sm_min,sm_max,sw
         call exitt
      endif
      shift=sd/sw
      if (mm.eq.0) return
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).gt.0.5) then
            if (base(h).lt.0.5) then
               write(6,*) 'SM FATAL cage/external BC overlap',nid
               call exitt
            endif
            pp(i,j,k,e)=tar(h)-shift
            mark(h)=1.0
         endif
         if (mark(h).gt.0.5) pmask(i,j,k,e)=0.0
      enddo
      enddo
      enddo
      enddo
c     An internal pressure Dirichlet set removes the constant nullspace.
c     Restore the original gauge convention AFTER solving delta p.
      ifvcor=.false.
      if (nid.eq.0.and.istep.eq.1)
     $ write(6,*) 'SM PIN geometry local copies/global extrema',
     $ mm,cnt,sm_min,sm_max
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_rhs_save(r)
      include 'SIZE'
      include 'TOTAL'
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real r(nn),base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      integer n
      n=lx1*ly1*lz1*nelv
      call copy(rhs,r,n)
      call dssum(rhs,lx1,ly1,lz1)
      call col2(rhs,pmask,n)
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_lift_end(dp,h1,h2)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real dp(nn),h1(nn),h2(nn)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      logical oldvc
      integer active
      common /sm_flags/ oldvc,active
      integer n,i,fu
      real rn,bn,err,tol
      n=lx1*ly1*lz1*nelv
      if (active.ne.1) call exitt
c     True assembled free-equation residual, same norm as private
c     hmh_gmres (left scaling is unity in this verified core).
      call axhelm(wk,dp,h1,h2,1,1)
      call dssum(wk,lx1,ly1,lz1)
      call col2(wk,pmask,n)
      call sub2(wk,rhs,n)
      rn=sqrt(max(0.0,glsc3(wk,wk,vmult,n)/volvm1))
      bn=sqrt(max(0.0,glsc3(rhs,rhs,vmult,n)/volvm1))
      err=0.0
      do i=1,n
         if (mark(i).gt.0.5) err=max(err,abs(dp(i)))
      enddo
      err=glmax(err,1)
      tol=max(10.0*abs(param(21)),1.0d-8*bn,1.0d-10)
      if (nid.eq.0) then
         open(newunit=fu,file='sm_pressure_history.dat',
     $    status='unknown',position='append')
         write(fu,'(2I10,1p5e24.15)') istep,mm,time,
     $    rn,bn,err,tol
         close(fu)
      endif
      if (.not.ieee_is_finite(rn).or.
     $ .not.ieee_is_finite(bn).or.
     $ .not.ieee_is_finite(err).or.rn.gt.tol.or.err.gt.1.d-9) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure residual',
     $      istep,rn,bn,err,tol
         call exitt
      endif
      call copy(pmask,base,n)
      ifvcor=oldvc
      active=0
      return
      end

c-----------------------------------------------------------------------
      subroutine sm_post_pressure
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      integer n,e,i,j,k,h,fu
      real sw,sd,mean,err,ss,share,pscale
      n=lx1*ly1*lz1*nelv
      sw=0.0
      sd=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         sw=sw+bm1(i,j,k,e)
         sd=sd+bm1(i,j,k,e)*(pr(i,j,k,e)-tar(h))
      enddo
      enddo
      enddo
      enddo
      sw=glsum(sw,1)
      sd=glsum(sd,1)
      if (sw.le.0.0) call exitt
      mean=sd/sw
      err=0.0
      ss=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         err=max(err,abs(pr(i,j,k,e)-tar(h)-mean))
         ss=ss+bm1(i,j,k,e)*(pr(i,j,k,e)-tar(h)-mean)**2
      enddo
      enddo
      enddo
      enddo
      err=glmax(err,1)
      ss=sqrt(max(0.0,glsum(ss,1)/sw))
c     Continuous pressure must agree at all shared copies. Audit
c     at startup and sparse milestones, not on every iteration.
      share=-1.0
      if (istep.le.3.or.mod(istep,1000).eq.0) then
         call copy(wk,pr,n)
         call copy(rhs,pr,n)
         call dsop(wk,'MAX',lx1,ly1,lz1)
         call dsop(rhs,'MIN',lx1,ly1,lz1)
         call sub2(wk,rhs,n)
         share=glamax(wk,n)
      endif
      pscale=max(1.0,glamax(pr,n))
      if (nid.eq.0) then
         open(newunit=fu,file='sm_pressure_cage_history.dat',
     $    status='unknown',position='append')
         write(fu,'(2I10,1p5e24.15)') istep,mm,time,
     $    ss,err,mean,share
         close(fu)
      endif
      if (.not.ieee_is_finite(err).or.
     $ .not.ieee_is_finite(ss).or.
     $ .not.ieee_is_finite(share).or.
     $ (mm.ne.0.and.err.gt.1.d-8*pscale).or.
     $ share.gt.1.d-8*pscale) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure cage/share',
     $     istep,err,share,pscale
         call exitt
      endif
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_velocity_check
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mi(lx1,ly1,lz1,lelv),mc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mi,mc
      real ub(lx1,ly1,lz1,lelv),vb(lx1,ly1,lz1,lelv)
      real wb(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ ub,vb,wb
      integer e,i,j,k,fu
      real err,emax
      err=0.0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         if (mi(i,j,k,e).eq.1.or.mc(i,j,k,e).eq.1) then
            err=max(err,abs(vx(i,j,k,e)-ub(i,j,k,e)),
     $                  abs(vy(i,j,k,e)-vb(i,j,k,e)))
         endif
      enddo
      enddo
      enddo
      enddo
      emax=glmax(err,1)
      if (nid.eq.0) then
         open(newunit=fu,file='sm_velocity_history.dat',
     $    status='unknown',position='append')
         write(fu,'(I10,1p2e24.15)') istep,time,emax
         close(fu)
      endif
      if (.not.ieee_is_finite(emax).or.emax.gt.1.d-8) then
         if (nid.eq.0) write(6,*) 'SM FATAL velocity cage',
     $      istep,emax
         call exitt
      endif
      return
      end
"""
def prepare(args):
    src=args.previous/"P8_GRAD_FULL"
    require(sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact 9F P8 input manifest")
    rows=verify(src)
    require(len(rows)==165,"unexpected number of inputs")
    require(not args.out.exists(),"out exists; never overwrite")
    args.out.mkdir(parents=True)
    configs={}
    for name,mode in CASES.items():
        d=args.out/name
        d.mkdir()
        for h,s in rows:
            target=d/s;target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/s,target)
        patchfile(d/"SIZE","parameter (lx2=lx1-2)","parameter (lx2=lx1)")
        usr=(d/"set.usr").read_text()
        usr=once(usr,"if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.\n     $    lx2.ne.lx1-2.or.lx1.ne.9) then",
                     "if (ldim.ne.2.or..not.ifaxis.or..not.ifsplit.or.\n     $    lx2.ne.lx1.or.lx1.ne.9) then")
        usr=once(usr,"if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.7\n     $ .or.ly2.ne.7.or..not.ifaxis.or.ifsplit.or.ifstrs)",
                     "if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.9\n     $ .or.ly2.ne.9.or..not.ifaxis.or..not.ifsplit.or.ifstrs)")
        usr=once(usr,"if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.\n     $ lx1.ne.9.or.lx2.ne.7.or.lz1.ne.1) call exitt",
                     "if (ldim.ne.2.or..not.ifaxis.or..not.ifsplit.or.\n     $ lx1.ne.9.or.lx2.ne.9.or.lz1.ne.1) call exitt")
        # Match legacy metadata/initialization checks to actual PLAN4 mode.
        usr=once(usr,"stage23_interior_on = 1",f"stage23_interior_on = {int(mode==2)}")
        usr=once(usr,"stage23_lift_on = 1",f"stage23_lift_on = {int(mode!=0)}")
        usr=once(usr,"if (stage23_interior_on.ne.1) then",
                     f"if (stage23_interior_on.ne.{int(mode==2)}) then")
        usr=once(usr,"if (stage23_lift_on.ne.1) then",
                     f"if (stage23_lift_on.ne.{int(mode!=0)}) then")
        usr=once(usr,"stage23_interior_on.ne.1 .or.\n     $    stage23_lift_on.ne.1) then",
                     f"stage23_interior_on.ne.{int(mode==2)} .or.\\n     $    stage23_lift_on.ne.{int(mode!=0)}) then".replace("\\n","\n"))
        usr=once(usr,"'FATAL STAGE24: interior treatment inactive'",
                     "'SM FATAL interior treatment mode'")
        usr=once(usr,"'FATAL STAGE24: pressure-cage lift inactive'",
                     "'SM FATAL pressure cage mode'")
        usr=once(usr,"if (abs(param(42)-1.0).gt.1.0e-12) then",
                     "if (abs(param(42)).gt.1.0e-12) then")
        usr=once(usr,"'FATAL STAGE31: expected PCG P042=1, got '",
                     "'SM FATAL expected GMRES P042=0, got '")
        usr=once(usr,"'STAGE31 PCG production P042/tol='",
                     "'SM PLAN4 GMRES P042/tol='")
        usr=once(usr,"'STAGE35A LOCALCART PCG MAXIT=10000'",
                     "'SM standard PLAN4 pressure solve'")
        usr=once(usr,"'STAGE31 SPATIAL RESUME: PHYSICS UNCHANGED'",
                     "'SM experimental PNPN; no trace projector'")
        usr=once(usr,"'STAGE27 MEAN-FREE PRESSURE CORE: ACTIVE'",
                     "'SM legacy controls checked; PLAN4 active'")
        usr=once(usr,"      sf_global=iglsum(sf_bad,1)",
                  "      if (maxval(abs(s35pr8(1:3))).gt.1.d6) sf_bad=1\n"
                  "      if (maxval(abs(s35fr8(1:3))).gt.1.d6) sf_bad=1\n"
                  "      if (maxval(abs(s35p8(1:3))).gt.1.d4) sf_bad=1\n"
                  "      if (maxval(abs(s35f8(1:3))).gt.1.d4) sf_bad=1\n"
                  "      sf_global=iglsum(sf_bad,1)")
        # Retain legacy divergence record for compatibility only; it is NOT
        # a physical divergence norm. Wall and exterior sample diagnostics
        # below use actual velocity and its physical derivatives.
        usr += "\n"+F90.replace("__MODE__",str(mode))
        (d/"set.usr").write_text(usr)
        c=d/"ACTIVE_CORE_BK/core"
        drive=(c/"drive2.f").read_text()
        old=next(l for l in drive.splitlines() if re.match(r"^\s*call plan4 \(igeom\)",l,re.I))
        drive=once(drive,old,"         call physalis_pre_plan3_hook(igeom)\n"+old+
                   "\n         call physalis_post_plan3_hook(igeom)")
        (c/"drive2.f").write_text(drive)
        plan=(c/"plan4.f").read_text()
        plan=once(plan,"         call crespsp  (respr)","         call es_audit('P4_BEFORE_P',vx,vy)\n         call crespsp  (respr)\n         call sm_rhs_save(respr)")
        plan=once(plan,"         call add2    (pr,dpr,ntot1)","         call sm_lift_end(dpr,h1,h2)\n         call add2    (pr,dpr,ntot1)")
        plan=once(plan,"      call bcdirpr (pr)","      call bcdirpr (pr)\n      call sm_lift_begin(pr)")
        plan=once(plan,"         call ortho   (pr)","         call ortho   (pr)\n         call sm_post_pressure")
        plan=once(plan,"         call opadd2       (vx,vy,vz,dv1,dv2,dv3)","         call opadd2       (vx,vy,vz,dv1,dv2,dv3)\n         call sm_velocity_check\n         call es_audit('P4_AFTER_U',vx,vy)\n         call physalis_restore_cage_mask(v1mask,v2mask,v3mask)")
        (c/"plan4.f").write_text(plan)
        gm=(c/"gmres.f").read_text()
        # There are multiple GMRES routines: patch only the equal-order one.
        start=gm.index("      subroutine hmh_gmres(")
        stop=gm.index("      subroutine set_overlap2",start)
        sub=gm[start:stop]
        old="            call ortho        (z_gmres(1,j)) ! Orthogonalize wrt null space, if present"
        sub=once(sub,old,old+"\n            call col2(z_gmres(1,j),pmask,n)")
        gm=gm[:start]+sub+gm[stop:]
        (c/"gmres.f").write_text(gm)
        sl=(d/"set.slurm").read_text()
        sl=once(sl,"#SBATCH --job-name=SN9F_P8","#SBATCH --job-name=SN9M_"+name.removeprefix("P8_PNPN_"))
        sl=once(sl,"echo \"QI original Physalis cold-start, steps=40000, ranks=16\"",
                   "echo \"SM PNPN PLAN4 experimental cold-start, mode="+str(mode)+", ranks=16\"")
        sl=once(sl,"test -s es_surface_history.dat || fail \"missing live wall/PCORR diagnostics\"",
                   "test -s es_surface_history.dat || fail \"missing live wall diagnostics\"\n"
                   "test -s sm_pressure_history.dat || fail \"missing true pressure residual\"\n"
                   "test -s sm_pressure_cage_history.dat || fail \"missing applied pressure cage check\"\n"
                   "test -s sm_velocity_history.dat || fail \"missing applied cage check\"")
        (d/"set.slurm").write_text(sl)
        cfg=json.loads((d/"sf_config.json").read_text())
        cfg.update(formulation="PNPN",pressure_order=8,stage9m_mode=mode,
                   pressure_treatment=["free","inner_cage","inner_cage_and_frozen_interior"][mode],
                   source_case="9F P8_GRAD_FULL",exact_trace_constraint=False,
                   status="experimental_unvalidated_MPI")
        dump(d/"sf_config.json",cfg)
        (d/"QH_READY").write_text("Stage9M experimental PNPN; no exact trace constraint\n")
        (d/"QH_INPUT_SHA256.txt").write_text("".join(sha(d/s)+"  "+s+"\n" for h,s in rows))
        configs[name]=cfg
    dump(args.out/"QH_PAIR.json",configs)
    # Save reference common-coordinate velocity fields for independent comparison.
    for step in (20000,40000):
        files=sorted(src.glob(f"stage37_samples_r*_t{step:06d}.dat"))
        require(len(files)==16,"missing 9F common coordinate records")
        import numpy as np
        a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
        a=a[np.argsort(a[:,0])]
        require(a.shape[1]==13 and np.all(np.isfinite(a)) and len(np.unique(a[:,0]))==len(a),"bad reference samples")
        require(np.count_nonzero(np.hypot(a[:,3],a[:,4])>=1.3)==4634,"reference exterior point count changed")
        np.savetxt(args.out/f"sm_reference_t{step:06d}.dat",a,fmt="%.17e")
    (args.out/"SM_REFERENCE_SHA256.txt").write_text("".join(
        sha(args.out/f"sm_reference_t{step:06d}.dat")+"  "+f"sm_reference_t{step:06d}.dat"+"\n"
        for step in (20000,40000)))
    (args.out/"QH_PAIR_READY").write_text(sha(args.out/"QH_PAIR.json")+"\n")
    check(args.out)
def check(root):
    require(sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    for h,s in readmanifest(root/"SM_REFERENCE_SHA256.txt"):
        require(sha(root/s)==h,"reference sample checksum")
    configs=json.loads((root/"QH_PAIR.json").read_text())
    require(set(configs)==set(CASES),"wrong cases")
    for name in CASES:
        verify(root/name)
        print(name,"CHECKSUM PASS")
    return configs
A=0.005
NU=1e-4
def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    import numpy as np
    from numpy.polynomial.legendre import Legendre
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    require(np.all(s>1e-12),"singular Lamb evaluation")
    mu=z/s; st=r/s
    ur=np.zeros_like(s); ut=ur.copy(); pr=ur.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(3,2),1):
        L=Legendre.basis(n)
        norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu); dY=-norm*st*L.deriv()(mu)
        a1=n*(n+3)/(2*(2*n+3))*s**(n+1)
        a2=.25*n*(n-2)*s**(-n)
        a3=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        b1=n*(n+1)*s**(n-1)
        b2=.5*n*(n-2)*(2*n+1)*s**(-n)
        b3=-.5*n*n*(2*n-1)*s**(-n-2)
        ar=a1/(n+3)-a3/n-.25*n*s**(-n)
        br=b1/(n+1)-b3/n-.5*n*(2*n+1)*s**(-n)
        at=(a1+a2+a3)/(n*(n+1))
        bt=(b1+b2+b3)/(n*(n+1))
        ur+=NU/A*(ar*P+br*F)*Y
        ut+=NU/A*(at*P+bt*F)*dY
        pr+=NU**2/A**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P
                    -n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    out=np.stack((ur*mu-ut*st,ur*st+ut*mu),axis=-1)
    return np.concatenate((out,pr[...,None]),axis=-1) if pressure else out

def drag(c):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    q,w=leggauss(128); r=np.sqrt(1-q*q)
    p=lamb(q,r,c,True)[:,2]
    p-=np.average(p,weights=w)
    h=5e-5
    grad=sum(k*lamb(q*(1+i*h),r*(1+i*h),c)
        for i,k in enumerate([-25,48,-36,16,-3]))/(12*h*A)
    tau=NU*(-r*grad[:,0]+q*grad[:,1])
    normal=2*NU*(q*grad[:,0]+r*grad[:,1])
    cp=float(4*np.dot(w,-p*q)); cv=float(4*np.dot(w,normal*q-tau*r))
    return {"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}


def analyze(root):
    import numpy as np
    cfg=check(root); result={}
    for name,mode in CASES.items():
        d=root/name; r={"mode":mode,"completed":(d/"QH_COMPLETE").is_file()}
        try:
            f=d/"es_surface_history.dat"
            rows=[l.split() for l in f.read_text().splitlines() if l.startswith("FINAL ")] if f.exists() else []
            if rows:
                x=rows[-1];r.update(step=int(x[1]),time=float(x[2]),Un_rms=float(x[3]),Ut_rms=float(x[4]),Un_max=float(x[5]),Ut_max=float(x[6]),mean_Un=float(x[7]))
                r["surface_vector_rms"]=(r["Un_rms"]**2+r["Ut_rms"]**2)**.5
            for k,fname in [("pressure","sm_pressure_history.dat"),("pressure_cage","sm_pressure_cage_history.dat"),("velocity","sm_velocity_history.dat")]:
                f=d/fname
                if f.exists():
                    a=np.loadtxt(f,ndmin=2)
                    r[k+"_last"]=a[-1].tolist()
                    r[k+"_max_abs_cols"]=np.max(abs(a),axis=0).tolist()
            for step in (20000,40000):
                files=sorted(d.glob(f"es_native_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>150])
                    a=a[np.argsort(a[:,1])];w=a[:,3]/2
                    require(len(a)==131 and np.isclose(w.sum(),1),"wall quadrature")
                    dp=a[:,8]-a[:,9];dp-=np.dot(w,dp)
                    mu=a[:,2]; st=np.sqrt(np.maximum(0,1-mu*mu))
                    pwall=a[:,8]-np.dot(w,a[:,8])
                    cp=float(8*np.dot(w,-pwall*mu))
                    cv=float(8*np.dot(w,(a[:,11]+a[:,8])*mu-a[:,10]*st))
                    r[f"wall_{step}"]={"div_rms":float(np.sqrt(w@(a[:,12]**2))),
                        "pressure_mismatch_rms":float(np.sqrt(w@(dp**2))),
                        "shear_rms":float(np.sqrt(w@(a[:,10]**2))),
                        "SEM_surface_stress_diagnostic":{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}}
                files=sorted(d.glob(f"stage37_samples_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
                    a=a[np.argsort(a[:,0])]
                    b=np.loadtxt(root/f"sm_reference_t{step:06d}.dat",ndmin=2)
                    require(a.shape==b.shape and np.max(abs(a[:,:5]-b[:,:5]))<1e-8,"reference coordinates mismatch")
                    # stage37 format gid step time z/a R/a Uz Ur ...
                    mask=np.hypot(a[:,3],a[:,4])>=1.3
                    w=a[mask,4];du=a[mask,5:7]-b[mask,5:7]
                    rms=np.sqrt(np.sum(w[:,None]*du**2,axis=0)/w.sum())
                    div=a[mask,8]+a[mask,11]+a[mask,6]/(A*a[mask,4])
                    db=b[mask,8]+b[mask,11]+b[mask,6]/(A*b[mask,4])
                    r[f"exterior_difference_vs_9F_{step}"]={"count":int(mask.sum()),
                        "axial_rms":float(rms[0]),"radial_rms":float(rms[1]),
                        "vector_rms":float(np.linalg.norm(rms)),
                        "candidate_div_rms":float(np.sqrt(np.dot(w,div**2)/w.sum())),
                        "reference_9F_div_rms":float(np.sqrt(np.dot(w,db**2)/w.sum())),
                        "scope":"sample grid, not exact volume quadrature; 9F is not BF"}
            # Actual committed active Lamb coefficients; force formula
            # follows Stage9F's axisymmetric mode-1 convention.
            f=d/"ne_coeff_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                r["coefficient_last_rows"]=a[-3:].tolist()
                for step in (20000,40000):
                    c=a[a[:,0]==step]
                    if c.shape==(3,8) and np.array_equal(c[:,1],[1,2,3]):
                        cd=drag(c[:,6:8])
                        r[f"Lamb_drag_{step}"]=cd
                        if step==20000:
                            bf={"Cd_pressure":0.5119577047717532,
                                "Cd_viscous":0.5766151366409902,
                                "Cd":1.0885728414127434}
                            r["BF_P24_t0p4_Cd_reference"]=bf
                            r["BF_Cd_relative_errors_t0p4"]={k:(cd[k]-v)/v for k,v in bf.items()}
            if rows:
                r["no_slip_screen"]=bool(r["Un_rms"]<=1e-4 and r["Ut_rms"]<=1e-4
                                         and r["Un_max"]<=1e-3 and r["Ut_max"]<=1e-3)
            f=d/"stage37_convergence_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                if a.shape[1]==13:
                    r["CFL_max"]=float(np.max(a[:,10]))
            f=d/"qh_runtime.log"
            if f.exists():
                r["last_runtime_lines"]=f.read_text(errors="replace").splitlines()[-30:]
        except Exception as e: r["analysis_error"]=str(e)
        r["physical_improvement_proven"]=False
        result[name]=r
        print(name,r.get("step"),r.get("surface_vector_rms"),r.get("analysis_error",""))
    dump(root/"sm_audit.json",result)
def collect(root,archive):
    check(root);require(not archive.exists(),"archive exists")
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__),arcname=Path(__file__).name)
        for f in root.iterdir():
            if f.is_file(): t.add(f,arcname=str(Path(root.name)/f.name))
        for name in CASES:
            d=root/name
            for f in d.iterdir():
                if f.is_file() and (f.name.startswith(("sm_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","stage23_","stage27_","stage33c_","stage19_","stage24_","qh_","slurm_","QH_","set0.f")) or f.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")):
                    t.add(f,arcname=str(Path(root.name)/name/f.name))
            for f in ("drive2.f","plan4.f","gmres.f"):
                t.add(d/"ACTIVE_CORE_BK/core"/f,arcname=str(Path(root.name)/name/"ACTIVE_CORE_BK/core"/f))
    print(archive,archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest="action",required=True)
    q=s.add_parser("prepare");q.add_argument("--previous",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    for act in ("check","analyze","collect"):
        q=s.add_parser(act);q.add_argument("--out",type=Path,required=True)
        if act=="collect":q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":analyze(a.out)
    else:collect(a.out,a.archive)
if __name__=="__main__":main()

```

---

# Historical appendix — prior handover, original text retained

**CAUTION: The old document below is archival. Any old instruction to run Stage2C-7C-R, enriched/global exact constraint, or old MPI policy is superseded by the latest sections above. It remains here so no prior research record is lost.**

# NekPhysalis 연구 인수인계 기록 — 2026-12-01

> 다음 ChatGPT 대화에 이 Markdown 파일을 첨부하고 “이 문서를 읽고 Stage 2C-7C-R의 결과부터 계속 진행하라”라고 요청하면 된다. 이 파일은 현재까지의 연구 대화, 실제 실험 결과, 실패 및 수정 이력, 실행 방법, 설계 결정과 앞으로의 계획을 합친 기술 인수인계 기록이다. 원문 대화 전체를 시스템에서 직접 내보낸 transcript는 아니다. 확인 가능한 대화 기록 및 파일을 기반으로 작성했으며, 이전에 보고된 수치와 이번에 다시 확인한 원본 audit를 구분한다.

## 0. 다음 대화에서 가장 먼저 읽을 사항

- 최신 완료된 HPC 실행: `ENRICHED_GLOBAL_SOLVER_RESULTS.tar.gz`, Stage 2C-7C, 6400 elements, 8 MPI, 0 CFD steps. **Helmholtz PASS, pressure FAIL.**
- 최신 개발 코드: `NekPhysalis_enriched_pressure_recovery.py` (Stage 2C-7C-R). Hybrid native SEMG + viscous pressure mass + local cut-patch Schur preconditioner. 로컬 mock/fixture 테스트 완료, **실제 HPC 결과는 아직 없음**.
- 다음 사용자가 보내야 할 archive: `ENRICHED_PRESSURE_RECOVERY_RESULTS.tar.gz`. 이미 실행했으면 재실행 요구하지 말고 실제 결과부터 분석한다.
- 기존 A03 및 N13은 동결/보존한다. 신규 case로만 작업한다.
- **Diagnostic 및 1000 steps 이하 short run은 ccmt account/QoS, 8 MPI ranks. Full run은 기존 16 MPI ranks, 별도 account/QoS/partition 지정 없음. `--partition=ccmt` 절대 사용하지 않는다.**
- Moving particle 실험은 현재 금지/연구 범위 밖이다. uniform fixed background mesh는 미래 moving-particle/3D 확장 때문에 반드시 유지한다.
- Original analytical Lamb를 polynomial로 대체하거나 direct forcing IBM으로 돌아가지 않는다.
- 아직 global enriched production CFD가 구현/검증된 것은 아니다. 실제 압력 solver, zero-divergence projection, derivative/traction, feedback 및 temporal integration이 남았다.
- No-slip machine precision은 approximation space의 설계 성질이지, 그 자체로 정확한 momentum/pressure/drag 또는 실제 물리적 leakage 개선의 증거가 아니다.

## 1. 연구 목표와 사용자의 요구

사용자는 NekIBM을 대체할 original Physalis 기반의 Nek5000 spectral element CFD solver를 개발 중이다. 현재 2D axisymmetric stationary sphere, 향후 3D NekRS 및 moving particle을 염두에 둔다. 지금은 stationary particle에 집중하고 offset/moving 시험을 하지 않는다. Uniform mesh를 유지하면서 Original Lamb analytical solution을 Navier–Stokes operator에 일관되게 연결해야 한다. Artificial direct forcing, 표면값 사후 덮어쓰기, polynomial 대체는 최종 방향이 아니다.

초기 질문은 U20의 P-convergence 그래프가 Cd만 보여준다는 것이었다. P3,5,6,8,10,12에 대해 정확한 입자 표면 s=a에서 penetration, tangential slip, normal/tangential velocity, squared values, kinetic energy/TKE, pressure error, stress/traction 및 angular distribution을 보고 싶었다. s/a=1.05,1.14,1.3에서 평가한 것을 s=a 결과로 대체하면 안 된다. Body-fitted reference와 비교하는 것도 목표이다.

답변은 한국어, 기술적이고 직접적으로. 실제 실행 가능한 .py와 terminal 명령 제공, 기존 데이터로 충분하면 full CFD를 반복하지 않음. 실패 원인을 원본 source/log로 추적, 계산을 하지 않았으면 했다고 하지 않음. 모든 허용오차와 설계 선택을 명시. NekDoc, Nek5000 GitHub, 필요시 Users Group 출처를 제공. 새 채팅에서 경로/조건을 다시 물을 필요 없음.

### 1.1 물리량의 정의와 비교 원칙

축대칭 좌표 z,R, 중심 z0=0, s=sqrt(z²+R²), mu_angle=cos(theta)=z/s (dynamic viscosity mu와 구분).
- n=(cos(theta),sin(theta)), t=(-sin(theta),cos(theta)); u_n=u_z cos(theta)+u_R sin(theta), u_t=-u_z sin(theta)+u_R cos(theta). Tangential sign convention 명시.
- Surface mean = (1/2) integral_{-1}^{1} f dmu_angle. RMS=sqrt(mean(u²)), MSE=mean(u²), physical L2=sqrt(4 pi a²)*RMS. Uinf=1인 현재 case에서 무차원 velocity와 수치상 같지만 단위 명시.
- Net flux integral u_n dS와 absolute leakage flux integral |u_n| dS는 별개. Net flux 상쇄 가능.
- Instantaneous KE=|u|²/2; TKE는 충분한 시간 통계의 fluctuation이고 정상 축대칭 유동의 순간 KE와 혼동하지 말 것.
- Pressure gauge-free 비교는 동일 가중 평균 제거 후 수행. Solver의 pressure nullspace와 후처리 gauge-free 비교는 서로 다른 문제.
- Stress sigma=-pI+mu(grad u+grad u^T); t=sigma n. Axisymmetric hoop term 포함. Traction의 gauge와 방향 일치. Drag는 실제 표면 traction 적분 및 Cd=Fz/(0.5 rho Uinf² pi a²), 기존 legacy force와 구분.
- Original Physalis analytical physical inner field는 no-slip을 이미 만족할 수 있다. Background SEM trace 및 fictitious solid 내부의 nonzero velocity만으로 실제 fluid leakage를 단정하지 않는다. 사용자는 nevertheless solver representation과 exterior coupling을 개선하려 한다.
- BF와 NP의 checkpoint 시간이 다르며 steady 수렴을 별도로 확인해야 한다.

## 2. 프로젝트, 경로, 실행 규약

Repository: https://github.com/jungyun-kim-uf/NekPhysalis ; frozen branch `2d-pnpn2-baseline`.
HPC run root:
```
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/
```
Stage 1 공통 작업 위치 (공백 없음):
```
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation
```
Baseline U20:
```
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED
```
Old Q6 diagnostic:
```
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI
```
BF:
```
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24
```

### 2.1 Reference configuration

| Parameter | NekPhysalis |
|---|---|
| Dimension | 2D axisymmetric, no swirl |
| Particle | stationary sphere, a=0.005 m, z0=0 |
| rho, mu, Uinf | 1, 0.0001, 1 |
| Re=2a Uinf/nu | 100 |
| Grid | 160 x 40 = 6400 affine uniform elements; h/a=1 |
| Domain | z/a=-72..88; R/a=0..40 |
| SEM | PNPN−2, P6 primary, P3/5/8/10/12 convergence |
| Velocity nodes per element | 7x7=49 |
| Pressure | Q4, 5x5=25, discontinuous |
| Time | BDF2, dt=2e-5 s, 40000 steps, t=0.8 s |
| Output | writeInterval=10000, final set0.f00004 |
| Lamb | HN3, n=1..3, extraction q/a=1.14 |
| Baseline mode | 1008, Uout-S1/Pin-S1 |
| Native flags | IFAXIS=T, IFSTRS=F |
| Full-run ranks | 16 (older baseline audit runs had other ranks) |

BF reference: Re100 P24, 714 elements, dt=2e-6, step200000, t=.4. Final `set0.f00004`. BF surface geometry max offset/a 8.07684e-8. BF t=.3→.4 velocity RMS .00104302168, gauge-free pressure RMS 6.6414e-6. Local temporal uncertainty, surface shear/pressure convergence still need checking; not a guaranteed exact solution.

### 2.2 Slurm — user corrected earlier assistant mistake explicitly

Diagnostic and <=1000 steps:
```bash
#!/bin/bash
#SBATCH --account=ccmt
#SBATCH --qos=ccmt
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
```
Full run:
```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
```
Do not set partition=ccmt. Account/QoS only for short/diagnostic. Update launcher, rank validation and SIZE together. For 8 ranks, prior generator used `lpmin=8`, `lelg=10000`, `lelt=lelg/lpmin+8=1258`. Average elements per rank=800; actual local maximum must fit. Preserve original build/core; don't delete active build while running. Existing directories are immutable inputs; use new output directory for repeated tests.

## 3. Baseline/Q6 history — why the project changed direction

### 3.1 Early surface postprocessing and Q6

Initial postprocessing revealed nonzero raw SEM surface slip. Early discussion incorrectly risked identifying it directly as leakage, then corrected by studying original Physalis physical-field definition and source. Q6 examined actual cage-node mapping, BC enforcement, pressure correction, pressure-lift/gauge, pre/post coefficient update, fictitious interior and near exterior nodes.

Original U20 cage is not the physical surface s=a. The imposed Lamb cage values may be changed by projection. Pressure cage residual initially appeared large due to pressure constant offset; compare gauge-free pressure. Geometry identification must use actual native nodes, not assumed ideal GLL nodes. Native axis elements have GLJ radial velocity nodes, output is remapped to GLL; Pymech `elem` is indexed by global ID, not by zipping with `elmap`.

Relevant outputs: `Q6diag_actual_velocity_GLL_map.csv`, `Q6diag_actual_pressure_GLL_map.csv`, `Q6diag_PCORR_actual_node_changes.csv`, `Q6diag_velocity_stage_changes.csv`, `Q6diag_velocity_phase_metrics.csv`, `Q6diag_pressure_phase_metrics.csv`, `Q6diag_pressure_enforcement_changes.csv`, `Q6diag_near_exterior_GLL.csv`, `Q6diag_validation.json`.

Historical Q6 path/name mentioned 64 MPI but actual diagnostic was 8 MPI. Stale expected rank count (64) must not override actual logs and files. User had encountered missing archive/script/path issues; closure tools evolved through v2, v3, v4, v4_1, v4_2 to correct source, phase, field mapping and input provenance.

### 3.2 Baseline closure/freezing

Scripts: `NekPhysalis_baseline_verification.py`, `NekPhysalis_baseline_closure.py`, `_v2.py`, `_v3.py`, `NekPhysalis_baseline_freeze_v4.py`, `_v4_1.py`, `_v4_2.py`. See attached inventory at end.
Actual V4_1 audit: NOT_CLOSED formally; several manual review/blocked conditions. Baseline later frozen for development, not a claim that every validation passed.
- PCORR recomputation PASS.
- Final interior constrained velocity residual 6.531989e-9, final cage residual 5.236398e-8.
- Peak transient cage RMS 2.4775082 (baseline known limitation).
- Pressure raw residual .06708926232, gauge-free 1.582311e-17 (absolute pressure units).
- P6 force relative reproducibility 1.300617e-7, coefficient vector relative 2.5708341e-7.
- P6 field all velocity RMS 9.93855e-10, exterior 9.93106e-10, interior 1.73899e-8; gauge-free pressure RMS 3.82403e-8 all, 3.81945e-8 exterior, 8.37274e-7 interior.
- Actual GLL field crosscheck RMS 9.3115e-17, coordinate difference 1.80203e-18, shared copy discrepancy 5.46721e-16.
- Source provenance V4 initially reported 115/115 differences (path/input issue); V4_1 2/115 differences, review still required.
- V4_1 Stage38 logged three-way 0/42 blocked; BASELINE_FINAL later 42/42 complete, 0 issues; phase and BF time remain review.
- BF time mismatch and physical leakage causality remain limitations.

P-convergence raw SEM surface RMS (previous reported values):
| P | Normal | Tangential |
|---|---:|---:|
|3|.0115585|.1475294|
|5|.0075396|.0883101|
|6|.00325897|.09917296|
|8|.00445565|.03732929|
|10|.002625997|.06073525|
|12|.00196542|.02985260|

Nonmonotonic, not enough to infer physical leakage or guarantee spectral convergence.

### 3.3 Stage38 data layout and source

`stage38_rings_r%05d_t%06d.dat`: ringID thetaID step time s/a mu_angle GLweight z/a R/a Uz Ur pGlobal UzLamb UrLamb pLamb dUz_dz dUz_dR dUr_dz dUr_dR rc (20 columns; 3I9 16e24.15 I2).
Analytical routines in actual `set.usr`: `s35ad_axisym8_vel` (historical lines 15384–15481), `s35ad_axisym8_press` (15482–15517). Line numbers vary after patches; inspect source rather than assume. HN3 uses n1..3.
History file `stage37_convergence_history.dat`: step time dt Fz_legacy coeff_resid cage_u_res cage_p_res div_norm P10_active Phi10_active CFL P10_raw Phi10_raw. `stage35AD_signature.dat` includes step/time/norms/P1..8/Phi1..8.
Always match coefficient phase, timestep, geometry and pressure gauge.

## 4. Stage 1 — temporal constraint preservation

Scripts: `NekPhysalis_stage1_prepare.py`, `NekPhysalis_stage1_parallel.py`, `NekPhysalis_stage1_clean.py`, `NekPhysalis_stage1_full_run.sh`. Source cases `STAGE1_FULL_RUNS/A00_BASE`, `A01_CORRECTION_ONLY`, `A03_CONSISTENT`. A02 Schur-only failed at step8.
- A00 original baseline.
- A01 correction-only mask.
- A02 Schur-only mask (unstable).
- A03 same free mask F in `cdabdtp` (navier1.f, zbi_kind=0) and `incomprn` (induct.f, zbi_kind=1). Mode 1008, consistent pressure projection. Preserve as temporal reference.

| Metric | A00 | A01 | A03 |
|---|---:|---:|---:|
| Peak cage pressure-correction residual | 2.477508 step3 | 0 | 0 |
| Exterior weak divergence peak first 100 steps | 2.056e-11 | 3.926e-5 | 1.978e-11 |
| Global divergence peak | 4.446e-5 | 4.002e-5 | 8.098e-6 |
| Final Fz legacy | 4.002718140e-5 | — | 4.002718053e-5 |
| Solver time s | 784.476 | — | 1040.47 |

A01/A03 cage correction zero across 45 sampled checkpoints through step40000. A03 vs A00 final global velocity RMS 1.620e-8 and gauge-free pressure 2.736e-7. A03 cost +32.6%. A03 POST_COEFF_UPDATE peak .031682, final1.319e-8: a separate target phase issue. t=.6→.8 velocity change .00688; not demonstrated steady. Full-time divergence verification remains pending.
A03 final field SHA256 `85387a251d728f745bed147a831ee82d7d8b6ffd8d57859c89c6798580b80a4e`; usr `3a569dd3f5bbd88b741c0d7b8d369ec4aa45a7ed0cd9b472ca9da37fb860385d`.
PNPN (pressure equal order) considered later, PLAN4 pressure-first; same velocity representation will not automatically eliminate spatial slip.

## 5. Stage 2A — spatial root cause

### 5.1 Cage expansion failure (exploratory, not formal Stage2)

`NekPhysalis_stage2_surface.py`: B00_S1 mode1008, B01_C2 mode1064, B02_C3 mode1078 (Pin-S1). C3 diverged; C2 cage/sample overlap, pressure iterations 660–685; max cage radius1.19238a exceeds q=1.14a. Abandoned simple cage expansion.

### 5.2 Root cause D-series

`NekPhysalis_stage1_root_cause_analysis.py`; `STAGE1_ROOT_CAUSE_RESULTS.tar.gz`, refined `STAGE1_ROOT_CAUSE_REFINED_RESULTS.tar.gz`.
D0 exact Lamb; D1 pure continuation blocked because singular center is in both cut elements; D1R regularization cutoffs .25,.5,.75 worse; D2 zero interior + Lamb exterior nodal representation; D3 actual CFD SEM.

A03 768 GL:
| Case | normal RMS | tangential RMS |
|---|---:|---:|
| D0 | 1.542e-17 | 3.927e-16 |
| D2 | .00258551 | .09878769 |
| D3 | .00325871006 | .09917292243 |
| D3-D2 | .00394064 | .00415482 |

A00 nearly identical. Tangential squared decomposition: representation .009759007 (99.22% of total under this decomposition), coupling .00001726251, cross .00005899868, total .009835269. Normal terms 6.684863e-6,1.552863e-5,-1.159430e-5,total1.061919e-5. Tangential weighted D2/D3 correlation .99912657. This is evidence about representation under the constructed decomposition, not a causal proof.
D3 normal max .01225579 theta157.10°, tangent max .20471969 theta131.57°. Net flux -4.319666e-8; L2 normal5.775913e-5 tangent1.757794e-3. Gauge-free pressure SEM .183231 Lamb .195823 diff .137809. Shear SEM .037920 Lamb .106953 diff .071830; normal traction diff .136811.
Runtime crosscheck FAIL: max velocity .0093711, gauge-free pressure .4563824. Ring1.05 velocity RMS .001692 pressure .062735; 1.14 .001119/.017463. Lamb Python vs Stage38 max vel2.22e-14 pressure3.44e-15; native remap round trip2.22e-16. This triggered native audit.

### 5.3 Spatial representation R-series

`NekPhysalis_spatial_representation_study.py`; `STAGE1_SPATIAL_STUDY_RESULTS.tar.gz`. 48–768 GL, 64 fit points, rcond1e-6, q lock1.14.
| Case | normal RMS | tangent RMS | strong div s^-1 | shear mismatch | max node change |
|---|---:|---:|---:|---:|---:|
| R00 actual | .003258710 | .09917292 | 41.54235 | .07182974 | — |
| D2 | .002585510 | .09878769 | 36.92128 | .07179569 | — |
| R01 regular extension | .07025719 | .00808606 | 462.728 | .01484832 | 3.147839 |
| R02 gradient match | .004542274 | .01098987 | 46.67132 | .01674606 | .903035 |
| R03 solenoidal interior | .005366744 | .01346175 | 47.72088 | .02024492 | 1.645758 |
| R05-I interior-only SVD | .0005860191 | .0009549857 | 6717.655 | 1.150269 | 170.6772 |
| R05-N near-surface SVD | 8.320607e-8 | 7.805327e-8 | 51.72029 | .06178735 | .1894271 |

R05-I rejected. R05-N 73 nodes, ranks37/35, conditions241426.8/170292.7; max normal1.771431e-6, tangent9.301664e-7, pole normal2.243736e-6; exterior node change .1720838, locked nodes0. Locking nodes outside q does not lock interpolated q.
R04 continuous blend `(1-b)uL+b u_h` gives exact wall roundoff and wall div7.363e-7/shear mismatch1.45e-17 by construction, not a CFD solution.
R04 strong div at s/a [1,1.001,1.01,1.05,1.10,1.14,1.20,1.30] = [7.363e-7,.2008413,2.203654,15.942,35.73923,16.94592,18.14931,16.34184]; A03 [41.54235,42.17974,38.15854,27.24712,24.56994,16.94592,18.14931,16.34184].
R04 velocity change rings1.01 .07098304,1.05 .009046,1.10 .004391, >=1.14 zero. R05-N changes .095183,.0740445,.0430881,.022188,.00648582,.00198922 at 1.01,1.05,1.10,1.14,1.20,1.30. R02/R03 changes at1.14 .016584/.017362.
R06 solenoidal streamfunction blend proposed; R07 direct offgrid constraint rejected as IBM-like.

## 6. E/F full-run experiments — polynomial approach rejected

### 6.1 E-series exact surface
`NekPhysalis_exact_surface_full_runs.py`, `EXACT_SURFACE_FULL_FIELDS_RESULTS.tar.gz`.
Two actual cut elements E72/E73 are affine [-a,0] and [0,a] x [0,a], origin corner in both, outer radius sqrt2 a. All velocity DOFs in cut elements assigned regular polynomial streamfunction Psi=Y²g²Q(Z,Y), Z=z/a,Y=R/a,g=Z²+Y²−1, pressure polynomial wall match, HN3 fit. This is not the original Lamb solution.
- E03–06 P6 diverged at steps24–26; E08 P8 step17; E10 P10 step20; E12 build failed. Surface roundoff no-slip even for diverging cases.
- E00 S1 q1.14 normal/tangent .00325879/.09917293; E00N native q1.14 .00321382/.09887449; E01 P6 S1 q1.6 .00357038/.08627627; E02 q1.8 .00397837/.07812366.
- Native extraction alone only slightly improves surface trace.

### 6.2 F-series
`NekPhysalis_F_coupling_full_runs.py`, `F_COUPLING_INTERIM_FIELDS_RESULTS.tar.gz`, 10 cases P6 q1.6.
F01–05 diverged beta=.01. F06/07/08 polynomial beta=.001 or ramp .01 completed40000:
| case | normal RMS | tangent RMS | shear RMS |
|---|---:|---:|---:|
|F06|2.081e-17|1.838e-16|.040909|
|F07|2.388e-17|1.866e-16|.040909|
|F08|3.128e-17|2.523e-16|.056142|
|F09 original Lamb full patch beta=.001|.001854|.08303|.034311|

A03 SEM shear .037920 vs Lamb .106953; no validated BF comparison. User agreed abandon polynomial replacement as main Track A. A stable polynomial solution is not proof of original Physalis correctness.

## 7. Stage 2B — Original Lamb and native operator audit

### 7.1 Original Lamb offline operator analysis

`NekPhysalis_original_lamb_operator_analysis.py`, `ORIGINAL_LAMB_OPERATOR_RESULTS.tar.gz`.
A03 unique cage nodes17, element-local30, inside60; axis elements160. 384 GL: SEM normal .003259 tangent .09917; Lamb1.731e-17/3.354e-16. Lamb div1.397e-9, numerical Stokes axial8.168e-7 radial5.765e-7.
Cage tangential .152590, free .056780, solid ~0; squared terms .02328380+.00322397−.01667250=.00983527. Normal cage .012391, free .011632. SEM–Lamb gradient RMS245.94,544.75,264.42,261.04; Laplacian1.401e6,1.117e6. Extraction support normalized abs basis solid8.412%, cage13.91%, free77.678% — not error fractions.
An offset sweep of 21 points with frozen coefficients was performed historically; user corrected direction: no further moving/offset work now. Interior continuation not helpful.

### 7.2 Native audit

`NekPhysalis_native_operator_audit.py`, `_v2.py`, `NATIVE_OPERATOR_AUDIT_RESULTS.tar.gz`; case `NATIVE_OPERATOR_AUDIT/N00_A03_SNAPSHOT`, numSteps=0, snapshot set0.f00004, `NA_COEFF.dat`, 16 MPI historically. Compile collision `pm` COMMON fixed to `na_pm`; private build exists error: only after job done remove new case `.nek_uniformmesh`, `obj`, `nek5000`, `set.f` if rebuilding (never original).
Actual stored/native velocity max2.3e-15; native vs findpts velocity max at s/a=1,1.05,1.1,1.14,1.2,1.3,1.5: .018608,.009371,.006423,.005361,.003651,.002341,.000737.
Stored/native GL pressure max3.73e-14; stored/mapped gauge-free max1.00270 at wall, findpts/mapped .008757, findpts/native1.01146; extraction gauge-free max .08316. Restart reconstructed pressure caveat: original output-before native pressure DOF not directly saved.
48 GL native wall normal/tangent .00326308/.09917377 vs findpts .00312424/.09841914. `opdiv` unmasked E72 L2 3.167e-7 E73 1.442e-7; manufactured zero interior/Lamb exterior2.861e-7/7.616e-8 (cutoff4a affects distant). Audit calls gradm1,opdiv,opgradt,ophx,mappr; not assembled constrained Schur/timestep operator.

## 8. Stage 2C-1 — Native extraction full runs

`NekPhysalis_native_extraction_full_runs.py`, `NATIVE_EXTRACTION_FULL_FIELDS_RESULTS.tar.gz`. N10 A03 reused; N11 native velocity legacy pressure; N12 legacy velocity native pressure; N13 both native. Actual `es_native_extract(s35ng,s35gx,s35rs,ne_z,ne_r,ne_p)` inside `s35ad_axisym8_update` replaces s35uz/s35ur and/or s35pp. Physical-coordinate native Lagrange on affine mesh, unique owner; paired findpts diagnostic.
128 GL wall plus poles/equator every timestep, `es_surface_history.dat`; native details at 1,10000,20000,30000,40000; `ne_samples.dat`, `ne_coeff_history.dat`. All 3 completed40000 steps, t=.8000000000005185, malformed0.

| Case | normal RMS | tangent RMS | normal MSE | tangent MSE | normal L2 | tangent L2 |
|---|---:|---:|---:|---:|---:|---:|
|N11|.00325024174|.09905835061|1.05640714e-5|.00981255682|5.76090349e-5|.00175576355|
|N12|.00322213642|.09898698537|1.03821631e-5|.00979842327|5.71108811e-5|.00175449863|
|N13|.00321381586|.09887448766|1.03286124e-5|.00977616431|5.69634029e-5|.00175250466|

N13 max normal .01194603 tangent .20400846; peak normal .276139589 tangent .343654204. A03 previous 768 GL vs N13 128 GL; normal improvement ~1.38%, tangent .30% only. N13 same as E00N. N13 final native/legacy extraction velocity vector RMS .00111030 max .00534033, gf pressure RMS .01735998 max .08265512, pressure mean diff .00150892. N11 step1 RMS velocity .044668896, gf pressure23.40073; step2 .0431256/11.50486, step3 .041857/.280412, step10 .03402757/.11696998.

N13 final committed coefficients (step40000, beta=.01; column format step n time beta rawP rawPhi committedP committedPhi):
|n|P|Phi|
|---|---:|---:|
|1|-337.64791611052760|518.23726360829824|
|2|511.77229231570021|-133.14842655743098|
|3|-198.51935233954282|21.329344100546383|

N11: -336.59025239974318/517.54841894270976; 517.59094472231402/-134.32683332852019; -198.22594280518851/21.287371294389782.
N12: -337.71862181188988/518.36957225666777; 511.44599938175844/-133.14400146887803; -198.41758337967156/21.323777853454938.

N13 surface file `# step id mu w un ut lamb_un lamb_ut p lamb_p shear normal_traction div uz ur gzz gzr grz grr`; 131 rows (128 GL + 3 points weight0). Lamb normal/tangent RMS1.176559e-33/2.712289e-17, gf pressure SEM–Lamb .13617730, SEM shear RMS .03785721, strong div41.37425936 s^-1, net flux -4.25292834e-8. N11/N12 corresponding pressure .13706890/.13644672, shear .03789467/.03788221, div41.47051/41.41517. Q6 cage PCORR BEFORE→AFTER zero at45 snapshots all cases. `Q6diag_validation.json` expected64 stale; actual16 ranks. Solver times N11 2057.34s, N12 2175.70, N13 2455.11 vs A03 1040.47 (diagnostics/dual extraction confound).
N13 usr SHA256 `ce4d8a21c24375f97c566057d5cf1bf399a77b9eb32bde5ac085e57258c0fb62`. N11 `d402b54193051db8ee0a88147e54cf865a3079cc58dde322a0d21762cafdd1bb`; N12 `bb8cd9bfa3d1dedf41f1e7d2f4d478d8bd1880f2a9a138482bd99f9690d22d9c`.
Current development reference N13, not production-verified. A03 remains temporal baseline. Native extraction alone is not spatial cure.
Historical commands: `prepare`, `bash NATIVE_EXTRACTION_FULL_RUNS/submit_all.sh`, `analyze`, `collect --fields --archive NATIVE_EXTRACTION_FULL_FIELDS_RESULTS.tar.gz`.

## 9. Stage 2C-2 — Original Lamb enrichment study (L-series)

`NekPhysalis_original_lamb_enrichment_study.py`, `ORIGINAL_LAMB_ENRICHMENT_RESULTS.tar.gz`. N13 step40000 frozen coefficients and actual mesh. 8-element patch E71,72,73,74,231,232,233,234; unique velocity nodes325; outer boundary fixed nodes49. Native velocity vs stored and Lamb vs runtime agreements ~1e-15. Initial 48-point run, then HPC offline analyses 384 and 768 GL. No new CFD.

Basic physical representation: u=L+w_h, preserving original Lamb analytical component. Localized lifting uses smooth transition 1.05a→1.8a (exploratory, not changed extraction q=1.14a). Correction basis uses geometry factor g=(z²+R²−a²)/a². Original Lamb term is unchanged as an analytical function; localization modifies its contribution to the composite field. Do not equate this enriched formulation with original Physalis without qualification.

| Case | Description |
|---|---|
|L00|N13 native SEM|
|L01|Lamb lifting + unconstrained SEM remainder|
|L02|Lamb lifting + g times SEM|
|L03|Lamb lifting + g² times SEM (also constrains first derivative at wall)|
|L04|Lamb + solenoidal streamfunction correction Psi=R²g²Q|
|L05|Solenoidal localized Lamb lifting + g SEM|
|L02R/L05R|Regularized fitting (SVD relative cutoff1e-3)|
|L06|Fluid-side local weak matrices|

### 9.1 768-point results

| Case | Normal RMS | Tangent RMS | Wall strong divergence s^-1 | Shear mismatch RMS |
|---|---:|---:|---:|---:|
|L00|3.214e-3|9.887e-2|41.40376|.071684|
|L01|4.121e-3|9.893e-2|244.3804|.125259|
|L02|1.545e-17|3.924e-16|377.8765|.153498|
|L03|1.545e-17|3.924e-16|1.104583e-4|3.201e-8|
|L04|1.545e-17|3.929e-16|7.22608e-7|.001693|
|L05|1.545e-17|3.924e-16|374.714|.153359|
|L02R|1.545e-17|3.924e-16|75.1584|.037215|
|L05R|1.545e-17|3.924e-16|90.77493|.042914|

L04 MSE normal2.388e-34 tangent1.543e-31, physical L2 2.739e-19/6.963e-18, max1.462e-16/2.600e-15, net flux -3.025e-37. Poles/equator exactly zero.
L04 div (384 vs768): s/a=1:7.228e-7/7.226e-7; 1.001:3.681e-7/3.677e-7; 1.01:3.409e-7/3.412e-7; 1.05:2.451e-7/2.446e-7; 1.14:1.190e-7/1.191e-7; 1.2:7.706e-8/7.653e-8; 1.5:1.214e-7/1.211e-7. N13 div at q=16.8532.
L04 velocity RMS changes relative N13 at [1,1.001,1.01,1.05,1.14,1.2,1.5] = [.098927,.095930,.071708,.013018,.029445,.025859,.035994]. q change at384 .029775; 768 .029445. Coefficient feedback must be accounted for.
L04 interface jumps not recorded (local annulus only). Other max internal jumps: L00 2.665e-15, L01 3.734e-10, L02 2.112e-11, L03 2.005e-11, L05 3.983e-11, L02R 3.053e-15, L05R 4.219e-15.
L04 is divergence-free analytically via w_z=(1/R)d_R Psi, w_R=−(1/R)d_z Psi; g² makes w=0 at wall but allows wall gradient/shear correction. L03 g² vector correction fixes shear to Lamb by construction; not necessarily physical Re100 shear.

Fit conditions at768: L01 6.65e9; L02 1.89e9; L03 9.62e9; L05 1.89e9; regularized variants1e3; L04 5.46472e3 (15 modes, rank15, max coeff .074486); 384 condition5936.53, max coeff.074057. Comparison across different bases/dimensions not directly equivalent. Initial48 run nonregularized coeff maxima L01 3.45e6, L02 3.01e6, L03 1.16e7, L05 6.32e6, regularized L02R3.63 L05R4.10, L04 .0741.

L06 E72 fluid-side quadrature64, rank by tolerance (not exact rank):
| Operator | g^0 | g^1 | g² |
|---|---:|---:|---:|
| Axial mass /49 |42|39|37|
| Radial mass /42 |38|36|35|
| Axial stiffness /49 |42|41|38|
| Radial stiffness /42 |39|38|35|
| D rows /25 |25|25|25|
E73 similar. g^1 axial mass retained condition4.656e9, min singular1.936e-19. Local D full row rank not global inf-sup proof. L06 is not L04 streamfunction operator.

Decision: L04 promising analytical candidate, but cannot replace actual CFD solely via fitting. Need Galerkin momentum solve, actual SEM coupling, pressure and stability. Do not perform new fitting experiments indefinitely.

### 9.2 Reproduction
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 NekPhysalis_original_lamb_enrichment_study.py --order 384 --fit-order 14 --weak-orders 12 24 48
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 NekPhysalis_original_lamb_enrichment_study.py --order 768 --fit-order 20 --weak-orders 24 48 64 --out ORIGINAL_LAMB_ENRICHMENT_STUDY_768
tar -czf ORIGINAL_LAMB_ENRICHMENT_RESULTS.tar.gz ORIGINAL_LAMB_ENRICHMENT_STUDY ORIGINAL_LAMB_ENRICHMENT_STUDY_768
```
Files audit.json, metrics.csv, surface_distribution.csv, surface_poles.csv, fit_rank.csv, interface_jumps.csv, weak_local.csv. Both fitting and quadrature varied, not independent refinement.

## 10. Stage 2C-3 — Local Galerkin Stokes

`NekPhysalis_lamb_galerkin_stokes_verification.py`, local outputs `galerkin_test/metrics.csv`, `audit.json`. Actual N13 coefficients, independent shell a≤s≤1.8a, no actual SEM assembly. 36 tests, quadrature16/24/40, correction degrees0/2/4/6. Original Lamb unchanged, g²h²R*² Q with h=1.8²−s*²; correction zero both wall and outer shell, solenoidal. Actual Galerkin weak Stokes solve, not fitting:
K_ij=2mu∫epsilon(phi_i):epsilon(phi_j) dV; hoop strain u_R/R included. RHS from lifting and independent manufactured strong forcing. Pressure recovered using strong momentum gradient projection in restricted quadratic space, not PNPN−2 pressure solve.

M00 original Lamb preservation P6 correction L2 for q16/24/40 = 1.438e-12,9.441e-13,6.610e-13.
M01 representable correction relative velocity L2 by degree0/2/4/6 = .2702,3.829e-13,6.139e-13,7.766e-13.
M02 higher correction relative L2 = .313895,.30625,.1037321,9.337174e-13; representable polynomial test, not general spectral convergence.
M02 P6 q40: wall normal/tangent RMS8.183e-17/6.237e-16, correction div L2 nondim3.488e-14, algebraic residual1.216e-15. Pressure correction errors M00/M01/M02=1.639e-11/2.344e-12/8.018e-12.
Stiffness raw/scaled condition degree0=1/1; degree2=126.64/64.59; degree4=14657/3264.94; degree6=2.109e6/1.600e5. Mass P6 condition3.19e6.
No-slip physically accurate only for this test's prescribed conditions. Outer boundary fixed to Lamb; general outer SEM data not addressed.
Command: `python3 NekPhysalis_lamb_galerkin_stokes_verification.py --orders 16 24 40 --degrees 0 2 4 6`; output LAMB_GALERKIN_STOKES. No sbatch, no full CFD.

## 11. Stage 2C-4 — Two-region interface Galerkin

`NekPhysalis_lamb_interface_coupling.py`, depends on preceding Galerkin file. Output `interface_test/metrics.csv`; HPC offline output `LAMB_INTERFACE_COUPLING`. 27 tests: q16/24/40, bubble modes0/2/4. Inner a..1.8a, outer1.8a..2.5a; both use same Lamb lifting and independent radial Hermite/Legendre streamfunction corrections. One angular mode ell=2. Shared F,F' at interface enforce velocity continuity, traction not prescribed but checked after solve.
Psi=F(s)(1−mu_angle²)P_l'(mu_angle); u_s=l(l+1)F P_l/s², u_theta=F' d_theta P_l/s. Inner wall F=F'=0. Compare traction using same normal on both sides. K=Kinner+Kouter.

| Test (q40) | velocity rel L2 | interface velocity jump | traction jump | pressure error |
|---|---:|---:|---:|---:|
|M10 Lamb, bubbles2|correction L2 ~8e-12|6.423e-24|2.709e-10|9.369e-10|
|M11 transmitted|1.843e-11|4.170e-15|2.662e-10|9.252e-10|
|M12 higher, bubbles2|5.994e-5|1.850e-14|.0659094|.08234|
|M12 higher, bubbles4|5.302e-11|2.818e-14|5.883e-8|1.626e-7|

M11 algebraic residual1.127e-16. M12 radial momentum residual1.323→3.864e-6 with basis expansion. M12 bubbles4 wall RMS4.116e-16/5.735e-16, MSE1.694e-31/3.289e-31, L2 7.296e-18/1.016e-17. Scaled stiffness conditions bubbles2=1.210 (6 unknowns), bubbles4=2.720 (10 unknowns). Not comparable to full mixed SEM condition.
Limitation: both regions streamfunction, same Lamb, restricted angular pressure recovery. Not actual exterior GLL/GLJ SEM or physical interface traction coupling.
Command `python3 NekPhysalis_lamb_interface_coupling.py --orders 16 24 40 --bubbles 0 2 4`.

## 12. Stage 2C-5 — Actual local mixed SEM Galerkin

`NekPhysalis_enriched_SEM_coupling.py`, depends `NekPhysalis_original_lamb_enrichment_study.py`; actual `sem_test3/metrics.csv`, `audit.json`. 8 actual N13 elements, patch z/a=-2..2,R/a=0..2, 325 unique nodes, 529 free velocity DOFs with prescribed patch boundary, pressure200 discontinuous Q4. Compare Candidate A local solenoidal streamfunction with Candidate B enriched mixed SEM; choose B for integration due to PNPN−2 proximity, retain A for comparison.

Representation u=L+gamma v_h, p=P_L+pi_h; gamma=(1-b)g+b, b quintic smoothstep transition1.05a..1.8a. L localized with divergence-free streamfunction (not simply scalar multiply velocity); outside1.8a gamma=1 and L=0. At wall gamma=0, L original no-slip. Actual fluid-side integrals using 2pi R and full-strain form here, later corrected to native per-radian vector-Laplacian for integration. Matrix [K,-D^T;D,0]. Pressure independent DOF. 12 tests q12/20/32.

| Case | Description | q32 result |
|---|---|---|
|S00|Lamb exact Stokes|relative velocity5.779e-8, correction L2 3.067e-6|
|S01|manufactured pressure z*+R*²|relative velocity5.220e-8, pressure RMS1.840e-5|
|S02|actual N13 patch boundary|incompatible flux -0.01099006 nondim|
|S03|diagnostic flux corrected N13 boundary|flux1.221e-15, weak residual2.656e-12|

S00 q20 rel velocity6.752e-7 correction3.583e-5; q12 ~4e-5. S01 pressure q12 .0251103, q20 .0002081975, q32 .00001840138.
Wall RMS S00/S01 3.209e-17/5.964e-16; S02/S03 3.243e-17/5.858e-16. S03 MSE1.052e-33/3.432e-31, L2 5.748e-19/1.038e-17, max3.290e-16/2.589e-15.
S02 physical flux -2.748e-7 m³/s; S03 adds artificial top boundary radial correction alpha(1−z*²/4), alpha3.2796e-4 (~.0328% Uinf), diagnostic only; not final algorithm.
S02/S03 integrated div -.01099/-1.226e-7; projected weak div3.248e-12/2.656e-12; momentum residual1.080e-11/1.174e-11; strong div .07934 nondim both (15.87 s^-1). S00/S01 strong div8.989e-6/8.126e-6. Weak vs strong divergence distinguish.
Internal element max velocity jumps S00 3.897e-17, S01 3.509e-17, S02 1.336e-14, S03 1.333e-14. Exterior 6392 element traction coupling unimplemented.
Rank truncation: 529→524 velocity, 200→198 pressure, gauge removes1, Schur rank197, additional nullity0, scaled retained stiffness7.839e9, whitened Schur10.874. Does not establish stability of original full space. Future avoid silently removing governing modes.
Command `python3 NekPhysalis_enriched_SEM_coupling.py --orders 12 20 32`; output ENRICHED_SEM_COUPLING.

## 13. Stage 2C-6 — BDF2/EXT2 temporal prototype

`NekPhysalis_enriched_temporal_solver.py`, actual outputs `temporal_verified/metrics.csv`, `history.csv`, `audit.json`; `temporal_rank12/`, `temporal_rank14/`.
Same local mixed SEM, prescribed manufactured time-varying Lamb coefficients (not feedback). BDF2 lifting term essential:
```
u^n=L^n+gamma v^n
dt u ≈ (3L^{n+1}-4L^n+L^{n−1})/(2dt)
      +gamma(3v^{n+1}-4v^n+v^{n−1})/(2dt)
```
gamma stationary. H_E=3/(2dt) M_E+nu K_E. D and transpose from same velocity space. Mixed signs [H,-D^T;D,0], predictor H^-1 r, Schur S=D H^-1 D^T, rhs=d−D predictor, correction +H^-1D^T p. Not identical to existing Nek splitting (may use mass inverse). EXT2 convection uses physical composite field.

| Physical dt | Stokes L2 error | NS EXT2 L2 error | omit lifting dt |
|---|---:|---:|---:|
|2e-4|.000725|.000887|.108764|
|1e-4|.000193247|.000237705|.120131|
|5e-5|.0000496443|.0000612932|.125537|
|2e-5|~8e-6|~1e-5|.128690|

At actual dt2e-5: t*=.4, dt*=.004, 100-step interval, exact initial two states, 99 BDF2 updates. Pressure L2 Stokes1.20e-6 NS1.33e-5. Projected weak div6.14e-16/6.26e-16, full weak div2.92e-10, momentum4.18e-13, Schur vs monolithic1.81e-11. Max wall normal/tangent RMS3.574e-17/6.630e-16, MSE1.277e-33/4.396e-31, L2 6.334e-19/1.175e-17. Predictor tangential RMS6.632e-16 → corrected6.630e-16.
Omit lifting dt: velocity error .128690, pressure .035272, wall RMS6.686e-16, full weak div3.721e-8. No-slip alone cannot detect huge physical error.

| Rank tolerance | velocity retained/529 | pressure retained/200 before gauge | full weak div | Schur-monolithic |
|---|---:|---:|---:|---:|
|1e-10|524|198|2.916e-10|1.807e-11|
|1e-12|527|198|2.937e-10|2.592e-11|
|1e-14|528|200|5.102e-11|1.009e-9|

q16 for first, q24 others, confounding. Dense direct solve not iterative/global. Forcing is semidiscrete manufactured (not independent continuum NS). Full boundary and coefficient feedback remain.
Command:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 NekPhysalis_enriched_temporal_solver.py --order 16 --dts 0.04 0.02 0.01 0.004 --end 0.4
```
Output ENRICHED_TEMPORAL_SOLVER.

## 14. Stage 2C-7A — Native Fortran operator bridge

`NekPhysalis_enriched_native_bridge.py`, depends enrichment study; input N13, archive `ENRICHED_NATIVE_BRIDGE_RESULTS.tar.gz`. Actual HPC numSteps=0 (historical 16 MPI). Local dense 98x98 M/K, D 25x98, transpose, pressure mass and lifting vectors; `dssum` shared velocity assembly, compare independent Python. 8 element IDs [71,72,73,74,231,232,233,234].
Nondim Helmholtz 375M+0.02K (dt*=.004, nu*=.02).
Lifting vectors mass ∫phi_E·L, stiffness 2∫epsilon(phi_E):epsilon(L), pressure ∫P_L div phi_E, divergence ∫q div L. Only vector transport/norm checked, not time update.
Local mock kernel pretest max difference1.414e-13, D2.581e-15. Actual run:
| metric | value |
|---|---:|
| Geometry discrepancy |1.776e-15|
| Local action max abs |1.136868e-13|
| Assembled action max abs |1.136868e-13|
| Scaled local/assembled |1.210719e-14|
| Divergence |2.498002e-15|
| Adjoint |3.996803e-15|
| Lifting vector norm |7.105427e-15|
Runtime initialization+diag ~1.15s, no compile time, successful.
All enriched elements owned rank0; no actual cross-rank patch contributions. `dssum` executed in MPI but not proof rank-crossing correctness.
Code `prepare --order 24`, `cd ENRICHED_NATIVE_BRIDGE; sbatch set.slurm`, then `analyze`, `collect`. Files EB_*.dat, EB_COMPLETE, eb_local/assembled/pressure_r*.dat, expected.json, bridge_audit.json, source_hashes.json. Actual pressure basis at this point modal Q4, 2pi normalization and full-strain mismatch remain.

## 15. Stage 2C-7B — Global enriched operator action

`NekPhysalis_enriched_global_operator.py` (with native bridge + enrichment study), package `NekPhysalis_global_operator_package.zip`, `global_operator_precheck.json`, actual HPC `ENRICHED_GLOBAL_OPERATOR_RESULTS.tar.gz`. numSteps0, ccmt account/QoS 8 ranks (user corrected mistaken partition flag).
### 15.1 Essential corrections to local prototype
1. Native `bm1` integrates per-radian R dR dz, not 2pi R. For 8 elements volume ratio vs analytical per-radian 1±4.4e-16. Physical integral force/flux still multiply 2pi as appropriate.
2. Actual N13 IFSTRS=F, IFAXIS=T. Native vector Laplacian, not full-strain K. Axial stiffness ∫grad phi·grad phi R; radial adds phi_i phi_j/R². Essential axis u_R=0, handle basis regularity. Full-strain and vector Laplacian not automatically discretely equivalent.
3. Scaling from nondim matrices originally with2pi: M multiply a³/(2pi), K a/(2pi), D a²/(2pi); use new vector-Laplacian K. Physical BDF2 Helmholtz H=75000M+0.0001K.
4. Pressure modal→native nodal GL/GJ: if p_nodal=T_p p_modal, divergence test basis converts accordingly, transpose consistent. Native pressure coordinates max3.33e-15; modal→nodal D max2.19e-19. Velocity GLL/GLJ, pressure GL/GJ.
5. Global replacement H_Nek+sum_e(H_E−H_Nek,e), not addition alone. Standard 6392 + enriched8. Unique patch nodes325, element-local392, total copies450 including58 exterior. Test `DSSUM(hybrid)=DSSUM(native)+DSSUM(delta)`.

### 15.2 Actual outcome
`global_audit.json`: action_pass=true, normalization_pass=true, identity_pass=false, ready_for_solver=false. Runtime .578s, geometry3.331e-15, 8MPI, normal completion. Action relative8.883e-14, assembled delta max0, replacement max1.355e-19, adjoint2.763e-19, symmetry3.166e-18, 2 positive energy probes, no missing copies. Still all patch rank0, rank-crossing count0.
Raw identity max radial stiffness5.442e-2 and radial gradient3.973e-2; axial mass6.139e-15, radial mass5.798e-15, axial K2.264e-13, axial G1.377e-14, D5.710e-14. All significant radial mismatches localized to R=0 rows of E71–74. Offline removal of essential radial rows gives free radial K max6.358e-14, G1.372e-14; nonaxis elements already agree. Must use actual masks in inverse, not merely exclude output rows.
Mass smallest eigenvalue E71/E74 2.606e-14, E72 −5.097e-26, E73 −1.856e-26, E231/E234 4.690e-11, E232/E233 7.266e-13. Tiny negative likely roundoff of near-singular Gram, cannot ignore conditioning. E72/E73 max8.326e-10.
Identity low order confirmed later; high order unresolved because native collocation vs higher-order consistent quadrature and other potential differences.
Command: `python3 NekPhysalis_enriched_global_operator.py prepare --order 24`; `cd ENRICHED_GLOBAL_OPERATOR; sbatch set.slurm`; `analyze`, `collect`. GO_*.dat, global_expected.json, GO_COMPLETE, go_local/pressure/assembled_r*.dat, global_audit.json.

## 16. Stage 2C-7C — Global constrained Helmholtz and pressure inverse

`NekPhysalis_enriched_global_solver.py`, `global_solver_precheck.json`, HPC `ENRICHED_GLOBAL_SOLVER_RESULTS.tar.gz` (latest completed run). Standalone, reuses actual GO blocks/snapshot. No actual CFD steps, manufactured global homogeneous correction. Native v1mask/v2mask applied to input/output, no cage mask. F free physical BC operator; H_f=F^T H_E F, D_f=D_E F, G_f=F^T D_E^T. Same H inverse for predictor, Schur, correction.
### 16.1 Conditioning and preconditioner
Patch 325 nodes, 625 admissible DOFs after axis constraint (different from 529 local Dirichlet case). Diagonal-scaled H min9.831e-15 max15.852 condition1.612e15. Patch-only PCG residual5.706e-14, coefficient error187.8%, physical mass L2 error1.356e-9, H energy1.674e-9. Eigenvalue floor1e-12*max applied to preconditioner ONLY, 4 modes floored, no governing DOFs deleted.
Global PC0 diagonal vs PC1 patch block. Native pressure mass diagonal PC for restarted GMRES (restart20, max200, htol1e-9, ptol1e-7). No native SEMG called despite .par setting. Physical outer flux independently integrated from 1680 face-node quadrature entries.
### 16.2 Actual runtime results (re-read directly from gs_audit.json in this handover)
Runtime13.488354229s, 8MPI, 6400 elements, t=.8000000000005, compilation/termination success.
| test | result |
|---|---|
|Runtime, ownership, masked low-order identity|PASS|
|Adjoint/compatibility|PASS|
|Helmholtz inverse|PASS|
|Mixed pressure solve|FAIL|
|Zero-divergence projection|NOT EXECUTED (mixed failed)|
|Surface1 reconstruction|PASS|
|Local manufactured accuracy|FAIL|
|diagnostic_pass|false|
|ready_for_time_stepping|false|

Masked low-order H/G/D relative5.9488e-15/1.37636e-14/5.71037e-14; high-order .01997489/.04005901/.00352177. Map audit geometry/mask max4.24585e-10, copy weight error0. Adjoint2.42061e-15.
| Helmholtz metric | PC0 diagonal | PC1 patch |
|---|---:|---:|
| Iterations |100|17|
| true rel residual |5.72375e-8|7.99383e-10|
| converged |no|yes|
| H energy relative error |—|1.26174e-8|
| coefficient relative error |—|1559.7256|
| physical velocity L2 relative |—|9.85556e-9|

Predictor18 iterations, residual1.4751e-10. All 210 inner H solves converged, min19 max42 avg32.68095, max residual9.99170e-10.
Pressure outer residual history:
|iterations|relative|
|---:|---:|
|20|.016774107|
|40|.008322125|
|60|.004885841|
|80|.003227791|
|100|.002328826|
|120|.001808032|
|140|.001484615|
|160|.001268234|
|180|.001124511|
|200|.00101743901083|

200-step residual >1e-7 target by10174x, outer failed. Not solved by changing tolerance or merely increasing iterations.
Mixed correction H residual9.95342e-10; full div defect .00101743901083; momentum residual1.47668e-10; coefficient relative1667.3735; H energy error .00029238119; **physical global velocity L2 .00029224450** (important: previous reply rounded/reported energy .00029238 as velocity; use actual named JSON columns); pressure coeff relative .5988509963.
Local physical velocity L2 .000312429485, local pressure .02211751784, extraction velocity .002007691704, extraction RMS absolute2.192071e-5, local max velocity error .0001356403.
Wall reconstructed with solved correction/frozen Lamb: normal1.72009503e-17 tangent3.35776381e-16, MSE2.9587269e-34/1.1274578e-31, L2 3.0487891e-19/5.9514814e-18, max1.3588233e-16/2.5893368e-15, correction trace max7.89214e-18, coefficient trace max.04241395, offwall correction RMS6.90296e-5, poles/equator0. No-slip by construction despite pressure failure.
Constant pressure `||G1||/||Gp_ref||=82.80362657` native and enriched. Thus current constrained operator not constant-null, no pressure gauge removal. Target compatibility relative .00463171; native/hybrid constant gradient defect6.13821e-9; manufactured boundary flux defect/a²6.50521e-13. Manufactured nonzero div target: integral per-radian −3.057969803476819e-5 vs outer flux −3.05796979546199e-5, diff8.0148e-14. Not mass-conservation failure because nonzero target. Actual zero-div projection still absent.
All 8 patch elements rank0, no cross-rank test.

### 16.3 Derivative accuracy reanalysis — why residual alone insufficient
From latest `NekPhysalis_pressure_recovery_precheck.json`, actual failed GS solution, frozen Lamb cancels; NOT BF or physical Re100 error.
| Metric | relative error |
|---|---:|
|Local vector gradient L2|.01763271868|
|Extraction gradient|.00982631821|
|Wall shear correction|.04295202264|
|Wall pressure correction|.02944971979|
|Extraction pressure correction|.02096602355|

Local strong divergence error RMS .1333685965 s^-1, max local grad error6.076746167 s^-1, max patch coeff abs error2706.208068. Wall shear abs error RMS4.808892e-5 Pa, reference .00111959623 Pa. Wall pressure abs .00488553527, reference .16589411747. Extraction pressure abs .00330174461, ref .15748072599. GL384 surface, q24 volume.
Hence pressure convergence + derivative accuracy gates required.

## 17. Stage 2C-7C-R — Latest pressure recovery code (not yet run on HPC)

**This is the current next action.**
- `NekPhysalis_enriched_pressure_recovery.py` standalone; verified code exists in prior chat container.
- `NekPhysalis_pressure_recovery_precheck.json` actual prior GS audit, pressure patch spectrum, derivative metrics and test scope.
- Reuses `ENRICHED_GLOBAL_SOLVER/` on HPC, no old case changes.
- Goal recover pressure convergence without changing governing H,M,D,G, Lamb, geometry, rank. No actual CFD yet.

### 17.1 Local pressure mode diagnosis
Approximate Schur `S_patch=D_patch P_H^-1 D_patch^T`, from actual 200 pressure DOFs, not exact global Schur/infsup. Scaled min1.18616755e-8 max5.01841557, condition4.23078136e8, diag ratio229856.968. Smallest six eigenvalues1.18617e-8,1.19342e-8,2.46467e-6,2.60076e-6,7.94411e-6,8.04020e-6. Each weak mode's squared scaled eigenvector components almost entirely E72/E73. Global low-frequency modes and cut-patch weak modes are likely distinct issues; hypothesis, not proven unique cause.
Whitening max error1.91585e-8; preconditioner eigenvalue floor1e-12 relative, modes floored0; governing removed DOFs0. Actual pressure factor Fortran/Python mock relative5.0173455e-16.

### 17.2 Algorithm and code choices
Hybrid `P_S^-1=alpha P_SEMG^-1+mu M_p,native^-1+R_p^T S_patch^-1 R_p`, alpha75000, mu1e-4. Actual Schur unchanged, approximate inner inverse, restarted flexible GMRES. Four selectable `--pc mass|semg|patch|hybrid` (hybrid default). Try hybrid first; don't run all blindly. `mass` isolates restart, `semg` global coarse, `patch` local, `hybrid` combined. May need alternative if preconditioner fails or basis itself unstable.
Direct native `call hsmg_solve(gs_z,gs_in)`. Zero-step skips `prinit` in standard initialization; manually invoke only in isolated diagnostic. Actual log says STAGE23 pressure solver=GMRES but P042/P095=1/0. NekDoc P042=0 GMRES, 1 CG, P043=0 additive. Save param42,43; set both0 for `prinit`; restore on exit. Check actual private drive1.f,drive2.f,navier6.f,gmres.f,hsmg.f before executing. Native routine may have version-specific assumptions; compilation and runtime unverified.
Restart60 (was20), pressure max600 (was200), inner hmax400, htol1e-9, verification htol1e-10, ptol1e-8 (was1e-7). Do not silently gauge-remove constant mode. Independently run zero-div projection even if mixed solve fails. Require integrated projection defect |1^T r_p|/a²<=5e-7 during iteration; check independent final flux.
Native SEMG + patch additive preconditioner is a trial, not proven robust. Inexact Schur action may limit convergence; independent true residual essential. Large coefficient errors and high-order identity discrepancy remain.

### 17.3 Latest run commands (HPC)
```
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 NekPhysalis_enriched_pressure_recovery.py prepare
cd ENRICHED_PRESSURE_RECOVERY
sbatch set.slurm
# after completion:
cd ..
python3 NekPhysalis_enriched_pressure_recovery.py analyze
python3 NekPhysalis_enriched_pressure_recovery.py collect
```
`analyze` can exit2 when fails; still `collect` (separate shell command, not `&&`). Send `ENRICHED_PRESSURE_RECOVERY_RESULTS.tar.gz`. Existing `ENRICHED_GLOBAL_SOLVER/` must contain actual original snapshot/mesh/helpers/core. Missing files in previously uploaded result archives were mocked only for local fixture tests; do not use mock as HPC source.
If hybrid native SEMG initialization fails:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 NekPhysalis_enriched_pressure_recovery.py prepare --pc patch --out ENRICHED_PRESSURE_RECOVERY_PATCH
cd ENRICHED_PRESSURE_RECOVERY_PATCH
sbatch set.slurm
cd ..
python3 NekPhysalis_enriched_pressure_recovery.py analyze --out ENRICHED_PRESSURE_RECOVERY_PATCH
python3 NekPhysalis_enriched_pressure_recovery.py collect --out ENRICHED_PRESSURE_RECOVERY_PATCH
```
Other CLI options from actual source: `prepare|export|analyze|collect`, `--source` default ENRICHED_GLOBAL_SOLVER, `--out` default ENRICHED_PRESSURE_RECOVERY, `--pc` default hybrid, `--restart 60`, `--pressure-floor 1e-12`, `--hmax 400`, `--pmax 600`, `--htol 1e-9`, `--verify-htol 1e-10`, `--ptol 1e-8`. Restart allowed10..120 and <=pmax; verify-htol<=htol.
Expected output files: set.usr, set.par, set.slurm, SIZE, ACTIVE_CORE_BK/, audit_snapshot.fld, GO_*.dat, GS_PATCH.dat, GS_PRESSURE_PATCH.dat, GS_MAP.dat, GS_CONFIG.dat, GS_BOUNDARY.dat, GS_LAMB_COEFF.dat, GS_RECOVERY_CONFIG.json, GS_INPUT_SHA256.txt, gs_prior_audit.json, gs_pressure_patch_precheck.json; runtime gs_ppc_setup.dat, gs_ppc_gauge.dat, gs_ppc_trace.dat, gs_inner_trace.dat, gs_outer_trace.dat, gs_mixed.dat, gs_projection.dat, gs_field_*.dat, gs_pressure_r*.dat, gs_recovery_audit.json, Slurm logs.
### 17.4 Acceptance criteria (research proposals, not official Nek tolerances)
| Metric | Target |
|---|---:|
|Masked low-order identity|<=1e-8|
|H true relative residual|<=1e-9|
|Pressure true relative residual|<=1e-8|
|Global/local physical velocity L2 relative|<=1e-5|
|Local pressure L2 relative|<=1e-3|
|Extraction velocity relative|<=1e-4|
|Local vector gradient relative|<=1e-3|
|Extraction gradient relative|<=1e-3|
|Extraction pressure relative|<=1e-3|
|Wall shear/pressure correction relative|<=1e-2|
|Surface normal/tangent RMS|<=1e-12|
|Surface max (base analyzer)|<=1e-10|
|Normalized global flux defect|<=1e-6|

Check actual analyzer flags AND raw residuals; GS_COMPLETE alone not PASS. Separate mixed and projection success. No automatic ready-for-time-stepping on manufactured diagnostics alone.
### 17.5 Precheck scope
Actual previous archive and source analyzed. Python syntax, 4 PC variants, unchanged H/M/D/G/PCG, fixed-form line check, mock Fortran compilation, synthetic FGMRES and actual pressure factor action, fixture case creation passed.
Synthetic mixed FGMRES 5 iterations estimated9.82186e-9, independently9.85432e-9; projection with flux criterion60 iterations residual3.07748e-16, independent3.10265e-16. These are NOT actual 6400-element results. No full private core build or actual native SEMG HPC runtime here. Missing mesh/helper files used placeholder only during fixture; actual prepare uses HPC original files.
Do not claim Stage 2C-7C-R passed until user returns results.

## 18. Roadmap and technical decision gates

| Stage | Status |
|---|---|
|Baseline original Physalis/Q6|frozen development baseline, closure reviews remain|
|Stage1 A03|temporal constraint reference, full run complete|
|Stage2A spatial root cause|completed offline investigation|
|E/F polynomial full runs|tested and main direction rejected|
|Stage2B native audit|actual zero-step diagnostic complete|
|Stage2C-1 N13|full run complete, development reference|
|Stage2C-2 L-series|offline enrichment complete|
|Stage2C-3 Stokes|independent prototype tests complete|
|Stage2C-4 interface|two-shell prototype complete, not actual external SEM traction|
|Stage2C-5 mixed SEM|local mixed prototype, conditioning/flux issues|
|Stage2C-6 temporal|local manufactured BDF2/EXT2 prototype|
|Stage2C-7A bridge|actual native local action pass|
|Stage2C-7B global action|actual action pass; low-order masked identity later pass, high-order unresolved|
|Stage2C-7C global inverse|H pass, pressure fail, projection skipped|
|Stage2C-7C-R hybrid pressure recovery|code prepared, awaiting actual HPC results|
|Stage2C-7D original Lamb feedback|not implemented|
|Stage2C-8 short CFD|not run|
|Stage2D full enriched Re100 CFD|not run|
|Stage2E BF validation|not done|

### 18.1 Immediate next chat procedure
1. Open actual `ENRICHED_PRESSURE_RECOVERY_RESULTS.tar.gz` if available; read actual `set.usr`, `set.slurm`, `gs_recovery_audit.json`, PC setup/gauge/trace, pressure true residual and inner solves, mixed/projection raw logs. Compare against §16. Verify 8 ranks/ccmt account/QoS, source hash and success/fail.
2. If compilation/init fails, isolate native SEMG issue from Schur issue; check actual private source/version and build log. Do not claim solver success or jump to feedback. Fix precise routine interface/init, or run patch variant if useful to isolate.
3. If pressure residual still fails, diagnose estimated vs true residual, inner accuracy, GMRES restart, preconditioner scaling, global vs local weak modes and basis conditioning. Don't endlessly increase iteration cap. Consider more robust cut basis stabilization (e.g. mathematically justified extension/aggregation, orthogonalization, better Schwarz or exact local Schur), but compare governing space changes vs PC-only changes. No arbitrary rank deletion without validation. Respect stationary uniform mesh.
4. If pressure/projection pass but derivative/traction errors fail, still do NOT move to production timestep; investigate ill-conditioned basis/derivatives. Confirm high-order identity and actual normalization; consider independent manufactured continuum solution and tests beyond algebraically manufactured.
5. If all diagnostic gates pass, implement actual Original Lamb extraction feedback and time-dependent lifting within new solver (Stage2C-7D). Need pressure/velocity at q=1.14a from physical composite u,p, not bare correction DOF. Compare original extraction algorithm (s35ad_axisym8_update and native extract), correct raw→relaxed committed coefficients, consistent time level, BDF history L^{n+1}, L^n, L^{n−1}, pressure phase. Avoid applying original cage overwrites or artificial forcing that conflicts with enriched space.
6. Implement actual global temporal operator: mass history, diffusion, convection EXT2 of physical composite, lift mass/stiffness/pressure/divergence contributions, physical BC in correction space, consistent H/D/G and Schur, restore output/restart semantics. Do not assume old Nek mass inverse correct for dense enriched mass. Native exterior operators should retain correct contribution, no double counting. Native full solver vs diagnostic `userchk` must be explicitly distinguished.
7. Run short actual CFD (1→10→100→1000 steps, ccmt8) only once new solver exists. Validate initial/restart history, CFL, physical boundary conditions, correction stages, coeff feedback, pressure convergence, integrated and local divergence, extraction, stress, no-slip (RMS/MSE/L2/max and poles), force. Keep same stationary mesh and Re100 dt. Stop on failures. Short runs need not all be separate if a single gated run covers them and allows restart diagnosis.
8. Full 40000-step Re100 P6 HN3 dt2e-5 t=.8, 16 MPI only after short runs pass. Compare A03/N13 with same time and diagnostics; BF P24 reference with temporal/local uncertainty. Evaluate velocity/pressure/shear/drag, local and exterior errors, force consistency, computational cost. Subsequent P-convergence only after single case stable. PNPN and moving/3D later.

### 18.2 Important unresolved scientific issues
- Continuous divergence-free L04 vs weak divergence in mixed SEM. Actual mixed strong divergence not automatically zero.
- Original Physalis inner analytical region vs enriched modified formulation: if w nonzero near wall, composite is not pure Original Lamb there even though original Lamb term unchanged. Clearly state distinction and check physical consistency; alternatively investigate analytical/numerical domain decomposition.
- Near-singular cut-cell mass/stiffness, coefficient magnitude, derivative/traction sensitivity, global inf-sup, pressure preconditioner robustness.
- High-order identity limit not established; collocated native versus consistent quadrature may explain some, not necessarily all.
- Patch rank crossing not tested; all MPI diagnostics patch owned rank0; don't claim general MPI rank independence.
- Actual native restart pressure reconstructed from mapped output; original pressure DOFs not necessarily recoverable exactly.
- BF reference not fully converged, t=.4 vs NP .8. Need local error and gauge-free pressure/traction validation.
- Full-time divergence and POST_COEFF_UPDATE target phase issue in A03.
- Strong vs weak divergence, flux and pressure gauge are distinct. No-slip by construction can coexist with wrong velocity/pressure. Actual physical field must be consistently reconstructed for analysis.
- No full enriched CFD has been run; earlier E/F/N native runs cannot be treated as validation of current enriched formulation.
- Future moving-particle/3D work explicitly out of current scope.

## 19. Source references and reproducibility rules

Official source links used throughout conversation (verify against actual private branch/version before modifying; upstream master may differ):
- NekDoc theory: https://nek5000.github.io/NekDoc/theory.html
- NekDoc appendix (check actual keys/legacy parameters first): https://nek5000.github.io/NekDoc/appendix.html
- User routines: https://nek5000.github.io/NekDoc/problem_setup/usr_file.html
- FAQ: https://nek5000.github.io/NekDoc/faq.html
- navier1.f: https://github.com/Nek5000/Nek5000/blob/master/core/navier1.f — cdabdtp, ophx, ophinv, opdiv, opgradt, uzprec, masking.
- induct.f: https://github.com/Nek5000/Nek5000/blob/master/core/induct.f — incomprn/correction.
- navier5.f: https://github.com/Nek5000/Nek5000/blob/master/core/navier5.f
- navier6.f: https://github.com/Nek5000/Nek5000/blob/master/core/navier6.f
- hmholtz.f: https://github.com/Nek5000/Nek5000/blob/master/core/hmholtz.f — axhelm etc.
- bdry.f: https://github.com/Nek5000/Nek5000/blob/master/core/bdry.f — masks and boundary conditions.
- interp.f: https://github.com/Nek5000/Nek5000/blob/master/core/interp.f
- prepost.f: https://github.com/Nek5000/Nek5000/blob/master/core/prepost.f — output remapping.
- gmres.f: https://github.com/Nek5000/Nek5000/blob/master/core/gmres.f
- hsmg.f: https://github.com/Nek5000/Nek5000/blob/master/core/hsmg.f
- drive1.f: https://github.com/Nek5000/Nek5000/blob/master/core/drive1.f
- drive2.f: https://github.com/Nek5000/Nek5000/blob/master/core/drive2.f
- dssum.f: https://github.com/Nek5000/Nek5000/blob/master/core/dssum.f (previously cited; verify path in actual version).
- Original Physalis Gudmundsson/Prosperetti: https://arxiv.org/abs/1109.1812
- Sierakowski/Prosperetti: https://www.osti.gov/biblio/22570233
- Nek Users Group postprocessing: https://groups.google.com/g/nek5000/c/UNrBP6EhaPc/m/y7aSyVerBwAJ
- GMRES discussions: https://groups.google.com/g/nek5000/c/_jcpvuwmwL4

Avoid inventing `.par`/`.rea` keys. Check official appendix then exact code. Use `.usr` for additional control when appropriate; actual enriched operator may require core changes. Check source hashes, distinguish private version from upstream. Preserve raw output and scripts. Report exact execution scope and any mocked files. Do not use stale `expected_ranks=64` in analyzer as truth. User wants files, not only plans. Do not promise asynchronous work. Final answer in Korean, and cite sources appropriate to task.

## 20. Source-file inventory and audit evidence

The appendices below preserve directly read JSON evidence and a file inventory to make future reanalysis possible. The Markdown itself does not contain binary fields, tar archives or executable scripts; upload the relevant originals in the next chat when code modification or exact source verification is needed. The inventory is what was actually visible in the current container when this handover was compiled; files on HPC may be more extensive.

### 20.1 Python/shell source inventory (actual files visible)

| File | Bytes | SHA256 |
|---|---:|---|
| `NekPhysalis_F_coupling_full_runs.py` | 62465 | `7fd3e0d24ddf9de71ce3dad4396f44cda8b461ba05853482b3e9f6aaed173000` |
| `NekPhysalis_baseline_closure.py` | 32482 | `95898b59750de35508b255546ee0c4a055e0f43518240250e9667bbcb8b47f0e` |
| `NekPhysalis_baseline_closure_v2.py` | 32787 | `e3639a9c7a7a278fc3ac25a9d741fc5ae64427601db11acd5fb6c4c5425322fb` |
| `NekPhysalis_baseline_closure_v3.py` | 40452 | `4e153b276b2da64a09d62b537345965f4da66beeaa6c91788ddeeac67737dd7a` |
| `NekPhysalis_baseline_freeze_v4.py` | 51671 | `4b327cf371f44122b1ad3625ef75182fe54178d6ea140bf67126f32d4ef911cd` |
| `NekPhysalis_baseline_freeze_v4_1.py` | 53199 | `61d35ba5af299df27c3feb692165e7eae5bcf0c9ddd9c4c6965bb63103bcfd4f` |
| `NekPhysalis_baseline_freeze_v4_2.py` | 54091 | `4b555c3ac1bf8a0daa1629a33035be5da714972ad3bddd8e2e4a2aef123390f6` |
| `NekPhysalis_baseline_verification.py` | 62872 | `4a02338349af5dac2cf3f117f92f2343cea2f9e345aac85cd3fcd9893304082d` |
| `NekPhysalis_enriched_SEM_coupling.py` | 13335 | `a41b9e2c640b29953fdddb82ff5fa9aaea9782809c0569a90da13fc8013dc8ce` |
| `NekPhysalis_enriched_global_operator.py` | 25299 | `74691cf40aaf87660d4519a00ca03c45a05df8131bf1835570fdeaf7646a441a` |
| `NekPhysalis_enriched_global_solver.py` | 63600 | `782fb2aab53beb2106fc6cf4a20a6508a0bd5275393c7caf6d9d026cd2174441` |
| `NekPhysalis_enriched_native_bridge.py` | 17775 | `44897b251045e195f567606fd95edf3c0478eaf224e2ffb0f79c6f77d5c2622f` |
| `NekPhysalis_enriched_pressure_recovery.py` | 85543 | `368180026ec4ae432d4379b718b5c35d4126a8ac28715e5abc1752c6285704cb` |
| `NekPhysalis_enriched_temporal_solver.py` | 13333 | `ea46ed8a986b65ff44a02e043c7dda8215ec3a96a5f0ea3a730f4363aabd2bda` |
| `NekPhysalis_exact_surface_full_runs.py` | 52140 | `95942cae58b88bb0671823729b0e1579c2d2f90a91e6e204b677bfde64284344` |
| `NekPhysalis_lamb_galerkin_stokes_verification.py` | 10182 | `21903cae9aee44670c8770a025b6dfe9aded0b067a9b70cbe8d1933afbe8dd1b` |
| `NekPhysalis_lamb_interface_coupling.py` | 7891 | `ba1f2de737df518e0245b920248b07e48f908a30c21833a8c5fdd64f46777116` |
| `NekPhysalis_native_extraction_full_runs.py` | 39061 | `b16048bad56cb14a7fccfab7b86f7e9f278c0b171dc9b4c1459fb690e88ba25f` |
| `NekPhysalis_native_operator_audit.py` | 20383 | `e3d3dfbd08f1b2b79c107c3bfad2b9d2ef2650530835340ac38d7b31a7878c1b` |
| `NekPhysalis_native_operator_audit_v2.py` | 20395 | `1d54495b7a315dc1b709500a7cc135962d64c4ab7d14d84b099efef195082bbd` |
| `NekPhysalis_original_lamb_enrichment_study.py` | 28045 | `b4c54ac475c15437713499b830eb8f7ee99575775f4778e9740e3e6a51045387` |
| `NekPhysalis_original_lamb_operator_analysis.py` | 25825 | `d9a35cd1ba84bbe5b8c3ac5df5608e70ade4ae891d96f9c538e7e4cee70f349a` |
| `NekPhysalis_spatial_representation_study.py` | 24213 | `434d1cc279e246a361ce41d3c0ddb7af58ead69ed7907edc7e1f3ccadac3a273` |
| `NekPhysalis_stage1_clean.py` | 2289 | `591d4f977cca2f61f68c5c36911e5fbc80768c168c6afc9e34bd5da8081d1de6` |
| `NekPhysalis_stage1_full_run.sh` | 4147 | `0ce45d49fd22b9e8eb9c952551e02837d5c6915b9fd95a9275584fb3f0750c8c` |
| `NekPhysalis_stage1_parallel.py` | 7614 | `b0baa15fd4344d3de13e88abd493efe3db1663d8ba7e264442f05f46b08aa207` |
| `NekPhysalis_stage1_prepare.py` | 9209 | `ffd1a873cafa398ec74964359b08555d58f0b3d178b232d68c1a2e676548d5cd` |
| `NekPhysalis_stage1_root_cause_analysis.py` | 21754 | `63348b3227646d22b8cad007c66cc854e78dc8daca8c7a7fc7c6053ce165c388` |
| `NekPhysalis_stage2_surface.py` | 8982 | `96b4ce2848fd255b8bebe01f42cc959f5a797ccf66036eeba25f590f5818b1ea` |

### 20.2 Uploaded archive inventory (actual files visible)

| Archive | Bytes | Tar member count |
|---|---:|---:|
| `BASELINE_CLOSURE_V2_RESULTS.tar.gz` | 647099 | 39 |
| `BASELINE_CLOSURE_V3_RESULTS.tar.gz` | 3469223 | 71 |
| `BASELINE_FINAL_RESULTS.tar.gz` | 5093462 | 136 |
| `BASELINE_FREEZE_V4_1_RESULTS.tar.gz` | 3913675 | 117 |
| `BASELINE_FREEZE_V4_RESULTS.tar.gz` | 3201372 | 94 |
| `BASELINE_STAGE38_FINAL_RESULTS.tar.gz` | 518734 | 12 |
| `ENRICHED_GLOBAL_OPERATOR_RESULTS.tar.gz` | 1383401 | 43 |
| `ENRICHED_GLOBAL_SOLVER_RESULTS.tar.gz` | 3271442 | 61 |
| `ENRICHED_NATIVE_BRIDGE_RESULTS.tar.gz` | 1506801 | 66 |
| `EXACT_SURFACE_FULL_FIELDS_RESULTS.tar.gz` | 274241957 | 2345 |
| `F_COUPLING_INTERIM_FIELDS_RESULTS.tar.gz` | 262911281 | 2150 |
| `NATIVE_EXTRACTION_FULL_FIELDS_RESULTS.tar.gz` | 128602067 | 1061 |
| `NATIVE_OPERATOR_AUDIT_RESULTS.tar.gz` | 680902 | 83 |
| `ORIGINAL_LAMB_ENRICHMENT_RESULTS.tar.gz` | 6399183 | 16 |
| `ORIGINAL_LAMB_OPERATOR_RESULTS.tar.gz` | 748083 | 10 |
| `STAGE1_FULL_DIAGNOSTICS.tar.gz` | 38213407 | 840 |
| `STAGE1_FULL_FIELDS.tar.gz` | 68577346 | 18 |
| `STAGE1_ROOT_CAUSE_REFINED_RESULTS.tar.gz` | 780486 | 16 |
| `STAGE1_ROOT_CAUSE_RESULTS.tar.gz` | 383442 | 16 |
| `STAGE1_SPATIAL_STUDY_RESULTS.tar.gz` | 1078741 | 7 |
| `STAGE1_TEMPORAL_RESULTS.tar.gz` | 31070842 | 494 |

Additional package: `NekPhysalis_global_operator_package.zip`. Local prototype output directories: `galerkin_test`, `interface_test`, `sem_test3`, `temporal_test`, `temporal_verified`, `temporal_rank12`, `temporal_rank14`, `global_solver_patch_precheck`, `global_solver_patch_precheck_v2`, `gs_pressure_recovery_precheck`. Case fixture directories (`bridge_prepare_fixture`, `bridge_prepare_test`, `global_prepare_test`, `global_prepare_test_v2`) may contain mocked files; never use them as physical simulation inputs.

### 20.3 Exact archived baseline and native/global diagnostic audit JSON

The following are raw source-file contents copied from uploaded archives. They retain original labels, including NOT_CLOSED, FAIL and REVIEW; these are more authoritative than a conversational summary when discrepancies arise.

#### `BASELINE_FREEZE_V4_1_RESULTS.tar.gz` → `BASELINE_FREEZE_V4_1/closure_status.json`

```json
{
  "status": "NOT_CLOSED",
  "checks": [
    {
      "check": "PCORR node residual recomputation",
      "status": "PASS",
      "detail": "element-local values compared to solver phase summary"
    },
    {
      "check": "final interior constrained velocity residual",
      "status": "PASS",
      "detail": "6.531989015363192e-09"
    },
    {
      "check": "final cage residual",
      "status": "PASS",
      "detail": "5.236398282464337e-08"
    },
    {
      "check": "transient cage preservation",
      "status": "OBSERVED",
      "detail": "peak sampled RMS=2.4775082; known baseline limitation, not closure failure"
    },
    {
      "check": "pressure gauge-free matching",
      "status": "PASS",
      "detail": "raw=0.0670892623201165, gauge-free=1.5823112613210483e-17; absolute pressure units"
    },
    {
      "check": "MPI provenance",
      "status": "REVIEW",
      "detail": "{'velocity': 8, 'pressure': 8, 'expected': 64}"
    },
    {
      "check": "P sweep log coverage",
      "status": "PASS",
      "detail": "6/6"
    },
    {
      "check": "P6 force and coefficient reproducibility",
      "status": "PASS",
      "detail": "force relative=1.300617e-07, coefficient vector relative=2.5708341e-07"
    },
    {
      "check": "case configuration review",
      "status": "REVIEW",
      "detail": "inspect case_input_hashes.csv and diffs; confirm actual inputs and MPI log"
    },
    {
      "check": "source provenance",
      "status": "REVIEW",
      "detail": "115 files, 2 differences; manual numerical diff/build review required"
    },
    {
      "check": "BF checkpoint time",
      "status": "REVIEW",
      "detail": "BF step=200000, time=0.4000000000004; compare actual NP field time and steady convergence"
    },
    {
      "check": "BF temporal convergence",
      "status": "REVIEW",
      "detail": "{'previous_time': 0.3000000000003, 'final_time': 0.4000000000004, 'velocity_RMS_Uinf': 0.0010430216838897583, 'pressure_gf_RMS': 6.641397112744754e-06}"
    },
    {
      "check": "BF surface geometry",
      "status": "PASS",
      "detail": "max radial offset/a=8.0768435e-08; geometric face identification, confirm wall BC"
    },
    {
      "check": "P6 field reproducibility",
      "status": "PASS",
      "detail": "[{'region': 'all', 'velocity_RMS_Uinf': 9.93854953957219e-10, 'velocity_relative_L2': 9.93836522591732e-10, 'pressure_gf_RMS': 3.824032159195661e-08}, {'region': 'exterior', 'velocity_RMS_Uinf': 9.93105811337297e-10, 'velocity_relative_L2': 9.930849420366667e-10, 'pressure_gf_RMS': 3.8194458685837546e-08}, {'region': 'interior', 'velocity_RMS_Uinf': 1.7389857018290743e-08, 'velocity_relative_L2': 1.646471055948047e-06, 'pressure_gf_RMS': 8.372739317025011e-07}]"
    },
    {
      "check": "P6 actual GLL field crosscheck",
      "status": "PASS",
      "detail": "RMS=9.311507271639941e-17; max coordinate distance=1.802027509264653e-18; max copy error=5.4672143489065705e-16"
    },
    {
      "check": "Stage38 direct logged three-way",
      "status": "BLOCKED",
      "detail": "0/42 complete logged rings; 6 issues; review phase and BF time separately"
    },
    {
      "check": "P3 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P5 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P6 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P8 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P10 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P12 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "Pdiag sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "BF exterior and surface coverage",
      "status": "REVIEW",
      "detail": "inspect numerical errors and verify BF physical conditions/time/mesh convergence; SEM surface is background trace"
    },
    {
      "check": "Lamb three-way comparison",
      "status": "BLOCKED",
      "detail": "requires source-verified Lamb reconstruction at identical coordinates and coefficient phase"
    },
    {
      "check": "traction validation",
      "status": "REVIEW",
      "detail": "requires verified viscosity and BF; inspect stress and pressure gauge convention"
    },
    {
      "check": "physical leakage causality",
      "status": "LIMITATION",
      "detail": "SEM trace/interior velocity cannot establish physical leakage; requires independent physical-field definition and controlled comparison"
    }
  ],
  "arguments": {
    "root": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED",
    "diag": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI",
    "bf": "/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24",
    "bf_field": "set0.f00004",
    "field": "set0.f00004",
    "out": "BASELINE_FREEZE_V4_1",
    "step": "40000",
    "a": "0.005",
    "z0": "0.0",
    "Uinf": "1.0",
    "viscosity": "0.0001",
    "rho": "1.0",
    "n_angle": "96",
    "n_radius": "24",
    "repro_tol": "0.001",
    "node_tol": "1e-06",
    "final_cage_tol": "1e-06",
    "pressure_tol": "1e-06",
    "mpi_log": "None",
    "bf_reviewed": "False",
    "case_reviewed": "False",
    "baseline_core": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/P06_U6400_HN3_GL048_S1S1_Q1140_32MPI/.nek_uniformmesh/core",
    "diag_core": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI/.nek_uniformmesh/core",
    "source_reviewed": "False",
    "lamb_csv": "None",
    "stage38_columns": "None",
    "lamb_reviewed": "False",
    "diagnostic_only": "False",
    "self_test": "False"
  }
}
```

#### `BASELINE_FINAL_RESULTS.tar.gz` → `BASELINE_FINAL/closure_status.json`

```json
{
  "status": "NOT_CLOSED",
  "checks": [
    {
      "check": "PCORR node residual recomputation",
      "status": "PASS",
      "detail": "element-local values compared to solver phase summary"
    },
    {
      "check": "final interior constrained velocity residual",
      "status": "PASS",
      "detail": "6.531989015363192e-09"
    },
    {
      "check": "final cage residual",
      "status": "PASS",
      "detail": "5.236398282464337e-08"
    },
    {
      "check": "transient cage preservation",
      "status": "OBSERVED",
      "detail": "peak sampled RMS=2.4775082; known baseline limitation, not closure failure"
    },
    {
      "check": "pressure gauge-free matching",
      "status": "PASS",
      "detail": "raw=0.0670892623201165, gauge-free=1.5823112613210483e-17; absolute pressure units"
    },
    {
      "check": "MPI rank evidence",
      "status": "PASS",
      "detail": "{'actual_log_ranks': [8], 'expected': 8, 'diagnostic_counts': {'velocity': 8, 'pressure': 8, 'expected': 64}, 'note': 'archive legacy expected value is not authoritative'}"
    },
    {
      "check": "P sweep log coverage",
      "status": "PASS",
      "detail": "6/6"
    },
    {
      "check": "P6 force and coefficient reproducibility",
      "status": "PASS",
      "detail": "force relative=1.300617e-07, coefficient vector relative=2.5708341e-07"
    },
    {
      "check": "case configuration review",
      "status": "REVIEW",
      "detail": "inspect case_input_hashes.csv and diffs; confirm actual inputs and MPI log"
    },
    {
      "check": "source provenance",
      "status": "REVIEW",
      "detail": "115 files, 2 differences; manual numerical diff/build review required"
    },
    {
      "check": "BF checkpoint time",
      "status": "REVIEW",
      "detail": "BF step=200000, time=0.4000000000004; compare actual NP field time and steady convergence"
    },
    {
      "check": "BF temporal convergence",
      "status": "REVIEW",
      "detail": "{'previous_time': 0.3000000000003, 'final_time': 0.4000000000004, 'velocity_RMS_Uinf': 0.0010430216838897583, 'pressure_gf_RMS': 6.641397112744754e-06}"
    },
    {
      "check": "BF surface geometry",
      "status": "PASS",
      "detail": "max radial offset/a=8.0768435e-08; geometric face identification, confirm wall BC"
    },
    {
      "check": "P6 field reproducibility",
      "status": "PASS",
      "detail": "[{'region': 'all', 'velocity_RMS_Uinf': 9.93854953957219e-10, 'velocity_relative_L2': 9.93836522591732e-10, 'pressure_gf_RMS': 3.824032159195661e-08}, {'region': 'exterior', 'velocity_RMS_Uinf': 9.93105811337297e-10, 'velocity_relative_L2': 9.930849420366667e-10, 'pressure_gf_RMS': 3.8194458685837546e-08}, {'region': 'interior', 'velocity_RMS_Uinf': 1.7389857018290743e-08, 'velocity_relative_L2': 1.646471055948047e-06, 'pressure_gf_RMS': 8.372739317025011e-07}]"
    },
    {
      "check": "P6 field pressure reproducibility",
      "status": "PASS",
      "detail": "absolute pressure units; all/exterior/interior"
    },
    {
      "check": "P6 actual GLL field crosscheck",
      "status": "PASS",
      "detail": "RMS=9.311507271639941e-17; max coordinate distance=1.802027509264653e-18; max copy error=5.4672143489065705e-16"
    },
    {
      "check": "Stage38 direct logged three-way",
      "status": "PASS",
      "detail": "42/42 complete logged rings; 0 issues; review phase and BF time separately"
    },
    {
      "check": "Stage38 coefficient phase",
      "status": "REVIEW",
      "detail": "writer checkpoint phase and BF reference time require independent review"
    },
    {
      "check": "P3 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P5 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P6 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P8 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P10 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P12 sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "Pdiag sampling",
      "status": "PASS",
      "detail": "SEM ring coverage and interior quadrature"
    },
    {
      "check": "P3 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 3, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 16, 'rms': 4.5503565318568727e-10, 'max': np.float64(8.640027860254225e-10)}]"
    },
    {
      "check": "P5 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 5, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 44, 'rms': 1.4473212283320237e-08, 'max': np.float64(4.2839545762297216e-08)}]"
    },
    {
      "check": "P6 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 6, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 60, 'rms': 3.016243686822492e-08, 'max': np.float64(1.4068781268183426e-07)}]"
    },
    {
      "check": "P8 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 8, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 104, 'rms': 4.021126804355574e-09, 'max': np.float64(1.7742075637089838e-08)}]"
    },
    {
      "check": "P10 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 10, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 156, 'rms': 8.63496674716735e-09, 'max': np.float64(8.459009620032362e-08)}]"
    },
    {
      "check": "P12 native interior RMS",
      "status": "PASS",
      "detail": "[{'P': 12, 'region': 'all_inside', 'kind': 'native_GLJ_GLL_geometric', 'n': 224, 'rms': 1.2117753272330857e-08, 'max': np.float64(1.1709650241993393e-07)}]"
    },
    {
      "check": "BF exterior and surface coverage",
      "status": "REVIEW",
      "detail": "inspect numerical errors and verify BF physical conditions/time/mesh convergence; SEM surface is background trace"
    },
    {
      "check": "Optional independent Lamb reconstruction",
      "status": "REVIEW",
      "detail": "optional independent exact-surface reconstruction; Stage38 logged rings evaluated separately; requires source-verified phase"
    },
    {
      "check": "traction validation",
      "status": "REVIEW",
      "detail": "requires verified viscosity and BF; inspect stress and pressure gauge convention"
    },
    {
      "check": "physical leakage causality",
      "status": "LIMITATION",
      "detail": "SEM trace/interior velocity cannot establish physical leakage; requires independent physical-field definition and controlled comparison"
    }
  ],
  "arguments": {
    "root": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED",
    "diag": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI",
    "bf": "/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24",
    "bf_field": "set0.f00004",
    "field": "set0.f00004",
    "out": "BASELINE_FINAL",
    "step": "40000",
    "a": "0.005",
    "z0": "0.0",
    "Uinf": "1.0",
    "viscosity": "0.0001",
    "rho": "1.0",
    "n_angle": "96",
    "n_radius": "24",
    "repro_tol": "0.001",
    "node_tol": "1e-06",
    "final_cage_tol": "1e-06",
    "pressure_tol": "1e-06",
    "expected_diag_ranks": "8",
    "mpi_log": "None",
    "bf_reviewed": "False",
    "case_reviewed": "False",
    "baseline_core": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/P06_U6400_HN3_GL048_S1S1_Q1140_32MPI/.nek_uniformmesh/core",
    "diag_core": "/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI/.nek_uniformmesh/core",
    "source_reviewed": "False",
    "lamb_csv": "None",
    "lamb_reviewed": "False",
    "diagnostic_only": "False",
    "stage38_only": "False",
    "self_test": "False"
  }
}
```

#### `ENRICHED_NATIVE_BRIDGE_RESULTS.tar.gz` → `ENRICHED_NATIVE_BRIDGE/bridge_audit.json`

```json
{
  "local": {
    "max_abs": [
      3.3306690738754696e-16,
      1.3877787807814457e-16,
      8.366918269331336e-14,
      3.064215547965432e-14,
      1.7763568394002505e-15,
      1.1102230246251565e-15,
      1.1368683772161603e-13,
      5.684341886080802e-14
    ],
    "scaled_max": [
      3.3306690738754696e-16,
      1.3877787807814457e-16,
      1.2107189182174657e-14,
      6.6704653112836705e-15,
      1.7767047165821212e-16,
      3.073644964282608e-16,
      3.760866229831064e-16,
      6.219793747975381e-16
    ]
  },
  "assembled": {
    "max_abs": [
      3.3306690738754696e-16,
      1.3877787807814457e-16,
      8.366918269331336e-14,
      3.064215547965432e-14,
      1.7763568394002505e-15,
      1.1102230246251565e-15,
      1.1368683772161603e-13,
      5.684341886080802e-14
    ],
    "scaled_max": [
      3.3306690738754696e-16,
      1.3877787807814457e-16,
      1.2107189182174657e-14,
      6.6704653112836705e-15,
      1.8773565189539978e-16,
      3.073644964282608e-16,
      3.760866229831064e-16,
      6.219793747975381e-16
    ]
  },
  "div_max": 2.4980018054066022e-15,
  "adjoint_max": 3.9968028886505635e-15,
  "lift_norm_max": 7.105427357601002e-15,
  "pass": true
}
```

#### `ENRICHED_GLOBAL_OPERATOR_RESULTS.tar.gz` → `ENRICHED_GLOBAL_OPERATOR/global_audit.json`

```json
{
  "scope": "global action only; no time stepping, no masks or inverses",
  "elements": {
    "71": {
      "identity_relative_by_component": [
        3.885475987708938e-15,
        3.75640940863058e-15,
        1.3953947118028845e-13,
        2.983741865811985e-14,
        1.372523019183444e-14,
        0.032956420278645635
      ],
      "identity_raw_relative": [
        3.885475987708938e-15,
        3.75640940863058e-15,
        1.3953947118028845e-13,
        0.05442176870748406,
        1.372523019183444e-14,
        0.032956420278645635
      ],
      "identity_div_relative": 5.1616667767554384e-14,
      "native_volume_ratio": 0.9999999999999998,
      "modal_conversion_max": 1.2027867851011065e-19,
      "enriched_mass_eigenvalues": [
        2.606001720439875e-14,
        8.456893738777625e-13,
        1.0317088695288493e-12,
        1.7623065721466874e-12,
        6.9911242429912375e-12,
        8.340103560122357e-12,
        1.1052987453468405e-11,
        1.619205174641371e-11,
        2.0350760341602835e-11,
        2.8840340714617497e-11,
        3.5228174336796173e-11,
        4.528567583502938e-11,
        5.4822938224361155e-11,
        6.312478731217963e-11,
        1.2877754491340514e-10,
        1.5848868915967334e-10,
        1.8918219455068187e-10,
        2.0433289546502743e-10,
        2.1714795746054477e-10,
        2.44281943098129e-10,
        2.7055609211347816e-10,
        3.022437288281618e-10,
        3.1108873538535166e-10,
        3.5397956050184945e-10,
        3.72642015253922e-10,
        4.1815442064976644e-10,
        4.823819396478848e-10,
        5.090881753139945e-10,
        5.604831041783943e-10,
        6.527900019788966e-10,
        6.659701533027468e-10,
        7.978107796704289e-10,
        1.141868781964287e-09,
        1.2434728194512209e-09,
        1.4855429994560195e-09,
        1.608796817785557e-09,
        1.6220380667459498e-09,
        1.883465655747151e-09,
        2.012428787846889e-09,
        2.2367001246111903e-09,
        2.285529759241496e-09,
        2.615726798090345e-09,
        2.8638624227985196e-09,
        3.1263212530227276e-09,
        3.2709900321755227e-09,
        3.400230936388727e-09,
        3.866164062225251e-09,
        4.015034928702585e-09,
        4.596524553914428e-09
      ]
    },
    "72": {
      "identity_relative_by_component": [
        3.1807871705849517e-15,
        3.389359009034659e-15,
        1.6729821396259225e-13,
        2.872471866398258e-14,
        7.302929927556575e-15,
        0.039729535128191606
      ],
      "identity_raw_relative": [
        3.1807871705849517e-15,
        3.389359009034659e-15,
        1.6729821396259225e-13,
        0.05442176870748411,
        7.302929927556575e-15,
        0.039729535128191606
      ],
      "identity_div_relative": 4.79609931797817e-14,
      "native_volume_ratio": 0.9999999999999998,
      "modal_conversion_max": 9.740878893424454e-21,
      "enriched_mass_eigenvalues": [
        -5.097497188587391e-26,
        1.024991765368432e-26,
        2.5677095672062253e-26,
        1.7587371916265726e-24,
        6.65021369583002e-24,
        5.209176324891339e-23,
        8.244736947075721e-22,
        2.0756030898134806e-21,
        1.3766388063873256e-20,
        5.823362332765396e-20,
        1.7871923354178677e-19,
        3.966369830398689e-19,
        2.4992947505790198e-18,
        7.880072575979219e-18,
        1.3760628073419673e-17,
        2.4198111208138087e-17,
        3.669249560293459e-17,
        1.3676284457896288e-16,
        2.9305376455188457e-16,
        4.540117922785357e-16,
        7.043593751768746e-16,
        1.7753407532537923e-15,
        4.065521604779955e-15,
        1.179067996342761e-14,
        2.8532205126639116e-14,
        5.9723895793079e-14,
        7.84898360156295e-14,
        1.4931979155808426e-13,
        1.5672999877717692e-13,
        2.805470177379515e-13,
        1.0973970212710313e-12,
        1.9530807893150048e-12,
        3.409523348834756e-12,
        4.67020252761166e-12,
        5.678593133393375e-12,
        7.232112019755204e-12,
        1.7631321479361228e-11,
        2.387884368122204e-11,
        3.8905422283694876e-11,
        5.4909511370518323e-11,
        5.978685717967148e-11,
        7.117156925648918e-11,
        1.0628827546178818e-10,
        1.4962624303828542e-10,
        1.737070625764832e-10,
        1.996013247703139e-10,
        4.048568888734361e-10,
        4.4451859331034647e-10,
        8.326042511204303e-10
      ]
    },
    "73": {
      "identity_relative_by_component": [
        2.889438105899793e-15,
        3.610812144730168e-15,
        2.197912394927181e-13,
        3.495488290471593e-14,
        1.0152537010359588e-14,
        0.0346846846846849
      ],
      "identity_raw_relative": [
        2.889438105899793e-15,
        3.610812144730168e-15,
        2.197912394927181e-13,
        0.054421768707484004,
        1.0152537010359588e-14,
        0.0346846846846849
      ],
      "identity_div_relative": 4.731527878692477e-14,
      "native_volume_ratio": 1.0000000000000002,
      "modal_conversion_max": 4.446922973085077e-20,
      "enriched_mass_eigenvalues": [
        -1.8563707497940593e-26,
        3.5819162410559e-27,
        1.326619471135876e-26,
        1.803286205481825e-24,
        6.714303931339796e-24,
        5.2137372733313545e-23,
        8.244758188589369e-22,
        2.0756655258506715e-21,
        1.376640127785396e-20,
        5.823364749393446e-20,
        1.7871912502534284e-19,
        3.966369585190201e-19,
        2.499294743662619e-18,
        7.880072566639392e-18,
        1.376062801550622e-17,
        2.419811120684293e-17,
        3.669249560826139e-17,
        1.367628445468183e-16,
        2.9305376457745184e-16,
        4.540117922723684e-16,
        7.043593751777937e-16,
        1.7753407532719722e-15,
        4.065521604756658e-15,
        1.1790679963353167e-14,
        2.8532205126633525e-14,
        5.972389579308893e-14,
        7.848983601563257e-14,
        1.4931979155807856e-13,
        1.567299987771725e-13,
        2.8054701773795865e-13,
        1.0973970212710272e-12,
        1.953080789315001e-12,
        3.409523348834775e-12,
        4.670202527611653e-12,
        5.678593133393366e-12,
        7.2321120197551974e-12,
        1.7631321479361228e-11,
        2.387884368122202e-11,
        3.8905422283694844e-11,
        5.490951137051839e-11,
        5.978685717967157e-11,
        7.117156925648925e-11,
        1.062882754617882e-10,
        1.4962624303828555e-10,
        1.73707062576483e-10,
        1.99601324770314e-10,
        4.0485688887343655e-10,
        4.44518593310347e-10,
        8.326042511204313e-10
      ]
    },
    "74": {
      "identity_relative_by_component": [
        3.5458411103836284e-15,
        3.899903854904802e-15,
        2.2644090847266012e-13,
        2.3958931936622163e-14,
        1.15814322912709e-14,
        0.032229965156794785
      ],
      "identity_raw_relative": [
        3.5458411103836284e-15,
        3.899903854904802e-15,
        2.2644090847266012e-13,
        0.05442176870748416,
        1.15814322912709e-14,
        0.032229965156794785
      ],
      "identity_div_relative": 4.841062300172662e-14,
      "native_volume_ratio": 1.0,
      "modal_conversion_max": 1.6855955650360577e-19,
      "enriched_mass_eigenvalues": [
        2.6060017205968504e-14,
        8.456893738764924e-13,
        1.0317088695287574e-12,
        1.7623065721464355e-12,
        6.991124242990976e-12,
        8.340103560122657e-12,
        1.1052987453467298e-11,
        1.6192051746413637e-11,
        2.035076034160226e-11,
        2.884034071461808e-11,
        3.522817433679627e-11,
        4.5285675835029274e-11,
        5.482293822436111e-11,
        6.312478731218003e-11,
        1.2877754491340537e-10,
        1.5848868915967365e-10,
        1.891821945506817e-10,
        2.043328954650268e-10,
        2.1714795746054508e-10,
        2.4428194309812906e-10,
        2.705560921134781e-10,
        3.0224372882816187e-10,
        3.1108873538535156e-10,
        3.5397956050184966e-10,
        3.7264201525392294e-10,
        4.1815442064976763e-10,
        4.823819396478856e-10,
        5.090881753139945e-10,
        5.604831041783948e-10,
        6.527900019788961e-10,
        6.659701533027457e-10,
        7.978107796704286e-10,
        1.1418687819642883e-09,
        1.2434728194512196e-09,
        1.4855429994560172e-09,
        1.6087968177855556e-09,
        1.6220380667459496e-09,
        1.883465655747154e-09,
        2.012428787846888e-09,
        2.236700124611196e-09,
        2.2855297592414984e-09,
        2.6157267980903475e-09,
        2.8638624227985217e-09,
        3.1263212530227276e-09,
        3.270990032175526e-09,
        3.4002309363887305e-09,
        3.866164062225253e-09,
        4.015034928702583e-09,
        4.596524553914428e-09
      ]
    },
    "231": {
      "identity_relative_by_component": [
        6.1386465578325915e-15,
        5.7974628891157394e-15,
        1.0701086288586129e-13,
        4.779545639015612e-14,
        1.2104311470830783e-14,
        8.429048094263007e-15
      ],
      "identity_raw_relative": [
        6.1386465578325915e-15,
        5.7974628891157394e-15,
        1.0701086288586129e-13,
        4.779545639015612e-14,
        1.2104311470830783e-14,
        8.429048094263007e-15
      ],
      "identity_div_relative": 5.710366160522345e-14,
      "native_volume_ratio": 0.9999999999999993,
      "modal_conversion_max": 2.286988957586611e-19,
      "enriched_mass_eigenvalues": [
        4.6895893582697083e-11,
        6.443625780698763e-11,
        8.800225934909233e-11,
        1.2025417677882325e-10,
        2.8349381136439005e-10,
        3.038194241857877e-10,
        3.834051729400326e-10,
        4.1959612165188104e-10,
        4.765865087513691e-10,
        5.114354916269427e-10,
        5.253919459958254e-10,
        5.883368747607335e-10,
        6.023243183392162e-10,
        6.271753355038655e-10,
        6.559844095986492e-10,
        7.006821164037766e-10,
        7.318828594755718e-10,
        8.07325639209083e-10,
        8.315513144222133e-10,
        9.433979543940864e-10,
        1.0005311488891616e-09,
        1.088559176377525e-09,
        1.1030923800893397e-09,
        1.1921530833197307e-09,
        1.8142850052228682e-09,
        2.4410954072587448e-09,
        2.8262957148304417e-09,
        3.2332770452590426e-09,
        3.5694208566785654e-09,
        3.689552264974335e-09,
        3.784835233423719e-09,
        3.977122982971064e-09,
        4.3510334387362554e-09,
        4.766426203701734e-09,
        4.809024070075085e-09,
        5.025875661173116e-09,
        5.770126161293218e-09,
        5.798063194759086e-09,
        6.315407145407675e-09,
        6.369040768989907e-09,
        6.411384105486587e-09,
        7.3410378749438546e-09,
        7.808365437080571e-09,
        8.05247691592892e-09,
        8.644179865725218e-09,
        9.029278147871761e-09,
        9.91658606825818e-09,
        9.997891265814048e-09,
        1.0981055823806975e-08
      ]
    },
    "232": {
      "identity_relative_by_component": [
        3.923325922549705e-15,
        4.179566268897398e-15,
        8.785384410241798e-14,
        3.915095022925694e-14,
        1.3763618253929909e-14,
        6.147268541973471e-15
      ],
      "identity_raw_relative": [
        3.923325922549705e-15,
        4.179566268897398e-15,
        8.785384410241798e-14,
        3.915095022925694e-14,
        1.3763618253929909e-14,
        6.147268541973471e-15
      ],
      "identity_div_relative": 5.2693989959042066e-14,
      "native_volume_ratio": 0.9999999999999999,
      "modal_conversion_max": 2.270048298641525e-19,
      "enriched_mass_eigenvalues": [
        7.26601311203584e-13,
        5.2559522536215075e-12,
        2.029039710359022e-11,
        3.766352844873867e-11,
        4.598743415049408e-11,
        8.561685113187898e-11,
        9.494245886620592e-11,
        1.179942579395964e-10,
        2.1354660314683946e-10,
        2.2846900951347477e-10,
        2.995048771117721e-10,
        3.040867243840545e-10,
        3.4637551860539075e-10,
        4.961860077105214e-10,
        5.101902514078718e-10,
        5.628521176783461e-10,
        6.390502640370406e-10,
        6.865153714511109e-10,
        7.293359115970783e-10,
        7.861943795542133e-10,
        8.40190380242821e-10,
        8.974266768429574e-10,
        1.0042756316729918e-09,
        1.0171433018521532e-09,
        1.0713521846815354e-09,
        1.1575106623456728e-09,
        1.4100664038168684e-09,
        1.8945113574341724e-09,
        2.0428527139917363e-09,
        2.5001367434413827e-09,
        2.995347260284679e-09,
        3.3747669922232232e-09,
        3.895097113582313e-09,
        4.342626641230185e-09,
        4.602815869785717e-09,
        5.001555204247259e-09,
        5.051021003345311e-09,
        5.512796623366754e-09,
        5.862019185018298e-09,
        6.179789088067481e-09,
        6.732495345227332e-09,
        7.112825561424999e-09,
        7.7685807463823e-09,
        8.084030450994058e-09,
        9.089380860483387e-09,
        9.396903726269177e-09,
        1.0343846430379343e-08,
        1.0630084721137522e-08,
        1.1752425561231965e-08
      ]
    },
    "233": {
      "identity_relative_by_component": [
        5.001070029734798e-15,
        5.2487576400106845e-15,
        1.4658576580792113e-13,
        6.357548599311905e-14,
        8.33248440360351e-15,
        8.974051158633169e-15
      ],
      "identity_raw_relative": [
        5.001070029734798e-15,
        5.2487576400106845e-15,
        1.4658576580792113e-13,
        6.357548599311905e-14,
        8.33248440360351e-15,
        8.974051158633169e-15
      ],
      "identity_div_relative": 5.315512468668757e-14,
      "native_volume_ratio": 1.0,
      "modal_conversion_max": 2.168404344971009e-19,
      "enriched_mass_eigenvalues": [
        7.26601311201499e-13,
        5.25595225362292e-12,
        2.0290397103592337e-11,
        3.7663528448738435e-11,
        4.598743415049369e-11,
        8.561685113187878e-11,
        9.494245886620807e-11,
        1.1799425793959786e-10,
        2.1354660314684145e-10,
        2.2846900951347718e-10,
        2.995048771117698e-10,
        3.0408672438405383e-10,
        3.4637551860539127e-10,
        4.961860077105211e-10,
        5.101902514078707e-10,
        5.628521176783464e-10,
        6.390502640370417e-10,
        6.86515371451112e-10,
        7.293359115970793e-10,
        7.861943795542148e-10,
        8.401903802428216e-10,
        8.974266768429596e-10,
        1.004275631672992e-09,
        1.0171433018521528e-09,
        1.0713521846815356e-09,
        1.1575106623456722e-09,
        1.4100664038168719e-09,
        1.894511357434173e-09,
        2.042852713991736e-09,
        2.5001367434413807e-09,
        2.9953472602846798e-09,
        3.3747669922232253e-09,
        3.895097113582311e-09,
        4.342626641230186e-09,
        4.602815869785715e-09,
        5.001555204247263e-09,
        5.051021003345316e-09,
        5.512796623366756e-09,
        5.862019185018291e-09,
        6.179789088067476e-09,
        6.732495345227329e-09,
        7.112825561425001e-09,
        7.768580746382307e-09,
        8.08403045099406e-09,
        9.089380860483394e-09,
        9.396903726269182e-09,
        1.0343846430379352e-08,
        1.0630084721137512e-08,
        1.1752425561231959e-08
      ]
    },
    "234": {
      "identity_relative_by_component": [
        5.363713944879005e-15,
        5.288430789217115e-15,
        1.2309706443331635e-13,
        4.7430063649155785e-14,
        6.6671189319874904e-15,
        9.931948831673035e-15
      ],
      "identity_raw_relative": [
        5.363713944879005e-15,
        5.288430789217115e-15,
        1.2309706443331635e-13,
        4.7430063649155785e-14,
        6.6671189319874904e-15,
        9.931948831673035e-15
      ],
      "identity_div_relative": 4.8461360131099226e-14,
      "native_volume_ratio": 0.9999999999999997,
      "modal_conversion_max": 2.168404344971009e-19,
      "enriched_mass_eigenvalues": [
        4.689589358269714e-11,
        6.443625780698759e-11,
        8.800225934909326e-11,
        1.2025417677882343e-10,
        2.8349381136439046e-10,
        3.038194241857877e-10,
        3.8340517294003256e-10,
        4.195961216518831e-10,
        4.765865087513669e-10,
        5.114354916269429e-10,
        5.253919459958246e-10,
        5.883368747607323e-10,
        6.023243183392173e-10,
        6.271753355038645e-10,
        6.559844095986485e-10,
        7.006821164037767e-10,
        7.3188285947557e-10,
        8.0732563920908e-10,
        8.315513144222131e-10,
        9.433979543940887e-10,
        1.0005311488891587e-09,
        1.0885591763775247e-09,
        1.103092380089336e-09,
        1.1921530833197324e-09,
        1.8142850052228651e-09,
        2.441095407258747e-09,
        2.8262957148304392e-09,
        3.2332770452590455e-09,
        3.5694208566785638e-09,
        3.6895522649743363e-09,
        3.7848352334237225e-09,
        3.9771229829710694e-09,
        4.351033438736251e-09,
        4.766426203701736e-09,
        4.809024070075079e-09,
        5.025875661173126e-09,
        5.770126161293217e-09,
        5.798063194759097e-09,
        6.315407145407676e-09,
        6.369040768989915e-09,
        6.411384105486596e-09,
        7.341037874943853e-09,
        7.808365437080581e-09,
        8.052476915928914e-09,
        8.64417986572523e-09,
        9.029278147871755e-09,
        9.916586068258194e-09,
        9.997891265814034e-09,
        1.0981055823806981e-08
      ]
    }
  },
  "completion": [
    0.8000000000005,
    8.0,
    3.3306690738754696e-15,
    1.298223681334143e-14,
    1.298223681334143e-14,
    7369091.228605907,
    1.3552527156068805e-19,
    0.27274158730161563,
    46979.28741293908,
    6.5111319114130595e-12,
    2056719.3017470913,
    162757.14712989854
  ],
  "cross_rank_nonzero_delta_nodes": 0,
  "missing_expected_copies": [],
  "action_relative_max": 8.882797690337126e-14,
  "identity_relative_max": 0.039729535128191606,
  "assembled_delta_abs_max": 0.0,
  "missing_delta_nodes": 0,
  "exterior_copies": 58,
  "patch_ownership": {
    "0": 8,
    "1": 0,
    "2": 0,
    "3": 0,
    "4": 0,
    "5": 0,
    "6": 0,
    "7": 0
  },
  "action_pass": true,
  "normalization_pass": true,
  "identity_pass": false,
  "global_adjoint_abs": [
    1.298223681334143e-14,
    1.298223681334143e-14
  ],
  "global_adjoint_relative": 2.763395855545874e-19,
  "global_helmholtz_symmetry_relative": 3.1657853873798643e-18,
  "positive_energy_two_probes": true,
  "ready_for_solver": false
}
```

#### `ENRICHED_GLOBAL_SOLVER_RESULTS.tar.gz` → `ENRICHED_GLOBAL_SOLVER/gs_audit.json`

```json
{
  "scope": "global homogeneous correction / manufactured algebraic solve; zero CFD steps",
  "ready_for_time_stepping": false,
  "completion": [
    0.8000000000005,
    8.0,
    6400.0,
    13.488354229
  ],
  "map_audit": [
    8.0,
    4.2458481175344787e-10,
    0.0
  ],
  "identity": [
    [
      1.0,
      5.948801552940683e-15,
      1.3763618253929889e-14,
      5.710366160522333e-14
    ],
    [
      2.0,
      0.019974889845907742,
      0.04005900926424496,
      0.0035217664780260198
    ]
  ],
  "preflight": [
    2.4206126051055366e-15,
    82.80362656720743,
    0.0,
    0.004631705957015835,
    82.80362656720743,
    6.13820909210331e-09,
    6.505213034913027e-13
  ],
  "helmholtz": [
    [
      100.0,
      5.7237545191968824e-08,
      0.0
    ],
    [
      17.0,
      7.993834787043854e-10,
      1.0,
      1.2617395787183699e-08,
      1559.7255833450358,
      9.855564589846855e-09
    ]
  ],
  "predictor": [
    18.0,
    1.4751083430564954e-10,
    1.0
  ],
  "mixed": [
    200.0,
    0.001017439010830097,
    0.0,
    9.95341832345126e-10,
    1.0,
    0.0010174390108300278,
    1.4766842283842412e-10,
    1667.3734942703525,
    0.0002923811866781789,
    0.5988509963335084,
    -3.057969803476819e-05,
    0.0002922445001454048,
    -3.05796979546199e-05
  ],
  "projection": null,
  "owners": {
    "gs_owner_r00000.dat": [
      71,
      72,
      73,
      74,
      231,
      232,
      233,
      234
    ],
    "gs_owner_r00001.dat": [],
    "gs_owner_r00002.dat": [],
    "gs_owner_r00003.dat": [],
    "gs_owner_r00004.dat": [],
    "gs_owner_r00005.dat": [],
    "gs_owner_r00006.dat": [],
    "gs_owner_r00007.dat": []
  },
  "surface_1": {
    "scope": "offline reconstruction using runtime solved correction and frozen N13 Lamb; not CFD physical solution",
    "normal_rms": 1.7200950303572473e-17,
    "tangent_rms": 3.3577638059729034e-16,
    "normal_mse": 2.9587269134597e-34,
    "tangent_mse": 1.1274577776701638e-31,
    "normal_L2": 3.048789060480144e-19,
    "tangent_L2": 5.951481388327834e-18,
    "normal_max": 1.3588233119436748e-16,
    "tangent_max": 2.5893367655436626e-15,
    "correction_trace_max": 7.89213980881301e-18,
    "coefficient_trace_max": 0.04241394861524857,
    "offwall_correction_rms": 6.902962687293773e-05,
    "poles_equator_velocity": [
      [
        0.0,
        0.0
      ],
      [
        0.0,
        0.0
      ],
      [
        0.0,
        0.0
      ]
    ],
    "extraction_correction_RMS_error": 2.1920710581241956e-05,
    "extraction_correction_relative_error": 0.0020076917037806113,
    "local_velocity_L2_relative": 0.00031242948537119584,
    "local_pressure_L2_relative": 0.022117517837710102,
    "local_velocity_error_max": 0.0001356403164262456,
    "quadrature_order": 24
  },
  "metric_columns": {
    "completion": [
      "time",
      "mpi_ranks",
      "global_elements",
      "elapsed_s"
    ],
    "identity": [
      "probe_id",
      "local_H_relative",
      "local_G_relative",
      "local_D_relative"
    ],
    "map_audit": [
      "patch_elements",
      "geometry_mask_max_error",
      "copy_weight_error"
    ],
    "preflight": [
      "adjoint_relative",
      "G1_over_Gp_norm",
      "constant_null_removed",
      "target_constant_compatibility_relative",
      "native_G1_over_Gp_norm",
      "hybrid_native_constant_gradient_defect_relative",
      "manufactured_boundary_flux_defect_over_a2"
    ],
    "helmholtz_diagonal": [
      "iterations",
      "true_residual_relative",
      "converged"
    ],
    "helmholtz_patch": [
      "iterations",
      "true_residual_relative",
      "converged",
      "H_energy_error_relative",
      "coefficient_error_relative",
      "physical_velocity_L2_error_relative"
    ],
    "predictor": [
      "iterations",
      "true_residual_relative",
      "converged"
    ],
    "mixed": [
      "outer_iterations",
      "outer_residual_relative",
      "outer_converged",
      "correction_H_residual_relative",
      "correction_H_converged",
      "full_divergence_defect_relative_to_Schur_rhs",
      "momentum_defect_relative",
      "coefficient_error_relative",
      "H_energy_error_relative",
      "pressure_error_relative",
      "integrated_divergence_per_radian",
      "physical_velocity_L2_error_relative",
      "independent_boundary_flux_per_radian"
    ],
    "projection": [
      "outer_iterations",
      "outer_residual_relative",
      "outer_converged",
      "correction_H_residual_relative",
      "correction_H_converged",
      "full_divergence_relative_to_initial",
      "integrated_divergence_per_radian",
      "independent_boundary_flux_per_radian"
    ]
  },
  "checks": {
    "runtime_complete": true,
    "ownership_map": true,
    "masked_low_order_identity": true,
    "adjoint_and_compatibility": true,
    "helmholtz_inverse": true,
    "mixed_solve": false,
    "zero_divergence_projection": false,
    "surface_1": true,
    "surface_2": false,
    "local_manufactured_accuracy": false
  },
  "diagnostic_pass": false,
  "notes": "High-order identity is descriptive: consistent full-element mass differs from native collocation. Pressure gauge is removed only if native constant mode is null and enriched constant mode passes consistency. No cage mask, no coefficient feedback, no temporal lifting."
}
```

### 20.4 Latest pressure recovery precheck (exact JSON)

This includes the prior runtime audit, derivative accuracy, pressure spectrum and local tests. It is NOT a new HPC result.


#### `global_operator_precheck.json`

```json
{
  "scope": "Offline precheck only. Actual archived A03 native audit geometry/mass; actual N13 native bridge matrices. No new Nek5000 MPI execution.",
  "archive_native_volume_ratios": {
    "71": 1.0,
    "72": 1.0,
    "73": 1.0000000000000004,
    "74": 1.0000000000000002,
    "231": 0.9999999999999996,
    "232": 1.0000000000000002,
    "233": 1.0000000000000002,
    "234": 1.0
  },
  "archive_native_pressure_geometry_max_dimensionless": {
    "71": 3.3306690738754696e-15,
    "72": 2.3314683517128287e-15,
    "73": 1.1102230246251565e-15,
    "74": 1.7763568394002505e-15,
    "231": 2.886579864025407e-15,
    "232": 2.220446049250313e-15,
    "233": 2.220446049250313e-15,
    "234": 2.4424906541753444e-15
  },
  "modal_to_nodal_divergence_max_abs": 2.185345003916095e-19,
  "unique_patch_nodes": 325,
  "expected_patch_node_element_copies": 450,
  "expected_exterior_copies": 58,
  "local_fortran_syntax_mock_include": "PASS",
  "prepare_fixture_with_actual_snapshot": "PASS; HPC helper fixture, not full production build",
  "analyzer_synthetic_input_test": "PASS; not a native action result",
  "actual_mpi_global_action": "NOT RUN"
}
```

#### `global_solver_precheck.json`

```json
{
  "actual_previous_archive": "5269e25db3800cfc120edbec1887515d0f88d9732e0ee9791bf5e229fbe06bb0",
  "actual_patch": {
    "scope": "assembled enriched patch only; no exterior contribution to patch PC; actual full H is not altered",
    "nodes": 325,
    "copies": 450,
    "patch_elements": [
      71,
      72,
      73,
      74,
      231,
      232,
      233,
      234
    ],
    "active_patch_dofs": 625,
    "discarded_operator_dofs": 0,
    "pc_floor_relative": 1e-12,
    "pc_floor_absolute": 1.5851555590509516e-11,
    "preconditioner_floored_modes": 4,
    "scaled_eigen_min": 9.831295225987793e-15,
    "scaled_eigen_max": 15.851555590509518,
    "scaled_condition": 1612356787802275.0,
    "patch_diag_min": 2.411756159994441e-12,
    "patch_diag_max": 0.000792051193985339,
    "relative_asymmetry": 4.277667674445695e-17,
    "patch_pcg_iterations": 1,
    "patch_pcg_true_relative_residual": 5.706243948376202e-14,
    "patch_pcg_relative_coefficient_error": 1.8780152928789773,
    "patch_pcg_relative_energy_error": 1.6739323789014114e-09,
    "patch_pcg_relative_velocity_L2_error": 1.3563103717681813e-09,
    "hmax": 400,
    "pmax": 200,
    "htol": 1e-09,
    "ptol": 1e-07
  },
  "actual_snapshot_boundary": {
    "bounds_nondimensional": [
      [
        -72.0,
        0.0
      ],
      [
        88.0,
        40.00000000000001
      ]
    ],
    "dimensions": [
      160,
      40
    ],
    "face_node_entries": 1680,
    "face_areas_per_radian": [
      0.02,
      0.02,
      0.16000000000000011
    ],
    "expected_face_areas_per_radian": [
      0.020000000000000007,
      0.020000000000000007,
      0.16000000000000003
    ],
    "scope": "Independent outer-face polynomial integration; physical units per radian"
  },
  "actual_patch_constant_gradient_delta_abs_l2": 9.850162916427354e-12,
  "actual_patch_constant_gradient_delta_max": 4.541286369817198e-12,
  "actual_patch_constant_gradient_delta_relative_to_patch_probe": 1.7468025537209434e-06,
  "local_validation": {
    "python_syntax": "pass",
    "fixed_form_gfortran_mock_include": "pass",
    "mock_serial_helmholtz_test": {
      "iterations": 1,
      "true_relative_residual": 0.0,
      "max_error": 1.1102230246251565e-16
    },
    "mock_serial_schur_gmres_test": {
      "iterations": 11,
      "true_relative_residual": 1.5858490155938103e-11,
      "max_pressure_error": 2.7272850644521895e-11
    },
    "prepare_fixture": "pass: real GO inputs and actual N13 snapshot/coefficients; original A03 mesh files; placeholder build/core files (not runnable)",
    "synthetic_analyzer": "pass/fail gate checked; synthetic reports are not actual solver results",
    "actual_Nek5000_MPI_compile_or_run": "not performed"
  }
}
```

#### `NekPhysalis_pressure_recovery_precheck.json`

```json
{
  "source_archive": "ENRICHED_GLOBAL_SOLVER_RESULTS.tar.gz",
  "source_archive_sha256": "ebe77fb99a26529c7864742c53c7deb225d7e411ed0d182ab2b3a3225a0b80df",
  "prior_runtime_audit": {
    "scope": "global homogeneous correction / manufactured algebraic solve; zero CFD steps",
    "ready_for_time_stepping": false,
    "completion": [
      0.8000000000005,
      8.0,
      6400.0,
      13.488354229
    ],
    "map_audit": [
      8.0,
      4.2458481175344787e-10,
      0.0
    ],
    "identity": [
      [
        1.0,
        5.948801552940683e-15,
        1.3763618253929889e-14,
        5.710366160522333e-14
      ],
      [
        2.0,
        0.019974889845907742,
        0.04005900926424496,
        0.0035217664780260198
      ]
    ],
    "preflight": [
      2.4206126051055366e-15,
      82.80362656720743,
      0.0,
      0.004631705957015835,
      82.80362656720743,
      6.13820909210331e-09,
      6.505213034913027e-13
    ],
    "helmholtz": [
      [
        100.0,
        5.7237545191968824e-08,
        0.0
      ],
      [
        17.0,
        7.993834787043854e-10,
        1.0,
        1.2617395787183699e-08,
        1559.7255833450358,
        9.855564589846855e-09
      ]
    ],
    "predictor": [
      18.0,
      1.4751083430564954e-10,
      1.0
    ],
    "mixed": [
      200.0,
      0.001017439010830097,
      0.0,
      9.95341832345126e-10,
      1.0,
      0.0010174390108300278,
      1.4766842283842412e-10,
      1667.3734942703525,
      0.0002923811866781789,
      0.5988509963335084,
      -3.057969803476819e-05,
      0.0002922445001454048,
      -3.05796979546199e-05
    ],
    "projection": null,
    "owners": {
      "gs_owner_r00000.dat": [
        71,
        72,
        73,
        74,
        231,
        232,
        233,
        234
      ],
      "gs_owner_r00001.dat": [],
      "gs_owner_r00002.dat": [],
      "gs_owner_r00003.dat": [],
      "gs_owner_r00004.dat": [],
      "gs_owner_r00005.dat": [],
      "gs_owner_r00006.dat": [],
      "gs_owner_r00007.dat": []
    },
    "surface_1": {
      "scope": "offline reconstruction using runtime solved correction and frozen N13 Lamb; not CFD physical solution",
      "normal_rms": 1.7200950303572473e-17,
      "tangent_rms": 3.3577638059729034e-16,
      "normal_mse": 2.9587269134597e-34,
      "tangent_mse": 1.1274577776701638e-31,
      "normal_L2": 3.048789060480144e-19,
      "tangent_L2": 5.951481388327834e-18,
      "normal_max": 1.3588233119436748e-16,
      "tangent_max": 2.5893367655436626e-15,
      "correction_trace_max": 7.89213980881301e-18,
      "coefficient_trace_max": 0.04241394861524857,
      "offwall_correction_rms": 6.902962687293773e-05,
      "poles_equator_velocity": [
        [
          0.0,
          0.0
        ],
        [
          0.0,
          0.0
        ],
        [
          0.0,
          0.0
        ]
      ],
      "extraction_correction_RMS_error": 2.1920710581241956e-05,
      "extraction_correction_relative_error": 0.0020076917037806113,
      "local_velocity_L2_relative": 0.00031242948537119584,
      "local_pressure_L2_relative": 0.022117517837710102,
      "local_velocity_error_max": 0.0001356403164262456,
      "quadrature_order": 24
    },
    "metric_columns": {
      "completion": [
        "time",
        "mpi_ranks",
        "global_elements",
        "elapsed_s"
      ],
      "identity": [
        "probe_id",
        "local_H_relative",
        "local_G_relative",
        "local_D_relative"
      ],
      "map_audit": [
        "patch_elements",
        "geometry_mask_max_error",
        "copy_weight_error"
      ],
      "preflight": [
        "adjoint_relative",
        "G1_over_Gp_norm",
        "constant_null_removed",
        "target_constant_compatibility_relative",
        "native_G1_over_Gp_norm",
        "hybrid_native_constant_gradient_defect_relative",
        "manufactured_boundary_flux_defect_over_a2"
      ],
      "helmholtz_diagonal": [
        "iterations",
        "true_residual_relative",
        "converged"
      ],
      "helmholtz_patch": [
        "iterations",
        "true_residual_relative",
        "converged",
        "H_energy_error_relative",
        "coefficient_error_relative",
        "physical_velocity_L2_error_relative"
      ],
      "predictor": [
        "iterations",
        "true_residual_relative",
        "converged"
      ],
      "mixed": [
        "outer_iterations",
        "outer_residual_relative",
        "outer_converged",
        "correction_H_residual_relative",
        "correction_H_converged",
        "full_divergence_defect_relative_to_Schur_rhs",
        "momentum_defect_relative",
        "coefficient_error_relative",
        "H_energy_error_relative",
        "pressure_error_relative",
        "integrated_divergence_per_radian",
        "physical_velocity_L2_error_relative",
        "independent_boundary_flux_per_radian"
      ],
      "projection": [
        "outer_iterations",
        "outer_residual_relative",
        "outer_converged",
        "correction_H_residual_relative",
        "correction_H_converged",
        "full_divergence_relative_to_initial",
        "integrated_divergence_per_radian",
        "independent_boundary_flux_per_radian"
      ]
    },
    "checks": {
      "runtime_complete": true,
      "ownership_map": true,
      "masked_low_order_identity": true,
      "adjoint_and_compatibility": true,
      "helmholtz_inverse": true,
      "mixed_solve": false,
      "zero_divergence_projection": false,
      "surface_1": true,
      "surface_2": false,
      "local_manufactured_accuracy": false
    },
    "diagnostic_pass": false,
    "notes": "High-order identity is descriptive: consistent full-element mass differs from native collocation. Pressure gauge is removed only if native constant mode is null and enriched constant mode passes consistency. No cage mask, no coefficient feedback, no temporal lifting."
  },
  "prior_inner_stats": {
    "calls": 210,
    "converged": 210,
    "min_iterations": 19,
    "max_iterations": 42,
    "mean_iterations": 32.680952380952384,
    "max_relative_residual": 9.991703695145432e-10
  },
  "prior_derivative_accuracy": {
    "scope": "manufactured correction error, frozen Lamb cancels; not BF or Re100 accuracy",
    "local_vector_gradient_L2_relative": 0.01763271868383951,
    "local_strong_divergence_error_rms_per_s": 0.133368596499873,
    "max_local_gradient_error_per_s": 6.076746166971838,
    "max_abs_patch_coefficient_error": 2706.208068020233,
    "wall_shear_correction_error_rms_Pa": 4.80889226430422e-05,
    "wall_shear_correction_ref_rms_Pa": 0.0011195962306644164,
    "wall_shear_correction_relative_error": 0.042952022636325034,
    "wall_pressure_correction_error_rms": 0.004885535274844826,
    "wall_pressure_correction_ref_rms": 0.16589411746942379,
    "wall_pressure_correction_relative_error": 0.02944971979338138,
    "extraction_pressure_correction_error_rms": 0.0033017446093987447,
    "extraction_pressure_correction_ref_rms": 0.15748072598796678,
    "extraction_pressure_correction_relative_error": 0.020966023547866,
    "extraction_gradient_relative_error": 0.009826318206350042,
    "surface_quadrature_order": 384,
    "volume_quadrature_order": 24
  },
  "local_pressure_patch": {
    "scope": "D_patch @ previous velocity-PC inverse @ D_patch.T; not the exact global Schur matrix or inf-sup proof",
    "pressure_dofs": 200,
    "operator_dofs_removed": 0,
    "floor_relative": 1e-12,
    "preconditioner_floored_modes": 0,
    "scaled_min_eigenvalue": 1.1861675517699253e-08,
    "scaled_max_eigenvalue": 5.018415568651498,
    "scaled_condition": 423078136.0663029,
    "diagonal_ratio": 229856.9683106871,
    "approximate_whitening_max_error": 1.9158502673199962e-08,
    "smallest_modes": [
      {
        "eigenvalue": 1.1861675517699253e-08,
        "element_fraction": {
          "71": 3.278918943571339e-13,
          "72": 0.4999999254410378,
          "73": 0.5000000745563031,
          "74": 3.2789093039062923e-13,
          "231": 1.0639471653542057e-13,
          "232": 8.952097498991747e-13,
          "233": 8.952098656586878e-13,
          "234": 1.0639465049999111e-13
        }
      },
      {
        "eigenvalue": 1.1934191602017658e-08,
        "element_fraction": {
          "71": 4.343593045905784e-13,
          "72": 0.5000000745555646,
          "73": 0.499999925442629,
          "74": 4.3435896080278875e-13,
          "231": 6.082090760658161e-14,
          "232": 4.0819709557061737e-13,
          "233": 4.081966977465371e-13,
          "234": 6.082081510250683e-14
        }
      },
      {
        "eigenvalue": 2.4646657247158373e-06,
        "element_fraction": {
          "71": 1.5303719816724948e-09,
          "72": 0.500000375030712,
          "73": 0.49999962024427097,
          "74": 1.5303715920767017e-09,
          "231": 9.840479200773536e-11,
          "232": 7.337317170325372e-10,
          "233": 7.337314473802233e-10,
          "234": 9.840459360031874e-11
        }
      },
      {
        "eigenvalue": 2.6007559821750727e-06,
        "element_fraction": {
          "71": 5.398803805369451e-10,
          "72": 0.49999962023062305,
          "73": 0.5000003768692989,
          "74": 5.398816415911353e-10,
          "231": 2.756344909489806e-10,
          "232": 6.345233176910881e-10,
          "233": 6.345237421355409e-10,
          "234": 2.7563464391335684e-10
        }
      },
      {
        "eigenvalue": 7.944113992878724e-06,
        "element_fraction": {
          "71": 4.011927076597817e-09,
          "72": 0.49998563153064357,
          "73": 0.5000143539749416,
          "74": 4.012227371478839e-09,
          "231": 1.6953244772935521e-10,
          "232": 3.065520667201947e-09,
          "233": 3.0656630212604344e-09,
          "234": 1.695444720975166e-10
        }
      },
      {
        "eigenvalue": 8.04020452279577e-06,
        "element_fraction": {
          "71": 7.461036573372101e-09,
          "72": 0.5000143514147645,
          "73": 0.4999856271396951,
          "74": 7.46072413140903e-09,
          "231": 4.4078000763891556e-10,
          "232": 2.8211883618215894e-09,
          "233": 2.8210428348250446e-09,
          "234": 4.407683152894741e-10
        }
      },
      {
        "eigenvalue": 0.0003324858278798814,
        "element_fraction": {
          "71": 2.2127252854525415e-06,
          "72": 0.49999499566263694,
          "73": 0.4999958674443651,
          "74": 2.2127280087874285e-06,
          "231": 5.66963360166106e-07,
          "232": 1.788753585942224e-06,
          "233": 1.7887582660792303e-06,
          "234": 5.669644914001674e-07
        }
      },
      {
        "eigenvalue": 0.0003991901993725475,
        "element_fraction": {
          "71": 3.3361235369162554e-06,
          "72": 0.49998973279208353,
          "73": 0.49998886784487295,
          "74": 3.336117600519515e-06,
          "231": 1.1483763717410493e-06,
          "232": 6.215188104995531e-06,
          "233": 6.215182396450842e-06,
          "234": 1.1483750335542027e-06
        }
      }
    ]
  },
  "verification": {
    "actual_previous_GS_source_matches_generator": true,
    "python_syntax": true,
    "four_pc_variants_generated": true,
    "fortran_fixed_form_line_check": true,
    "governing_H_M_D_G_and_PCG_unchanged": true,
    "mock_fortran_compile": true,
    "synthetic_FGMRES_output": "1           5   9.8218596811119281E-009           1   9.8543209756332128E-009\n           2          60   3.0774832251994864E-016           1   3.1026523200084277E-016",
    "synthetic_FGMRES_exit": 0,
    "actual_pressure_factor_action_mock_relative_difference": 5.017345510222848e-16,
    "case_generation_test": true,
    "case_generation_mocked_missing_files": [
      "set.ma2",
      "audit_snapshot.fld",
      "set.re2",
      "makenek",
      "README_Q6_Diagnostic.md",
      "ACTIVE_CORE_BK/core/drive1.f",
      "ACTIVE_CORE_BK/core/drive2.f",
      "ACTIVE_CORE_BK/core/navier6.f",
      "ACTIVE_CORE_BK/core/hsmg.f",
      "ACTIVE_CORE_BK/core/gmres.f"
    ],
    "prior_failure_rejected_by_new_analyzer": true,
    "actual_Nek5000_MPI_compile": false,
    "actual_native_SEMG_execution": false,
    "actual_global_pressure_recovery_execution": false
  }
}
```

## 21. Historical conversation source supplement

The older user-provided pasted conversation and terminal excerpts are preserved below as original text. These are historical records; commands, paths and conclusions in them may be superseded by the later sections above. The path-search dump is retained for provenance, not a list of recommended cases. The following is not a complete verbatim export of the current chat; it is the verbatim text of the three available pasted attachments.

### `Pasted text(20261130-194409).txt`

````text
NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED 에서 우리는  이 그래프를 만들었다. 근데 이건 Cd이다.  이 모든 p에 따른 slip error, penetration error, 그리고 tangential velocity, normal velocity, TKE, squared value, pressure error, surface distribution 을 그릴려고 한다. 어디서 딱 바로 particle surface에서. 그리고 저 사진의 값도 그리려고 한다. s=a인 particle surface에서의. no slip을 보려고 하는거니까 이에 관련하여 .py을 만들어라. postprocessing할 py을 만들어라. 위의 값들을 모두 볼수 있게









































NekPhysalis U20의 P3, P5, P6, P8, P10, P12에 대해 정확히 입자 표면 
s
=
a
s=a에서 no-slip, penetration, pressure, stress, kinetic-energy 관련 지표를 계산하는 Python 후처리 코드를 만들었습니다.

이번에는 
s
/
a
=
1.05
s/a=1.05나 
1.3
1.3에서 평가하는 것이 아닙니다. **실제 particle surface인 
s
/
a
=
1.000
s/a=1.000**을 평가합니다.

1. 후처리 코드 다운로드
NekPhysalis U20 — Surface BC Audit

전체 Python 코드, Nek field reader, 실행 스크립트, README

전체 패키지 다운로드 (.tar.gz)

Python 후처리 코드 · README

2. 계산하는 항목
항목

출력 및 의미

Normal velocity 
u
n
u 
n
​
 

Surface penetration

Tangential velocity 
u
t
u 
t
​
 

Surface slip

Maximum/RMS penetration

P별 no-penetration 오차

Maximum/RMS slip

P별 no-slip 오차

u
n
2
,
 
u
t
2
,
 
∣
u
∣
2
u 
n
2
​
 , u 
t
2
​
 , ∣u∣ 
2
 

표면 속도 제곱의 각도별 분포

Absolute leakage flux

유입·유출 상쇄 없는 표면 관통 유량

Instantaneous kinetic energy

1
2
∣
u
∣
2
2
1
​
 ∣u∣ 
2
 

TKE temporal proxy

저장된 여러 시점의 velocity fluctuation 제곱평균

Surface pressure error

BF P24와 gauge-free 압력 비교

Normal/tangential traction error

BF P24와 표면 응력 비교

Squared stress mismatch

수첩에 적으신 
∫
∣
(
σ
−
σ
r
e
f
)
n
∣
2
∫∣(σ−σ 
ref
​
 )n∣ 
2
  적분

Interior numerical velocity

Particle 내부 SEM 속도 존재 여부

수첩의 
∫
(
u
⋅
n
)
2
 
d
θ
 
d
ϕ
∫(u⋅n) 
2
 dθdϕ도 계산합니다. 단, 실제 구면 면적 적분에는 
sin
⁡
θ
sinθ 가중치가 필요하므로, 수첩에 적힌 형태와 물리적 구면 적분을 각각 별도로 저장하도록 했습니다.

3. 두 가지 velocity를 따로 검증합니다
이번 코드에서 가장 중요한 부분입니다.

① SEM surface trace: 저장된 set0.f00004를 정확히 
s
=
a
s=a에 보간합니다. Particle 내부와 인접 background velocity가 표면에서 어떤 값을 만드는지 확인합니다.

② Lamb-reconstructed velocity: U20 set.usr의 s35ad_axisym8_vel과 s35ad_axisym8_press 식을 실제 저장된 Lamb 계수로 재구성합니다.

U20의 stage35AD_signature.dat에는 이 계수들이 저장되므로, 동일 step의 기록을 읽어 사용합니다.

이렇게 해야 Lamb 해가 no-slip을 수학적으로 만족하는 것과 background SEM field가 표면에서 어떤 거동을 보이는 것을 혼동하지 않을 수 있습니다.

4. HiPerGator 실행
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run

tar -xzf NekPhysalis_U20_surface_BC_audit.tar.gz

cd NekPhysalis_U20_surface_BC_audit

python3 Q6_surface_BC_audit.py --self-test

bash run.sh

기본적으로 표면의 Gauss–Legendre 96개 각도에서 계산하며, P별 곡선과 표면 분포 그림을 생성합니다.

주요 결과 파일은 다음과 같습니다.

Q6_surface_BC_results/
├── Q6_summary_vs_P.csv
├── Q6_BF_surface_points.csv
├── Q6_interior_nodal_velocity_vs_P.csv
├── Q6_near_surface_SEM_Lamb_BF_vs_radius.csv
├── Q6_validation_status.json
├── Figure_Q6_RMS_penetration_vs_P.png
├── Figure_Q6_RMS_slip_vs_P.png
├── Figure_Q6_absolute_leakage_vs_P.png
├── Figure_Q6_pressure_error_vs_P.png
├── Figure_Q6_traction_error_vs_P.png
├── Figure_Q6_surface_KE_vs_P.png
└── surface_by_order/
    ├── Q6_P03_surface_distributions.csv
    ├── Q6_P06_surface_distributions.csv
    ├── ...
    └── Figure_Q6_P06_surface_distributions.png
이 외에도 속도 제곱 적분, 응력 제곱 적분, TKE proxy 및 각 P의 pressure/stress distribution 그래프가 생성됩니다.

5. 중요한 해석 기준
Lamb surface velocity가 0에 가깝다고 해서 NekPhysalis에 leakage가 전혀 없다는 결론을 바로 내리면 안 됩니다. U20의 Lamb 표현에는 no-slip completion이 포함되어 있기 때문입니다.

따라서 최종적으로는 다음을 함께 봐야 합니다.

s
=
a
s=a에서 SEM normal/tangential velocity

s
=
a
s=a에서 Lamb normal/tangential velocity

s
/
a
=
1.005
∼
1.30
s/a=1.005∼1.30에서 SEM–Lamb 불일치

P별 absolute leakage flux와 squared penetration integral

Particle 내부 numerical velocity

또한 TKE는 한 시점의 
1
2
∣
u
∣
2
2
1
​
 ∣u∣ 
2
 와 다릅니다. 코드는 여러 저장 시점의 fluctuation proxy를 별도로 계산하지만, 기존 U20의 시간 간격만으로 통계적으로 수렴한 난류 운동에너지를 주장하지는 않습니다.

6. 검증 상태
코드의 수학적 단위 테스트와 BF P24 실제 field의 표면 보간을 확인했습니다. BF에서는 96개 각도 × 8개 반경의 768개 지점을 전부 읽었으며, 후처리 계산과 그래프 생성도 테스트했습니다.

다만 실제 U20 NP P3–P12 field와 Lamb 계수를 이용한 최종 실행은 HiPerGator에서 필요합니다. 따라서 아직 NekPhysalis의 실제 leakage 수치를 제시하지 않았습니다.

Docs: Nek5000 User Routines · Nek5000 Appendix — Density and viscosity parameters

Source: 사용자 U20 set.usr의 s35ad_axisym8_vel, s35ad_axisym8_press, s35ad_write_signature를 기준으로 구현했습니다. 공개 저장소는 NekPhysalis GitHub입니다.

실행 후에는 Q6_summary_vs_P.csv와 Q6_validation_status.json을 먼저 확인하면 됩니다. 이를 통해 P별로 실제 surface penetration이 어떻게 변하는지 분석할 수 있습니다.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


Q6_surface_BC_audit.py
Code

README.md
Document
User attachment
User attachment
자, 이 그림을 봐봐. 이게 즉 이걸 계산한건데, no slip condition을 따를려면 1,2,3,4,가 전부 0으로 나와야하는거 맞니?
아니요. 고정된 rigid particle의 no-slip/no-penetration boundary condition을 만족하려면 1번과 2번은 0이어야 하지만, 3번과 4번은 반드시 0일 필요가 없습니다.

이 네 지표는 서로 다른 물리적 조건을 측정하기 때문입니다.

Overview: 그림 1–4의 정확한 의미
번호

계산한 값

완벽한 no-slip 조건에서 0이어야 하나?

이유

1

Normal velocity 
u
n
u 
n
​
 , tangential velocity 
u
t
u 
t
​
 

예

고정 입자의 표면속도는 모든 방향에서 0

2

∫
S
u
n
2
 
d
S
∫ 
S
​
 u 
n
2
​
 dS

예

표면을 통과하는 유체가 없으면 법선속도 제곱 적분도 0

3

BF 대비 surface pressure error

아니요

No-slip은 압력이 아니라 속도에 대한 경계조건

4

BF 대비 surface traction/stress error

아니요

No-slip이어도 입자 표면에는 압력과 전단응력이 작용

1. Normal and tangential velocity
고정된 구 표면에서는

u
n
(
a
,
θ
)
=
0
,
u
t
(
a
,
θ
)
=
0
u 
n
​
 (a,θ)=0,u 
t
​
 (a,θ)=0
​
 
입니다.

첫 번째 그래프에서 Lamb 곡선은 거의 0인데 SEM trace는 그렇지 않습니다.

그림을 보면 대략 다음과 같습니다.

SEM RMS normal velocity: P12에서 
0.002
U
∞
0.002U 
∞
​
 

SEM RMS tangential velocity: P12에서 
0.03
U
∞
0.03U 
∞
​
 

이 두 값은 물리적 입자 표면 속도로 해석한다면 no-penetration과 no-slip에서 벗어난 것입니다.

하지만 NekPhysalis에서 SEM trace가 실제 물리적 표면속도를 나타내는지는 별도로 확인해야 합니다. Lamb reconstruction이 물리적 표면 해이고 SEM은 보조 계산장이라면, SEM trace의 nonzero 값만으로 실제 leakage라고 결론 내릴 수 없습니다.

2. Squared penetration integral
I
p
e
n
e
t
r
a
t
i
o
n
=
∫
S
(
u
⋅
n
)
2
 
d
S
.
I 
penetration
​
 =∫ 
S
​
 (u⋅n) 
2
 dS.
이 값도 이상적인 no-penetration 조건에서 정확히 0입니다.

양수인 법선속도와 음수인 법선속도가 서로 상쇄되지 않기 때문에, 단순한 net flux보다 누출 오차를 감지하는 데 유용합니다.

따라서 1번의 normal velocity와 2번은 우리가 원하는 fluid leakage verification의 핵심 지표입니다.

단, 그림의 
∫
u
n
2
 
d
θ
d
ϕ
∫u 
n
2
​
 dθdϕ는 면적가중 적분과 구분해야 합니다. 실제 구면 면적적분은 
d
S
=
a
2
sin
⁡
θ
 
d
θ
d
ϕ
dS=a 
2
 sinθdθdϕ를 사용합니다.

3. Pressure error
E
p
=
[
1
S
∫
S
(
Δ
p
N
P
−
Δ
p
B
F
)
2
d
S
]
1
/
2
.
E 
p
​
 =[ 
S
1
​
 ∫ 
S
​
 (Δp 
NP
​
 −Δp 
BF
​
 ) 
2
 dS] 
1/2
 .
여기서 
Δ
p
Δp는 압력 기준값을 맞춘 값입니다.

No-slip을 완벽히 만족해도 pressure error가 0이라는 보장은 없습니다.

압력은 유동을 유지하고 입자에 힘을 가하는 데 필요한 물리적 변수입니다. 표면에서 압력 자체는 일반적으로 0이 아닙니다.

3번은 boundary-condition verification이라기보다 BF 대비 surface pressure accuracy 검증입니다.

4. Surface stress/traction error
I
σ
=
∫
S
∥
σ
N
P
n
−
σ
B
F
n
∥
2
d
S
.
I 
σ
​
 =∫ 
S
​
 ∥σ 
NP
​
 n−σ 
BF
​
 n∥ 
2
 dS.
이것도 no-slip 조건만으로 0이 되지는 않습니다.

왜냐하면 고정된 구 표면에서 속도가 0이어도, 표면 근처의 velocity gradient는 0이 아닐 수 있기 때문입니다.

σ
=
−
p
I
+
μ
[
∇
u
+
(
∇
u
)
T
]
.
σ=−pI+μ[∇u+(∇u) 
T
 ].
따라서 no-slip을 만족하는 입자에도 압력과 점성 전단응력이 작용하며, 바로 그것이 drag를 발생시킵니다.

4번은 NP와 BF의 surface traction이 얼마나 일치하는지를 평가하는 지표입니다. 두 해의 traction이 완전히 같을 때 0이 됩니다.

현재 그림에서 가장 중요한 발견
NekPhysalis P12의 표면속도 비교

SEM normal RMS

~0.2%
U
∞
U 
∞
​
  기준
SEM tangential RMS

~3%
U
∞
U 
∞
​
  기준
여기서 주목할 점은 SEM trace의 tangential velocity가 normal velocity보다 훨씬 크다는 것입니다.

이는 현재 SEM 표면 trace에서는 no-slip의 접선 성분 불일치가 no-penetration의 법선 성분 불일치보다 크다는 뜻입니다.

반면 Lamb reconstruction에서는 두 값이 거의 0입니다.

따라서 다음 질문이 가장 중요합니다.

NekPhysalis에서 실제 유체-입자 경계조건을 만족시키는 물리적 velocity가 Lamb field인가, 아니면 저장된 SEM field인가?

이것을 U20의 coupling 구현과 대조해야 두 결과를 올바르게 해석할 수 있습니다.

최종 결론
1번: 0이어야 합니다. No-slip/no-penetration의 직접적인 검사입니다.

2번: 0이어야 합니다. Fluid leakage의 제곱 적분 검사입니다.

3번: 0일 필요는 없습니다. Pressure accuracy 검사이며, 작을수록 BF와 가깝습니다.

4번: 0일 필요는 없습니다. Stress accuracy 검사이며, 작을수록 BF와 가깝습니다.

제가 논문에서 가장 중요하게 다룰 것은 1번과 2번입니다. 다만 Lamb의 0이 경계조건의 수학적 구성에서 나온 것인지, 실제 SEM–Lamb coupling도 충분히 정확한지는 분리해서 제시해야 합니다.

Docs: NekDoc — No-slip wall boundary condition 

Nek5000 documentation

Source: NekPhysalis source repository

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

User attachment
User attachment
User attachment
User attachment
User attachment
User attachment
자, 봐봐 이것만 봐도 지금 nekphysalis가 지금 no-slip을 충족시키지 못하고 있는것을 알수 있는거 맞지?
이 그림들을 보면 NekPhysalis의 저장된 SEM velocity field는 
s
=
a
s=a에서 no-slip condition을 만족하지 않는다는 것을 확인할 수 있습니다. 특히 접선속도 
u
t
u 
t
​
 의 차이가 상당히 큽니다.

하지만 이것만으로 NekPhysalis의 실제 물리적 경계조건이 실패했다고 결론 내리면 안 됩니다. 지금 그림에는 서로 다른 두 velocity representation이 나타나 있기 때문입니다.

1. 그림에서 확실히 확인되는 사실
비교 대상

Normal velocity 
u
n
u 
n
​
 

Tangential velocity 
u
t
u 
t
​
 

BF P24

거의 0

거의 0

NP Lamb reconstruction

거의 0

거의 0

NP SEM trace

0이 아닌 진동 존재

상당한 음의 속도 존재

특히 P6의 경우 그래프에서 SEM tangential velocity가 일부 각도에서 약 
−
0.20
U
∞
−0.20U 
∞
​
 까지 나타납니다. P12에서도 약 
−
0.075
U
∞
−0.075U 
∞
​
 까지 내려갑니다.

이것은 작은 반올림 오차가 아닙니다.

따라서 다음 진술은 가능합니다.

“The background SEM velocity field does not satisfy the no-slip condition when directly evaluated at the particle surface.”

반면 다음 진술은 아직 입증되지 않았습니다.

“NekPhysalis fails to enforce the physical no-slip boundary condition.”

두 문장은 다릅니다.

2. 왜 이런 차이가 나타날 수 있는가?
Physalis 방법은 입자 표면의 no-slip 조건을 Lamb 해로 표현하고, 그 정보를 입자 주위의 cage grid points로 전달합니다. 따라서 background SEM이 구 표면 
s
=
a
s=a에서 직접 0이라는 조건을 강제받는 구조와는 다를 수 있습니다. 

DOI
+1

이번 그림은 바로 그 차이를 드러냅니다.

Lamb: 모든 P에서 
u
n
,
u
t
≈
0
u 
n
​
 ,u 
t
​
 ≈0. 표면 경계조건을 재구성한 결과입니다.

SEM: 표면에서 0이 아닌 속도가 존재합니다. 그러나 이 값이 물리적인 표면 유속인지, 고체를 가로지르는 계산용 field의 연장값인지 아직 판정되지 않았습니다.

BF: 실제 곡면 mesh boundary에 no-slip을 적용한 비교 기준입니다.

특히 P12에서도 SEM 접선속도가 크게 남아 있다는 점은 확인할 가치가 있습니다. 다만 P를 높여도 SEM trace가 반드시 0으로 수렴해야 한다는 전제 자체를 먼저 검증해야 합니다.

3. 제가 반드시 확인하겠다는 세 가지
① 구 표면에서 실제로 사용되는 physical velocity가 무엇인가?

U20의 set.usr에서 s35ad_axisym8_vel로 재구성한 Lamb 해가 정확히 어느 영역에 적용되고, SEM 값이 어느 cage 위치에서 사용되는지 확인해야 합니다.

② 입자 바로 바깥에서 SEM–Lamb 속도는 일치하는가?

Δ
u
(
s
,
θ
)
=
u
S
E
M
(
s
,
θ
)
−
u
L
a
m
b
(
s
,
θ
)
Δu(s,θ)=u 
SEM
​
 (s,θ)−u 
Lamb
​
 (s,θ)
를 
s
/
a
=
1.00
,
1.01
,
1.05
,
1.10
,
1.14
,
1.20
,
1.30
s/a=1.00,1.01,1.05,1.10,1.14,1.20,1.30에서 비교하면, 불일치가 구 표면 내부의 보조 field에만 해당하는지, 실제 유체 계산 영역까지 이어지는지 판단하는 데 도움이 됩니다.

③ Cage 경계에서 velocity matching이 정확한가?

구 표면에서의 Lamb 속도가 0이라는 결과보다 더 독립적인 검증은 실제로 coupling을 적용하는 cage 위치에서 계산된 SEM velocity와 부과된 Lamb velocity의 차이입니다. 다만 점값의 일치만으로 외부 해의 오염 여부까지 완전히 증명할 수는 없습니다.

4. Pressure 그래프도 주의해서 봐야 합니다
P3–P12 그래프에서 SEM pressure는 일부 각도, 특히 뒤쪽 극에 가까운 부분에서 매우 큰 변동을 보입니다.

이것은 추가적인 pressure/coupling consistency 검증이 필요하다는 신호입니다. 하지만 압력의 차이만으로 no-slip 위반이나 leakage를 증명하지는 못합니다.

압력에 대해서도 SEM field가 해당 구 표면에서 물리적으로 의미 있는 값인지 확인해야 합니다.

결론
현재 그림으로 확인된 문제는 명확합니다. NekPhysalis의 background SEM field를 구 표면까지 보간하면, no-slip과 no-penetration 조건에서 상당한 차이가 나타납니다.

그러나 Lamb으로 표현된 물리적 입자 표면에서는 두 조건이 거의 정확히 만족됩니다.

따라서 지금 단계에서 가장 정확한 결론은 다음과 같습니다.

The background SEM velocity exhibits nonzero normal and tangential components when evaluated at the particle surface, whereas the Lamb-reconstructed velocity satisfies the prescribed no-slip and no-penetration conditions. Further verification of the SEM–Lamb coupling is required to determine whether these discrepancies affect the physical exterior flow.

이 결과를 보고 NekPhysalis가 no-slip을 만족하지 못한다고 즉시 결론 내리기보다는, 실제 coupling에서 불일치가 외부 유동으로 전달되는지를 먼저 확인하는 것이 맞습니다.

Docs: Nek5000 boundary conditions

Source: NekPhysalis repository · Nek5000 source

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

근데 uLamb은 결국은 analytical value이기때문에 내 계산과 상관없이 무조건 0이 되는거 아닌가?
네, 맞습니다. 지금 우리가 사용한 U20의 Lamb reconstruction이 no-slip 조건을 해석적으로 만족하도록 구성되어 있다면, 
s
=
a
s=a에서 
u
L
a
m
b
=
0
u 
Lamb
​
 =0이 나오는 것은 사실상 당연한 결과입니다.

그리고 이것은 이번 Q6 검증에서 매우 중요한 지적입니다.

Overview: Lamb velocity가 0이라고 해서 계산이 정확한 것은 아닙니다
Physalis 방법에서는 입자 주변의 Lamb 해를 구성할 때 고정된 구의 no-slip 조건을 해석식 자체에 반영합니다.

개념적으로 다음과 같이 표현할 수 있습니다.

u
L
a
m
b
(
s
,
θ
)
=
∑
k
=
1
N
c
k
 
F
k
(
s
,
θ
)
,
u 
Lamb
​
 (s,θ)= 
k=1
∑
N
​
 c 
k
​
 F 
k
​
 (s,θ),
여기서 경계조건을 만족하도록 구성된 함수들이

F
k
(
a
,
θ
)
=
0
F 
k
​
 (a,θ)=0
이라면,

u
L
a
m
b
(
a
,
θ
)
=
0
u 
Lamb
​
 (a,θ)=0
​
 
은 계수 
c
k
c 
k
​
 가 정확하든 부정확하든 성립합니다.

실제 Lamb 표현에서는 여러 항의 상쇄로 이 조건을 구현할 수도 있지만 원리는 같습니다.

즉,

Lamb 계수는 NekPhysalis 계산으로 결정됩니다.

Lamb의 표면 no-slip 조건은 해석적 구성에서 보장됩니다.

따라서 계수가 잘못 계산되어도 표면속도는 0이 될 수 있습니다.

표면에서 0이라는 사실만으로 SEM–Lamb coupling이 정확하다고 증명할 수 없습니다.

Physalis 문헌에서도 해석해를 입자 표면과 주변 계산 격자점 사이의 연결 수단으로 사용하는 구조를 설명합니다. 

ris.utwente.nl

그러면 지금 Q6 그래프는 어떻게 해석해야 할까요?
결과

해석

Lamb 
u
n
(
a
,
θ
)
≈
0
u 
n
​
 (a,θ)≈0

해석식에 포함된 no-penetration 조건을 재확인

Lamb 
u
t
(
a
,
θ
)
≈
0
u 
t
​
 (a,θ)≈0

해석식에 포함된 no-slip 조건을 재확인

SEM trace 
u
n
(
a
,
θ
)
≠
0
u 
n
​
 (a,θ)

=0

Background SEM field를 표면으로 보간하면 nonzero 값이 존재

SEM trace 
u
t
(
a
,
θ
)
≠
0
u 
t
​
 (a,θ)

=0

Background SEM field가 Lamb 표면속도와 다름

특히 Lamb의 0은 P3부터 P12까지 나타나는 것이 정상입니다. Physalis 문헌에서도 Lamb expansion의 절단 차수와 관계없이 표면 no-slip 조건이 정확히 만족된다고 설명합니다. 

JScholarship

따라서 Lamb의 표면속도가 0이라는 그래프를 NekPhysalis 계산의 no-slip 정확도가 우수하다는 독립적인 증거로 사용하는 것은 적절하지 않습니다.

그렇다면 우리가 실제로 검증해야 할 것은?
저는 이제 다음 두 가지가 핵심이라고 생각합니다.

1. Cage boundary에서 SEM과 Lamb이 일치하는가?

E
c
a
g
e
=
∑
i
w
i
∣
u
S
E
M
(
x
i
)
−
u
L
a
m
b
(
x
i
)
∣
2
U
∞
2
∑
i
w
i
.
E 
cage
​
 = 
U 
∞
2
​
 ∑ 
i
​
 w 
i
​
 
∑ 
i
​
 w 
i
​
 ∣u 
SEM
​
 (x 
i
​
 )−u 
Lamb
​
 (x 
i
​
 )∣ 
2
 
​
 
​
 .
실제로 coupling에 사용하는 cage 위치에서 두 속도를 비교해야 합니다. 이때 동일한 시간과 동일한 coefficient update 단계의 값을 사용해야 합니다.

2. 실제 외부 유체영역에서도 SEM–Lamb 불일치가 존재하는가?

입자 표면 밖의 물리적 유체영역에서 두 velocity representation의 차이가 어떻게 변하는지 살펴봐야 합니다. 특히 cage 근처에서 차이가 크다면 coupling accuracy를 의심할 수 있습니다.

단, Lamb 근사는 입자 근방에서 사용하는 것이므로, 임의의 먼 외부영역까지 두 field가 같아야 하는 것은 아닙니다.

그리고 내부 SEM velocity가 존재하는지도 별도로 확인해야 합니다. 하지만 이것만으로 실제 fluid leakage가 발생했다고 단정할 수는 없습니다.

제 최종 판단
사용자 생각이 맞습니다. U20의 Lamb reconstruction이 표면 no-slip을 해석적으로 강제한다면, 
u
L
a
m
b
(
a
)
=
0
u 
Lamb
​
 (a)=0은 계산의 성공 여부와 무관하게 얻어지는 결과입니다.

따라서 기존 Q6에서 Lamb의 0을 보여주는 것은 경계조건의 *수학적 구성 확인*이지, NekPhysalis의 *수치적 coupling 검증*이 아닙니다.

실제로 궁금한 것은 다음입니다.

“Lamb에서 정확히 만족시키는 no-slip/no-penetration 조건이 SEM 계산에 제대로 전달되어, 외부 유체가 입자를 통과하지 않도록 작동하는가?”

이 질문에 답하려면 다음 단계는 표면의 Lamb velocity를 다시 그리는 것이 아니라, 실제 U20의 cage-node boundary assignment와 SEM–Lamb matching residual을 확인하는 것입니다.

단, U20의 s35ad_axisym8_vel이 해당 조건을 정확히 어떤 항의 조합으로 강제하는지는 실제 set.usr 구현과 다시 대조해야 합니다.

Docs: NekDoc — Boundary conditions

Examples: Physalis 방법 — Lamb 전개 차수와 표면 no-slip 조건

Source: NekPhysalis repository

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

https://github.com/jungyun-kim-uf/NekPhysalis/tree/main/nek5000-2d 이것을 꼼꼼하게 살펴보아라. 2d nekphysalis 코드이다.







































제공하신 NekPhysalis 2D 소스를 검토했고, 이전에 제공하신 U20 P-sweep의 실제 set.usr와 core snapshot도 대조했습니다.

이번 검토에서 중요한 사실을 발견했습니다.

NekPhysalis는 입자의 실제 곡면 
s
=
a
s=a에 직접 no-slip 조건을 부과하는 것이 아니라, 입자 내부와 주변의 선택된 GLL 노드에 Physalis 경계값을 부과합니다. 또한 U20의 pressure-correction 단계에는 별도로 확인해야 할 마스크 조건이 있습니다.

이 두 가지는 지금 관찰한 Lamb velocity는 0인데 SEM surface trace는 0이 아닌 현상을 이해하는 데 직접적으로 관련됩니다.

1. Overview: NekPhysalis 2D의 실제 계산 구조
소스에서 확인한 주요 흐름은 다음과 같습니다.

① Lamb coefficients

Particle 주변 유동의 해석적 표현

② Cage velocity reconstruction

선택된 GLL cage 노드에 Lamb velocity 지정

③ Nek5000 velocity / pressure solve

Dirichlet 적용, velocity solve, pressure correction

④ Updated SEM field

Cage 외부 계산장 및 새로운 Lamb coefficient 추출

공개 core의 drive2.f에서 실제 호출 순서가 확인됩니다.

call physalis_pre_plan3_hook(igeom)
call plan3(igeom)
call physalis_post_plan3_hook(igeom)
Source: core/drive2.f, lines 702–732. 
GitHub

U20은 phys_replay_enabled=0으로 설정되어 있어, 동일 시간에서 여러 번 plan3를 반복하는 replay 방식이 아니라 single-pass predictor/update 방식입니다.

이 차이는 SEM field와 저장된 Lamb coefficients를 비교할 때도 중요합니다.

2. Source: 입자 내부 velocity는 어떻게 처리하는가?
U20 set.usr의 physalis_build_gll_cage를 확인했습니다.

2.1 입자 내부 GLL 노드를 구분합니다
set.usr, 약 3937–3939행:

if (rp.lt.phys_a) then
    mask_inside_u(i,j,k,e)=1
즉,

s
<
a
s<a
인 GLL 노드를 내부 노드로 표시합니다.

이어 이 노드의 지정 속도 u_bc_cage, v_bc_cage를 particle의 병진·회전속도로 초기화합니다.

현재 고정 입자에서는 이 목표 속도가 0입니다.

하지만 여기서 반드시 구분해야 합니다.

내부 GLL 노드에 속도 0을 지정하는 것과, 그 노드들 사이를 보간한 모든 위치에서 속도가 정확히 0인 것은 다릅니다.

Nek5000은 element별 고차 다항식으로 속도장을 나타냅니다. 따라서 입자 내부와 외부를 가로지르는 element에서는 선택된 노드의 값이 0이어도, 그 사이의 보간 속도는 0이 아닐 수 있습니다.

이것은 사용자가 NekIBM에서 관찰한 particle interior numerical velocity 문제와 직접 관련된 부분입니다.

2.2 내부의 모든 공간을 고체로 제거하는 방식이 아닙니다
이 2D 구현은 body-fitted mesh처럼 
s
=
a
s=a를 element boundary로 표현하지 않습니다.

배경 SEM mesh 위에서 내부 노드와 cage 노드를 분류하고, 해당 자유도의 값을 제어하는 방식입니다.

따라서 저장된 set0.f00004를 입자 내부 또는 표면까지 보간했을 때 nonzero velocity가 나오는지 검사하는 것은 유용합니다. 다만 그것만으로 곧바로 실제 유체 침투라고 결론 내릴 수는 없습니다.

3. Source: U20의 velocity cage는 어디에 있는가?
여기는 정확히 확인했습니다.

U20의 설정은 다음과 같습니다.

설정

실제 값

stage9_cage_mode

1008

Velocity cage

Outside, first layer (Uout-S1)

Pressure cage

Inside, first layer (Pin-S1)

Lamb extraction radius

q
/
a
=
1.14
q/a=1.14

Particle

Fixed sphere

이 중 stage9_cage_mode=1008은 U20 set.usr의 stage35bq_decode_cage에서 Uout-S1 / Pin-S1로 해석됩니다.

더 중요한 것은 velocity cage의 위치 선정 방식입니다.

stage35bm_build_topo_velocity는 입자 내부 마스크와 인접한 첫 번째 외부 GLL 노드들을 선택합니다.

즉, 대략적인 구조는 다음과 같습니다.


개념도입니다. 실제 U20 cage는 반경이 정확히 일정한 원이 아니라 GLL 노드 연결관계로 결정됩니다.
이 때문에 
s
=
a
s=a 표면 위의 모든 각도에서 직접 Dirichlet velocity를 지정하는 구조가 아닙니다.

따라서 지금 그림에서 SEM surface trace가 nonzero인 현상에 대한 첫 번째 구조적 설명이 됩니다.

4. Source: Cage 속도는 실제로 어떻게 부과되는가?
이 부분은 단순한 후처리가 아닙니다. 실제 Nek5000 solver에 연결되어 있습니다.

U20에서는 다음 루틴이 사용됩니다.

set.usr, s35bd_direct_exterior_velocity_cage, 약 10521–10587행.

이 루틴은 선택된 velocity cage 노드마다 s35ad_axisym8_vel을 호출해 Lamb velocity를 계산하고, 그 값을 u_bc_cage, v_bc_cage에 저장합니다.

이후 physalis_inject_cage_bc_bcdirvc가 내부·cage 노드의 값을 Nek5000의 Dirichlet 경계조건 배열에 주입합니다.

공개 core의 bdry.f에서도 해당 호출을 확인했습니다.

call physalis_inject_cage_bc_bcdirvc(
     tmp1,tmp2,tmp3,mask1,mask2,mask3,nel)
그다음 Dirichlet mask와 지정 속도를 이용해 계산장에 값을 적용합니다.

이것은 NekPhysalis가 실제 solver에서 속도조건을 강제하려고 설계되었다는 분명한 근거입니다.

하지만 적용 대상은 선택된 GLL 자유도이지, 정확한 곡면 전체가 아닙니다.

Source: core/bdry.f, lines 672–696. 

GitHub

5. 가장 중요한 발견: Pressure-correction mask의 적용 조건
이번 검토에서 가장 주의 깊게 봐야 한다고 판단한 부분입니다.

공개 core/navier1.f에 다음 루틴이 있습니다.

physalis_apply_u_free_mask

원래 목적은 압력 보정이 이미 구속된 velocity 노드를 변경하지 못하도록 하는 것입니다.

그런데 해당 루틴에는 다음 조건이 있습니다.

if (phys_mode.lt.5) return
if (stage9_cage_mode.ne.22) return
if (istep.le.0) return
U20의 실제 stage9_cage_mode는 22가 아니라 1008입니다.

따라서 코드에 적힌 조건대로라면, U20에서는 이 particular pressure-correction projector가 실행되지 않습니다.

이 사실은 공개 소스와 이전에 업로드하신 U20의 ACTIVE_CORE_BK/core/navier1.f 양쪽에서 확인했습니다.

Source: core/navier1.f — physalis_apply_u_free_mask. 

GitHub

이것이 왜 중요한가?
Nek5000의 pressure-correction 단계에서는 압력 기울기를 이용해 velocity를 보정합니다.

공개 core/induct.f에서 다음 순서가 확인됩니다.

call physalis_apply_u_free_mask(dv1,dv2,dv3,1)
call opadd2cm(ux,uy,uz,dv1,dv2,dv3,dtb)
즉, 보호 마스크가 비활성화되어 있다면 pressure correction이 내부·cage velocity 자유도에 영향을 줄 가능성이 있습니다.

Source: core/induct.f — velocity pressure correction. 

GitHub

여기서 제 판단을 정확하게 구분하겠습니다.

확인된 사실: stage9_cage_mode=1008에서는 해당 physalis_apply_u_free_mask 루틴이 바로 반환됩니다.

가능한 결과: Pressure correction이 구속된 GLL velocity 값을 변경할 수 있습니다.

아직 확인되지 않은 것: 실제 U20에서 얼마나 변경되는지, 이후 다른 처리로 회복되는지, 이것이 SEM 표면속도 불일치의 주원인인지.

따라서 이 부분을 지금 당장 bug라고 단정하지는 않겠습니다. 하지만 우리가 가장 우선적으로 조사해야 할 코드 경로입니다.

6. Lamb velocity가 표면에서 0인 이유도 코드에서 확인됩니다
U20 set.usr의 다음 두 루틴을 조사했습니다.

physalis_lamb_vel_at_point

s35ad_axisym8_vel

첫 번째 루틴은 소스 주석에서 no-slip-completed radial functions를 사용한다고 명시합니다.

두 번째 루틴에서는 
N
=
3
N=3까지의 axisymmetric Lamb 계수로 속도를 재구성합니다.

따라서 고정 입자에서 
s
=
a
s=a의 Lamb reconstructed velocity가 0에 가까운 것은 해석식에 내장된 경계조건을 반영한 결과입니다.

이전 질문에 대해 사용자가 지적했던 내용이 정확합니다.

Lamb surface velocity가 0이라는 사실은 NekPhysalis의 수치적 coupling이 잘 작동한다는 독립적인 검증이 아닙니다.

반면 SEM surface trace가 0이 아니라는 사실은 별도로 조사할 가치가 있는 실제 수치 결과입니다.

7. 지금까지의 Q6 결과를 코드와 연결하면
관찰된 결과

코드에서 확인한 관련 구조

현재 해석

Lamb 
u
n
,
u
t
≈
0
u 
n
​
 ,u 
t
​
 ≈0

No-slip-completed Lamb functions

해석적 경계조건에 따른 예상 결과

SEM 
u
n
≠
0
u 
n
​
 

=0

곡면 전체가 아닌 내부/cage GLL 노드에 조건 적용

직접 표면 보간값이 0일 보장 없음

SEM 
u
t
≠
0
u 
t
​
 

=0

동일한 GLL 기반 경계조건 및 보간

접선방향 불일치가 나타날 수 있음

P 증가에도 일부 SEM slip 잔존

Geometric mask와 polynomial interpolation, pressure-correction 경로

원인별 기여도 미확정

SEM pressure의 큰 표면 변동

Pressure가 별도 cage에서 처리됨

Pressure reconstruction 및 interpolation 검증 필요

여기서 SEM surface velocity의 불일치를 단순한 interpolation artifact라고 확정할 수는 없습니다.

왜냐하면 실제로 압력 보정 이후 내부·cage 노드에서 지정 속도가 얼마나 보존되는지 아직 측정하지 않았기 때문입니다.

8. 이제 fluid leakage를 정확히 검증하려면
기존 Q6의 surface plot을 다시 그리는 것보다, 저는 다음 세 가지를 우선하겠습니다.

A. 실제 cage GLL 노드에서의 velocity residual
각 P에서 다음을 직접 계산해야 합니다.

E
c
a
g
e
=
1
U
∞
1
N
c
∑
i
∈
c
a
g
e
∣
u
S
E
M
,
i
−
u
B
C
,
i
∣
2
.
E 
cage
​
 = 
U 
∞
​
 
1
​
  
N 
c
​
 
1
​
  
i∈cage
∑
​
 ∣u 
SEM,i
​
 −u 
BC,i
​
 ∣ 
2
 
​
 .
여기서 
u
B
C
,
i
u 
BC,i
​
 는 실제 u_bc_cage에 지정된 값입니다.

중요한 것은 pressure correction 이전과 이후를 따로 측정하는 것입니다.

이렇게 하면 어떤 단계에서 cage 조건이 변하는지 명확하게 알 수 있습니다.

B. 입자 내부 GLL 노드의 velocity
E
i
n
s
i
d
e
=
1
U
∞
1
N
i
n
s
i
d
e
∑
i
∈
i
n
s
i
d
e
∣
u
S
E
M
,
i
∣
2
.
E 
inside
​
 = 
U 
∞
​
 
1
​
  
N 
inside
​
 
1
​
  
i∈inside
∑
​
 ∣u 
SEM,i
​
 ∣ 
2
 
​
 .
고정 입자의 내부 구속 노드라면 목표 속도는 0입니다.

이 값이 크다면 해당 노드에서 목표 속도와 실제 저장 속도가 다르다는 직접적인 증거가 됩니다.

이는 입자 내부의 임의 위치를 보간한 nonzero velocity보다 더 분명한 solver-level diagnostic입니다.

C. 입자 바깥쪽에서의 법선속도와 유량
실제 표면 통과 여부를 조사하려면 표면 바로 바깥의 유속도 확인해야 합니다.

Q
a
b
s
(
s
)
=
∫
S
s
∣
u
S
E
M
⋅
n
∣
 
d
S
.
Q 
abs
​
 (s)=∫ 
S 
s
​
 
​
 ∣u 
SEM
​
 ⋅n∣dS.
예를 들어 
s
/
a
=
1.001
,
1.005
,
1.01
,
1.02
,
1.05
s/a=1.001,1.005,1.01,1.02,1.05에서 계산하되, 
s
>
a
s>a인 위치의 법선속도는 원래 반드시 0이어야 하는 것은 아닙니다.

따라서 표면으로 접근할 때의 극한과 분포를 살펴보는 방식으로 해석해야 합니다.

아울러 
s
=
a
s=a의 SEM trace가 실제 표면을 통한 수치 유량을 의미하는지, 아니면 고체와 유체를 가로지르는 SEM 다항식의 보간값인지도 구분해야 합니다.

9. 이미 있는 U20 diagnostics는 무엇을 검증하는가?
U20에는 physalis_update_velocity_cage_residual이 있습니다.

이 루틴은 실제 SEM cage velocity와 prescribed cage velocity의 차이를 계산하는 진단용 코드입니다.

또한 stage37_cage_audit.dat도 있습니다.

그러나 이 둘은 같은 검증이 아닙니다.

physalis_update_velocity_cage_residual: 실제 velocity 값들의 mismatch 측정

stage37_cage_audit.dat: cage 위치, 노드 수, extraction radius와의 기하학적 관계 검사

특히 Stage37의 PASS는 no-slip/no-penetration을 검증했다는 의미가 아닙니다.

그 상태는 extraction shell 
q
/
a
q/a가 velocity cage보다 바깥에 있다는 기하학적 조건을 나타냅니다.

기존 U20의 stage37 결과가 PASS였더라도 실제 cage velocity residual이 작다는 보장은 없습니다.

10. Docs / Examples / Source 요약
공식 문서

NekDoc — Boundary Conditions
NekDoc — User Routines File
공개 2D 구현의 핵심 소스

drive2.f — Physalis pre/post solver hooks
bdry.f — Internal cage Dirichlet injection
navier1.f — Pressure-correction free-velocity mask
induct.f — Pressure-gradient velocity correction
버전 관련 주의: 저장소 README는 이 공개 코드를 preliminary source snapshot이라고 설명합니다. 따라서 공개 snapshot과 U20 실행 당시의 모든 파일이 동일하다고 가정해서는 안 됩니다. 다만 이번에 지적한 mode=22 조건은 업로드된 U20 core snapshot에서도 확인했습니다. 

GitHub

최종 판단
지금까지의 표면속도 그림과 실제 2D 구현을 연결하면 다음과 같이 정리할 수 있습니다.

첫째, NekPhysalis의 Lamb 표현은 
s
=
a
s=a에서 no-slip을 해석적으로 만족하도록 만들어져 있습니다.

둘째, 실제 Nek5000 유동장에 대한 구속은 곡면 전체가 아니라 GLL 내부 및 cage 노드를 통해 적용됩니다. 따라서 SEM field를 정확히 
s
=
a
s=a에 보간했을 때 nonzero velocity가 나타날 수 있습니다.

셋째, 그리고 이것이 새롭게 확인한 핵심인데, U20의 stage9_cage_mode=1008에서는 pressure-correction 보호 마스크가 비활성화됩니다. 이것이 실제 cage 자유도와 최종 SEM 표면속도에 얼마나 영향을 주는지는 아직 확인되지 않았습니다.

따라서 이제 연구 질문은 단순히 “Lamb에서 no-slip이 만족되는가?”가 아닙니다.

“U20의 실제 velocity solve 및 pressure-correction을 거친 뒤에도 내부·cage GLL 노드의 prescribed velocity가 보존되는가? 그리고 그 결과가 입자 표면을 통한 비물리적 침투를 유발하는가?”

이것이 지금 코드에서 가장 먼저 답해야 하는 질문입니다.

기존 CFD 결과를 모두 버릴 근거는 아직 없습니다. 하지만 사용자가 발견한 SEM 표면속도 불일치를 해명하려면, 위의 solver-level 진단을 먼저 해야 합니다.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

그럼 이제 뭘 행하는건가? 그리고 physalis 가 원래  particle surface에 no slip 을 직접 부여하는게 아니라 해석적으로 만족하게끔하는거 아닌가? 이 부분은 이 코드가 physalis method를 implement한 nek solver에 문제가 없는거 아닌가?
네. 말씀하신 것이 Physalis method의 핵심 원리이고, 저는 그 부분에 동의합니다.

그리고 앞서 제가 stage9_cage_mode=1008에서 pressure-correction mask가 작동하지 않는 것을 문제일 가능성이 높은 것처럼 설명한 부분은 수정하겠습니다. 소스 코드를 다시 확인한 결과, 그 조건만으로 NekPhysalis 구현에 오류가 있다고 판단할 근거는 없습니다.

지금 우리가 해야 하는 일은 Physalis의 표면 no-slip을 다시 증명하는 것이 아니라, 해석적인 Lamb solution과 Nek5000의 수치해가 올바르게 결합되어 있는지를 검증하는 것입니다.

1. Overview: Physalis는 원래 어떻게 no-slip을 만족하는가?
사용자 말씀이 맞습니다.

Physalis의 기본 아이디어는 다음과 같습니다.

입자 표면에서 no-slip을 만족하는 국소 해석해(Lamb solution)를 구성합니다.

입자 주변 cage 노드의 velocity를 이 해석해로 계산합니다.

외부 유동장은 Nek5000 같은 수치 solver로 계산합니다.

해석해와 수치해를 coupling하여 Lamb coefficients와 외부 유동장을 결정합니다.

즉, 입자 표면 
s
=
a
s=a에 모든 방향에서 직접 Dirichlet condition을 적용하는 방식이 아닙니다.

Physalis 원 논문에서도 입자 표면의 no-slip 조건을 주변 계산 격자점에 전달하는 것이 핵심이라고 설명합니다. 

ScienceDirect
+1

따라서 고정 입자에 대해서

u
L
a
m
b
(
a
,
θ
)
=
0
u 
Lamb
​
 (a,θ)=0
이 되는 것은 의도된 수학적 특성입니다.

그렇다면 실제로 중요한 것은 다음 관계입니다.

u
S
E
M
(
x
c
)
≈
u
L
a
m
b
(
x
c
)
u 
SEM
​
 (x 
c
​
 )≈u 
Lamb
​
 (x 
c
​
 )
​
 
여기서 
x
c
x 
c
​
 는 실제 velocity coupling에 사용하는 cage 노드입니다.

이 관계가 충분히 정확히 만족되고, 외부 유동장이 올바르게 계산된다면, SEM field를 입자 표면까지 보간했을 때 0이 아니라는 것만으로 Physalis 구현에 문제가 있다고 할 수 없습니다.

2. 현재 U20의 SEM 표면속도가 0이 아닌 것은 잘못인가?
반드시 그렇지는 않습니다.

현재 P6에서 관찰한 결과를 구분하면 다음과 같습니다.

Field

s
=
a
s=a에서의 결과

해석

Lamb reconstruction

u
n
,
u
t
≈
0
u 
n
​
 ,u 
t
​
 ≈0

해석적 no-slip 만족

SEM surface trace

u
n
,
u
t
≠
0
u 
n
​
 ,u 
t
​
 

=0

배경 SEM 다항식을 표면까지 보간한 값

실제 velocity cage

아직 직접 확인하지 않음

검증이 필요한 부분

SEM mesh는 구의 곡면에 맞춰진 body-fitted mesh가 아닙니다.

그러므로 구의 내부와 외부를 가로지르는 element의 다항식을 
s
=
a
s=a까지 보간하면 0이 아닌 값이 나올 수 있습니다.

이것이 반드시 실제 유체가 입자를 통과한다는 의미는 아닙니다.

입자 주변 물리적 유동을 Lamb solution으로 표현하는 Physalis의 설계를 고려하면, 
s
=
a
s=a에서의 SEM trace를 그대로 no-slip 오차라고 정의하는 것부터 재검토해야 합니다.

그렇다고 SEM의 비영(非零) 속도를 무조건 무시하자는 뜻은 아닙니다. Cage에서 연결된 외부 유동장에 영향을 주는지 확인해야 합니다.

3. Source: Pressure-correction mask에 대한 판단 수정
공개 소스의 core/navier1.f, 4711–4750행을 다시 확인했습니다.

c For U-in mode 22, velocity DOFs already constrained
c by the custom Physalis internal Dirichlet treatment
c are not free pressure-correction DOFs.

if (phys_mode.lt.5) return
if (stage9_cage_mode.ne.22) return
if (istep.le.0) return
여기서 중요한 것은 주석입니다.

이 projector는 U-in mode 22를 위해 작성된 특수한 처리입니다.

현재 U20은 mode=1008, 즉 Uout-S1 / Pin-S1 구성입니다.

따라서 mode 1008에서 이 루틴이 실행되지 않는다는 사실 자체는 코드의 의도와 모순되지 않습니다.

물론 다른 경로에서 cage velocity가 올바르게 보존되는지는 확인해야 합니다. 실제 pressure-correction 적용은 core/induct.f, 261–270행에 있습니다. 

GitHub
+1

지금 mode 1008을 mode 22로 바꾸거나 projector 조건을 수정하는 것은 권하지 않습니다. 먼저 실제 cage residual을 측정해야 합니다.

4. 그러면 이제 무엇을 해야 하는가?
저는 기존 U20 P-sweep을 유지하고, 다음 세 가지 검증부터 수행하는 것이 맞다고 생각합니다.

A. 실제 velocity cage에서 SEM–Lamb matching error 측정
첫 번째 우선순위

E
c
a
g
e
(
P
)
=
1
U
∞
1
N
c
∑
i
=
1
N
c
∣
u
S
E
M
(
x
i
)
−
u
L
a
m
b
(
x
i
)
∣
2
.
E 
cage
​
 (P)= 
U 
∞
​
 
1
​
  
N 
c
​
 
1
​
  
i=1
∑
N 
c
​
 
​
 ∣u 
SEM
​
 (x 
i
​
 )−u 
Lamb
​
 (x 
i
​
 )∣ 
2
 
​
 .
이것이 지금 가장 직접적인 coupling 검증입니다.

실제 Uout-S1 cage 노드에서 지정한 Lamb velocity와 solver가 계산한 SEM velocity를 비교합니다.

P3, P5, P6, P8, P10, P12 전체에 대해 계산하면 polynomial refinement에 따른 cage matching accuracy까지 평가할 수 있습니다.

단, 같은 시간 단계에서 실제 사용된 Lamb coefficients와 SEM velocity를 비교해야 합니다.

B. Cage 안팎에서 SEM–Lamb velocity consistency 측정
두 번째 우선순위

입자 주변의 공통 위치에서

Δ
u
(
s
,
θ
)
=
u
S
E
M
(
s
,
θ
)
−
u
L
a
m
b
(
s
,
θ
)
Δu(s,θ)=u 
SEM
​
 (s,θ)−u 
Lamb
​
 (s,θ)
를 계산합니다.

특히 실제 cage가 위치한 영역을 중심으로 불일치가 어디에서 발생하는지 확인합니다.

관찰 결과

해석

Cage에서 거의 일치

Velocity coupling이 정상적으로 작동한다는 근거

Cage에서 큰 불일치

Boundary assignment 또는 solver update 검사 필요

Cage는 일치하지만 표면 SEM trace는 비영

보간된 배경장과 물리적 Lamb 해의 차이일 가능성

Cage 외부에서도 큰 불일치

Coupling accuracy 또는 near-field 모델의 유효성 추가 검증 필요

Lamb 해는 국소 근사이므로 먼 유동장 전체에서 SEM과 일치할 필요는 없습니다.

C. Interior numerical velocity 검사
세 번째 우선순위

고정된 입자 내부 
s
<
a
s<a에서 실제 GLL 노드의 속도를 조사합니다.

E
i
n
s
i
d
e
=
1
U
∞
1
N
i
n
s
i
d
e
∑
i
∣
u
S
E
M
,
i
∣
2
.
E 
inside
​
 = 
U 
∞
​
 
1
​
  
N 
inside
​
 
1
​
  
i
∑
​
 ∣u 
SEM,i
​
 ∣ 
2
 
​
 .
여기서는 입자 내부에 nonzero numerical velocity가 존재하는지 확인합니다.

그다음 그것이 단순한 수치적 extension인지, 실제 외부 유동장과의 coupling에 영향을 주는지 구분합니다.

입자 내부의 nonzero SEM velocity 자체를 fluid leakage라고 부르지는 않겠습니다.

5. CFD simulation을 다시 해야 하는가?
지금 바로 다시 할 필요는 없습니다.

현재 U20에 이미 physalis_update_velocity_cage_residual과 같은 진단 코드가 있으므로, 먼저 기존 로그에서 cage residual이 기록되어 있는지 확인해야 합니다.

기존 자료에서 충분한 residual을 얻을 수 있다면 그것을 이용하면 됩니다.

반대로 pressure correction 전후의 각 cage 노드 값을 기록하지 않았다면, 그 특정 단계의 값은 최종 set0.f00004만으로 완전히 재구성하기 어렵습니다.

그 경우에는 전체 P-sweep을 다시 실행하기보다 P6 한 사례를 대상으로 짧은 diagnostic run을 추가하는 것이 합리적입니다.

제가 추천하는 순서는 다음과 같습니다.

Step 1 — 기존 U20 결과 분석

Cage residual 출력, 내부 GLL velocity, 사용된 Lamb 계수 확인
Step 2 — P6에서 solver-level 진단

기존 출력만으로 부족하면 pressure correction 전후의 constrained-node velocity 측정
Step 3 — P3–P12 비교

Cage matching error, interior velocity, 국소 SEM–Lamb 불일치를 P에 따라 비교
6. 최종 판단
제가 현재까지 확인한 내용으로는 Physalis 방법 자체와 U20에서 사용한 경계조건 구현 사이에 명백한 모순이 발견된 것은 아닙니다.

사용자가 지적한 대로 Physalis는 입자 표면에 no-slip을 해석적으로 만족시키고, 그 정보를 주변 cage에 전달하는 방법입니다.

따라서 다음과 같이 결론을 구분하겠습니다.

Lamb surface velocity = 0: 원래 Physalis에서 의도한 결과입니다.

SEM surface trace ≠ 0: 그것만으로 solver 버그나 물리적 leakage를 의미하지 않습니다.

실제 cage velocity가 prescribed velocity와 불일치: 확인된다면 구현이나 coupling accuracy를 조사할 근거가 됩니다.

외부 유동장의 비물리적 침투: 현재 자료만으로는 확인되지 않았습니다.

지금 우리가 해야 할 가장 중요한 작업은 mode=1008을 고치거나 U20을 재실행하는 것이 아니라, 실제 cage-node velocity matching residual을 확인하는 것입니다.

이것이 정상이라면 지금 관찰된 SEM 표면속도만으로 NekPhysalis에 문제가 있다고 주장할 이유는 상당히 줄어듭니다. 다만 cage matching이 좋다는 사실만으로 모든 외부 유동장 오차나 leakage 가능성까지 완전히 배제할 수는 없습니다.

Docs: Nek5000 Boundary Conditions

Physalis literature: Physalis Part II — Transfer of no-slip conditions to adjacent grid nodes · Physalis Part III — Convergence analysis

Source: NekPhysalis free-velocity projector · Physalis pre/post fluid-solver hooks.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

User attachment
User attachment
User attachment
User attachment
User attachment
위의 모든 step을 검증하기 위한 후처리 코드 .py를 만들어봐. /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED 여기에 넣어서 돌릴거다. 단, p3 5 6  8  10  12 만 지금 저런 값들이 저장되어있다.































기존 U20 계산 결과를 사용하여 P3, P5, P6, P8, P10, P12의 Physalis coupling, cage boundary condition, particle 내부 velocity, SEM–Lamb 일치도를 검증하는 Python 후처리 코드를 만들었습니다.

실제 U20 set.usr의 진단 루틴과 파일 출력 형식을 확인해 작성했습니다. 기존 CFD simulation을 다시 실행할 필요는 없습니다.

1. 후처리 코드 다운로드
NekPhysalis_U20_cage_validation.py

독립 실행형 Python 후처리 · 약 830줄

Python 코드 다운로드

전체 패키지 (.tar.gz) · 상세 실행 및 검증 안내 (.md)

2. 무엇을 검증하는가?
검증

기존 데이터

결과

1. Velocity cage BC

stage37_convergence_history.dat

실제 기록된 cage velocity residual vs P 및 시간

2. Pressure cage BC

동일 파일

Pressure residual, divergence, coefficient residual

3. Cage geometry

stage37_cage_audit.dat + set0.f00004

Uout-S1 GLL cage 재구성 및 노드 수·반경 비교

4. Interior velocity

set0.f00004

s
<
a
s<a GLL 노드의 RMS/max numerical velocity

5. SEM–Lamb matching

stage38_rings_*.dat

s
/
a
=
1.05
s/a=1.05–1.50에서 두 velocity의 차이

6. Surface trace

set0.f00004

s
=
a
s=a의 SEM normal/tangential velocity

7. Sampling integrity

stage37_samples_*, stage39_samples_*

누락·중복 좌표, MPI 파일, 보간 실패 검사

8. P-convergence

위 결과 종합

여섯 P에 대한 residual 및 velocity 비교

가장 중요한 것은 1번과 5번입니다.

1번은 원래 U20 소스의 physalis_update_velocity_cage_residual이 계산해 저장한 값입니다. 실제 solver의 cage BC와 SEM field 사이의 mismatch를 확인하는 데 사용할 수 있습니다.

5번은 실제 U20 실행 중 동일 위치에서 출력한 SEM과 Lamb 데이터를 비교하므로, 저장된 field를 임의의 반경에 다시 보간하는 것보다 직접적인 기존 coupling 진단입니다.

3. HiPerGator 실행
다음 위치에 .py를 넣으세요.

/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/
00uniformmesh/
NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/
그다음 실행합니다.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED

python3 NekPhysalis_U20_cage_validation.py --self-test

python3 NekPhysalis_U20_cage_validation.py \
    --root . \
    --orders 3 5 6 8 10 12 \
    --ring-checkpoints all \
    --sample-checkpoints all

필요한 라이브러리는 numpy, matplotlib이며, MPI 실행은 필요하지 않습니다.

4. 생성되는 결과
U20_COUPLING_AUDIT_RESULTS/
├── U20_summary_vs_P.csv
├── U20_cage_convergence_history.csv
├── U20_stage38_ring_metrics.csv
├── U20_stage37_39_sample_integrity.csv
├── U20_validation_status.csv
├── U20_validation_manifest.json
├── P03_S1_candidate_nodes.csv
├── P06_S1_candidate_nodes.csv
├── P12_S1_candidate_nodes.csv
├── P##_ring_profile.csv
├── P##_SEM_surface_trace.csv
├── Figure_U20_logged_cage_velocity_res_vs_P.png
├── Figure_U20_cage_velocity_res_history.png
├── Figure_U20_inside_GLL_RMS_vs_P.png
├── Figure_U20_SEM_Lamb_ring_RMS_vs_radius.png
└── 기타 P별 pressure 및 surface trace 그래프
특히 U20_summary_vs_P.csv에서 P별 결과를 바로 비교할 수 있습니다.

5. 한 가지 중요한 제한
Pressure correction 전후의 개별 cage-node velocity를 직접 비교하는 작업은 현재 저장된 최종 field만으로는 완성할 수 없습니다.

기존 stage37_convergence_history.dat의 cage residual은 분석할 수 있지만, 하나의 timestep에서 압력 보정 직전과 직후에 각 GLL 노드가 어떻게 변했는지는 별도로 저장하지 않았다면 복구할 수 없습니다.

따라서 코드는 이를 NOT_RECORDED로 표시합니다. 이는 검증에 통과했다는 뜻도, solver에 오류가 있다는 뜻도 아닙니다.

또한 
s
=
a
s=a의 SEM trace는 background numerical field에 대한 진단으로만 해석하고, Physalis의 물리적 no-slip 조건 위반으로 자동 판정하지 않습니다.

6. 검증 상태
Python 문법, 수학적 단위 테스트, Lamb reconstruction 일치 검사, 실제 BF field reader, 인공 U20 6400-element field 및 Stage38 파일 형식 테스트를 수행했습니다.

실제 HiPerGator P3–P12의 전체 진단 파일을 이용한 검증은 아직 수행하지 않았습니다. 따라서 현재 시점에서는 실제 cage residual이 충분히 작은지 결론 내리지 않겠습니다.

실행 후 우선 다음 세 파일을 보내주세요.

U20_summary_vs_P.csv, U20_stage38_ring_metrics.csv, U20_validation_status.csv

이 세 파일을 보면 실제 cage BC가 얼마나 잘 만족되는지, particle 내부 velocity가 존재하는지, 그리고 SEM–Lamb 불일치가 P 증가에 따라 감소하는지를 구분해서 판단할 수 있습니다.

Docs: Nek5000 User Routines · Nek5000 Theory.

Source: NekPhysalis 2D source · 기존 U20 set.usr의 physalis_update_velocity_cage_residual, stage35bm_build_topo_velocity, stage37_write_convergence_history, stage38_sample_near_sphere.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


NekPhysalis_U20_cage_validation_README.md
Document

NekPhysalis_U20_cage_validation.py
Code

U20_COUPLING_AUDIT_RESULTS.tar
File
결과다 확인해봐



















U20 Physalis coupling 검증 결과 분석
업로드하신 U20_COUPLING_AUDIT_RESULTS.tar를 열어 CSV와 검증 기록을 확인했습니다.

1. Overview: 가장 중요한 결론
현재 결과에서는 NekPhysalis의 velocity cage boundary condition이 매우 작은 residual로 만족되고 있습니다. 이것은 우리가 앞서 걱정했던 *SEM 표면속도가 0이 아니므로 Physalis coupling이 실패한 것 아닌가?*라는 의문에 대한 중요한 답입니다.

다만 다음 세 가지는 구분해야 합니다.

확인됨: 실행 중 기록된 velocity cage matching residual은 매우 작습니다.

확인됨: 입자 내부 GLL 노드와 표면으로 보간한 SEM field에는 0이 아닌 속도가 존재합니다.

아직 확인되지 않음: 그 내부·표면 SEM 속도가 실제 물리적 leakage를 발생시키거나 외부 유동을 오염시킨다는 주장.

실제 U20 solver가 기록한 cage velocity residual
Step 40,000, 
t
=
0.8
t=0.8. U20_summary_vs_P.csv의 logged_cage_u_res 기준.

Polynomial order

Cage velocity residual

Divergence norm

P3

2.22
×
10
−
9
2.22×10 
−9
 

1.32
×
10
−
14
1.32×10 
−14
 

P5

4.08
×
10
−
8
4.08×10 
−8
 

1.24
×
10
−
13
1.24×10 
−13
 

P6

5.11
×
10
−
8
5.11×10 
−8
 

1.13
×
10
−
13
1.13×10 
−13
 

P8

1.65
×
10
−
8
1.65×10 
−8
 

3.50
×
10
−
14
3.50×10 
−14
 

P10

2.03
×
10
−
8
2.03×10 
−8
 

2.30
×
10
−
14
2.30×10 
−14
 

P12

1.88
×
10
−
8
1.88×10 
−8
 

1.65
×
10
−
14
1.65×10 
−14
 

이 residual은 U20의 physalis_update_velocity_cage_residual에서 기록한 값으로, cage 위치에서 SEM 속도와 지정된 속도의 차이를 측정합니다. 단, 실제 표면 
s
=
a
s=a의 속도 오차가 아니라 cage 조건의 오차입니다.

따라서 현재 자료에서 가장 강하게 뒷받침되는 결론은 다음입니다.

The prescribed Physalis velocity conditions are accurately matched at the velocity-cage degrees of freedom, as indicated by the recorded cage velocity residuals.

이 결과만으로 입자 표면을 통한 leakage가 전혀 없다고 증명할 수는 없지만, velocity cage 조건이 제대로 적용되지 않았다는 가설을 지지하지는 않습니다.

2. 주의해야 할 결과: Pressure cage residual
Velocity cage residual과 달리 pressure cage residual은 작지 않습니다.

P

Velocity cage residual

Pressure cage residual

3

2.22e-9

0.01855

5

4.08e-8

0.32467

6

5.11e-8

0.25522

8

1.65e-8

0.13375

10

2.03e-8

0.11326

12

1.88e-8

0.17267

이 차이는 추가 확인이 필요합니다.

다만 pressure cage residual이 0.25라고 해서 압력 경계조건이 25% 틀렸다는 의미는 아닙니다. 해당 residual의 정규화 방식과 pressure matching을 실제로 강제하는 위치·시점을 먼저 확인해야 합니다.

또한 pressure cage는 velocity cage와 다른 위치인 Pin-S1입니다. 따라서 pressure residual과 velocity residual을 같은 허용오차 기준으로 해석해서는 안 됩니다.

현재로서는 pressure residual을 별도의 검증 대상으로 남겨두는 것이 정확합니다.

3. 입자 내부에는 실제로 nonzero SEM velocity가 있습니다
s
<
a
s<a 내부 고유 GLL 위치, 저장된 최종 field 기준. 
U
∞
=
1
U 
∞
​
 =1.

P

내부 RMS 
∣
u
∣
/
U
∞
∣u∣/U 
∞
​
 

내부 최대 
∣
u
∣
/
U
∞
∣u∣/U 
∞
​
 

P3

0.0133

0.0290

P5

0.0200

0.0634

P6

0.00859

0.0294

P8

0.0149

0.0661

P10

0.00313

0.0143

P12

0.00682

0.0383

이 결과는 사용자가 NekIBM에서 보셨던 현상과 연결됩니다.

NekPhysalis의 배경 SEM field에도 고체 내부에서 0이 아닌 속도값이 저장됩니다.

하지만 Physalis의 물리적인 particle-surface 조건은 Lamb 해에 의해 표현되고, 내부 SEM 값은 계산용 field에 속하므로 이 결과만으로 fluid leakage라고 할 수는 없습니다.

또한 내부 RMS가 P에 따라 단조감소하지 않습니다. 특히 P10보다 P12가 큽니다. 따라서 현재 자료만으로 내부 numerical velocity가 
P
P 증가에 따라 0으로 수렴한다고 주장할 수는 없습니다.

4. SEM–Lamb matching은 어디까지 일치하는가?
U20_stage38_ring_metrics.csv에는 실제 시뮬레이션 중 동일한 위치에서 추출한 SEM 및 Lamb 속도의 차이가 들어 있습니다.

Step 40,000, 축대칭 구면 평균 RMS 
∣
u
S
E
M
−
u
L
a
m
b
∣
/
U
∞
∣u 
SEM
​
 −u 
Lamb
​
 ∣/U 
∞
​
 .

P

s
/
a
=
1.05
s/a=1.05

s
/
a
=
1.14
s/a=1.14

s
/
a
=
1.30
s/a=1.30

3

3.080%

4.023%

31.411%

5

1.759%

1.927%

11.339%

6

1.222%

2.437%

14.279%

8

2.814%

1.643%

12.677%

10

1.780%

1.781%

14.218%

12

1.134%

1.405%

12.157%

여기서 중요한 사실은 두 가지입니다.

첫째, 실제 velocity cage residual은 
10
−
8
10 
−8
  수준이지만, cage와 정확히 일치하지 않는 구면 샘플에서는 SEM–Lamb 차이가 1–4% 정도 나타납니다.

이는 모순되지 않습니다. Cage의 지정 GLL 노드에서 두 속도가 일치하더라도, 그 사이의 임의 위치에서 보간한 SEM 다항식이 Lamb 함수와 완전히 동일할 필요는 없기 때문입니다.

둘째, 
s
/
a
=
1.3
s/a=1.3에서 차이가 훨씬 커집니다. 하지만 Lamb expansion은 입자 주변 국소해이므로, 멀어지는 모든 반경에서 SEM과 같아야 한다고 전제할 수 없습니다.

이 차이의 물리적 의미는 해당 반경이 실제 coupling 및 Lamb approximation의 유효 영역 안에 있는지 확인한 후 판단해야 합니다.

5. 후처리에서 발견한 검증상의 문제
Offline candidate cage reconstruction이 실제 cage geometry와 일치하지 않습니다.

U20_summary_vs_P.csv의 다음 열을 확인했습니다.

native_cage_rebuild_vs_stage37_audit = MISMATCH

이 결과는 여섯 P 모두에서 나타납니다.

예를 들어 P10은 실제 Stage37 velocity cage가 42개인데, 후처리 코드의 후보 cage는 element-local 기준 44개입니다.

따라서 후처리의 native_posthoc_candidate_cage_RMS_mismatch_over_U는 실제 solver의 cage enforcement error로 사용하면 안 됩니다.

또한 해당 후처리에서는 마지막 Lamb coefficient를 사용했기 때문에, 저장된 field를 만들 때 사용한 coefficient와 갱신 시점이 다를 수도 있습니다.

반면 logged_cage_u_res는 실제 U20 실행 중 계산된 진단값입니다. 현재는 이것을 cage matching의 가장 신뢰할 수 있는 증거로 삼는 것이 맞습니다.

Stage37/39 파일 무결성
이 부분은 모두 정상입니다.

P3–P12, step 10,000·20,000·30,000·40,000의 기록이 완비돼 있습니다.

Stage37: 매 checkpoint마다 4,634개 공통 좌표.

Stage39: 매 checkpoint마다 18,514개 공통 좌표.

누락점, 중복 GID, 보간 실패는 모두 0입니다.

P3–P10은 32 MPI, P12는 64 MPI 기록과 일치합니다.

따라서 이번 분석 결과가 단순한 샘플 누락이나 MPI 출력 파일 누락 때문에 나타났다는 증거는 없습니다.

6. 실제 leakage는 확인됐는가?
아직 확인되지 않았습니다.

앞서 확인한 SEM surface trace에서는 P6의 법선 RMS가 약 
0.00326
U
∞
0.00326U 
∞
​
 , 접선 RMS가 약 
0.0992
U
∞
0.0992U 
∞
​
 입니다.

하지만 이는 물리적 Lamb 해가 아니라 배경 SEM 다항식을 
s
=
a
s=a까지 보간한 값입니다.

이를 물리적 fluid leakage라고 해석하려면 실제 solver에서 물리적 표면속도가 어떤 field로 정의되는지와 coupling 경로를 함께 확인해야 합니다.

반대로 cage matching residual이 매우 작다는 사실 역시 모든 외부 유체영역에서 비물리적 침투가 없다는 완전한 증명은 아닙니다.

7. 이제 무엇을 해야 할까?
제 판단으로는 U20 P-sweep 전체를 다시 돌리거나 Physalis solver를 수정할 근거는 아직 없습니다.

다음 두 가지에 집중하는 것이 좋겠습니다.

1. Pressure cage residual 원인 확인. 실제 U20 set.usr의 physalis_enforce_pressure_cage는 pressure mismatch를 가중 제곱합의 비율로 계산합니다. 또한 gauge-free residual도 내부적으로 계산하지만, 이번 Stage37 history에는 그 값이 별도로 기록되어 있지 않습니다. 그러므로 raw pressure residual이 0.1–0.3 수준으로 남는 이유를 pressure gauge 및 적용 시점과 함께 확인해야 합니다.

2. 실제 cage-node 보존 여부의 독립 검증. 현재 기록은 좋은 근거이지만, 지정된 velocity가 pressure correction을 거친 뒤에도 보존되는지 개별 GLL 노드별로 확인하는 자료는 없습니다. 이 부분이 반드시 필요하다면 P6 한 사례에만 solver-level 진단을 추가하는 것이 합리적입니다.

특히 현재 U20 velocity cage는 Uout-S1, pressure cage는 Pin-S1입니다. 물리적으로 다른 조건을 부과하고 있으므로 검증 기준도 별도로 유지해야 합니다.

최종 판단
Velocity cage matching: 매우 작은 residual로 확인됨

Stage37/39 sampling integrity: 정상

Pressure cage consistency: 추가 조사 필요

Physical surface leakage / exterior contamination: 아직 판정 불가

이번 결과는 NekPhysalis의 velocity coupling이 의도한 대로 작동하고 있다는 상당히 강한 근거입니다. 특히 이전 SEM 표면속도 그림만 보고 no-slip implementation에 문제가 있다고 판단할 필요는 없어 보입니다.

하지만 pressure cage mismatch가 지속된다는 점과 실제 cage 마스크를 오프라인에서 재구성하지 못했다는 점은 다음 검증에서 해소해야 합니다.

Docs: Nek5000 Theory — Spectral-element discretization 

Nek5000 documentation

Source: NekPhysalis 2D implementation · U20 실행본 set.usr의 physalis_update_velocity_cage_residual, physalis_enforce_pressure_cage, stage37_write_convergence_history.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

그럼 다음 추가조사를 위한 .py를 다시 만들어라.


























이번 추가 조사에서 먼저 확인할 중요한 사실이 있습니다.

U20 set.usr에는 pressure cage residual을 두 가지 방식으로 계산하는 코드가 이미 있습니다.

stage37_convergence_history.dat: 압력 기준값을 제거하지 않은 raw pressure residual.

stage27_postsolve_diag.dat: raw residual과 gauge-free residual, 두 cage 압력의 평균값을 함께 기록.

이전 결과에서 P6의 raw pressure residual은 약 0.2552였지만, Stage27에 기록된 마지막 gauge-free residual은 약 **
1.81
×
10
−
7
1.81×10 
−7
 **였습니다.

따라서 pressure residual이 크다는 사실만으로 pressure coupling이 잘못됐다고 판단하면 안 됩니다. 압력의 상수 기준값(gauge) 차이가 얼마나 기여하는지를 기존 데이터로 직접 검증할 수 있습니다.

새 코드는 이 두 기록을 같은 timestep에서 대조하고, Stage35BQ pressure-lift 진단 및 실제 cage geometry까지 함께 검사하도록 구성하겠습니다.

1. 추가 조사용 Python 코드 완성
이번에는 기존 결과를 다시 계산하는 데 그치지 않고, pressure gauge 문제와 실제 cage geometry의 불일치 원인을 분리해서 확인하도록 만들었습니다.

NekPhysalis U20 — Pressure & Cage Follow-up

P3, P5, P6, P8, P10, P12 · 읽기 전용 후처리

전체 패키지 다운로드 (.tar.gz)

Python 코드 (.py) · 상세 README

2. 이번 코드가 검증하는 내용
검사 항목

목적

Pressure gauge residual

큰 pressure residual이 압력 기준값 차이 때문인지 확인

Pressure residual vs time

계산이 진행되면서 raw/gauge-free error가 어떻게 변하는지

Pressure RHS lift

stage35BQ_lift_diag.dat의 압력 보정 관련 진단

Actual vs reconstructed cage geometry

Stage37 기록과 오프라인 GLL cage 후보의 개수·반경 대조

GLL classification sensitivity

s
=
a
s=a 부근의 좌표 정밀도와 inside/outside 분류 영향

SEM–Lamb pressure comparison

7개 반경의 pressure distribution 차이

Validation status

실제로 검증된 항목과 기록이 없어 검증하지 못한 항목 구분

특히 P10에서 기존 후처리의 cage 후보가 44개, 실제 Stage37 기록이 42개였던 문제를 중점적으로 조사합니다.

3. HiPerGator 실행 방법
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED

tar -xzf NekPhysalis_U20_pressure_cage_followup.tar.gz

python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py --self-test

python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py \
    --root . \
    --orders 3 5 6 8 10 12 \
    --ring-checkpoints all

tar.gz 파일은 실행 전에 위 디렉터리에 복사해 두면 됩니다.

4. 생성되는 결과
U20_PRESSURE_CAGE_FOLLOWUP_RESULTS/
├── U20_followup_summary_vs_P.csv
├── U20_pressure_gauge_history.csv
├── U20_pressure_lift_history.csv
├── U20_ring_gauge_analysis.csv
├── U20_cage_mask_precision_sweep.csv
├── U20_followup_validation_status.csv
├── U20_followup_manifest.json
├── Figure_U20_pressure_raw_vs_gaugefree_vs_P.png
├── Figure_U20_P06_pressure_history.png
├── Figure_U20_GLL_mask_threshold_sensitivity.png
└── ...
여기서 가장 먼저 확인할 파일은 **U20_followup_summary_vs_P.csv와 U20_pressure_gauge_history.csv**입니다.

해석 기준
Pressure raw residual은 크고 gauge-free residual은 매우 작다면, 압력의 기준값 차이가 주요 원인이라는 근거가 됩니다.

반면 geometry sensitivity 결과에서 cage 개수가 일치하더라도, 오프라인에서 재구성한 노드가 실제 solver의 cage 노드와 정확히 동일하다는 증명은 아닙니다.

또한 이번 .py는 기존 CFD 데이터를 읽는 코드이므로, 저장하지 않았던 pressure correction 직전·직후의 개별 GLL 속도는 복원할 수 없습니다. 이 항목은 명시적으로 NOT_RECORDED로 표시합니다.

5. 실행 후 보내주실 결과
아래처럼 결과 전체를 압축해 보내주세요.

tar -czf U20_PRESSURE_CAGE_FOLLOWUP_RESULTS.tar.gz \
    U20_PRESSURE_CAGE_FOLLOWUP_RESULTS/

그러면 pressure residual의 원인이 gauge인지, 실제 coupling mismatch인지, 그리고 P10의 cage 후보 불일치가 GLL 경계 분류에서 비롯됐는지를 분석하겠습니다.

현재 코드는 Python 문법 검사, 자체 테스트, 기존 U20 audit 수치를 이용한 시험 입력 테스트를 통과했습니다. 실제 HiPerGator의 원본 Stage27 로그와 모든 P의 binary field를 사용한 최종 실행은 아직 확인되지 않았습니다.

Docs: Nek5000 User Routines

Source: NekPhysalis 2D source 및 U20 set.usr의 physalis_enforce_pressure_cage, stage35bm_build_topo_velocity, stage27_postsolve 진단 루틴.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


NekPhysalis_U20_pressure_cage_followup.py
Code

README.md
Document
(plot) [jungyun.kim@login8 NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED]$ python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py --self-test

python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py \
    --root . \
    --orders 3 5 6 8 10 12 \
    --ring-checkpoints all
python3: can't open file '/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py': [Errno 2] No such file or directory
python3: can't open file '/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py': [Errno 2] No such file or directory
(plot) [jungyun.kim@login8 NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED]$
…
이 오류는 NekPhysalis 계산 오류가 아니라 Python 파일의 경로 문제입니다.

python3: can't open file ... [Errno 2] No such file or directory
현재 디렉터리에서 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py 파일을 찾지 못했다는 뜻입니다.

제가 제공한 .tar.gz 내부 구조를 확인했으며, 압축을 풀면 해당 폴더와 Python 파일이 생성되는 것이 맞습니다.

1. 해결 방법
먼저 HiPerGator에 다운로드한 NekPhysalis_U20_pressure_cage_followup.tar.gz를 현재 U20 디렉터리에 넣어주세요.

압축 패키지 다시 다운로드

그다음 다음 명령어를 순서대로 실행하세요.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED

# 압축 파일 존재 확인
ls -lh NekPhysalis_U20_pressure_cage_followup.tar.gz

# 압축 해제
tar -xzf NekPhysalis_U20_pressure_cage_followup.tar.gz

# Python 파일 존재 확인
ls -lh NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py

# 자체 테스트
python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py --self-test

# P3, P5, P6, P8, P10, P12 전체 분석
python3 NekPhysalis_U20_pressure_cage_followup/NekPhysalis_U20_pressure_cage_followup.py \
    --root . \
    --orders 3 5 6 8 10 12 \
    --ring-checkpoints all

2. 압축 파일도 없다고 나온다면
다운로드한 .py 파일을 U20 디렉터리에 직접 넣는 방법도 있습니다.

Python 파일 직접 다운로드

현재 디렉터리에 이 파일을 바로 넣었다면 폴더 이름 없이 실행하면 됩니다.

python3 NekPhysalis_U20_pressure_cage_followup.py --self-test

python3 NekPhysalis_U20_pressure_cage_followup.py \
    --root . \
    --orders 3 5 6 8 10 12 \
    --ring-checkpoints all

중요: 현재 오류는 아직 후처리 코드가 실행되기도 전에 발생했습니다. 따라서 기존 U20 결과나 pressure/cage residual에 문제가 있다는 의미는 아닙니다.

정상 실행되면 U20_PRESSURE_CAGE_FOLLOWUP_RESULTS/ 폴더가 생성됩니다.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


NekPhysalis_U20_pressure_cage_followup.py
Code

U20_PRESSURE_CAGE_FOLLOWUP_RESULTS.tar
File
확인해봐





U20 Pressure & Cage Follow-up 결과 분석
업로드하신 U20_PRESSURE_CAGE_FOLLOWUP_RESULTS.tar의 CSV, 검증 상태, manifest를 확인했습니다.

1. 가장 중요한 결과: 큰 pressure residual의 원인이 확인됐습니다
기존 Stage37에서 보였던 큰 pressure cage residual은 대부분 pressure gauge, 즉 압력의 상수 기준값 차이 때문입니다.

실제 U20의 Pin-S1 pressure cage에서 계산한 raw residual과 gauge-free residual을 같은 timestep인 **step 40,000, 
t
=
0.8
t=0.8**에서 비교한 결과입니다.

P

Raw pressure residual

Gauge-free residual

Raw / Gauge-free

3

0.018547

2.33×10⁻¹⁰

7.96×10⁷

5

0.324665

1.66×10⁻⁸

1.96×10⁷

6

0.255215

1.81×10⁻⁷

1.41×10⁶

8

0.133747

2.38×10⁻⁸

5.62×10⁶

10

0.113265

5.39×10⁻⁸

2.10×10⁶

12

0.172668

2.42×10⁻⁸

7.13×10⁶

이는 stage27_postsolve_diag.dat의 gauge-free 계산 결과이며, 같은 시점의 Stage37 raw residual과도 수치적으로 일치합니다.

따라서 P6의 raw pressure residual 0.2552를 pressure boundary condition의 25.52% 오차로 해석해서는 안 됩니다.

압력은 일정한 상수를 더해도 같은 압력구배를 만들기 때문에, 압력장의 공간적 불일치를 평가할 때는 기준값을 제거하는 것이 중요합니다.

이번 결과에서는 그 기준값을 제거하자 모든 P의 pressure cage residual이 매우 작아졌습니다.

2. Pressure residual은 시간에 따라 어떻게 변했는가?
P6의 pressure cage를 보면 변화가 명확합니다.

Step

Raw residual

Gauge-free residual

1,000

0.230591

5.70×10⁻⁴

10,000

0.255099

5.99×10⁻⁶

20,000

0.255206

4.94×10⁻⁸

30,000

0.255211

1.85×10⁻⁸

40,000

0.255215

1.81×10⁻⁷

Raw residual은 약 0.255로 남아 있지만, gauge-free residual은 계산이 진행되면서 매우 작아졌습니다.

따라서 실제 pressure cage의 공간적 압력 분포는 Lamb pressure와 매우 잘 일치하고, raw residual은 서로 다른 압력 기준값의 영향을 크게 받고 있다고 해석할 수 있습니다.

단, raw와 gauge-free residual은 정규화 분모도 다릅니다. 따라서 두 값의 비율을 *오차의 몇 퍼센트가 gauge 때문인가*라는 비율로 해석할 수는 없습니다.

별도 확인: Cage 바깥쪽 압력은 완전히 일치하는가?
그렇지는 않습니다.

실제 pressure cage가 아닌 
s
/
a
=
1.14
s/a=1.14의 sampling ring에서 gauge를 제거한 SEM–Lamb pressure 차이는 다음과 같습니다.

P

Gauge-free pressure RMS difference

3

0.02945

5

0.03142

6

0.02299

8

0.01470

10

0.01174

12

0.00903

즉, pressure cage에서는 거의 일치하지만 임의의 인접 반경에서는 차이가 남습니다.

이 역시 모순은 아닙니다. Cage에서 강제한 값과 그 사이 또는 바깥쪽에 위치한 유동장의 보간값은 서로 다른 검증 대상입니다.

3. Cage geometry 불일치는 아직 해결되지 않았습니다
이번 U20_cage_mask_precision_sweep.csv를 보면, 좌표의 반올림 정밀도와 내부/외부 분류 허용오차를 바꿔도 실제 cage geometry를 완전히 재현하지 못했습니다.

P

실제 velocity cage 노드 수

가장 가까운 오프라인 후보 수

반경 경계의 최대 차이 
(
s
/
a
)
(s/a)

3

18

18

0.02855

5

28

28

0.02655

6

30

30

0.02459

8

36

36

0.01789

10

42

40

0.00953

12

50

50

0.01370

특히 P10은 후보 노드 수가 40개 또는 44개로 바뀌지만, 실제 Stage37 기록의 42개와 일치하지 않습니다.

그리고 P3·P5·P6·P8·P12에서도 개수만 일치할 뿐, 실제 cage의 반경 경계와는 일치하지 않습니다.

따라서 현재 오프라인 후보 노드를 실제 U20의 cage라고 가정하여 velocity residual을 계산하면 안 됩니다.

이것은 solver가 잘못됐다는 증거가 아니라, 후처리에서 실제 solver의 connectivity 및 node-selection 결과를 정확히 재현하지 못했다는 의미입니다.

이 부분을 완전히 해결하려면 원래 U20의 stage35bm_build_topo_velocity가 선택한 실제 cage-node 인덱스와 좌표를 solver 내부에서 출력해야 합니다.

4. Pressure-lift 진단은 문제가 있는가?
U20_pressure_lift_history.csv도 확인했습니다.

Step 40,000에서 Alift_to_rhs_ratio는 P에 따라 약 
10
−
10
10 
−10
 에서 
2.2
×
10
−
7
2.2×10 
−7
  수준입니다.

이는 기록된 RHS lift 관련 항이 해당 기준 RHS norm에 비해 매우 작다는 것을 의미합니다.

하지만 Stage35BQ pressure-lift 지표는 pressure boundary-condition residual과 다른 양입니다. 따라서 여기서 측정한 작은 비율을 pressure cage가 정확하다는 별도의 증거로 사용하지 않겠습니다.

Pressure matching에 대한 주된 증거는 여전히 실제 Pin-S1 cage의 stage27_postsolve_diag.dat 기록입니다.

5. 검증 상태를 종합하면
Pressure gauge 영향 — 확인 완료

여섯 P 모두 gauge-free pressure cage residual이 
10
−
7
10 
−7
  이하 또는 그와 비슷한 작은 수준입니다. 기존의 큰 raw residual을 실제 pressure BC 실패로 해석할 근거가 사라졌습니다.

Velocity cage matching — 기존 검증 유지

마지막 timestep에서 기록된 velocity cage residual은 
10
−
9
∼
10
−
8
10 
−9
 ∼10 
−8
  수준입니다.

실제 cage-node 위치 — 오프라인 재구성 미완료

실제 solver의 cage mask와 후처리 후보가 다릅니다. P10에서는 노드 수조차 일치하지 않습니다.

Pressure correction 전후의 개별 GLL velocity — 기록 없음

최종 field만으로는 solver 내부 각 단계의 값을 복원할 수 없습니다.

Physical leakage / exterior contamination — 아직 입증되지 않음

SEM surface trace의 nonzero velocity가 실제 외부 유동의 비물리적 침투를 일으킨다는 인과관계는 확인되지 않았습니다.

6. 이제 무엇을 해야 하는가?
제 판단으로는 pressure gauge를 확인하기 위한 추가 후처리는 더 이상 우선순위가 높지 않습니다.

이미 상당히 좋은 근거가 확보됐습니다.

다음에는 P6 한 사례에서 실제 solver의 다음 항목을 기록하는 것이 가장 유용합니다.

Actual cage-node map: 실제 선택된 GLL 노드 인덱스, 좌표, inside/velocity-cage/pressure-cage 구분.

Velocity before/after pressure correction: 같은 constrained node에서 pressure correction 전후의 속도와 지정된 BC 값.

Cage boundary residual: 실제 최종 velocity와 해당 시점의 prescribed Lamb velocity 차이.

이 작업은 기존 6개 P-sweep을 모두 다시 수행하라는 뜻이 아닙니다. 기존 출력만으로 복원할 수 없는 solver 내부 단계를 확인하기 위한 P6 한 사례의 진단 실행을 뜻합니다.

그리고 그 결과까지 정상이라면, 앞서 보았던 SEM 표면속도의 비영 값은 Physalis의 물리적 표면 경계조건 위반이라기보다 배경 SEM 다항식의 표면 trace와 물리적인 Lamb reconstruction의 차이로 해석할 근거가 훨씬 강해집니다.

최종 결론
이번 추가 조사는 성공적입니다. Pressure cage의 큰 raw residual은 gauge 차이로 설명되며, 실제 gauge-free pressure residual과 velocity cage residual은 모두 매우 작습니다.

현재 결과에서 NekPhysalis의 cage boundary-condition coupling이 실패했다는 증거는 발견되지 않았습니다.

남은 핵심은 실제 cage-node mask와 pressure correction 전후 속도 보존을 직접 확인하는 것입니다. 이것이 확인되기 전까지 표면 SEM trace만으로 fluid leakage가 발생한다고 주장하지 않는 것이 맞습니다.

Docs: Nek5000 Theory · Nek5000 User Routines.

Source: Nek5000 core/drive2.f — pressure solution and projection · NekPhysalis 2D implementation.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

그러면 이제 무슨 조사를 더 해야하니?
현재까지의 결과를 보면, NekPhysalis의 boundary condition이 잘못 구현됐다는 증거는 없습니다. 오히려 velocity cage residual과 gauge-free pressure residual이 매우 작아서, coupling이 정상적으로 작동하고 있다는 근거가 확보됐습니다.

따라서 이제는 분석을 계속 늘리기보다 남은 두 가지 의문을 해결하고 Q6 검증을 마무리하는 것이 좋겠습니다.

1. 지금까지 확인한 것
검증 항목

결과

판단

Lamb surface no-slip

u
n
,
u
t
≈
0
u 
n
​
 ,u 
t
​
 ≈0

해석적으로 만족하도록 구성됨

Velocity cage matching

10
−
9
∼
10
−
8
10 
−9
 ∼10 
−8
 

매우 작은 residual

Pressure cage matching

Gauge-free 
10
−
10
∼
10
−
7
10 
−10
 ∼10 
−7
 

매우 작은 residual

Particle 내부 SEM velocity

Nonzero 값 존재

확인됨. Leakage와는 별개

SEM surface trace

Nonzero 
u
n
,
u
t
u 
n
​
 ,u 
t
​
  존재

확인됨. 물리적 표면속도와 구분 필요

실제 cage-node map

오프라인 재구성 불일치

추가 확인 필요

외부 유동의 비물리적 오염

아직 증명되지 않음

추가 확인 필요

여기서 가장 중요한 연구 질문은 다음입니다.

“Physalis의 해석적 no-slip 조건이 실제 Nek5000 계산장에 올바르게 전달되고 있으며, 내부 numerical velocity가 외부 유동장에 비물리적인 영향을 주지 않는가?”

2. 다음 조사 — 우선순위별 계획
순서

조사

필요한 작업

목적

1

실제 cage-node map 확인

P6에서 solver가 선택한 GLL 노드 출력

후처리 마스크 불일치 해결

2

Pressure correction 전후 속도 보존

P6 한 사례의 solver-level 진단

Cage BC가 최종 속도장에서도 유지되는지 확인

3

외부 유동장 영향 확인

기존 BF–NP 데이터와 near-particle field 비교

내부 numerical velocity와 외부 오차의 관계 조사

Step 1. 실제 cage-node map 확인
현재 후처리에서 재구성한 cage 후보가 실제 Stage37 기록과 일치하지 않았습니다.

따라서 추정하는 대신, U20의 stage35bm_build_topo_velocity가 선택한 실제 노드를 기록하는 것이 정확합니다.

각 노드에 대해 다음을 저장하면 됩니다.

step, rank, element, i, j, k,
z/a, R/a, s/a,
inside_mask, velocity_cage_mask,
u_prescribed, v_prescribed,
u_computed, v_computed
이렇게 하면 P10의 42개 노드 문제도 직접 해결할 수 있습니다.

다만 이 작업은 마스크 재구성이 왜 불일치했는지 확인하기 위한 것이지, 현재 velocity coupling이 실패했다는 뜻은 아닙니다.

Step 2. Pressure correction 전후 속도 보존
실제 velocity cage 노드에서 다음 오차를 비교합니다.

E
b
e
f
o
r
e
=
∥
u
b
e
f
o
r
e
−
u
B
C
∥
2
U
∞
N
c
E 
before
​
 = 
U 
∞
​
  
N 
c
​
 
​
 
∥u 
before
​
 −u 
BC
​
 ∥ 
2
​
 
​
 
E
a
f
t
e
r
=
∥
u
a
f
t
e
r
−
u
B
C
∥
2
U
∞
N
c
E 
after
​
 = 
U 
∞
​
  
N 
c
​
 
​
 
∥u 
after
​
 −u 
BC
​
 ∥ 
2
​
 
​
 
여기서 동일한 timestep의 prescribed velocity를 사용해야 합니다.

결과

해석

Before·After 모두 매우 작음

Cage 속도가 solver 단계에서 잘 보존됨

Before는 작고 After는 큼

Pressure correction의 영향 조사 필요

After는 크지만 timestep 최종 residual은 작음

이후 재적용되는 BC가 있는지 확인

최종 residual도 큼

실제 cage enforcement 문제 조사 필요

소스상 NekPhysalis의 pre/post hooks는 plan3 주변에 배치되어 있습니다. 정확한 내부 측정 위치는 실제 U20 core의 처리 순서를 따라 정해야 합니다. 

GitHub

현재 최종 cage residual이 이미 
10
−
8
10 
−8
  수준이므로, 이 Step 2는 핵심적인 추가 확인이지 지금 당장 solver를 수정해야 한다는 뜻은 아닙니다.

Step 3. 외부 유동장이 영향을 받는가?
이것이 최종적으로 가장 중요한 물리적 검증입니다.

이미 Q3–Q5에서 BF P24와 NP의 velocity field를 비교했으므로, 데이터를 전부 새로 만들 필요는 없습니다.

추가로 확인할 것은 다음입니다.

입자에 가까운 유체 영역에서 BF–NP의 법선·접선속도 차이가 얼마나 되는가?

그 차이가 cage 주변에 집중되는가?

P3에서 P12로 갈수록 외부 유동장의 오차가 감소하는가?

실제 cage matching이 좋은데도 외부 오차가 크다면, 그 오차가 공간 근사, Lamb truncation, extraction 또는 다른 coupling 요소와 관련되는가?

중요: 
s
>
a
s>a에서 
u
n
≠
0
u 
n
​
 

=0이라고 해서 leakage가 아닙니다. 유체는 입자보다 큰 가상의 구면을 정상적으로 통과할 수 있습니다. 비침투 조건 
u
n
=
0
u 
n
​
 =0은 실제 입자 표면 
s
=
a
s=a에서 적용됩니다.

또한 외부 BF–NP 오차가 존재한다는 사실만으로 내부 SEM velocity가 그 오차의 원인이라고 입증되지는 않습니다. 인과관계까지 주장하려면 계산 조건을 통제한 별도 비교 실험이 필요합니다.

3. 모든 P를 다시 계산해야 하나?
아니요. 저는 우선 P6만 진단하는 것을 추천합니다.

P6은 기존 U20 연구에서 중요하게 비교한 사례이고, velocity cage residual도 이미 매우 작습니다.

우선 기존 로그에 실제 노드 정보가 없는지 확인하고, 없다면 P6의 solver 내부에서 한두 timestep의 진단값만 추가 기록하면 됩니다. 짧은 restart가 가능한지는 해당 시점의 Lamb 계수와 coupling 상태를 올바르게 복구할 수 있는지 먼저 확인해야 합니다.

P6에서 문제가 발견되지 않으면 P3–P12 전체를 다시 실행할 이유는 더욱 줄어듭니다.

4. Q6을 언제 완료했다고 판단할 것인가?
다음 세 가지를 확인하면 논문에서 상당히 설득력 있는 설명이 가능합니다.

실제 cage 자유도에서 prescribed Lamb velocity와 SEM velocity가 충분히 일치한다.

Velocity solve 및 pressure correction을 거친 뒤에도 최종 cage 조건이 보존된다.

물리적 외부 유동장이 독립적인 BF reference와 비교해 정량적으로 일치하며, 관찰된 오차의 범위를 명시한다.

이때 논문에서는 **“Lamb 해가 no-slip을 해석적으로 만족한다”**와 **“수치적 coupling이 그 조건을 정확하게 전달한다”**를 별개의 검증으로 제시하겠습니다.

최종 추천
지금 필요한 것은 새로운 6개 P-sweep이 아니라, P6의 실제 cage-node map과 solver 단계별 velocity residual을 확인하는 짧은 진단입니다.

그다음 기존 BF–NP field 비교와 결합하면, 내부 numerical velocity가 존재한다는 관찰을 실제 Physalis coupling 정확도와 구분해 설명할 수 있습니다.

Docs: NekDoc — User routines and solver-accessible arrays 

Nek5000 documentation

Source: NekPhysalis — fluid solver pre/post hooks · NekPhysalis — cage Dirichlet injection.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

순서

조사

필요한 작업

목적

1

실제 cage-node map 확인

P6에서 solver가 선택한 GLL 노드 출력

후처리 마스크 불일치 해결

2

Pressure correction 전후 속도 보존

P6 한 사례의 solver-level 진단

Cage BC가 최종 속도장에서도 유지되는지 확인

3

외부 유동장 영향 확인

기존 BF–NP 데이터와 near-particle field 비교

 내부 numerical velocity와 외부 오차의 관계 조사   >> 그럼 이를 위해서 뭘 해야하니? 다시돌려야하니? 아니면 후처리 .py로 가능하니

…
결론부터 말하면, 세 가지 조사 중 1번과 3번은 기존 데이터로 먼저 후처리할 수 있지만, 2번은 원칙적으로 NekPhysalis solver를 다시 실행해야 합니다. 다만 U20 P3–P12 전체를 처음부터 다시 돌릴 필요는 없습니다.

Overview: 어떤 작업이 재실행을 필요로 하는가?
조사

Python 후처리만으로 가능한가?

CFD 재실행

1. 실제 cage-node map

부분적으로 가능. 실제 노드 인덱스가 저장되지 않았다면 정확한 복원은 불가

정확한 map을 얻으려면 짧은 진단 실행

2. Pressure correction 전후 속도 보존

불가능. 최종 field만으로 중간 단계 속도를 복원할 수 없음

필요 — P6부터

3. 외부 유동장 영향

BF–NP velocity 차이와 SEM–Lamb mismatch 분석은 가능

초기 분석에는 불필요. 원인 규명 실험은 별도

1. 먼저 기존 데이터로 할 수 있는 조사
현재 P3, P5, P6, P8, P10, P12의 데이터는 이미 확보했습니다.

Velocity cage residual: 
10
−
9
∼
10
−
8
10 
−9
 ∼10 
−8
  수준

Gauge-free pressure residual: 
10
−
10
∼
10
−
7
10 
−10
 ∼10 
−7
  수준

내부 SEM velocity: Nonzero 값 존재

BF–NP velocity-field 비교: Q3–Q5에서 수행

SEM–Lamb near-particle mismatch: Stage38에서 측정

따라서 추가 Python 후처리를 통해 외부 유동장 오차가 어느 위치에 집중되는지, cage 근처에서 어떻게 변하는지는 기존 데이터로 분석할 수 있습니다.

하지만 내부 velocity가 외부 오차의 원인인지까지 증명하지는 못합니다.

2. 이제 가장 필요한 것은 P6 diagnostic run
제가 추천하는 작업은 다음과 같습니다.

P6의 기존 계산 설정은 변경하지 않고, solver에 진단 출력만 추가합니다.

실제 stage35bm_build_topo_velocity가 선택한 GLL 노드에서 다음 값을 저장합니다.

step, rank, element, i, j,
z/a, R/a, s/a,
inside_mask, velocity_cage_mask,
u_bc, v_bc,
u_before, v_before,
u_after, v_after,
u_final, v_final
여기서

u_bc, v_bc: 실제 지정된 Lamb cage velocity

u_before, v_before: pressure correction 직전

u_after, v_after: pressure correction 직후

u_final, v_final: 해당 timestep 최종 velocity

를 비교합니다.

이렇게 하면 pressure correction이 cage velocity를 바꾸는지, 바꾼다면 최종적으로 복구되는지 확인할 수 있습니다.

소스에서 실제 solver hook은 core/drive2.f, Dirichlet cage 적용은 core/bdry.f에 있습니다. 

GitHub
+1

전체 40,000 timestep을 다시 계산해야 하나?
반드시 그렇지는 않습니다.

기존 P6 계산에서 충분한 restart state가 보존되어 있다면, 거기서 재시작해 몇 timestep만 진단하는 방법이 가능합니다.

다만 set0.f00004가 있다는 사실만으로 충분하지는 않습니다. Physalis의 Lamb coefficients, cage 상태와 restart 시점의 일관성이 복구되는지 확인해야 합니다. 그렇지 않으면 기존 정상상태까지 다시 계산해야 할 수도 있습니다.

또한 이 조사는 solver의 중간 단계 값을 보는 것이므로 .py만 추가해서는 불가능합니다. U20 set.usr와 필요한 core 루틴에 진단 출력을 추가하고 재컴파일하는 작업이 필요합니다. 기존 solver 계산식 자체는 수정하지 않아야 합니다.

3. 제가 추천하는 실제 진행 순서
Phase 1 — 기존 P6 재시작 가능 여부 확인

set0.f00004와 Physalis 상태 파일을 확인합니다. 이 단계는 재실행이 아니라 파일 및 코드 점검입니다.

Phase 2 — P6 solver에 진단 출력 추가

실제 cage mask와 pressure correction 전후의 velocity를 기록합니다. 계산 조건을 변경하지 않은 별도의 진단용 실행본을 사용합니다.

Phase 3 — Python 분석

새 출력과 기존 BF–NP 데이터를 사용해 velocity residual, cage-node map, 내부 numerical velocity와 외부 field discrepancy를 비교합니다.

제 최종 추천
지금은 P3–P12 전체를 다시 실행하지 마세요.

먼저 P6 한 사례의 solver-level diagnostic만 진행하는 것이 적절합니다. 이미 velocity 및 pressure cage residual이 충분히 작으므로 구현 오류가 있다는 전제하에 코드를 수정할 이유도 없습니다.

P6에서 실제 cage 노드의 BC가 최종적으로 잘 유지된다는 사실까지 확인되면, 그것을 기존 Q3–Q5의 BF–NP field validation과 연결하여 Physalis coupling이 정상적으로 작동한다는 훨씬 강한 근거를 만들 수 있습니다.

Docs: NekDoc — User routines and solver data access 

Nek5000 documentation

Source: NekPhysalis 2D source implementation.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED.tar(1).gz
File
이게 우리가 p test 다시 한거였다. 그러면 P6 diagnostic run  을 위한 코드를 다시 만들어라.  다시 처음부터  start 하겠다. 우리가 진단에 필요한 모든 value들을 다 볼수있게 다시 P6 diagnostic run 코드를 만들어라. 단 64core로 만들어라.































업로드하신 NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED 원본을 기반으로, P6 전용 64 MPI diagnostic run을 새로 만들었습니다.

이번 코드는 기존 P6 계산을 처음부터 다시 수행하면서, solver 내부에서 실제 cage boundary condition이 어떻게 적용되고 유지되는지 기록합니다. 기존 P-sweep 결과는 수정하지 않습니다.

1. 코드 다운로드
NekPhysalis P6 — 64 MPI Diagnostic Run

원본 U20 P6 설정 + 수정된 Nek5000 core + SLURM + Python 분석

전체 실행 패키지 다운로드

상세 README · 원본 대비 코드 변경 내역

2. 유지한 계산 조건
항목

Diagnostic run 설정

Polynomial order

P6

Mesh

6,400 elements

GLL points

7 × 7 / element

Lamb harmonic degree

N
=
3
N=3

Gauss–Legendre

48

Extraction radius

q
/
a
=
1.14
q/a=1.14

Velocity cage

Uout-S1

Pressure cage

Pin-S1

Time step

2
×
10
−
5
2×10 
−5
 

Total steps

40,000, cold start

MPI

64 cores

기존 set.par, set.box와 물리 설정은 유지했습니다. SIZE의 MPI 용량만 64에 맞게 조정하고, set.usr, core/induct.f, core/bdry.f에 진단 출력을 추가했습니다.

3. 이번에 실제로 기록하는 값
단계

기록 내용

1. Cage-node map

실제 solver가 선택한 GLL 인덱스, 전역 element 번호, 좌표, 내부·cage mask

2. BC 적용 직후

지정된 Lamb velocity와 실제 SEM velocity

3. Pressure correction 직전

각 내부·cage 노드의 
u
z
,
u
R
u 
z
​
 ,u 
R
​
 , 지정 BC

4. Pressure correction 직후

동일한 노드의 
u
z
,
u
R
u 
z
​
 ,u 
R
​
  및 변화량

5. plan3 종료 직후

최종 velocity와 cage mismatch

6. Lamb 계수 갱신 후

새 계수·BC 상태와 SEM field

7. Pressure cage

Pressure enforcement 전후 값, raw/gauge-free residual

8. Particle 내부 및 외부 인접 GLL

내부 numerical velocity, 
u
n
,
u
t
u 
n
​
 ,u 
t
​
 , 외부 인접 유동장

진단은 초기 step 1, 2, 3, 10, 100과 이후 1,000 step 간격으로 step 40,000까지 기록합니다.

원래 U20의 Stage27·Stage37·Stage38·Lamb coefficient·field 출력도 그대로 유지됩니다.

4. HiPerGator에서 실행
패키지를 다음 U20 디렉터리에 복사한 후 실행하세요.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED

tar -xzf NekPhysalis_P6_64MPI_diagnostic.tar.gz

cd NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI

# 실행 조건 검사
python3 preflight_Q6_diag.py

# 후처리 코드 자체 테스트
python3 postprocess_Q6_diag.py --self-test

# P6 64-core cold-start diagnostic simulation 제출
sbatch set.slurm

set.slurm에는 다음 조건이 적용돼 있습니다.

#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --ntasks-per-node=64
#SBATCH --time=24:00:00

64개 MPI rank가 같은 독립 케이스를 실행합니다.

5. 결과 파일
시뮬레이션에서는 MPI rank별 상세 CSV가 저장됩니다.

Q6diag_vel_rank0000.csv
...
Q6diag_vel_rank0063.csv

Q6diag_pressure_rank0000.csv
...
Q6diag_pressure_rank0063.csv
자동 Python 후처리 결과는 Q6_DIAGNOSTIC_ANALYSIS/에 생성됩니다.

특히 중요한 파일은 다음과 같습니다.

Q6diag_actual_velocity_GLL_map.csv — 실제 velocity cage-node map

Q6diag_actual_pressure_GLL_map.csv — 실제 pressure cage-node map

Q6diag_PCORR_actual_node_changes.csv — pressure correction 전후의 동일 GLL 노드 속도 변화

Q6diag_velocity_phase_metrics.csv — 각 solver 단계의 RMS/max cage BC residual

Q6diag_pressure_phase_metrics.csv — raw/gauge-free pressure mismatch

Q6diag_near_exterior_GLL.csv — particle 주변의 자유 유체 GLL 속도

Q6diag_stage38_SEM_Lamb_rings.csv — SEM–Lamb radial matching

Q6diag_validation.json — 검증 상태

관련 그래프도 함께 생성합니다.

6. 이번 진단으로 무엇을 판단할 수 있는가?
가장 중요한 비교는 다음입니다.

Δ
u
P
C
O
R
R
=
u
a
f
t
e
r
−
u
b
e
f
o
r
e
.
Δu 
PCORR
​
 =u 
after
​
 −u 
before
​
 .
실제 cage 자유도에서 이 값이 얼마나 되는지 계산합니다.

또한 각 단계에서

E
c
a
g
e
=
RMS
⁡
(
∣
u
S
E
M
−
u
B
C
∣
)
U
∞
E 
cage
​
 = 
U 
∞
​
 
RMS(∣u 
SEM
​
 −u 
BC
​
 ∣)
​
 
를 비교해, cage velocity가 언제 적용되고 언제 보존되는지 확인할 수 있습니다.

다만 이 진단만으로 내부 SEM velocity가 외부 오차를 유발한다는 인과관계까지 증명할 수는 없습니다. 그 문제는 cage/pressure-correction 결과를 확인한 뒤 기존 BF–NP 유동장 검증과 연결해 판단해야 합니다.

검증 상태
수정된 Fortran 소스 3개는 원본 헤더를 이용한 문법 검사에 통과했습니다. Python은 자체 테스트 및 합성 MPI CSV를 이용한 후처리 테스트를 통과했습니다.

실제 HiPerGator의 64 MPI 전체 빌드·40,000-step 계산은 아직 실행하지 않았습니다. 따라서 실행 결과가 나오기 전까지 solver-level 검증이 완료됐다고 주장하지 않겠습니다.

Docs: Nek5000 User Routines

Source: NekPhysalis 2D implementation 및 업로드하신 U20 원본 source snapshot.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


README.md
Document
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh 에서 돌릴껀데 경로 수정해야하니?
아니요. 경로를 수정할 필요 없습니다. 제공한 P6 diagnostic 패키지의 set.slurm, prepare_mesh.sh, makenek을 확인했습니다.

현재 실행하려는 위치가

/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh
이므로, 여기에 패키지를 압축 해제하면 됩니다.

1. 실행 명령어
아래 명령어를 그대로 사용하세요.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh

# 압축 해제
tar -xzf NekPhysalis_P6_64MPI_diagnostic.tar.gz

# P6 diagnostic case로 이동
cd NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI

# 사전 검사
python3 preflight_Q6_diag.py

# Python 후처리 자체 테스트
python3 postprocess_Q6_diag.py --self-test

# 64 MPI 실행
sbatch set.slurm

2. 최종 디렉터리 구조
00uniformmesh/
│
├── NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED/
│   ├── P03_...
│   ├── P05_...
│   ├── P06_...
│   └── ...
│
└── NekPhysalis_P6_64MPI_diagnostic/
    └── P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI/
        ├── set.usr
        ├── set.par
        ├── set.box
        ├── SIZE
        ├── set.slurm
        ├── ACTIVE_CORE_BK/
        ├── preflight_Q6_diag.py
        └── postprocess_Q6_diag.py
기존 U20 P-test와 완전히 분리된 디렉터리에서 실행되므로 기존 결과를 덮어쓰지 않습니다.

3. 확인한 설정
항목

상태

64 MPI

--ntasks=64 설정 완료

Nek5000 source 경로

/blue/bala1s/jungyun.kim/Nek5000_physalis_2d

작업 디렉터리

SLURM 제출 위치에서 자동 설정

P6 설정

유지

Time step

2
×
10
−
5
2×10 
−5
 

Number of steps

40,000

시작 조건

Cold start, 
t
=
0
t=0

기존 P-test 보호

별도 실행 폴더 사용

주의: sbatch set.slurm은 반드시 P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI 폴더 안에서 실행하세요. 또한 NEK_BASE의 기본 경로에 원래 Nek5000 source와 bin/makenek이 존재해야 합니다.

정상 제출되면 SLURM job ID가 출력됩니다. 이후 다음 명령어로 상태를 확인할 수 있습니다.

squeue -u "$USER"

결론: 기존 경로 수정 없이 00uniformmesh에서 독립적으로 P6 64-core 진단을 실행하면 됩니다.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

근데 궁금한게, 그러면 우리가 cage 에 no slip boundary condition을 준거니까 정확히 s=a에 no slip이 아닌건가?
맞습니다. NekPhysalis에서는 실제 입자 표면 
s
=
a
s=a에 직접 Dirichlet boundary condition을 부과하지 않습니다. 하지만 그렇다고 
s
=
a
s=a에서 no-slip을 만족하지 않는다는 뜻은 아닙니다.

이것이 바로 Physalis method의 핵심입니다.

Overview: 두 위치에서 서로 다른 방식으로 조건을 만족합니다
1. 실제 particle surface: 
s
=
a
s=a
고정된 입자에서는

u
L
a
m
b
(
a
,
θ
)
=
0
u 
Lamb
​
 (a,θ)=0
​
 
입니다.

Lamb solution이 해석적으로 no-slip과 no-penetration을 만족하도록 구성되어 있기 때문입니다. 따라서 실제 입자 표면에서 사용하는 물리적 국소해는 no-slip을 만족합니다.

2. Velocity cage: 
s
s가 대략 
a
a보다 큰 GLL 노드들
여기서는 속도를 0으로 지정하는 것이 아닙니다.

u
S
E
M
(
x
c
)
=
u
L
a
m
b
(
x
c
)
u 
SEM
​
 (x 
c
​
 )=u 
Lamb
​
 (x 
c
​
 )
​
 
즉, cage에서 지정하는 값은 0이 아니라 해당 위치에서 계산한 Lamb velocity입니다. 위치에 따라 0이 아닐 수 있습니다.


그러면 SEM 표면속도가 0이 아닌 이유는?
Physalis에서는 위치에 따라 서로 다른 해를 사용합니다.

위치

물리적 유동을 나타내는 해

Particle surface 
s
=
a
s=a

Lamb analytical solution

Particle–cage 사이

Lamb local solution

Cage 외부 유동영역

Nek5000 SEM numerical solution

Particle 내부

계산용 SEM 값은 물리적 유체속도로 해석하지 않음

따라서 우리가 전에 관찰한

u
S
E
M
(
a
,
θ
)
≠
0
u 
SEM
​
 (a,θ)

=0
은 SEM 다항식을 particle surface까지 보간한 결과이지, 곧바로 실제 물리적 no-slip 위반을 의미하지 않습니다.

이 구분은 Physalis 원 논문에서도 분명하게 설명합니다. 실제 외부 유동장은 cage 밖의 numerical solution과 cage 안쪽의 analytical representation을 결합해 정의하며, cage 내부의 수치적 속도장은 물리적 해로 사용하지 않습니다. 

ris.utwente.nl

그렇다면 우리가 진행하는 P6 diagnostic run은 왜 필요한가?
실제 표면에서 Lamb 해가 0인 것은 알고 있습니다. 따라서 이제 확인해야 할 것은 그 경계조건이 Nek5000 계산장에 정확히 전달되는가입니다.

우리가 이미 구한 U20 결과에서는 velocity cage residual이 
10
−
9
∼
10
−
8
10 
−9
 ∼10 
−8
  수준으로 작았습니다.

새 P6 diagnostic run은 다음을 더 직접적으로 확인합니다.

실제 cage GLL 노드에 Lamb velocity가 올바르게 지정되는가?

Pressure correction 전후에도 지정된 cage velocity가 보존되는가?

Cage 외부의 SEM solution과 Lamb solution이 일관되게 연결되는가?

결론
NekPhysalis가 
s
=
a
s=a에서 직접 Dirichlet 조건을 부과하지 않는 것은 구현 오류가 아니라 Physalis의 의도된 설계입니다.

고정 입자에 대해 실제 표면 no-slip은 Lamb 해가 담당하고, cage에서는 그 해의 0이 아닐 수도 있는 속도값을 Nek5000에 전달합니다.

따라서 우리가 관찰한 SEM surface trace만으로 NekPhysalis에 fluid leakage가 있다고 판단해서는 안 됩니다.

지금 수행하려는 P6 diagnostic run은 이 설계가 실제 solver에서도 일관되게 구현됐는지 확인하는 데 필요한 검증입니다.

Docs: Nek5000 boundary conditions

Examples: Physalis Part II — Cage 안팎의 해석해와 수치해 결합 · Physalis — analytical no-slip satisfaction

Source: NekPhysalis core/bdry.f — velocity cage Dirichlet injection.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

계산 끝났는데 무슨 데이터를 주면 되니?
계산이 완료됐다면, 이제 P6 64-core diagnostic 결과를 분석하면 됩니다.

가장 중요한 것은 실제 cage-node map, pressure correction 전후 velocity, 내부 GLL velocity, SEM–Lamb matching 결과입니다.

1. 먼저 Python 후처리를 실행하세요
P6 diagnostic case 디렉터리에서 실행합니다.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI

python3 postprocess_Q6_diag.py \
    --root . \
    --out Q6_DIAGNOSTIC_ANALYSIS

2. 저에게 보내주실 데이터
가장 좋은 방법은 Q6_DIAGNOSTIC_ANALYSIS 폴더 전체를 보내주시는 것입니다.

파일

제가 확인할 내용

Q6diag_actual_velocity_GLL_map.csv

실제 velocity cage와 내부 노드 위치

Q6diag_actual_pressure_GLL_map.csv

실제 pressure cage 위치

Q6diag_velocity_phase_metrics.csv

단계별 cage BC 만족 여부

Q6diag_PCORR_actual_node_changes.csv

Pressure correction 전후 velocity 변화

Q6diag_velocity_stage_changes.csv

Solver 단계별 velocity 변화

Q6diag_pressure_phase_metrics.csv

Pressure cage residual과 gauge 영향

Q6diag_near_exterior_GLL.csv

Particle 바깥의 SEM velocity

Q6diag_stage38_SEM_Lamb_rings.csv

SEM–Lamb 근접 영역 일치도

Q6diag_validation.json

진단 출력 누락 및 검증 상태

가능하면 기존 U20 진단 파일인 stage37_convergence_history.dat, stage27_postsolve_diag.dat, stage35AD_signature.dat도 함께 보내주세요.

3. 한 번에 압축하는 명령어
# P6 diagnostic case 디렉터리에서 실행

files=(Q6_DIAGNOSTIC_ANALYSIS)

for f in \
    stage37_convergence_history.dat \
    stage27_postsolve_diag.dat \
    stage35AD_signature.dat
do
    if [ -f "$f" ]; then
        files+=("$f")
    fi
done

tar -czf P6_Q6_DIAGNOSTIC_REVIEW.tar.gz "${files[@]}"

ls -lh P6_Q6_DIAGNOSTIC_REVIEW.tar.gz

생성된 P6_Q6_DIAGNOSTIC_REVIEW.tar.gz 파일 하나를 업로드하시면 됩니다.

4. 제가 분석할 핵심 질문
Cage velocity: 실제 Uout-S1 cage에서 prescribed Lamb velocity가 얼마나 정확하게 만족되는가?

Pressure correction: Velocity correction 전후에 cage 속도가 변하는가? 변한다면 최종적으로 복구되는가?

Interior velocity: 고정 입자 내부 GLL 노드에서 nonzero velocity가 얼마나 존재하는가?

Exterior consistency: 입자 바깥에서 SEM–Lamb 차이가 어떻게 분포하는가?

Fluid leakage: 위 결과가 실제 표면 비침투 조건 위반을 뒷받침하는가, 아니면 Physalis의 계산용 SEM field 특성으로 설명되는가?

우선 압축 파일 하나만 보내주세요. 원본 Q6diag_vel_rank0000.csv부터 rank0063.csv까지의 대용량 MPI 출력은 아직 전부 보낼 필요 없습니다. 후처리에서 누락이나 불일치가 발견되면 해당 원본 CSV를 확인하겠습니다.

Source: NekPhysalis 2D implementation

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


P6_Q6_DIAGNOSTIC_REVIEW.tar.gz
File


업로드하신 P6_Q6_DIAGNOSTIC_REVIEW.tar.gz를 확인했는데, 압축파일 내부가 비어 있습니다.

확인 항목

결과

압축파일 크기

45 bytes

압축파일 형식

정상적인 .tar.gz

내부 파일 수

0개

Cage/pressure 진단 데이터

포함되지 않음

따라서 아직 P6의 pressure correction 전후 속도 변화나 cage boundary-condition residual을 분석할 수 없습니다.

1. HiPerGator에서 확인
먼저 P6 diagnostic 실행 디렉터리로 이동하세요.

cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI

ls -lh Q6_DIAGNOSTIC_ANALYSIS/
ls -lh Q6diag_vel_rank*.csv | head
ls -lh Q6diag_pressure_rank*.csv | head

Q6_DIAGNOSTIC_ANALYSIS가 없거나 비어 있다면 후처리를 다시 실행하세요.

python3 postprocess_Q6_diag.py \
    --root . \
    --out Q6_DIAGNOSTIC_ANALYSIS

2. 새 압축파일 생성
# 분석 결과 폴더가 있고 비어 있지 않은지 확인
find Q6_DIAGNOSTIC_ANALYSIS -type f | head -20

# 기존 로그를 포함하여 압축
files=(Q6_DIAGNOSTIC_ANALYSIS)

for f in \
    stage37_convergence_history.dat \
    stage27_postsolve_diag.dat \
    stage35AD_signature.dat
do
    if [ -f "$f" ]; then
        files+=("$f")
    fi
done

tar -czf P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz "${files[@]}"

# 압축파일 크기와 내부 목록 확인
ls -lh P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz
tar -tzf P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz | head -30

새 압축파일에서 CSV와 JSON 파일명이 실제로 출력되는지 확인한 후 P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz를 업로드해 주세요.

그러면 다음 세 가지를 우선 판정하겠습니다.

실제 cage GLL 노드에서 prescribed Lamb velocity가 유지되는가?

Pressure correction이 cage velocity를 변경하며, 최종적으로 복구되는가?

입자 내부 numerical velocity가 존재하더라도 외부 SEM–Lamb coupling은 정상인가?

현재 문제는 NekPhysalis 계산 실패가 아니라, 전달된 압축파일에 결과가 포함되지 않은 것입니다. CFD를 다시 실행할 필요는 아직 없습니다.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.


P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz
File






P6 64-core diagnostic 결과 분석
이번에는 압축파일이 정상적으로 전달됐습니다. P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz에 13개 데이터 파일이 있으며, 40,000 timestep까지의 진단 결과를 확인했습니다.

1. 핵심 발견: Pressure correction이 실제 cage velocity를 변경합니다
이번 diagnostic에서 가장 중요한 사실이 확인됐습니다.

NekPhysalis는 velocity cage에 Lamb velocity를 정확히 적용합니다. 하지만 이후 pressure correction이 해당 GLL 노드의 속도를 변경하며, 그 변화는 초기에는 상당히 크고 계산이 진행되면서 매우 작아집니다.

P6, Uout-S1 velocity cage 30개 element-local GLL 노드, 
U
∞
=
1
U 
∞
​
 =1.

Step

Pressure correction 직전 BC error

직후 BC error (RMS)

직후 최대 error

1

0

2.13025

3.54655

3

0

2.47751

5.27186

100

0

0.044799

0.068012

1,000

0

8.55
×
10
−
6
8.55×10 
−6
 

2.27
×
10
−
5
2.27×10 
−5
 

10,000

0

2.08
×
10
−
7
2.08×10 
−7
 

5.92
×
10
−
7
5.92×10 
−7
 

40,000

0

5.24
×
10
−
8
5.24×10 
−8
 

1.70
×
10
−
7
1.70×10 
−7
 

이는 단순히 SEM field를 입자 표면에 보간해서 발견한 차이가 아닙니다.

실제 solver가 선택한 cage 노드에서, 같은 timestep의 pressure correction 전후 속도를 직접 비교해 확인한 결과입니다.

따라서 다음과 같이 판단할 수 있습니다.

BC 적용: 정확하게 이루어집니다.

Pressure correction: Cage velocity를 실제로 변경합니다.

초기 과도구간: 변경량이 매우 큽니다.

최종 계산 상태 
t
=
0.8
t=0.8: 변경량이 
10
−
8
10 
−8
  수준으로 매우 작아집니다.

즉, 최종 cage matching은 정확하지만, 전체 시간적분 과정에서 cage 조건이 항상 정확하게 보존되는 것은 아닙니다.

2. 실제 cage-node map도 확인했습니다
이전 후처리에서는 실제 cage 노드를 정확히 재구성하지 못했습니다. 이번에는 solver 내부에서 직접 출력한 마스크를 사용하므로 그 문제가 해결됐습니다.

분류

Element-local GLL 기록 수

서로 다른 좌표 수

s
/
a
s/a 범위

Particle 내부 velocity 노드

60

54

0–0.97047

Velocity cage (Uout-S1)

30

17

1.00000–1.06739

Pressure cage (Pin-S1)

10

10

0.82732–0.98753

중복된 GLL 좌표는 인접 element에서 각각 기록된 것입니다.

여기서 중요한 발견은 **실제 velocity cage의 바깥쪽 반경이 
1.06739
a
1.06739a**라는 점입니다.

따라서 우리가 Stage38에서 비교한 
s
/
a
=
1.14
s/a=1.14는 velocity cage 자체가 아니라 그 바깥의 extraction 위치입니다.

이 두 위치에서 SEM–Lamb의 일치도를 동일한 기준으로 해석하면 안 됩니다.

3. Particle 내부 velocity는 어떻게 되었는가?
이번 진단에서는 실제 내부 구속 GLL 노드 60개를 직접 관찰했습니다.

Step 40,000 · 내부 RMS velocity

6.53×10⁻⁹
U
∞
U 
∞
​
  기준
Step 40,000 · 내부 최대 velocity

3.29×10⁻⁸
U
∞
U 
∞
​
  기준
고정 입자의 내부 구속 노드에서는 최종 속도가 거의 0입니다.

다만 이전 32-MPI U20 field 후처리에서는 P6 내부 속도 RMS가 약 0.00859로 계산됐습니다. 이 두 값을 직접 비교하기 전에 샘플링한 노드 집합, 저장 시점, 계산 실행본 및 마스크 정의를 대조해야 합니다.

즉, 이번 결과는 구속된 내부 GLL 자유도가 거의 0이라는 증거이지, 고체 내부의 모든 보간 위치에서 SEM 다항식이 0이라는 증거는 아닙니다.

4. Pressure cage 검증도 완료됐습니다
Step 40,000의 실제 pressure cage 10개 노드에서 얻은 결과입니다.

단계

Raw pressure RMS

Gauge-free RMS

PRE_PLAN3_P

0.067089

1.62
×
10
−
9
1.62×10 
−9
 

POST_PLAN3_P

0.067089

1.58
×
10
−
17
1.58×10 
−17
 

POST_COEFF_P

0.067089

4.30
×
10
−
9
4.30×10 
−9
 

별도 stage27_postsolve_diag.dat에도 최종 gauge-free residual 
1.36
×
10
−
8
1.36×10 
−8
 이 기록돼 있습니다. 두 진단은 정규화 방식이 달라 수치가 정확히 같을 필요는 없습니다.

따라서 이전에 관찰한 큰 raw pressure residual은 실제 압력 분포의 큰 불일치를 의미하지 않습니다. 상수 압력 기준값을 제거하면 pressure cage에서 두 해가 매우 잘 일치합니다.

5. Cage 외부에서 SEM–Lamb mismatch
Step 40,000에서 확인한 결과입니다.

반경

SEM–Lamb velocity RMS difference

s
/
a
=
1.05
s/a=1.05

1.22%

s
/
a
=
1.10
s/a=1.10

2.18%

s
/
a
=
1.14
s/a=1.14

2.44%

s
/
a
=
1.20
s/a=1.20

3.95%

s
/
a
=
1.30
s/a=1.30

14.28%

s
/
a
=
1.50
s/a=1.50

74.93%

이것은 velocity cage 노드가 아닌 위치에서의 차이입니다.

특히 
s
/
a
=
1.50
s/a=1.50처럼 입자에서 멀어진 위치에서는 국소 Lamb expansion과 SEM field가 반드시 일치해야 하는 것은 아닙니다. 따라서 74.93%를 boundary-condition failure나 leakage error로 해석하면 안 됩니다.

다만 실제 cage 바로 바깥에서의 연결이 얼마나 부드러운지는 별도의 near-cage accuracy 문제로 남습니다.

6. 이번 결과로 수정해야 하는 이전 판단
앞서 우리는 최종 velocity cage residual이 
10
−
8
10 
−8
  수준이라는 이유로, coupling이 매우 정확하다고 판단했습니다.

이번 solver-level 기록을 보면 이를 더 정확하게 표현해야 합니다.

최종적으로는 매우 정확하지만, 초기 과도구간에서는 pressure correction 후 cage residual이 상당히 큽니다.

특히 step 3에서 최대 약 
5.27
U
∞
5.27U 
∞
​
 의 cage velocity discrepancy가 기록됐습니다.

이것이 장기적으로 계산에 어떤 영향을 미치는지, 또는 초기 상태에서 나타나는 일시적인 수치적 과도응답인지 현재 자료만으로 확정할 수는 없습니다.

하지만 모든 timestep에서 cage BC가 정확히 보존된다는 주장은 이번 결과와 맞지 않습니다.

또한 Q6diag_validation.json에는 예상 64개 MPI rank 중 8개의 진단 출력 파일만 기록돼 있습니다. 실제 cage 및 near-particle 관측 노드는 rank 0에 집중되어 있어, 이것만으로 64-core 실행이 실패했다고 볼 수는 없습니다. 다만 전체 MPI 실행 확인은 별도의 SLURM 로그가 필요합니다.

7. 그렇다면 NekPhysalis에 fluid leakage가 있는가?
현재까지는 다음과 같이 판단합니다.

질문

판단

Lamb 표면에서 no-slip이 만족되는가?

해석적으로 만족

실제 velocity cage에 Lamb BC가 적용되는가?

확인됨

Pressure correction이 cage velocity를 변경하는가?

확인됨

최종 정상상태 근처에서도 그 변화가 큰가?

아니요, 약 
10
−
8
10 
−8
 

내부 구속 GLL 속도가 최종적으로 0에 가까운가?

확인됨

물리적인 입자 표면을 통해 실제 fluid leakage가 발생하는가?

아직 직접 입증되지 않음

내부 numerical velocity가 외부 유동을 오염시키는가?

아직 인과관계 미확인

다음 단계에 대한 제 추천
현재로서는 P6을 또 다시 돌리지 않겠습니다.

우선 이번 64-MPI diagnostic과 기존 32-MPI P6 계산의 최종 velocity, drag, Lamb coefficients를 대조해 진단용 코드가 원래 물리해를 바꾸지 않았는지 확인하는 것이 좋겠습니다.

그리고 초기 pressure correction의 큰 변화가 궁금하다면 현재 이미 확보된 step 1, 2, 3, 10, 100의 노드별 데이터를 이용해 어떤 위치에서 큰 변화가 발생하는지 분석할 수 있습니다. 이 작업에는 추가 CFD 실행이 필요 없습니다.

최종 판단: 이번 진단은 Physalis의 cage BC가 실제로 적용된다는 점과, pressure correction이 그 조건을 변경한다는 점을 동시에 보여줍니다. 최종적으로는 residual이 매우 작지만, 초기 과도구간의 큰 차이는 확인된 수치적 현상입니다. 이를 실제 particle-surface leakage와 동일시하지 않는 것이 중요합니다.

Docs: Nek5000 User Routines — solver arrays와 diagnostic access 

Nek5000 documentation

Source: NekPhysalis induct.f — pressure solve, pressure cage enforcement, velocity correction 

GitHub
 · NekPhysalis bdry.f — cage Dirichlet injection 

GitHub

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.

그래서 결과가 뭐라는거지 ? 다시 정리하고 더 데이터가 필요한건가? 후처리 또 해야할 값들이 있는건가
결론부터 말씀드리면, 지금 P6 diagnostic run은 충분히 의미 있는 결과를 얻었습니다. 지금 당장 CFD를 다시 돌릴 필요는 없습니다.

다만 **Physalis coupling이 정확한가?**라는 질문과 **실제 fluid leakage가 전혀 없는가?**라는 질문은 구분해야 합니다.

1. 이번 P6 진단의 최종 결과
업로드하신 P6_Q6_DIAGNOSTIC_REVIEW_v2.tar.gz를 다시 확인했습니다.

검증 항목

실제 결과

판단

Lamb surface no-slip

u
n
,
u
t
≈
0
u 
n
​
 ,u 
t
​
 ≈0

해석적으로 만족

Velocity cage BC 적용 직후

Residual = 0

정상 적용

Pressure correction 이후, step 40,000

RMS 
5.24
×
10
−
8
5.24×10 
−8
 

매우 정확한 matching

내부 구속 GLL velocity, step 40,000

RMS 
6.53
×
10
−
9
6.53×10 
−9
 

거의 0

Pressure cage gauge-free error, step 40,000

1.58
×
10
−
17
1.58×10 
−17
 , POST_PLAN3_P

매우 정확한 matching

Particle 내부 전체 SEM field

일부 nonzero 가능

물리적 leakage와 별개

실제 입자 표면을 통한 fluid leakage

직접적인 증거 없음

완전한 부재는 입증하지 못함

즉, 우리가 걱정했던 “NekPhysalis가 cage boundary condition을 제대로 적용하지 않는 것 아닌가?”라는 의심은 현재 최종상태 데이터에서 뒷받침되지 않습니다.

2. 그런데 한 가지 중요한 현상이 발견됐습니다
Velocity cage, pressure correction 이후 RMS error, 
U
∞
U 
∞
​
  기준

0
0.7
1.4
2.1
2.8
1
3
100
1000
10000
40000
1: Cage BC RMS error 2.1
3: Cage BC RMS error 2.5
100: Cage BC RMS error 0
1000: Cage BC RMS error 0
10000: Cage BC RMS error 0
40000: Cage BC RMS error 0
초기 구간과 정상상태 부근을 함께 비교한 측정값

초기에는 pressure correction이 cage 속도를 상당히 변경합니다.

Step 1: RMS 약 2.13

Step 3: RMS 약 2.48, 최대 5.27

Step 100: RMS 약 0.0448

Step 40,000: RMS 약 
5.24
×
10
−
8
5.24×10 
−8
 

따라서 모든 timestep에서 cage BC가 정확하게 유지된다고 주장할 수는 없습니다.

하지만 정상상태에 접근하면서 residual이 매우 작아지는 것도 확인했습니다.

이 초기 변화가 실제 외부 해에 어떤 영향을 미쳤는지는 아직 검증되지 않았습니다.

3. 추가로 후처리할 필요가 있는가?
저는 추가 CFD 실행 없이 다음 두 가지 분석만 마무리하길 추천합니다.

우선순위

추가 분석

기존 데이터로 가능한가?

1 — 필수

P6 diagnostic과 기존 P6 simulation의 최종 
C
D
C 
D
​
 , Lamb coefficients, velocity field 비교

가능, 기존 결과 파일 활용

2 — 권장

초기 pressure-correction residual과 cage velocity의 시간 이력 분석

가능, 이미 업로드한 CSV 활용

3 — 선택

외부 근접영역에서 BF–NP velocity 오차 및 SEM–Lamb mismatch를 함께 시각화

대부분 가능

첫 번째: Diagnostic run이 원래 물리해를 바꿨는가?
이것은 꼭 확인하는 것이 좋겠습니다.

우리는 원래 P6을 32 MPI로 실행했고, 새로운 diagnostic은 64 MPI로 실행했습니다.

두 계산의 물리 조건이 같다면 다음을 비교해야 합니다.

최종 drag coefficient 
C
D
C 
D
​
 

Lamb coefficients

최종 velocity field의 상대 
L
2
L 
2
​
  error

수렴 이력 및 pressure/cage residual

두 실행의 결과가 충분히 일치하면 진단 코드 추가와 MPI 설정 변경에도 원래 유동해가 재현되는지 확인할 수 있습니다.

현재 최종 cage residual은 기존 P6의 약 
5.11
×
10
−
8
5.11×10 
−8
 , 새 diagnostic의 약 
5.24
×
10
−
8
5.24×10 
−8
 로 비슷하지만, 이것만으로 전체 물리해가 같다고 증명되지는 않습니다.

두 번째: 초기 pressure correction을 더 분석해야 하나?
네. 다만 이미 저장된 데이터를 그래프로 정리하면 충분합니다.

특히 Step 1–100에서 큰 pressure correction이 발생한 정확한 cage-node 위치와 그 이후 감소하는 과정을 보면 됩니다.

이 분석은 다음 질문에 답합니다.

“Pressure correction으로 일시적으로 변경된 cage velocity가 시간이 지나면서 작아지고, 정상상태의 boundary-condition matching에 영향을 남기는가?”

시간별 residual의 감소는 확인할 수 있지만, 외부 해에 대한 인과적 영향까지 이 그래프 하나로 증명할 수는 없습니다.

4. 그럼 fluid leaking 검증은 끝난 것인가?
Physalis velocity coupling 검증은 상당 부분 완료됐습니다.

실제 cage node에서 Lamb velocity가 부과되고, 최종상태에서 수치적으로 매우 잘 일치합니다.

모든 시간에서의 경계조건 보존은 확인되지 않았습니다.

초기 pressure correction은 cage velocity를 크게 변경했습니다.

물리적인 leakage가 전혀 없다는 주장은 별개입니다.

Lamb은 표면 no-slip을 해석적으로 만족하지만, interior SEM velocity나 surface SEM trace만으로 외부 유동의 오염 여부까지 판정할 수는 없습니다.

현재 가장 정확한 연구 결론은 다음과 같습니다.

The NekPhysalis implementation accurately imposes the prescribed Lamb velocities at the velocity-cage nodes in the converged P6 simulation, with an RMS mismatch of approximately 
5.2
×
10
−
8
U
∞
5.2×10 
−8
 U 
∞
​
 . Although substantial pressure-correction-induced deviations occur during the initial transient, these decrease markedly as the solution approaches its final state. The nonzero background SEM velocity inside the particle does not, by itself, establish physical fluid leakage.

5. 제 최종 추천
현재 단계에서는 P6을 다시 돌리지 마세요. 그리고 P3–P12를 diagnostic mode로 재실행할 필요도 아직 없습니다.

다음 두 작업으로 Q6을 정리하는 것이 좋겠습니다.

기존 P6 vs diagnostic P6 비교: CFD 결과의 재현성 확인.

Cage pressure-correction transient 분석: 초기의 큰 변화와 최종 수렴을 정량적으로 문서화.

이후 Q6에서는 analytical no-slip satisfaction, numerical cage enforcement, background interior velocity를 구분해 제시하면 됩니다.

참고로 진단 결과에 MPI rank 파일 8개만 기록된 점은 실제 cage 주변 노드가 일부 rank에 집중되어 있기 때문일 수 있습니다. 64 MPI 실행 자체는 SLURM 로그로 별도 확인하는 것이 좋습니다.

Docs: Nek5000 User Routines

Source: NekPhysalis — pressure correction and velocity update · NekPhysalis — cage Dirichlet injection.

If this was helpful, please consider rating this GPT. For improvement suggestions, feel free to contact the GPT owner.
````

### `Pasted text(20261130-202250).txt`

````text
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33A_q119_transfer4_v1/S33A_01_P15_Q119/.nek_stage33a_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_01_P9_BASE/.nek_stage28_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S28_00_P6_BASE/.nek_stage28_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35A_LocalCartesian_P12_Q1185_cpu32_v2/S35A_P12_LOCALCART_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_01_R07110/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33G_Ucage_pairprobe2_v1/S33G_00_R07105/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_02_GR/.nek_stage33b_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_00_GG/.nek_stage33b_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_03_RR/.nek_stage33b_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33B_cage_factorial4_v1/S33B_01_RG/.nek_stage33b_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/S35E_00_P06_LOCAL_Q1060/.nek_success_v4/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/S35E_06_P24_LOCAL_Q1060/.nek_success_v4/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/SUCCESS_CORE/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/S35E_04_P18_LOCAL_Q1060/.nek_success_v4/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/S35E_01_P09_LOCAL_Q1060/.nek_success_v4/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35E_Pconv7_Q1060_dt2e6_restartBFready_v4/S35E_05_P21_LOCAL_Q1060/.nek_success_v4/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q118/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q122/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q115/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q122/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q120/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q118/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q125/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_B_Q125/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q120/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34C_cross10_v3/S34C_A_Q115/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_03_O105/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_02_O100/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_05_O120/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_04_O110/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_00_O085/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33E_Ucage_outeredge6_v1/S33E_01_O095/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34A_GG_Q120/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage34AB_baseline2_v3/S34B_GR_Q120/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AG_FullRestartRepairSmoke_Re100_CCMT8_v1/S35AG_Re100_U8P8_REF_CCMT8/.nek_stage35ag/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AG_FullRestartRepairSmoke_Re100_CCMT8_v1/ACTIVE_CORE_FIX/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AG_FullRestartRepairSmoke_Re100_CCMT8_v1/S35AG_Re100_U8P8_SRC_CCMT8/.nek_stage35ag/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AG_FullRestartRepairSmoke_Re100_CCMT8_v1/S35AG_Re100_U8P8_RST_CCMT8/.nek_stage35ag/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_00_C05_W035/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_01_C05_W070/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_03_C10_W070/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_02_C10_W035/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_05_C15_W070/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33D_Ucage_factorial6_v1/S33D_04_C15_W035/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_00_P12_BASE/.nek_stage31_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_00_R0670/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33F_Ucage_gap2_cpu32_v3/S33F_01_R0680/.nek_stage33d_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_03_P15_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_01_P09_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_05_P21_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_06_P24_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_00_P06_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_02_P12_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35B_GlobalCartesian_Pconv7_Q1185_cpu32_v1/S35B_04_P18_GLOBAL_Q1185/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AF_AxisymFullPressure_UcagePhaseDiag_Re100_CCMT8_v1/S35AF_Re100_U8P8_SRC_CCMT8/.nek_stage35af/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AF_AxisymFullPressure_UcagePhaseDiag_Re100_CCMT8_v1/S35AF_Re100_U8P8_RST_PFIX_CCMT8/.nek_stage35af/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AF_AxisymFullPressure_UcagePhaseDiag_Re100_CCMT8_v1/ACTIVE_CORE_PFIX/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AF_AxisymFullPressure_UcagePhaseDiag_Re100_CCMT8_v1/ACTIVE_CORE_BASE/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AF_AxisymFullPressure_UcagePhaseDiag_Re100_CCMT8_v1/S35AF_Re100_U8P8_RST_BASE_CCMT8/.nek_stage35af/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_02_P15_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_00_G0/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_04_RR/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_02_RG/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_03_GR/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage33C_pressure_repair5_v1/S33C_01_GG/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_00_Q1055/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_01_Q1064/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_Re100_stage35C_LocalCartesian_Qsweep3_P12_cpu32_v2/S35C_02_Q1075/.nek_stage33c_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AE_RestartLayerAudit_Re100_CCMT8_v1/ACTIVE_CORE/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AE_RestartLayerAudit_Re100_CCMT8_v1/S35AE_Re100_U8P8_RST_CCMT8/.nek_stage35ae/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/NekPhysalis_stage35AE_RestartLayerAudit_Re100_CCMT8_v1/S35AE_Re100_U8P8_SRC_CCMT8/.nek_stage35ae/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_002418/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_03_P18_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_005024/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003056/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_172112/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_003606/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001150/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_171433/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_001904/induct.f
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/freeeeeeeeeeeeze/S31_04_P21_BASE/.nek_stage31hp_src/core/backup_physalis_20260905_002418/induct.f
===== 5. BF P24 CASES =====
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re1000_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re10_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re1_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re25_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re500_P_24
/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re50_P_24
(plot) [jungyun.kim@login8 NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED]$
````

### `Pasted text(20261201-031456).txt`

````text
[jungyun.kim@login10 2d-pnpn2-stage1-Temporal_constraint_preservation]$ cd F_COUPLING_FULL_RUNS

for c in F00* F06* F07* F08* F09*; do
    echo "========================================"
    echo "$c"
    echo "========================================"
    head -n 3 "$c/es_surface_history.dat"
    tail -n 6 "$c/es_surface_history.dat"
done
========================================
F00_S1_Q160
========================================
BEFORE         1    2.000000000000000E-05   2.485849573160980E-03   1.368593695000404E-02   5.885376629098372E-03   2.424005277382323E-02  -3.153225200798444E-06   2.587236227598569E-05   3.307033489696516E-04   2.487378370734064E-01   0.000000000000000E+00   0.000000000000000E+00
AFTER         1    2.000000000000000E-05   2.761395783753904E-01   3.436539647316303E-01   6.334727652493042E-01   1.070595906899446E+00   1.539123512457905E-01   2.587236227598569E-05   3.307033489696516E-04   2.671971396578886E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL         1    2.000000000000000E-05   2.761395783753904E-01   3.436539647316303E-01   6.334727652493042E-01   1.070595906899446E+00   1.539123512457905E-01   4.238710668344028E-03   5.339279853525485E-02   2.671971396578886E+00   0.000000000000000E+00   0.000000000000000E+00
BEFORE      9247    1.849399999999937E-01   3.473381667533222E-03   8.430743064468113E-02   9.077815491547868E-03   1.700410268211573E-01  -8.500352895222257E-05   1.087379224513280E-02   1.355038314439718E-01   8.176417686079946E-01   0.000000000000000E+00   1.165243940681404E-17
AFTER      9247    1.849399999999937E-01   3.473380646460184E-03   8.430742836486192E-02   9.077816450328999E-03   1.700410142481293E-01  -8.500458241844277E-05   1.087379224513280E-02   1.355038314439718E-01   8.176418342445397E-01   0.000000000000000E+00   1.165243940681404E-17
FINAL      9247    1.849399999999937E-01   3.473380646460184E-03   8.430742836486192E-02   9.077816450328999E-03   1.700410142481293E-01  -8.500458241844277E-05   1.087385588061157E-02   1.355046252454503E-01   8.176418342445397E-01   0.000000000000000E+00   1.165243940681404E-17
BEFORE      9248    1.849599999999937E-01   3.473403940509800E-03   8.430796259087422E-02   9.077873264342666E-03   1.700420639342531E-01  -8.500958565050083E-05   1.087385588061157E-02   1.355046252454503E-01   8.176454912772375E-01   0.000000000000000E+00   7.768292937876024E-18
AFTER      9248    1.849599999999937E-01   3.473403069979654E-03   8.430796159483993E-02   9.077872543544585E-03   1.700420603539667E-01  -8.501029594466045E-05   1.087385588061157E-02   1.355046252454503E-01   8.176454896135801E-01   0.000000000000000E+00   7.768292937876024E-18
FINAL      9248    1.849599999999937E-01   3.473403069979654E-03   8.430796159483993E-02   9.077872543544585E-03   1.700420603539667E-01  -8.501029594466045E-05   1.087391860973768E-02   1.355054091935945E-01   8.176454896135801E-01   0.000000000000000E+00   7.768292937876024E-18
========================================
F06_MOMENTUM_RELAX
========================================
BEFORE         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   5.456072906290666E-21   5.886960794809088E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   5.456072906290666E-21   5.886960794809088E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   1.116181013201550E-18   1.106206962450396E-17   6.929929287294244E-02   0.000000000000000E+00   0.000000000000000E+00
FINAL     32384    6.476800000003662E-01   2.011089748363003E-17   1.793126423160747E-16   6.159777574493380E-17   7.540934835395489E-16   1.937362655728319E-18   2.380284319812327E-17   1.825279282818216E-16   1.045773556640484E-08   0.000000000000000E+00   0.000000000000000E+00
BEFORE     32385    6.477000000003662E-01   2.380284319812327E-17   1.825279282818216E-16   1.157883474485929E-16   7.475942849194708E-16   2.094981867553219E-18   2.380284319812327E-17   1.825279282818216E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     32385    6.477000000003662E-01   2.380284319812327E-17   1.825279282818216E-16   1.157883474485929E-16   7.475942849194708E-16   2.094981867553219E-18   2.380284319812327E-17   1.825279282818216E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     32385    6.477000000003662E-01   2.380284319812327E-17   1.825279282818216E-16   1.157883474485929E-16   7.475942849194708E-16   2.094981867553219E-18   2.244428523501376E-17   1.853245106959913E-16   1.378804026508362E-08   0.000000000000000E+00   0.000000000000000E+00
BEFORE     32386    6.477200000003662E-01   2.244428523501376E-17   1.853245106959913E-16   1.189000648612372E-16   7.544306005594893E-16  -4.146371833871400E-19   2.244428523501376E-17   1.853245106959913E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     32386    6.477200000003662E-01   2.244428523501376E-17   1.853245106959913E-16   1.189000648612372E-16   7.544306005594893E-16  -4.146371833871400E-19   2.244428523501376E-17   1.853245106959913E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
========================================
F07_MOMENTUM_RAMP
========================================
BEFORE         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   5.456072906290666E-21   5.886960794809088E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   5.456072906290666E-21   5.886960794809088E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL         1    2.000000000000000E-05   5.456072906290666E-21   5.886960794809088E-20   2.336853104090225E-20   2.494186504011937E-19  -3.091016400084973E-22   1.257773567345321E-18   1.130231529029355E-17   6.942403160011378E-02   0.000000000000000E+00   0.000000000000000E+00
FINAL     21252    4.250400000001435E-01   1.930720539520332E-17   1.822735493369255E-16   7.816145064723818E-17   7.530004712647528E-16  -2.732420712683022E-18   2.157023305971620E-17   1.853047075628136E-16   4.004872817819916E-07   0.000000000000000E+00   0.000000000000000E+00
BEFORE     21253    4.250600000001435E-01   2.157023305971620E-17   1.853047075628136E-16   1.122832986993265E-16   7.517799986539238E-16   1.857022390240090E-18   2.157023305971620E-17   1.853047075628136E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     21253    4.250600000001435E-01   2.157023305971620E-17   1.853047075628136E-16   1.122832986993265E-16   7.517799986539238E-16   1.857022390240090E-18   2.157023305971620E-17   1.853047075628136E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     21253    4.250600000001435E-01   2.157023305971620E-17   1.853047075628136E-16   1.122832986993265E-16   7.517799986539238E-16   1.857022390240090E-18   2.046431253468024E-17   1.839535601358837E-16   1.333665162750464E-07   0.000000000000000E+00   0.000000000000000E+00
BEFORE     21254    4.250800000001436E-01   2.046431253468024E-17   1.839535601358837E-16   1.418963974298840E-16   7.528687008931054E-16   1.519560815073103E-18   2.046431253468024E-17   1.839535601358837E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     21254    4.250800000001436E-01   2.046431253468024E-17   1.839535601358837E-16   1.418963974298840E-16   7.528687008931054E-16   1.519560815073103E-18   2.046431253468024E-17   1.839535601358837E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
========================================
F08_POLY_RELAX
========================================
BEFORE         1    2.000000000000000E-05   8.205957742357539E-21   8.059229162837125E-20   2.905607778653088E-20   3.423401321271682E-19   3.748899277169148E-22   8.205957742357539E-21   8.059229162837125E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER         1    2.000000000000000E-05   8.205957742357539E-21   8.059229162837125E-20   2.905607778653088E-20   3.423401321271682E-19   3.748899277169148E-22   8.205957742357539E-21   8.059229162837125E-20   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL         1    2.000000000000000E-05   8.205957742357539E-21   8.059229162837125E-20   2.905607778653088E-20   3.423401321271682E-19   3.748899277169148E-22   1.977629337163095E-18   1.601267246191079E-17   9.929123291529716E-02   0.000000000000000E+00   0.000000000000000E+00
BEFORE     17760    3.552000000000737E-01   2.753281379320312E-17   2.568198038252787E-16   1.195199905812781E-16   1.056383880555873E-15   6.892166958009557E-19   2.753281379320312E-17   2.568198038252787E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     17760    3.552000000000737E-01   2.753281379320312E-17   2.568198038252787E-16   1.195199905812781E-16   1.056383880555873E-15   6.892166958009557E-19   2.753281379320312E-17   2.568198038252787E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     17760    3.552000000000737E-01   2.753281379320312E-17   2.568198038252787E-16   1.195199905812781E-16   1.056383880555873E-15   6.892166958009557E-19   2.583863189038087E-17   2.514623549386416E-16   1.621565576481743E-06   0.000000000000000E+00   0.000000000000000E+00
BEFORE     17761    3.552200000000737E-01   2.583863189038087E-17   2.514623549386416E-16   1.223621726099319E-16   1.056297605988688E-15  -2.850044022459926E-19   2.583863189038087E-17   2.514623549386416E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     17761    3.552200000000737E-01   2.583863189038087E-17   2.514623549386416E-16   1.223621726099319E-16   1.056297605988688E-15  -2.850044022459926E-19   2.583863189038087E-17   2.514623549386416E-16   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     17761    3.552200000000737E-01   2.583863189038087E-17   2.514623549386416E-16   1.223621726099319E-16   1.056297605988688E-15  -2.850044022459926E-19   2.741556118517062E-17   2.515920019488978E-16   1.666845872660971E-06   0.000000000000000E+00   0.000000000000000E+00
========================================
F09_LAMB_RELAX
========================================
BEFORE         1    2.000000000000000E-05   3.526547020178010E-07   1.972323273152489E-05   8.218615604075256E-07   2.929354619972450E-05  -1.515838522424114E-20   3.526547020178010E-07   1.972323273152489E-05   0.000000000000000E+00   0.000000000000000E+00   2.315131705366380E-25
AFTER         1    2.000000000000000E-05   3.526547020178010E-07   1.972323273152489E-05   8.218615604075256E-07   2.929354619972450E-05  -1.515838522424114E-20   3.526547020178010E-07   1.972323273152489E-05   0.000000000000000E+00   0.000000000000000E+00   2.315131705366380E-25
FINAL         1    2.000000000000000E-05   3.526547020178010E-07   1.972323273152489E-05   8.218615604075256E-07   2.929354619972450E-05  -1.515838522424114E-20   1.115012021124582E-04   4.912044495607519E-03   2.853672014458421E-02   0.000000000000000E+00   2.315131705366380E-25
BEFORE     29113    5.822600000003008E-01   1.853816773414278E-03   8.303436215944902E-02   5.257224220685655E-03   1.705911515638263E-01  -1.405106035911315E-04   1.853816773414278E-03   8.303436215944902E-02   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     29113    5.822600000003008E-01   1.853816773414278E-03   8.303436215944902E-02   5.257224220685655E-03   1.705911515638263E-01  -1.405106035911315E-04   1.853816773414278E-03   8.303436215944902E-02   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     29113    5.822600000003008E-01   1.853816773414278E-03   8.303436215944902E-02   5.257224220685655E-03   1.705911515638263E-01  -1.405106035911315E-04   1.853816774140419E-03   8.303436262781942E-02   4.569205895588180E-09   0.000000000000000E+00   0.000000000000000E+00
BEFORE     29114    5.822800000003008E-01   1.853816774140419E-03   8.303436262781942E-02   5.257224259987078E-03   1.705911525362669E-01  -1.405106036634661E-04   1.853816774140419E-03   8.303436262781942E-02   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
AFTER     29114    5.822800000003008E-01   1.853816774140419E-03   8.303436262781942E-02   5.257224259987078E-03   1.705911525362669E-01  -1.405106036634661E-04   1.853816774140419E-03   8.303436262781942E-02   0.000000000000000E+00   0.000000000000000E+00   0.000000000000000E+00
FINAL     29114    5.822800000003008E-01   1.853816774140419E-03   8.303436262781942E-02   5.257224259987078E-03   1.705911525362669E-01  -1.405106036634661E-04   1.853816779777832E-03   8.303436239078126E-02   4.834865063862992E-09   0.000000000000000E+00   0.000000000000000E+00
[jungyun.kim@login10 F_COUPLING_FULL_RUNS]$ for c in F00* F06* F07* F08* F09*; do
    echo "========================================"
    echo "$c"
    echo "========================================"
    tail -n 9 "$c/f_coeff_history.dat"
done
========================================
F00_S1_Q160
========================================
      9298      9299         1    1.859599999999933E-01   1.000000000000000E-02  -3.021132101133282E+02   4.833421017409574E+02  -3.018529487895765E+02   4.830137236176693E+02
      9298      9299         2    1.859599999999933E-01   1.000000000000000E-02   1.888447076730071E+02  -6.740169078081159E+01   1.887053427451682E+02  -6.735823255046100E+01
      9298      9299         3    1.859599999999933E-01   1.000000000000000E-02  -2.459377751326514E+01   3.162366548930069E+00  -2.458857361466863E+01   3.161804404867754E+00
      9299      9300         1    1.859799999999933E-01   1.000000000000000E-02  -3.021107403104609E+02   4.833408808307600E+02  -3.018555267047854E+02   4.830169951898002E+02
      9299      9300         2    1.859799999999933E-01   1.000000000000000E-02   1.888464518040322E+02  -6.740223994599882E+01   1.887067538357568E+02  -6.735867262441637E+01
      9299      9300         3    1.859799999999933E-01   1.000000000000000E-02  -2.460222027879855E+01   3.164142890899297E+00  -2.458871008130993E+01   3.161827789728069E+00
      9300      9301         1    1.859999999999933E-01   1.000000000000000E-02  -3.021224378361209E+02   4.833521815156286E+02  -3.018581958160987E+02   4.830203470530585E+02
      9300      9301         2    1.859999999999933E-01   1.000000000000000E-02   1.888422227973062E+02  -6.740085148519036E+01   1.887081085253723E+02  -6.735909441302411E+01
      9300      9301         3    1.859999999999933E-01   1.000000000000000E-02  -2.459445827058644E+01   3.162499842160202E+00  -2.458876756320269E+01   3.161834510252391E+00
========================================
F06_MOMENTUM_RELAX
========================================
     32500     32501         1    6.500000000003685E-01   1.000000000000000E-03  -2.706869917207222E+02   4.638414931886734E+02  -2.706921657894097E+02   4.638459243095626E+02
     32500     32501         2    6.500000000003685E-01   1.000000000000000E-03   2.037419137500074E+02  -7.251123367748482E+01   2.037414073569122E+02  -7.251107833077376E+01
     32500     32501         3    6.500000000003685E-01   1.000000000000000E-03  -3.783581821029098E+01   5.730763054933233E+00  -3.783694137840084E+01   5.730999644811074E+00
     32501     32502         1    6.500200000003685E-01   1.000000000000000E-03  -2.707008355480834E+02   4.638537290277414E+02  -2.706921744591684E+02   4.638459321142807E+02
     32501     32502         2    6.500200000003685E-01   1.000000000000000E-03   2.037394375770441E+02  -7.251043041999752E+01   2.037414053871323E+02  -7.251107768286298E+01
     32501     32502         3    6.500200000003685E-01   1.000000000000000E-03  -3.783760630835023E+01   5.731140346459917E+00  -3.783694204333079E+01   5.730999785512723E+00
     32502     32503         1    6.500400000003685E-01   1.000000000000000E-03  -2.706818716289349E+02   4.638369680941470E+02  -2.706921641563382E+02   4.638459231502606E+02
     32502     32503         2    6.500400000003685E-01   1.000000000000000E-03   2.037442777088596E+02  -7.251200040304539E+01   2.037414082594541E+02  -7.251107860558317E+01
     32502     32503         3    6.500400000003685E-01   1.000000000000000E-03  -3.783676707370464E+01   5.730963278208872E+00  -3.783694186836117E+01   5.730999749005419E+00
========================================
F07_MOMENTUM_RAMP
========================================
     21349     21350         1    4.269800000001455E-01   1.000000000000000E-02  -2.706841361067908E+02   4.638291134847059E+02  -2.706622594539705E+02   4.638093004121452E+02
     21349     21350         2    4.269800000001455E-01   1.000000000000000E-02   2.037296673198303E+02  -7.250807076550915E+01   2.037288089180327E+02  -7.250784375141160E+01
     21349     21350         3    4.269800000001455E-01   1.000000000000000E-02  -3.784252632682232E+01   5.732102683289986E+00  -3.783918565283676E+01   5.731391311368336E+00
     21350     21351         1    4.270000000001455E-01   1.000000000000000E-02  -2.706552493019971E+02   4.638035887704725E+02  -2.706621893524508E+02   4.638092432957285E+02
     21350     21351         2    4.270000000001455E-01   1.000000000000000E-02   2.037259650487891E+02  -7.250686926168400E+01   2.037287804793403E+02  -7.250783400651433E+01
     21350     21351         3    4.270000000001455E-01   1.000000000000000E-02  -3.783386957508212E+01   5.730276023203336E+00  -3.783913249205921E+01   5.731380158486687E+00
     21351     21352         1    4.270200000001455E-01   1.000000000000000E-02  -2.706599641452086E+02   4.638077590314336E+02  -2.706621671003783E+02   4.638092284530855E+02
     21351     21352         2    4.270200000001455E-01   1.000000000000000E-02   2.037327065845636E+02  -7.250905545377684E+01   2.037288197403925E+02  -7.250784622098696E+01
     21351     21352         3    4.270200000001455E-01   1.000000000000000E-02  -3.784585264977024E+01   5.732804696504520E+00  -3.783919969363632E+01   5.731394403866865E+00
========================================
F08_POLY_RELAX
========================================
     17846     17847         1    3.569200000000754E-01   1.000000000000000E-03  -2.701148515958586E+02   4.597808229944123E+02  -2.697125329871842E+02   4.592056072634538E+02
     17846     17847         2    3.569200000000754E-01   1.000000000000000E-03   1.795310497466640E+02  -6.494096048921645E+01   1.792856880336302E+02  -6.486472468189245E+01
     17846     17847         3    3.569200000000754E-01   1.000000000000000E-03  -4.643418014401814E+01   7.395535790293581E+00  -4.639619872120152E+01   7.389542824694875E+00
     17847     17848         1    3.569400000000754E-01   1.000000000000000E-03  -2.701296170224724E+02   4.597940214160508E+02  -2.697129500712195E+02   4.592061956776064E+02
     17847     17848         2    3.569400000000754E-01   1.000000000000000E-03   1.795434823447241E+02  -6.494498356241634E+01   1.792859458279412E+02  -6.486480494077297E+01
     17847     17848         3    3.569400000000754E-01   1.000000000000000E-03  -4.643203539757150E+01   7.395081280963109E+00  -4.639623455787789E+01   7.389548363151142E+00
     17848     17849         1    3.569600000000754E-01   1.000000000000000E-03  -2.701140955770080E+02   4.597804513315514E+02  -2.697133512167253E+02   4.592067699332603E+02
     17848     17849         2    3.569600000000754E-01   1.000000000000000E-03   1.795417283892780E+02  -6.494440542584628E+01   1.792862016105026E+02  -6.486488454125805E+01
     17848     17849         3    3.569600000000754E-01   1.000000000000000E-03  -4.642925695109546E+01   7.394492899553211E+00  -4.639626758027111E+01   7.389553307687544E+00
========================================
F09_LAMB_RELAX
========================================
     29223     29224         1    5.844600000003030E-01   1.000000000000000E-03  -3.003644051683600E+02   4.890032946232373E+02  -3.003570865941580E+02   4.889963558550942E+02
     29223     29224         2    5.844600000003030E-01   1.000000000000000E-03   1.942374117739384E+02  -6.830170776731507E+01   1.942406613691071E+02  -6.830280426521823E+01
     29223     29224         3    5.844600000003030E-01   1.000000000000000E-03  -1.606394533905876E+01   1.375786559804679E+00  -1.606222915376807E+01   1.375418943753048E+00
     29224     29225         1    5.844800000003030E-01   1.000000000000000E-03  -3.003556203681717E+02   4.889955310577209E+02  -3.003570851279320E+02   4.889963550302969E+02
     29224     29225         2    5.844800000003030E-01   1.000000000000000E-03   1.942437962594056E+02  -6.830377858220548E+01   1.942406645039974E+02  -6.830280523953522E+01
     29224     29225         3    5.844800000003030E-01   1.000000000000000E-03  -1.605964346337247E+01   1.374878798539362E+00  -1.606222656807767E+01   1.375418403607834E+00
     29225     29226         1    5.845000000003030E-01   1.000000000000000E-03  -3.003649456183527E+02   4.890037737025737E+02  -3.003570929884224E+02   4.889963624489691E+02
     29225     29226         2    5.845000000003030E-01   1.000000000000000E-03   1.942379236391527E+02  -6.830187364086336E+01   1.942406617631326E+02  -6.830280430793654E+01
     29225     29226         3    5.845000000003030E-01   1.000000000000000E-03  -1.606301497381101E+01   1.375590180366278E+00  -1.606222735648340E+01   1.375418575384592E+00
[jungyun.kim@login10 F_COUPLING_FULL_RUNS]$
````

## 22. Suggested first message in the next chat

```text
첨부한 NekPhysalis_Research_Handover_2026-12-01.md를 끝까지 읽고, 기존 연구 맥락과 조건을 그대로 유지하라. 최신 단계는 Stage 2C-7C-R (hybrid pressure recovery)이다. 함께 올린 최신 결과 archive와 실제 source/log를 확인한 후 성공/실패 및 원인을 분석하고 다음 실행 가능한 Python/Fortran 코드와 명령어를 제시하라. 기존 A03/N13은 보존하고 stationary particle, uniform mesh, Original Lamb, no direct forcing을 유지하라. Diagnostic 및 1000-step 이하 short run은 --account=ccmt --qos=ccmt 및 8 MPI ranks, full run은 기존 16 ranks이다. --partition=ccmt는 사용하지 마라. 실제 pressure/projection/derivative 검증 통과 전에는 full CFD를 진행하지 마라. 수행한 검증과 아직 미수행인 것을 명확히 구분하라.
```

---
End of handover. Current checkpoint: waiting for actual Stage 2C-7C-R pressure recovery results. No additional CFD was run while compiling this document.
