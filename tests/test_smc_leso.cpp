#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "SMC_LESO/leso.h"
#include "SMC_LESO/smc.h"
#include "SMC_LESO/smc_leso.h"

namespace {

int g_failures = 0;

void ExpectNear(float actual, float expected, float tol, const char* expr,
                int line) {
  if (!std::isfinite(actual) || std::fabs(actual - expected) > tol) {
    std::fprintf(stderr, "FAIL line %d: %s -> actual=%.7g expected=%.7g (tol=%.3g)\n",
                 line, expr, static_cast<double>(actual),
                 static_cast<double>(expected), static_cast<double>(tol));
    ++g_failures;
  }
}

#define EXPECT_NEAR(a, e, t) ExpectNear((a), (e), (t), #a, __LINE__)

void StepExactZoh(float& theta, float& omega, float net_torque, float J,
                  float dt) {
  const float acc = net_torque / J;
  theta += dt * omega + 0.5f * dt * dt * acc;
  omega += dt * acc;
}

void TestLinearSmcWorkedExampleAndBoundaryLayer() {
  SmcParam p;
  p.c = 10.0f;
  p.k = 50.0f;
  p.epsilon = 4.0f;
  p.phi = 2.0f;
  p.J = 0.01f;
  p.u_max = 10.0f;
  p.error_eps = 0.0f;
  p.ftsmc_enable = false;

  SMC smc(p);
  const float u = smc.SMC_Tick(0.2f, -1.0f, 0.1f, 0.5f, 20.0f, 0.15f);
  EXPECT_NEAR(smc.error, 0.1f, 1e-6f);
  EXPECT_NEAR(smc.error_dot, -1.5f, 1e-6f);
  EXPECT_NEAR(smc.s, -0.5f, 1e-6f);
  EXPECT_NEAR(smc.tau_smc, 0.61f, 1e-5f);
  EXPECT_NEAR(u, 0.76f, 1e-5f);
  EXPECT_NEAR(smc.u, 0.76f, 1e-5f);
}

void TestLinearSmcSaturationAndClamp() {
  SmcParam p;
  p.c = 10.0f;
  p.k = 50.0f;
  p.epsilon = 4.0f;
  p.phi = 2.0f;
  p.J = 0.01f;
  p.u_max = 0.5f;
  p.ftsmc_enable = false;

  SMC smc(p);
  const float u = smc.SMC_Tick(0.5f, 1.0f, 0.0f);
  EXPECT_NEAR(smc.s, 6.0f, 1e-6f);
  EXPECT_NEAR(smc.tau_smc, -3.14f, 1e-5f);
  EXPECT_NEAR(u, -0.5f, 1e-6f);
  EXPECT_NEAR(smc.u, -0.5f, 1e-6f);
}

void TestZeroBoundaryLayerUsesSignFunction() {
  SmcParam p;
  p.c = 10.0f;
  p.k = 0.0f;
  p.epsilon = 5.0f;
  p.phi = 0.0f;
  p.J = 0.02f;
  p.u_max = 10.0f;
  p.ftsmc_enable = false;

  SMC smc(p);
  const float u_pos = smc.SMC_Tick(0.01f, 0.0f, 0.0f);
  EXPECT_NEAR(u_pos, -0.10f, 1e-6f);
  const float u_neg = smc.SMC_Tick(-0.01f, 0.0f, 0.0f);
  EXPECT_NEAR(u_neg, 0.10f, 1e-6f);
}

void TestFtsmcTerminalWorkedExampleAndScaleMatchedInnerLinear() {
  SmcParam p;
  p.c = 10.0f;
  p.k = 20.0f;
  p.epsilon = 0.0f;
  p.q = 1.0f;
  p.p = 2.0f;
  p.ftsmc_switch = 0.04f;
  p.phi = 1.0f;
  p.J = 0.01f;
  p.u_max = 10.0f;
  p.error_eps = 0.0f;
  p.ftsmc_enable = true;

  SMC smc(p);
  // Outer terminal branch: e = -0.25, e_dot = 2.0 -> s = -3.0, tau = 0.40 N*m
  const float u_term = smc.SMC_Tick(-0.25f, 2.0f, 0.0f);
  EXPECT_NEAR(smc.s, -3.0f, 1e-5f);
  EXPECT_NEAR(u_term, 0.40f, 1e-5f);

  // Inner linear branch: c_lin = 10 * 0.04^(-0.5) = 50 -> at e = 0.01, e_dot = 0 -> s = 0.50
  smc.SMC_Tick(0.01f, 0.0f, 0.0f);
  EXPECT_NEAR(smc.s, 0.50f, 1e-5f);
}

void TestFtsmcSurfaceC0ContinuousAcrossSwitchThreshold() {
  SmcParam p;
  p.c = 20.0f;
  p.k = 60.0f;
  p.epsilon = 2.0f;
  p.q = 21.0f;
  p.p = 27.0f;
  p.ftsmc_switch = 0.0174533f;  // ~1 deg in rad
  p.error_eps = 0.0f;
  p.ftsmc_enable = true;

  SMC smc(p);
  const float delta = 1e-5f;
  const float omega = 0.35f;

  smc.SMC_Tick(p.ftsmc_switch - delta, omega, 0.0f);
  const float s_pos_in = smc.s;
  smc.SMC_Tick(p.ftsmc_switch + delta, omega, 0.0f);
  const float s_pos_out = smc.s;
  EXPECT_NEAR(s_pos_in, s_pos_out, 1e-3f);

  smc.SMC_Tick(-p.ftsmc_switch + delta, omega, 0.0f);
  const float s_neg_in = smc.s;
  smc.SMC_Tick(-p.ftsmc_switch - delta, omega, 0.0f);
  const float s_neg_out = smc.s;
  EXPECT_NEAR(s_neg_in, s_neg_out, 1e-3f);
}

void TestDeadbandZeroesOnlySmcFeedbackAndPreservesExtraTorque() {
  SmcParam p;
  p.c = 20.0f;
  p.k = 60.0f;
  p.epsilon = 2.0f;
  p.error_eps = 0.005f;
  p.u_max = 1.0f;
  p.ftsmc_enable = true;

  SMC smc(p);
  const float u = smc.SMC_Tick(0.002f, 1.5f, 0.0f, 0.0f, 0.0f, 0.42f);
  EXPECT_NEAR(smc.s, 0.0f, 1e-6f);
  EXPECT_NEAR(smc.tau_smc, 0.0f, 1e-6f);
  EXPECT_NEAR(u, 0.42f, 1e-6f);

  // Extra torque still obeys total u_max clamp inside deadband
  const float u_clamped = smc.SMC_Tick(0.001f, 0.0f, 0.0f, 0.0f, 0.0f, 1.5f);
  EXPECT_NEAR(u_clamped, 1.0f, 1e-6f);
}

void TestLesoFirstTickSyncAndDisabledMode() {
  LesoParam p;
  p.w_o = 120.0f;
  p.J = 0.01f;
  LESO leso(p);

  const float d0 = leso.LESO_Tick(1.25f, 0.001f, 0.5f, 0.0f, -0.75f);
  EXPECT_NEAR(d0, 0.0f, 1e-6f);
  EXPECT_NEAR(leso.z1, 1.25f, 1e-6f);
  EXPECT_NEAR(leso.z2, -0.75f, 1e-6f);
  EXPECT_NEAR(leso.z3, 0.0f, 1e-6f);
  EXPECT_NEAR(leso.innovation, 0.0f, 1e-6f);

  LesoParam off_p;
  off_p.w_o = 0.0f;
  off_p.J = 0.01f;
  LESO leso_off(off_p);
  leso_off.LESO_Tick(0.1f, 0.001f, 0.0f, 0.0f, 0.2f);
  const float d_off = leso_off.LESO_Tick(0.9f, 0.001f, 0.0f, 0.0f, 1.5f);
  EXPECT_NEAR(d_off, 0.0f, 1e-6f);
  EXPECT_NEAR(leso_off.z1, 0.9f, 1e-6f);
  EXPECT_NEAR(leso_off.z2, 1.5f, 1e-6f);
  EXPECT_NEAR(leso_off.z3, 0.0f, 1e-6f);
}

void TestLesoEstimatesConstantTorqueDisturbanceOnPhysicsPlant() {
  const float J = 0.01f;
  const float d_true = -0.35f;
  const float dt = 0.001f;

  LesoParam p;
  p.w_o = 120.0f;
  p.J = J;
  LESO leso(p);

  float theta = 0.2f;
  float omega = 0.3f;
  float u_prev = 0.0f;
  leso.LESO_Tick(theta, dt, 0.0f, 0.0f, omega);

  for (int k = 1; k <= 300; ++k) {
    const float u_apply = 0.2f * std::sin(4.0f * k * dt);
    // Exact ZOH integration of rigid body over dt
    const float acc = (u_prev + d_true) / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;

    leso.LESO_Tick(theta, dt, u_prev, 0.0f, omega);
    u_prev = u_apply;
  }

  EXPECT_NEAR(leso.z1, theta, 1e-4f);
  EXPECT_NEAR(leso.z2, omega, 1e-3f);
  EXPECT_NEAR(leso.z3, d_true, 1e-3f);
}

void TestLesoExactZohStableAtHighBandwidthStepAndDeadbeatLimit() {
  const float J = 0.01f;
  const float d_true = 0.25f;

  // High w_o * dt = 2.5 (Forward Euler diverges for w_o * dt >= 2.0)
  LesoParam p_hi;
  p_hi.w_o = 250.0f;
  p_hi.J = J;
  LESO leso_hi(p_hi);

  const float dt_hi = 0.01f;
  float theta = 0.0f;
  float omega = 0.0f;
  leso_hi.LESO_Tick(theta, dt_hi, 0.0f, 0.0f, omega);
  for (int k = 1; k <= 30; ++k) {
    const float acc = d_true / J;
    theta += dt_hi * omega + 0.5f * dt_hi * dt_hi * acc;
    omega += dt_hi * acc;
    leso_hi.LESO_Tick(theta, dt_hi, 0.0f, 0.0f, omega);
  }
  EXPECT_NEAR(leso_hi.z3, d_true, 1e-3f);

  // Deadbeat property as p = exp(-w_o * dt) -> 0: recovers (theta, omega, d)
  // in 3 measurement updates from arbitrary wrong initial states.
  LesoParam p_db;
  p_db.w_o = 3000.0f;
  p_db.J = J;
  LESO leso_db(p_db);
  leso_db.Reset(-5.0f, 12.0f, -3.0f);  // Deliberately wrong initial state

  const float dt_db = 0.01f;  // w_o * dt = 30 -> p ~ 9e-14
  theta = 0.3f;
  omega = -0.4f;
  const float d_db = 0.40f;
  for (int k = 1; k <= 3; ++k) {
    const float acc = d_db / J;
    theta += dt_db * omega + 0.5f * dt_db * dt_db * acc;
    omega += dt_db * acc;
    leso_db.LESO_Tick(theta, dt_db, 0.0f, 0.0f, omega);
  }
  EXPECT_NEAR(leso_db.z1, theta, 1e-4f);
  EXPECT_NEAR(leso_db.z2, omega, 1e-3f);
  EXPECT_NEAR(leso_db.z3, d_db, 1e-3f);
}

void TestLesoExogenousOpposingTorqueDisturbanceClampAndReset() {
  const float J = 0.01f;
  const float dt = 0.001f;

  // Plant has known opposing torque 0.30 N*m + unknown residual disturbance -0.15 N*m
  LesoParam p;
  p.w_o = 150.0f;
  p.J = J;
  p.d_max = 0.0f;  // unclamped
  LESO leso(p);

  float theta = 0.0f;
  float omega = 1.0f;
  const float u_const = 0.45f;
  const float opposing = 0.30f;
  const float d_res_true = -0.15f;

  leso.LESO_Tick(theta, dt, u_const, opposing, omega);
  for (int k = 1; k <= 250; ++k) {
    const float acc = (u_const - opposing + d_res_true) / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
    leso.LESO_Tick(theta, dt, u_const, opposing, omega);
  }
  EXPECT_NEAR(leso.z3, d_res_true, 1e-3f);

  // Disturbance clamp d_max bounds z3 on both positive and negative extremes
  LesoParam p_lim;
  p_lim.w_o = 200.0f;
  p_lim.J = J;
  p_lim.d_max = 0.20f;
  LESO leso_lim(p_lim);

  theta = 0.0f;
  omega = 0.0f;
  leso_lim.LESO_Tick(theta, dt, 0.0f, 0.0f, omega);
  for (int k = 1; k <= 200; ++k) {
    const float acc = 0.80f / J;  // exceeds d_max = 0.20
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
    leso_lim.LESO_Tick(theta, dt, 0.0f, 0.0f, omega);
  }
  EXPECT_NEAR(leso_lim.z3, 0.20f, 1e-6f);

  // Reset returns to clean first-tick sync without startup spike
  leso_lim.Reset();
  const float d_after_reset = leso_lim.LESO_Tick(-3.0f, dt, 0.0f, 0.0f, 2.0f);
  EXPECT_NEAR(d_after_reset, 0.0f, 1e-6f);
  EXPECT_NEAR(leso_lim.z1, -3.0f, 1e-6f);
  EXPECT_NEAR(leso_lim.z2, 2.0f, 1e-6f);
  EXPECT_NEAR(leso_lim.innovation, 0.0f, 1e-6f);

  // Negative extreme clamp
  theta = -3.0f;
  omega = 2.0f;
  for (int k = 1; k <= 200; ++k) {
    const float acc = -0.80f / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
    leso_lim.LESO_Tick(theta, dt, 0.0f, 0.0f, omega);
  }
  EXPECT_NEAR(leso_lim.z3, -0.20f, 1e-6f);
}

void ExpectTrue(bool cond, const char* expr, int line) {
  if (!cond) {
    std::fprintf(stderr, "FAIL line %d: %s is false\n", line, expr);
    ++g_failures;
  }
}

#define EXPECT_TRUE(c) ExpectTrue((c), #c, __LINE__)

void TestSmcLesoPureInertiaDisturbanceRejectionAndObserveOnly() {
  const float J = 0.008f;
  const float B_true = 0.015f;
  const float tc_true = 0.08f;
  const float vc_true = 0.03f;
  const float d_ext = -0.35f;
  const float dt = 0.001f;
  const float target = 0.5f;

  auto run_case = [&](float eso_gain, float& out_err, float& out_z3,
                      float& out_tau_eso) {
    SmcLesoParam cfg;
    cfg.plant.J = J;
    cfg.plant.B = 0.0f;      // Pure-inertia total-disturbance mode
    cfg.plant.tau_c = 0.0f;
    cfg.plant.u_max = 3.0f;
    cfg.smc.c = 20.0f;
    cfg.smc.k = 60.0f;
    cfg.smc.epsilon = 2.0f;
    cfg.smc.phi = 1.0f;
    cfg.smc.ftsmc_enable = true;
    cfg.leso.w_o = 150.0f;
    cfg.leso.d_max = 2.0f;
    cfg.eso_gain = eso_gain;

    SMC_LESO ctrl(cfg);
    float theta = 0.0f;
    float omega = 0.0f;
    for (int k = 0; k < 1500; ++k) {
      const float u = ctrl.Tick(theta, omega, dt, target);
      // Sub-stepped plant integration
      const int sub = 5;
      const float h = dt / sub;
      for (int s_idx = 0; s_idx < sub; ++s_idx) {
        const float drag = B_true * omega + tc_true * std::tanh(omega / vc_true);
        const float acc = (u - drag + d_ext) / J;
        omega += acc * h;
        theta += omega * h;
      }
    }
    out_err = std::fabs(theta - target);
    out_z3 = ctrl.leso.z3;
    out_tau_eso = ctrl.tau_eso;
  };

  float err_obs = 0.0f, z3_obs = 0.0f, tau_eso_obs = 0.0f;
  run_case(0.0f, err_obs, z3_obs, tau_eso_obs);
  EXPECT_NEAR(tau_eso_obs, 0.0f, 1e-6f);
  EXPECT_NEAR(z3_obs, d_ext, 5e-3f);
  EXPECT_TRUE(err_obs > 0.01f);

  float err_comp = 0.0f, z3_comp = 0.0f, tau_eso_comp = 0.0f;
  run_case(1.0f, err_comp, z3_comp, tau_eso_comp);
  EXPECT_TRUE(err_comp < 1e-3f);
  EXPECT_NEAR(z3_comp, d_ext, 5e-3f);
  EXPECT_NEAR(tau_eso_comp, -d_ext, 5e-3f);
}

void TestSmcLesoObserverAntiWindupAndExternalAppliedTorque() {
  const float J = 0.01f;
  const float dt = 0.001f;

  // Case 1: Saturated actuator on a disturbance-free pure-inertia plant.
  // Because LESO receives clamped u_prev instead of huge unclamped tau_smc,
  // z3 must remain ~0 (no windup).
  SmcLesoParam cfg;
  cfg.plant.J = J;
  cfg.plant.u_max = 0.30f;
  cfg.smc.c = 20.0f;
  cfg.smc.k = 80.0f;
  cfg.smc.ftsmc_enable = false;
  cfg.leso.w_o = 150.0f;
  cfg.eso_gain = 1.0f;

  SMC_LESO ctrl(cfg);
  float theta = 0.0f;
  float omega = 0.0f;
  float max_abs_z3 = 0.0f;
  for (int k = 0; k < 150; ++k) {
    const float u = ctrl.Tick(theta, omega, dt, 2.0f);
    if (std::fabs(ctrl.leso.z3) > max_abs_z3) {
      max_abs_z3 = std::fabs(ctrl.leso.z3);
    }
    const float acc = u / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
  }
  EXPECT_TRUE(max_abs_z3 < 1e-3f);

  // Case 2: External applied_torque_prev override (e.g. motor disabled -> actual tau=0)
  ctrl.Reset();
  SmcLesoReference ref{1.0f, 0.0f, 0.0f};
  SmcLesoFeedback fb;
  fb.theta = 0.0f;
  fb.omega = 0.0f;
  fb.use_applied_torque_prev = true;
  fb.applied_torque_prev = 0.0f;
  for (int k = 0; k < 100; ++k) {
    ctrl.Tick(ref, fb, dt);
  }
  EXPECT_NEAR(ctrl.leso.z3, 0.0f, 1e-6f);
  EXPECT_NEAR(ctrl.u, 0.30f, 1e-6f);
}

void TestSmcLesoNominalDragZeroDoubleCountingAndResidualSeparation() {
  const float J = 0.008f;
  const float B = 0.02f;
  const float tc = 0.10f;
  const float vc = 0.05f;
  const float dt = 0.001f;

  SmcLesoParam cfg;
  cfg.plant.J = J;
  cfg.plant.B = B;
  cfg.plant.tau_c = tc;
  cfg.plant.v_c = vc;
  cfg.plant.u_max = 3.0f;
  cfg.smc.c = 20.0f;
  cfg.smc.k = 60.0f;
  cfg.smc.epsilon = 1.0f;
  cfg.smc.ftsmc_enable = false;
  cfg.leso.w_o = 150.0f;
  cfg.eso_gain = 1.0f;

  SMC_LESO ctrl(cfg);

  // Constant-velocity ramp: omega_r = 2.0 rad/s -> nominal drag = 0.02*2 + 0.10*tanh(40) = 0.14 N*m
  float theta = 0.0f;
  float omega = 2.0f;
  for (int k = 0; k < 200; ++k) {
    const float t = k * dt;
    const float u = ctrl.Tick(theta, omega, dt, 2.0f * t, 2.0f, 0.0f);
    const float drag_true = B * omega + tc * std::tanh(omega / vc);
    const float acc = (u - drag_true) / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
  }
  EXPECT_NEAR(ctrl.tau_drag, 0.14f, 1e-4f);
  EXPECT_NEAR(ctrl.leso.z3, 0.0f, 1e-4f);

  // Inject unmodeled external disturbance -0.18 N*m: LESO estimates ONLY -0.18 N*m, not -0.32 N*m
  const float d_ext = -0.18f;
  for (int k = 200; k < 500; ++k) {
    const float t = k * dt;
    const float u = ctrl.Tick(theta, omega, dt, 2.0f * t, 2.0f, 0.0f);
    const int sub = 4;
    const float h = dt / sub;
    for (int s_idx = 0; s_idx < sub; ++s_idx) {
      const float drag_true = B * omega + tc * std::tanh(omega / vc);
      const float acc = (u - drag_true + d_ext) / J;
      omega += acc * h;
      theta += omega * h;
    }
  }
  EXPECT_NEAR(ctrl.tau_drag, 0.14f, 2e-3f);
  EXPECT_NEAR(ctrl.leso.z3, d_ext, 3e-3f);
  EXPECT_NEAR(ctrl.tau_eso, -d_ext, 3e-3f);
}

void TestSmcLesoMovingBaseFrictionVelocityAndKnownLoad() {
  const float J = 0.008f;
  const float B = 0.02f;
  const float tc = 0.10f;
  const float vc = 0.05f;
  const float dt = 0.001f;

  // Part 1: Moving base rotates at psi_dot = 2.0 rad/s while axis holds world theta = 0.
  SmcLesoParam cfg;
  cfg.plant.J = J;
  cfg.plant.B = B;
  cfg.plant.tau_c = tc;
  cfg.plant.v_c = vc;
  cfg.plant.u_max = 3.0f;
  cfg.smc.c = 20.0f;
  cfg.smc.k = 60.0f;
  cfg.smc.ftsmc_enable = false;
  cfg.leso.w_o = 120.0f;
  cfg.eso_gain = 1.0f;

  SMC_LESO ctrl(cfg);
  float theta = 0.0f;
  float omega = 0.0f;
  const float base_omega = 2.0f;

  for (int k = 0; k < 200; ++k) {
    const float q_dot = omega - base_omega;
    SmcLesoReference ref{0.0f, 0.0f, 0.0f};
    SmcLesoFeedback fb;
    fb.theta = theta;
    fb.omega = omega;
    fb.friction_omega = q_dot;
    fb.use_friction_omega = true;

    const float u = ctrl.Tick(ref, fb, dt);
    const float drag_true = B * q_dot + tc * std::tanh(q_dot / vc);
    const float acc = (u - drag_true) / J;
    theta += dt * omega + 0.5f * dt * dt * acc;
    omega += dt * acc;
  }
  EXPECT_NEAR(ctrl.tau_drag, -0.14f, 1e-4f);
  EXPECT_NEAR(ctrl.leso.z3, 0.0f, 1e-4f);
  EXPECT_TRUE(std::fabs(theta) < 1e-5f);

  // Part 2: Known time-varying gravity load l(theta) = 0.25 * cos(theta)
  // compensated at output and deducted from LESO prediction -> z3 stays ~0.
  ctrl.Reset();
  ctrl.plant.B = 0.0f;
  ctrl.plant.tau_c = 0.0f;
  theta = 0.0f;
  omega = 0.5f * 3.0f;  // matches sine derivative at t = 0
  for (int k = 0; k < 400; ++k) {
    const float t = k * dt;
    const float w_f = 3.0f;
    SmcLesoReference ref{0.5f * std::sin(w_f * t),
                         0.5f * w_f * std::cos(w_f * t),
                         -0.5f * w_f * w_f * std::sin(w_f * t)};
    SmcLesoFeedback fb;
    fb.theta = theta;
    fb.omega = omega;
    fb.known_load = 0.25f * std::cos(theta);

    const float u = ctrl.Tick(ref, fb, dt);
    const int sub = 4;
    const float h = dt / sub;
    for (int s_idx = 0; s_idx < sub; ++s_idx) {
      const float load_true = 0.25f * std::cos(theta);
      const float acc = (u - load_true) / J;
      omega += acc * h;
      theta += omega * h;
    }
  }
  EXPECT_NEAR(ctrl.tau_load, 0.25f * std::cos(theta), 1e-3f);
  EXPECT_TRUE(std::fabs(ctrl.leso.z3) < 5e-3f);
}

void TestSmcLesoDeadbandPreservesDragLoadAndLesoCompensation() {
  const float J = 0.008f;
  const float dt = 0.001f;

  SmcLesoParam cfg;
  cfg.plant.J = J;
  cfg.plant.B = 0.02f;
  cfg.plant.tau_c = 0.0f;
  cfg.plant.u_max = 3.0f;
  cfg.smc.c = 20.0f;
  cfg.smc.k = 60.0f;
  cfg.smc.error_eps = 0.02f;  // generous deadband
  cfg.smc.ftsmc_enable = false;
  cfg.leso.w_o = 150.0f;
  cfg.eso_gain = 1.0f;

  SMC_LESO ctrl(cfg);
  float theta = 0.0f;
  float omega = 0.0f;
  const float known_load = 0.20f;
  const float d_ext = -0.15f;

  // Hold target = 0 inside deadband; LESO must still reject d_ext and known_load stays active
  for (int k = 0; k < 500; ++k) {
    SmcLesoReference ref{0.0f, 0.0f, 0.0f};
    SmcLesoFeedback fb;
    fb.theta = theta;
    fb.omega = omega;
    fb.known_load = known_load;
    const float u = ctrl.Tick(ref, fb, dt);
    const int sub = 4;
    const float h = dt / sub;
    for (int s_idx = 0; s_idx < sub; ++s_idx) {
      const float acc = (u - cfg.plant.B * omega - known_load + d_ext) / J;
      omega += acc * h;
      theta += omega * h;
    }
  }
  EXPECT_NEAR(ctrl.tau_smc, 0.0f, 1e-6f);
  EXPECT_NEAR(ctrl.tau_load, known_load, 1e-6f);
  EXPECT_NEAR(ctrl.tau_eso, -d_ext, 5e-3f);
  EXPECT_NEAR(ctrl.u, known_load - d_ext, 5e-3f);
}

void TestReviewEdgeCasesDragVcZeroEsoGainClampAndReset() {
  // 1. NominalDrag with v_c <= 0 falls back cleanly to sgn without NaN
  SmcLesoParam cfg;
  cfg.plant.B = 0.02f;
  cfg.plant.tau_c = 0.10f;
  cfg.plant.v_c = 0.0f;
  SMC_LESO ctrl(cfg);
  EXPECT_NEAR(ctrl.NominalDrag(0.0f), 0.0f, 1e-6f);
  EXPECT_NEAR(ctrl.NominalDrag(1.0f), 0.12f, 1e-6f);
  EXPECT_NEAR(ctrl.NominalDrag(-1.0f), -0.12f, 1e-6f);

  // 2. eso_gain is clamped to [0, 1]
  cfg.plant.B = 0.0f;
  cfg.plant.tau_c = 0.0f;
  cfg.plant.J = 0.01f;
  cfg.leso.w_o = 150.0f;
  cfg.leso.d_max = 0.5f;
  cfg.eso_gain = -0.5f;
  SMC_LESO ctrl_neg(cfg);
  ctrl_neg.leso.Reset(0.0f, 0.0f, 0.8f);  // Also verifies Reset clamps d_init to d_max=0.5
  EXPECT_NEAR(ctrl_neg.leso.z3, 0.5f, 1e-6f);
  ctrl_neg.Tick(0.0f, 0.0f, 0.001f, 0.0f);
  EXPECT_NEAR(ctrl_neg.tau_eso, 0.0f, 1e-6f);

  cfg.eso_gain = 2.5f;
  SMC_LESO ctrl_hi(cfg);
  ctrl_hi.leso.Reset(0.0f, 0.0f, -0.3f);
  float theta = 0.0f;
  float omega = 0.0f;
  const float dt = 0.001f;
  StepExactZoh(theta, omega, -0.3f, 0.01f, dt);
  ctrl_hi.Tick(theta, omega, dt, 0.0f);
  EXPECT_NEAR(ctrl_hi.tau_eso, -ctrl_hi.leso.z3, 1e-5f);

  // 3. SMC::Reset() clears readable states
  SMC smc;
  smc.SMC_Tick(0.2f, 0.5f, 0.0f);
  smc.Reset();
  EXPECT_NEAR(smc.error, 0.0f, 1e-6f);
  EXPECT_NEAR(smc.error_dot, 0.0f, 1e-6f);
  EXPECT_NEAR(smc.s, 0.0f, 1e-6f);
  EXPECT_NEAR(smc.tau_smc, 0.0f, 1e-6f);
  EXPECT_NEAR(smc.u, 0.0f, 1e-6f);
}

}  // namespace

int main() {
  TestLinearSmcWorkedExampleAndBoundaryLayer();
  TestLinearSmcSaturationAndClamp();
  TestZeroBoundaryLayerUsesSignFunction();
  TestFtsmcTerminalWorkedExampleAndScaleMatchedInnerLinear();
  TestFtsmcSurfaceC0ContinuousAcrossSwitchThreshold();
  TestDeadbandZeroesOnlySmcFeedbackAndPreservesExtraTorque();
  TestLesoFirstTickSyncAndDisabledMode();
  TestLesoEstimatesConstantTorqueDisturbanceOnPhysicsPlant();
  TestLesoExactZohStableAtHighBandwidthStepAndDeadbeatLimit();
  TestLesoExogenousOpposingTorqueDisturbanceClampAndReset();
  TestSmcLesoPureInertiaDisturbanceRejectionAndObserveOnly();
  TestSmcLesoObserverAntiWindupAndExternalAppliedTorque();
  TestSmcLesoNominalDragZeroDoubleCountingAndResidualSeparation();
  TestSmcLesoMovingBaseFrictionVelocityAndKnownLoad();
  TestSmcLesoDeadbandPreservesDragLoadAndLesoCompensation();
  TestReviewEdgeCasesDragVcZeroEsoGainClampAndReset();
  if (g_failures > 0) {
    std::fprintf(stderr, "%d assertion(s) failed.\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("All tests passed.\n");
  return EXIT_SUCCESS;
}
