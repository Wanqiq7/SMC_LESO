#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "SMC_LESO/smc_leso.h"

namespace {

constexpr float kPi = 3.14159265358979323846f;

struct BenchConfig {
  const char* name;
  float B0 = 0.0f;
  float tc0 = 0.0f;
  float vc0 = 0.05f;
  float w_o = 150.0f;
  float eso_gain = 1.0f;
  bool use_friction_omega = false;
};

struct Scenario {
  float J_true = 0.008f;
  float B_true = 0.015f;
  float tc_true = 0.08f;
  float vc_true = 0.03f;
  float ref_amp = 0.6f;
  float ref_hz = 0.8f;
  float d_ext_1 = 0.25f;
  float d_ext_2 = -0.20f;
  float base_omega = 0.0f;
  float tau_act = 0.002f;
  int delay_steps = 1;
  float sigma_theta = 4e-4f;
  float sigma_omega = 0.015f;
  float duration_s = 2.5f;
  float dt = 0.001f;
};

struct Metrics {
  float rms_err_deg = 0.0f;
  float max_err_deg = 0.0f;
  float torque_tv_per_s = 0.0f;
};

Metrics RunBenchmark(const BenchConfig& bcfg, const Scenario& sc) {
  SmcLesoParam cfg;
  cfg.plant.J = sc.J_true;
  cfg.plant.B = bcfg.B0;
  cfg.plant.tau_c = bcfg.tc0;
  cfg.plant.v_c = bcfg.vc0;
  cfg.plant.u_max = 3.0f;
  cfg.smc.c = 20.0f;
  cfg.smc.k = 60.0f;
  cfg.smc.epsilon = 5.0f;
  cfg.smc.phi = 1.0f;
  cfg.smc.ftsmc_enable = true;
  cfg.leso.w_o = bcfg.w_o;
  cfg.leso.d_max = 2.0f;
  cfg.eso_gain = bcfg.eso_gain;

  SMC_LESO ctrl(cfg);

  std::mt19937 rng(42);
  std::normal_distribution<float> n_th(0.0f, sc.sigma_theta);
  std::normal_distribution<float> n_om(0.0f, sc.sigma_omega);

  const int total_steps = static_cast<int>(sc.duration_s / sc.dt);
  const int warmup_steps = static_cast<int>(0.2f / sc.dt);
  const int sub_steps = 10;
  const float sub_dt = sc.dt / static_cast<float>(sub_steps);

  float theta = 0.0f;
  float omega = 0.0f;
  float tau_actual = 0.0f;
  std::vector<float> cmd_buf(static_cast<size_t>(sc.delay_steps), 0.0f);

  double sum_sq_err = 0.0;
  float max_abs_err = 0.0f;
  double torque_tv = 0.0;
  float prev_u = 0.0f;
  int counted = 0;

  for (int k = 0; k < total_steps; ++k) {
    const float t = static_cast<float>(k) * sc.dt;
    const float wf = 2.0f * kPi * sc.ref_hz;

    SmcLesoReference ref;
    ref.theta = sc.ref_amp * std::sin(wf * t);
    ref.omega = sc.ref_amp * wf * std::cos(wf * t);
    ref.alpha = -sc.ref_amp * wf * wf * std::sin(wf * t);

    float d_ext = 0.0f;
    if (t >= 1.2f && t < 1.9f) {
      d_ext = sc.d_ext_1;
    } else if (t >= 1.9f) {
      d_ext = sc.d_ext_2;
    }

    const float th_m = theta + n_th(rng);
    const float om_m = omega + n_om(rng);

    SmcLesoFeedback fb;
    fb.theta = th_m;
    fb.omega = om_m;
    fb.use_friction_omega = bcfg.use_friction_omega;
    fb.friction_omega = om_m - sc.base_omega;

    const float u_cmd = ctrl.Tick(ref, fb, sc.dt);
    float u_delayed = u_cmd;
    if (sc.delay_steps > 0) {
      cmd_buf.push_back(u_cmd);
      u_delayed = cmd_buf.front();
      cmd_buf.erase(cmd_buf.begin());
    }

    if (k >= warmup_steps) {
      const float err = std::fabs(theta - ref.theta);
      sum_sq_err += static_cast<double>(err) * static_cast<double>(err);
      if (err > max_abs_err) max_abs_err = err;
      torque_tv += static_cast<double>(std::fabs(u_cmd - prev_u));
      ++counted;
    }
    prev_u = u_cmd;

    for (int s_idx = 0; s_idx < sub_steps; ++s_idx) {
      if (sc.tau_act > 1e-6f) {
        tau_actual += (sub_dt / sc.tau_act) * (u_delayed - tau_actual);
      } else {
        tau_actual = u_delayed;
      }
      const float w_joint = omega - sc.base_omega;
      const float drag =
          sc.B_true * w_joint + sc.tc_true * std::tanh(w_joint / sc.vc_true);
      const float acc = (tau_actual - drag + d_ext) / sc.J_true;
      omega += acc * sub_dt;
      theta += omega * sub_dt;
    }
  }

  Metrics m;
  const float rad_to_deg = 180.0f / kPi;
  m.rms_err_deg =
      static_cast<float>(std::sqrt(sum_sq_err / static_cast<double>(counted))) *
      rad_to_deg;
  m.max_err_deg = max_abs_err * rad_to_deg;
  m.torque_tv_per_s =
      static_cast<float>(torque_tv / (static_cast<double>(counted) * sc.dt));
  return m;
}

Metrics RunAndPrint(const BenchConfig& bcfg, const Scenario& sc) {
  const Metrics m = RunBenchmark(bcfg, sc);
  std::printf("  %-32s | RMS = %6.4f deg | Max = %6.4f deg | TV/s = %6.2f\n",
              bcfg.name, static_cast<double>(m.rms_err_deg),
              static_cast<double>(m.max_err_deg),
              static_cast<double>(m.torque_tv_per_s));
  return m;
}

}  // namespace

int main() {
  std::printf("=== Scenario 1: Sine Tracking + Step Disturbances (1 kHz, 1 ms delay, 2 ms actuator lag) ===\n");
  Scenario s1;
  const Metrics s1_smc = RunAndPrint({"Pure SMC", 0.0f, 0.0f, 0.05f, 150.0f, 0.0f}, s1);
  const Metrics s1_drag = RunAndPrint({"SMC + Nominal Drag", 0.015f, 0.08f, 0.05f, 150.0f, 0.0f}, s1);
  const Metrics s1_pure_leso = RunAndPrint({"SMC + Pure-Inertia LESO", 0.0f, 0.0f, 0.05f, 150.0f, 1.0f}, s1);
  const Metrics s1_full = RunAndPrint({"SMC + Nominal Drag + Resid LESO", 0.015f, 0.08f, 0.05f, 150.0f, 1.0f}, s1);

  std::printf("\n=== Scenario 2: Low-Speed Friction Reversal (d_ext = 0, tau_c = 0.12 N*m, w_o = 100) ===\n");
  Scenario s2;
  s2.tc_true = 0.12f;
  s2.ref_amp = 0.5f;
  s2.ref_hz = 0.5f;
  s2.d_ext_1 = 0.0f;
  s2.d_ext_2 = 0.0f;
  const Metrics s2_smc = RunAndPrint({"Pure SMC", 0.0f, 0.0f, 0.05f, 100.0f, 0.0f}, s2);
  const Metrics s2_pure_leso = RunAndPrint({"SMC + Pure-Inertia LESO", 0.0f, 0.0f, 0.05f, 100.0f, 1.0f}, s2);
  const Metrics s2_exact = RunAndPrint({"Nominal Drag (100%) + Resid LESO", 0.015f, 0.12f, 0.05f, 100.0f, 1.0f}, s2);
  const Metrics s2_half = RunAndPrint({"Nominal Drag (50%)  + Resid LESO", 0.015f, 0.06f, 0.05f, 100.0f, 1.0f}, s2);
  const Metrics s2_over = RunAndPrint({"Nominal Drag (150%) + Resid LESO", 0.015f, 0.18f, 0.05f, 100.0f, 1.0f}, s2);

  std::printf("\n=== Scenario 3: Moving Base (base_omega = 2.0 rad/s, tau_c = 0.12 N*m, w_o = 100) ===\n");
  Scenario s3 = s2;
  s3.base_omega = 2.0f;
  const Metrics s3_pure_leso = RunAndPrint({"Pure-Inertia LESO", 0.0f, 0.0f, 0.05f, 100.0f, 1.0f, false}, s3);
  const Metrics s3_wrong_w = RunAndPrint({"Nominal Drag (wrong inertial w)", 0.015f, 0.12f, 0.05f, 100.0f, 1.0f, false}, s3);
  const Metrics s3_right_qf = RunAndPrint({"Nominal Drag (right joint q_dot)", 0.015f, 0.12f, 0.05f, 100.0f, 1.0f, true}, s3);

  // Quantitative regression gates confirming ablation hierarchy
  bool ok = true;
  if (!(s1_full.rms_err_deg < s1_pure_leso.rms_err_deg &&
        s1_pure_leso.rms_err_deg < s1_drag.rms_err_deg &&
        s1_drag.rms_err_deg < s1_smc.rms_err_deg)) {
    std::fprintf(stderr, "FAIL: Scenario 1 ablation ordering violated\n");
    ok = false;
  }
  if (!(s2_exact.rms_err_deg < s2_pure_leso.rms_err_deg * 0.3f &&
        s2_half.rms_err_deg < s2_pure_leso.rms_err_deg &&
        s2_over.rms_err_deg < s2_pure_leso.rms_err_deg &&
        s2_pure_leso.rms_err_deg < s2_smc.rms_err_deg * 0.3f)) {
    std::fprintf(stderr, "FAIL: Scenario 2 friction reversal ordering violated\n");
    ok = false;
  }
  if (!(s3_right_qf.rms_err_deg < s3_pure_leso.rms_err_deg &&
        s3_right_qf.rms_err_deg < s3_wrong_w.rms_err_deg * 0.25f)) {
    std::fprintf(stderr, "FAIL: Scenario 3 moving-base friction velocity ordering violated\n");
    ok = false;
  }

  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
