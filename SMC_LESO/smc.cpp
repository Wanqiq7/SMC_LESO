#include "smc.h"

#include <cmath>

SMC::SMC(const SmcParam& p) : param(p) {}

void SMC::Reset() {
  error = 0.0f;
  error_dot = 0.0f;
  s = 0.0f;
  tau_smc = 0.0f;
  u = 0.0f;
}

float SMC::Sat(float y) const {
  if (param.phi <= 0.0f) {
    if (y > 0.0f) return 1.0f;
    if (y < 0.0f) return -1.0f;
    return 0.0f;
  }
  const float scaled = y / param.phi;
  if (scaled > 1.0f) return 1.0f;
  if (scaled < -1.0f) return -1.0f;
  return scaled;
}

float SMC::SMC_Tick(float angle_now, float omega_now, float target_angle,
                    float target_omega, float target_alpha,
                    float extra_torque) {
  error = angle_now - target_angle;
  error_dot = omega_now - target_omega;
  const float abs_error = std::fabs(error);

  if (abs_error < param.error_eps) {
    s = 0.0f;
    tau_smc = 0.0f;
  } else {
    const bool ftsmc_active = param.ftsmc_enable && param.q > 0.0f &&
                              param.p > param.q && param.ftsmc_switch > 0.0f;
    float a_eq = 0.0f;

    if (ftsmc_active && abs_error >= param.ftsmc_switch) {
      const float r = param.q / param.p;
      const float sig_e = std::copysign(std::pow(abs_error, r), error);
      s = error_dot + param.c * sig_e;
      a_eq = -param.c * r * std::pow(abs_error, r - 1.0f) * error_dot;
    } else {
      const float c_lin =
          ftsmc_active
              ? param.c * std::pow(param.ftsmc_switch, param.q / param.p - 1.0f)
              : param.c;
      s = error_dot + c_lin * error;
      a_eq = -c_lin * error_dot;
    }

    tau_smc =
        param.J * (target_alpha + a_eq - param.k * s - param.epsilon * Sat(s));
  }

  u = tau_smc + extra_torque;
  if (param.u_max > 0.0f) {
    if (u > param.u_max) u = param.u_max;
    if (u < -param.u_max) u = -param.u_max;
  }
  return u;
}
