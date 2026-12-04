#include "smc_leso.h"

#include <cmath>

SMC_LESO::SMC_LESO(const SmcLesoParam& cfg)
    : plant(cfg.plant), smc(cfg.smc), leso(cfg.leso), eso_gain(cfg.eso_gain) {
  SyncPlantParam();
}

void SMC_LESO::SyncPlantParam() {
  smc.param.J = plant.J;
  smc.param.u_max = plant.u_max;
  leso.param.J = plant.J;
}

void SMC_LESO::Reset() {
  leso.Reset();
  smc.Reset();
  tau_smc = 0.0f;
  tau_drag = 0.0f;
  tau_load = 0.0f;
  tau_eso = 0.0f;
  u = 0.0f;
  last_u_ = 0.0f;
  last_opposing_torque_ = 0.0f;
}

float SMC_LESO::NominalDrag(float omega_f) const {
  float drag = plant.B * omega_f;
  if (plant.tau_c != 0.0f) {
    if (plant.v_c <= 0.0f) {
      const float sgn = (omega_f > 0.0f) ? 1.0f : ((omega_f < 0.0f) ? -1.0f : 0.0f);
      drag += plant.tau_c * sgn;
    } else {
      drag += plant.tau_c * std::tanh(omega_f / plant.v_c);
    }
  }
  return drag;
}

float SMC_LESO::Tick(const SmcLesoReference& ref, const SmcLesoFeedback& fb,
                     float dt) {
  SyncPlantParam();

  const float u_prev =
      fb.use_applied_torque_prev ? fb.applied_torque_prev : last_u_;
  const float d_hat =
      leso.LESO_Tick(fb.theta, dt, u_prev, last_opposing_torque_, fb.omega);

  const float omega_f = fb.use_friction_omega ? fb.friction_omega : fb.omega;
  tau_drag = NominalDrag(omega_f);
  tau_load = fb.known_load;

  float g = eso_gain;
  if (g < 0.0f) g = 0.0f;
  if (g > 1.0f) g = 1.0f;
  tau_eso = -g * d_hat;

  const float extra_torque = tau_drag + tau_load + tau_eso;
  u = smc.SMC_Tick(fb.theta, fb.omega, ref.theta, ref.omega, ref.alpha,
                   extra_torque);
  tau_smc = smc.tau_smc;

  last_u_ = u;
  last_opposing_torque_ = tau_drag + tau_load;
  return u;
}

float SMC_LESO::Tick(float angle_now, float omega_now, float dt,
                     float target_angle, float target_omega,
                     float target_alpha) {
  SmcLesoReference ref{target_angle, target_omega, target_alpha};
  SmcLesoFeedback fb;
  fb.theta = angle_now;
  fb.omega = omega_now;
  return Tick(ref, fb, dt);
}
