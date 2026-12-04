#include "leso.h"

#include <cmath>

LESO::LESO(const LesoParam& p) : param(p) {}

void LESO::Reset() {
  z1 = 0.0f;
  z2 = 0.0f;
  z3 = 0.0f;
  innovation = 0.0f;
  initialized_ = false;
}

void LESO::Reset(float theta_init, float omega_init, float d_init) {
  z1 = theta_init;
  z2 = omega_init;
  z3 = d_init;
  if (param.d_max > 0.0f) {
    if (z3 > param.d_max) z3 = param.d_max;
    if (z3 < -param.d_max) z3 = -param.d_max;
  }
  innovation = 0.0f;
  initialized_ = true;
}

float LESO::LESO_Tick(float angle_now, float dt, float applied_torque_prev,
                      float opposing_torque_prev, float omega_now) {
  if (param.w_o <= 0.0f || !initialized_) {
    Reset(angle_now, omega_now, 0.0f);
    return 0.0f;
  }

  const float net_torque = applied_torque_prev - opposing_torque_prev + z3;
  const float accel = net_torque / param.J;
  const float pred_z1 = z1 + dt * z2 + 0.5f * dt * dt * accel;
  const float pred_z2 = z2 + dt * accel;

  innovation = angle_now - pred_z1;

  const float wh = param.w_o * dt;
  const float q = -std::expm1(-wh);
  const float l1 = -std::expm1(-3.0f * wh);
  const float l2 = 1.5f * q * q * (2.0f - q) / dt;
  const float l3 = param.J * q * q * q / (dt * dt);

  z1 = pred_z1 + l1 * innovation;
  z2 = pred_z2 + l2 * innovation;
  z3 = z3 + l3 * innovation;
  if (param.d_max > 0.0f) {
    if (z3 > param.d_max) z3 = param.d_max;
    if (z3 < -param.d_max) z3 = -param.d_max;
  }

  return z3;
}
