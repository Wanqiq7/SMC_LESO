#ifndef SMC_LESO_SMC_LESO_H_
#define SMC_LESO_SMC_LESO_H_

#include "leso.h"
#include "smc.h"

struct PlantParam {
  float J = 0.008f;    // Nominal inertia J0 (kg*m^2)
  float B = 0.0f;      // Nominal viscous damping B0 (N*m*s/rad); 0 = pure inertia
  float tau_c = 0.0f;  // Nominal Coulomb friction tau_{c,0} (N*m); 0 = pure inertia
  float v_c = 0.05f;   // Smooth Coulomb transition velocity v_c (rad/s)
  float u_max = 3.0f;  // Total output torque limit (N*m); <=0 disables clamp
};

struct SmcLesoParam {
  PlantParam plant;
  SmcParam smc;
  LesoParam leso;
  float eso_gain = 1.0f;  // Disturbance compensation gain g in [0, 1]; 0 = observe-only
};

struct SmcLesoReference {
  float theta = 0.0f;  // Continuous target angle (rad)
  float omega = 0.0f;  // Target angular velocity (rad/s)
  float alpha = 0.0f;  // Target angular acceleration (rad/s^2)
};

struct SmcLesoFeedback {
  float theta = 0.0f;                    // Continuous measured angle (rad)
  float omega = 0.0f;                    // Measured angular velocity (rad/s)
  float friction_omega = 0.0f;           // Optional relative joint velocity omega_f (rad/s)
  bool use_friction_omega = false;       // false -> uses omega
  float known_load = 0.0f;               // Current-tick known opposing load torque (N*m)
  float applied_torque_prev = 0.0f;      // Optional previous-interval committed torque (N*m)
  bool use_applied_torque_prev = false;  // false -> uses previous clamped u
};

// Composed single-axis SMC + 3rd-order ZOH LESO controller in SI units:
//   J0 * theta_ddot = tau - (B0 * omega_f + tau_c0 * tanh(omega_f / v_c)) - l_known + d_res
// Note: plant.J and plant.u_max are the single source of truth and are synced
// into smc.param and leso.param on construction and on each Tick().
class SMC_LESO {
 public:
  PlantParam plant;
  SMC smc;
  LESO leso;
  float eso_gain = 1.0f;

  // Readable outputs from the latest tick (N*m)
  float tau_smc = 0.0f;   // Unclamped SMC feedback torque
  float tau_drag = 0.0f;  // Nominal drag compensation
  float tau_load = 0.0f;  // Known load compensation
  float tau_eso = 0.0f;   // Residual disturbance compensation (-g * z3)
  float u = 0.0f;         // Final clamped output torque

  explicit SMC_LESO(const SmcLesoParam& cfg = SmcLesoParam{});

  void Reset();

  // Compute nominal drag torque B0 * omega_f + tau_c0 * tanh(omega_f / v_c).
  float NominalDrag(float omega_f) const;

  // Full-featured tick supporting independent friction velocity, known load,
  // and external applied torque feedback.
  float Tick(const SmcLesoReference& ref, const SmcLesoFeedback& fb, float dt);

  // Convenience tick for fixed-base single-axis plants (omega_f = omega_now,
  // known_load = 0, previous applied torque = last clamped u).
  float Tick(float angle_now, float omega_now, float dt, float target_angle,
             float target_omega = 0.0f, float target_alpha = 0.0f);

 private:
  void SyncPlantParam();

  float last_u_ = 0.0f;
  float last_opposing_torque_ = 0.0f;
};

#endif  // SMC_LESO_SMC_LESO_H_
