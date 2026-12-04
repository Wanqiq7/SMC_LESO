#ifndef SMC_LESO_LESO_H_
#define SMC_LESO_LESO_H_

struct LesoParam {
  float w_o = 150.0f;  // Observer bandwidth omega_o (rad/s); <=0 disables observer
  float J = 0.008f;    // Nominal inertia J0 (kg*m^2)
  float d_max = 0.0f;  // Residual disturbance clamp (N*m); <=0 disables clamp
};

// Third-order position-driven ZOH current-observer LESO.
// Estimates continuous angle z1 (rad), velocity z2 (rad/s), and
// residual disturbance torque z3 (N*m) for:
//   J * theta_ddot = applied_torque - opposing_torque + d_res
class LESO {
 public:
  LesoParam param;

  float z1 = 0.0f;          // Estimated continuous angle theta_hat (rad)
  float z2 = 0.0f;          // Estimated angular velocity omega_hat (rad/s)
  float z3 = 0.0f;          // Estimated residual disturbance d_res_hat (N*m)
  float innovation = 0.0f;  // Position innovation nu = theta_m - z1_pred (rad)

  explicit LESO(const LesoParam& param = LesoParam{});

  void Reset();
  void Reset(float theta_init, float omega_init = 0.0f, float d_init = 0.0f);

  // Update observer over interval dt (s) using continuous angle_now (rad),
  // previous-interval applied_torque_prev (N*m), and previous-interval
  // opposing_torque_prev (nominal drag + known load, N*m).
  // On the first tick after construction/Reset(), initializes z1=angle_now,
  // z2=omega_now, z3=0 with zero startup innovation.
  float LESO_Tick(float angle_now, float dt, float applied_torque_prev,
                  float opposing_torque_prev = 0.0f, float omega_now = 0.0f);

 private:
  bool initialized_ = false;
};

#endif  // SMC_LESO_LESO_H_
