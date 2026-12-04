#ifndef SMC_LESO_SMC_H_
#define SMC_LESO_SMC_H_

struct SmcParam {
  float c = 20.0f;                  // Sliding surface coefficient
  float k = 60.0f;                  // Linear reaching gain (1/s)
  float epsilon = 2.0f;             // Switching reaching gain (rad/s^2)
  float q = 21.0f;                  // FTSMC numerator exponent (0 < q < p)
  float p = 27.0f;                  // FTSMC denominator exponent
  float error_eps = 0.0f;           // Position error deadband (rad); zeroes SMC term only
  float ftsmc_switch = 0.0174533f;  // Terminal/linear switch threshold (rad, ~1 deg)
  float phi = 1.0f;                 // Boundary layer half-width
  float J = 0.008f;                 // Nominal inertia J0 (kg*m^2)
  float u_max = 3.0f;               // Output torque limit (N*m); <=0 disables clamp
  bool ftsmc_enable = true;         // Enable Fast Terminal SMC branch
};

class SMC {
 public:
  SmcParam param;

  // Readable states from the latest tick (SI units)
  float error = 0.0f;      // e = theta - theta_r (rad)
  float error_dot = 0.0f;  // e_dot = omega - omega_r (rad/s)
  float s = 0.0f;          // Sliding surface value
  float tau_smc = 0.0f;    // Unclamped SMC feedback torque (N*m)
  float u = 0.0f;          // Clamped output torque (N*m)

  explicit SMC(const SmcParam& param = SmcParam{});

  void Reset();

  // Compute output torque in N*m using continuous unwrapped angles (rad).
  // extra_torque (N*m) is added prior to output clamping and bypasses deadband.
  float SMC_Tick(float angle_now, float omega_now, float target_angle,
                 float target_omega = 0.0f, float target_alpha = 0.0f,
                 float extra_torque = 0.0f);

 private:
  float Sat(float y) const;
};

#endif  // SMC_LESO_SMC_H_
