# SMC + LESO Single-Axis Control

Domain language for the hardware-agnostic C++ Sliding Mode Control (SMC) and Linear Extended State Observer (LESO) single-axis rotational motion controller in SI units.

## Language

**Reference Trajectory**:
The caller-supplied desired motion state $(\theta_r, \omega_r, \alpha_r)$ in SI units (`rad`, `rad/s`, `rad/s^2`).
_Avoid_: Setpoint, target angle alone

**Tracking Error**:
Actual axis motion minus the Reference Trajectory: $e = \theta - \theta_r$ and $\dot{e} = \omega - \omega_r$.
_Avoid_: Control error ($r - y$), residual

**Sliding Surface**:
The scalar error manifold $s(e, \dot{e})$ — linear ( $s = \dot{e} + c e$ ) or terminal ( $s = \dot{e} + c |e|^{q/p} \operatorname{sgn}(e)$ ) — toward which the SMC reaching law drives system trajectories.
_Avoid_: Switching signal, tracking error

**Boundary Layer**:
The half-width $\phi$ around the Sliding Surface where the discontinuous sign function is replaced by a linear saturation ramp $\operatorname{sat}(s/\phi)$ to suppress chattering.
_Avoid_: Deadband, error deadband

**Terminal Switch Threshold**:
The absolute position-error magnitude $e_{\mathrm{switch}}$ below which Fast Terminal SMC switches from the terminal surface to the scale-matched linear surface ($c_{\mathrm{lin}} = c \cdot e_{\mathrm{switch}}^{q/p - 1}$) to avoid the $|e|^{q/p - 1}$ singularity while keeping the Sliding Surface $C^0$-continuous.
_Avoid_: Boundary layer, deadband

**Nominal Drag**:
The modeled mechanical resistance torque $B_0\omega_f + \tau_{c,0}\tanh(\omega_f / v_c)$ combining nominal viscous damping and smooth Coulomb friction, shared identically between torque output compensation and the LESO prediction model.
_Avoid_: Friction feedforward alone, unmodeled drag

**Friction Velocity**:
The relative joint angular velocity $\omega_f$ across the bearing or contact interface that produces Nominal Drag; equals inertial angular velocity $\omega$ on a fixed base, but differs when the supporting base rotates ($\dot{q} = \dot{\theta} - \dot{\psi}$).
_Avoid_: World angular velocity, inertial rate

**Known Load**:
An externally supplied, physically verified load torque $\ell_{\mathrm{known}}$ (such as gravity holding torque) compensated explicitly at the output and deducted over the previous interval in the LESO prediction model.
_Avoid_: Disturbance, unverified feedforward

**Residual Disturbance**:
The unmodeled torque $d_{\mathrm{res}}$ (in `N·m`) remaining after Nominal Drag and Known Load are removed from the single-axis dynamics, estimated as the third state of the LESO; reduces to **Total Disturbance ($d_\Sigma$)** when $B_0 = \tau_{c,0} = \ell_{\mathrm{known}} = 0$.
_Avoid_: External torque alone, acceleration disturbance

**Continuous Angle**:
An unwrapped rotational angle in radians free of $\pm\pi$ wrap discontinuities, required by the position-driven LESO.
_Avoid_: Wrapped angle, raw encoder counts

**Applied Torque**:
The post-saturation torque $\tau_{\mathrm{used}}$ (in `N·m`) actually committed to the actuator over the previous control interval, fed into the LESO prediction step to prevent observer windup.
_Avoid_: Unconstrained torque, raw current command
