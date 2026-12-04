# SMC_LESO 核心算法模块

零硬件依赖、零框架依赖的标准 C++17 单轴 **SMC / FTSMC + 三阶位置型离散 LESO** 核心实现（仅依赖 `<cmath>`，全链路 SI 国际单位制、`float` 标量），可直接将整个 `SMC_LESO/` 目录拷贝进 STM32 等嵌入式工程或 Linux 宿主程序中使用。

## 文件说明

| 文件 | 职责 |
| --- | --- |
| `smc.h` / `smc.cpp` | 独立线性 SMC / $C^0$ 连续快速终端滑模（FTSMC）核心 |
| `leso.h` / `leso.cpp` | 独立三阶位置型 ZOH 当前型 LESO（残余扰动力矩状态，单位 `N·m`） |
| `smc_leso.h` / `smc_leso.cpp` | 组合控制器（统一名义阻力模型 + SMC + LESO + 限幅与上一拍历史缓存） |

## 单位与符号约定

- 角度：`rad`（**必须是连续展开角度，无 $\pm\pi$ 跳变**）
- 角速度：`rad/s`；角加速度：`rad/s^2`
- 转动惯量：`kg·m^2`；阻尼系数：`N·m·s/rad`；力矩：`N·m`；步长：`s`
- 误差方向：$e = \theta - \theta_r$，$\dot{e} = \omega - \omega_r$

## 快速接入（定基座单轴）

```cpp
#include "SMC_LESO/smc_leso.h"

SmcLesoParam cfg;
cfg.plant.J = 0.008f;      // 等效转动惯量 (kg·m^2)
cfg.plant.B = 0.015f;      // 名义粘性阻尼；置 0 即退化为纯惯量总扰动模式
cfg.plant.tau_c = 0.08f;   // 名义库仑摩擦；置 0 即退化为纯惯量总扰动模式
cfg.plant.v_c = 0.05f;     // 库仑摩擦平滑速度阈值 (rad/s)
cfg.plant.u_max = 3.0f;    // 输出力矩上限 (N·m)
cfg.smc.c = 20.0f;
cfg.smc.k = 60.0f;
cfg.smc.epsilon = 2.0f;
cfg.leso.w_o = 150.0f;     // 观测器带宽 (rad/s)；<=0 关闭观测器
cfg.leso.d_max = 2.0f;     // 残余扰动状态限幅 (N·m)
cfg.eso_gain = 1.0f;       // 补偿系数 g in [0,1]；设为 0 可先“只观测不补偿”

SMC_LESO yaw_ctrl(cfg);

void ControlLoop(float angle_unwrapped_rad, float omega_rad_s, float dt_s,
                 float target_rad) {
  float torque_nm = yaw_ctrl.Tick(angle_unwrapped_rad, omega_rad_s, dt_s, target_rad);
  SendMotorTorque(torque_nm);
}
```

## 动基座 / 已知负载 / 外部提交力矩接入

```cpp
SmcLesoReference ref{target_rad, target_omega_rad_s, target_alpha_rad_s2};
SmcLesoFeedback fb;
fb.theta = angle_unwrapped_rad;
fb.omega = omega_world_rad_s;
fb.friction_omega = joint_relative_omega_rad_s;  // 例如双 Yaw: q_dot = theta_dot - psi_dot
fb.use_friction_omega = true;
fb.known_load = gravity_hold_torque_nm;          // 例如 Pitch 重力保持力矩 (N·m)
fb.applied_torque_prev = last_committed_nm;      // 可选：电机使能/限幅后的真实上一拍提交力矩
fb.use_applied_torque_prev = true;

float torque_nm = yaw_ctrl.Tick(ref, fb, dt_s);
```

## 调用侧 $(-\pi, \pi]$ 角度展开示例

若底层传感器仅输出卷绕在 $(-\pi, \pi]$ 的角度，在调用 `Tick()` 前做一次轻量展开即可（保证连续角度同时喂给 SMC 和 LESO）：

```cpp
float UnwrapAngle(float wrapped_rad, float& prev_wrapped, float& unwrapped) {
  constexpr float kPi = 3.14159265358979323846f;
  float delta = wrapped_rad - prev_wrapped;
  if (delta > kPi) delta -= 2.0f * kPi;
  if (delta < -kPi) delta += 2.0f * kPi;
  prev_wrapped = wrapped_rad;
  unwrapped += delta;
  return unwrapped;
}
```

## 调试要点

1. 上电前先核对角度、角速度、输出力矩三者正方向一致，避免正反馈。
2. 首次引入 LESO 建议先令 `eso_gain = 0.0f`（只观测），确认 `leso.z3` 符号与幅值合理后再逐步增大 `eso_gain` 至 `1.0f`。
3. 切勿大幅高估名义惯量 `J`（离散延迟下 $J_0 \gg J_a$ 会迅速压缩稳定裕度，宁可略保守估小）。
4. 模式退出/重新使能电机时调用 `Reset()`，下一拍会自动用当前测量同步 `z1/z2` 并清零 `z3`，避免启动创新尖峰。
