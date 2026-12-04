# 单轴 SMC + LESO 控制器（C++17 参考实现与理论推导）

面向云台与单轴旋转伺服系统的**滑模控制（SMC / FTSMC）+ 三阶离散线性扩张状态观测器（LESO）**算法库与数学推导。参考 [xinruilee04/smc_controller](https://github.com/xinruilee04/smc_controller) 的轻量目录结构与直白书写风格，采用严格 **SI 国际单位制**、**零硬件/框架依赖（仅 `<cmath>`）**，核心模块解耦为独立 `SMC`、独立 `LESO` 与组合封装 `SMC_LESO`，配套宿主单元测试与闭环消融基准。

核心领域术语约定见 [GLOSSARY.md](GLOSSARY.md)。

## 目录结构

```text
.
├── README.md                  # 数学推导、设计权衡、文献依据与闭环基准
├── GLOSSARY.md                # 领域术语表
├── CMakeLists.txt             # 宿主构建与 CTest
├── SMC_LESO/                  # 零依赖核心库（可直接拷入嵌入式工程）
│   ├── readme.md              # 速查接口、移植要点与角度展开示例
│   ├── smc.h / smc.cpp        # 独立 SMC / C0 连续 FTSMC 核心
│   ├── leso.h / leso.cpp      # 独立三阶位置型 ZOH 当前型 LESO 核心
│   └── smc_leso.h / smc_leso.cpp  # 组合控制器（名义阻力 + SMC + LESO）
└── tests/
    ├── test_smc_leso.cpp      # 单元测试（控制律、连续性、极点、抗饱和、残余分离）
    └── sim_benchmark.cpp      # 1 kHz 含延迟/执行器滞后闭环消融基准
```

## 快速构建与验证

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
./build/sim_benchmark
```

快速接入与 `(-π, π]` 传感器角度展开代码见 [SMC_LESO/readme.md](SMC_LESO/readme.md)。

---

## 1. 被控对象动力学与扰动分工

考虑单轴刚体转动系统，真实动力学写为：

$$
J_a\ddot{\theta} = \tau - B_a\omega_f - f_a(\omega_f) - \ell_{\mathrm{known}} + d_a
$$

采用名义惯量 $J_0$、名义粘性阻尼 $B_0$、平滑库仑摩擦 $\tau_{c,0}\tanh(\omega_f/v_c)$ 及经核对的已知负载 $\ell_{\mathrm{known}}$（如 Pitch 重力保持力矩），整理为控制器使用的统一名义模型：

$$
J_0\ddot{\theta}
=
\tau
- \underbrace{\Bigl(B_0\omega_f + \tau_{c,0}\tanh\!\left(\frac{\omega_f}{v_c}\right)\Bigr)}_{\tau_{\mathrm{drag}}(\omega_f)}
- \ell_{\mathrm{known}}
+ d_{\mathrm{res}}
$$

其中 **残余扰动力矩（Residual Disturbance）** 为：

$$
d_{\mathrm{res}}
=
d_a
+ (J_0 - J_a)\ddot{\theta}
+ (B_0 - B_a)\omega_f
+ \Bigl[\tau_{c,0}\tanh\!\left(\frac{\omega_f}{v_c}\right) - f_a(\omega_f)\Bigr]
$$

该统一形式具有三个关键性质：

1. **纯惯量无损退化**：当 $B_0 = 0,\; \tau_{c,0} = 0,\; \ell_{\mathrm{known}} = 0$ 时，方程退化为 $J_0\ddot{\theta} = \tau + d_\Sigma$，LESO 第三状态自动估计**总扰动力矩（Total Disturbance）**，无需维护两套代码。
2. **消除换向突刺**：库仑摩擦在速度过零换向时产生幅度 $2\tau_c$ 的阶跃突变，纯惯量三阶 LESO 受三阶相位滞后限制会留下明显换向误差；显式补偿名义阻力后，LESO 只需估计平滑得多的残余失配与外扰。
3. **动基座摩擦速度分离**：轴承阻力由接触面相对角速度（**Friction Velocity**）决定。在定基座单轴上 $\omega_f = \omega$；在动基座或双 Yaw 云台上，小 Yaw 跟踪世界航向 $\theta$、父轴以 $\dot{\psi}$ 转动时，关节相对角速度为 $\omega_f = \dot{q} = \dot{\theta} - \dot{\psi}$。接口允许独立传入 `friction_omega`，避免把世界角速度误用于轴承摩擦补偿。

---

## 2. 滑模控制律（SMC / $C^0$ 连续 FTSMC）

### 2.1 误差定义与滑模面

沿用 `xinruilee04/smc_controller` 的误差符号约定（与 LQR 常见的 $r - y$ 相反），定义连续角度跟踪误差：

$$
e = \theta - \theta_r, \qquad \dot{e} = \omega - \omega_r
$$

其中 $(\theta_r, \omega_r, \alpha_r)$ 为调用方传入的 SI 参考轨迹，$\omega$ 始终取实测角速度。引入幂次符号函数 $\operatorname{sig}^r(e) = |e|^r\operatorname{sgn}(e)$（$r = q/p \in (0, 1)$）：

- **终端滑模区**（启用 FTSMC 且 $|e| \ge e_{\mathrm{switch}}$）：
  $$
  s = \dot{e} + c\,\operatorname{sig}^{r}(e), \qquad
  a_{\mathrm{eq}} = -c\,r\,|e|^{r-1}\dot{e}
  $$
- **线性滑模区**（关闭 FTSMC，或启用 FTSMC 且 $|e| < e_{\mathrm{switch}}$）：
  $$
  c_{\mathrm{lin}} =
  \begin{cases}
  c\,e_{\mathrm{switch}}^{r - 1}, & \text{FTSMC 启用} \\
  c, & \text{FTSMC 关闭}
  \end{cases},
  \qquad
  s = \dot{e} + c_{\mathrm{lin}}\,e, \qquad
  a_{\mathrm{eq}} = -c_{\mathrm{lin}}\,\dot{e}
  $$

**为何在 SI 弧度制下引入尺度匹配 $c_{\mathrm{lin}}$？**
在角度制下取 $e_{\mathrm{switch}} = 1^\circ$ 时恰好有 $1^{r} = 1$，因此不缩放 $c$ 时滑模面在切换点连续；但换算为 SI 弧度（如 $e_{\mathrm{switch}} = 1^\circ \approx 0.01745\,\mathrm{rad}$）后，$0.01745^{21/27} \approx 0.0430 \neq 0.01745$，不缩放会导致 $s$ 在切换点产生约 $2.5\times$ 阶跃跳变。采用 $c_{\mathrm{lin}} = c\,e_{\mathrm{switch}}^{r-1}$ 后，左右极限严格相等（$c_{\mathrm{lin}} e_{\mathrm{switch}} = c\,e_{\mathrm{switch}}^r$），保证滑模面 $s(e,\dot{e})$ 全局 $C^0$ 连续；当关闭 FTSMC 或 $e_{\mathrm{switch}} = 1\,\mathrm{rad}$ 时自动退化为 $c_{\mathrm{lin}} = c$。

### 2.2 趋近律、边界层与死区

采用带边界层饱和函数的指数趋近律：

$$
\dot{s} = -k\,s - \epsilon\,\operatorname{sat}\!\left(\frac{s}{\phi}\right), \qquad
\operatorname{sat}(x) =
\begin{cases}
x, & |x| \le 1 \\
\operatorname{sgn}(x), & |x| > 1
\end{cases}
$$

滑模反馈力矩为：

$$
\tau_{\mathrm{smc}} =
\begin{cases}
0, & |e| < e_{\mathrm{eps}} \\
J_0\Bigl(\alpha_r + a_{\mathrm{eq}} - k\,s - \epsilon\,\operatorname{sat}(s/\phi)\Bigr), & |e| \ge e_{\mathrm{eps}}
\end{cases}
$$

死区 $|e| < e_{\mathrm{eps}}$ **仅清零 $\tau_{\mathrm{smc}}$**，名义阻力、已知负载与 LESO 抗扰补偿继续生效，避免存在恒定负载时在死区边界反复启停振荡。

---

## 3. 三阶位置型离散 ZOH 当前型 LESO

### 3.1 预测—校正方程（状态量纲：`[rad, rad/s, N·m]`）

取状态向量 $z = [\hat{\theta},\; \hat{\omega},\; \hat{d}_{\mathrm{res}}]^T$，第三状态直接取**残余扰动力矩（`N·m`）**，与阻尼、负载、执行器限幅保持统一量纲。

按照 Herbst & Madonski (2022) 的零阶保持（ZOH）**当前型观测器（Current Observer / Predictor-Corrector）**形式：

1. **首拍同步**：初始化或 `Reset()` 后的首拍直接置 $z_1 = \theta_m,\; z_2 = \omega_m,\; z_3 = 0$，避免启动瞬态创新尖峰。
2. **预测步**（利用上一控制周期实际施加力矩 $\tau_{\mathrm{used},k-1}$ 以及与输出端完全一致的上一拍外生阻力与已知负载）：
   $$
   a^-_{k-1}
   =
   \frac{\tau_{\mathrm{used},k-1} - \tau_{\mathrm{drag}}(\omega_{f,k-1}) - \ell_{\mathrm{known},k-1} + z_{3,k-1}}{J_0}
   $$
   $$
   z^-_{1,k} = z_{1,k-1} + h\,z_{2,k-1} + \frac{h^2}{2}\,a^-_{k-1}, \qquad
   z^-_{2,k} = z_{2,k-1} + h\,a^-_{k-1}, \qquad
   z^-_{3,k} = z_{3,k-1}
   $$
3. **校正步**（三重离散极点配置于 $p = e^{-\omega_o h}$，令 $q = 1 - p = -\operatorname{expm1}(-\omega_o h)$ 保证小步长数值精度）：
   $$
   \nu_k = \theta_{m,k} - z^-_{1,k}
   $$
   $$
   L_1 = 1 - p^3 = -\operatorname{expm1}(-3\omega_o h), \qquad
   L_2 = \frac{3q^2(2-q)}{2h}, \qquad
   L_3 = \frac{J_0 q^3}{h^2}
   $$
   $$
   z_{1,k} = z^-_{1,k} + L_1\nu_k, \qquad
   z_{2,k} = z^-_{2,k} + L_2\nu_k, \qquad
   z_{3,k} = \operatorname{clamp}\!\left(z^-_{3,k} + L_3\nu_k,\; \pm d_{\max}\right)
   $$

**关键设计权衡说明**：
- **为何用 ZOH 当前型而非前向 Euler 或预测型？** 前向 Euler 在 $\omega_o h \ge 1$ 时极点变号、$\omega_o h \ge 2$ 时发散；ZOH 预测型比当前型多出 1 拍测量延迟；ZOH 当前型对任意 $\omega_o h > 0$ 谱半径严格等于 $e^{-\omega_o h} < 1$，且支持变步长 $h$。
- **为何名义阻力作为外生共享项而非嵌入 $A_d$？** 控制端加 $+\tau_{\mathrm{drag}}$、观测器预测端减 $-\tau_{\mathrm{drag}}$，可严格杜绝双重补偿，并在任意 $B_0$ 与动基座 $\omega_f \neq \omega$ 工况下保持观测器误差矩阵 $(I - LC)A_d$ 的三重极点严格位于 $p = e^{-\omega_o h}$。
- **观测器抗饱和**：默认将上一拍**限幅后**的输出力矩 `u` 反馈给 LESO（或接受调用方传入的外部 `applied_torque_prev`），防止执行器饱和时观测器将饱和缺口误判为外部扰动。

### 3.2 组合控制律与稳定性直觉

总输出力矩为：

$$
\tau_{\mathrm{cmd},k}
=
\operatorname{clamp}\!\Bigl(
\tau_{\mathrm{smc},k}
+ \tau_{\mathrm{drag}}(\omega_{f,k})
+ \ell_{\mathrm{known},k}
- g\,z_{3,k},
\;\; \pm u_{\max}
\Bigr)
$$

在未饱和、固定滑模分支且边界层外，令 $V = \frac{1}{2}s^2$，代入组合控制律可得：

$$
\dot{s} = -k\,s - \epsilon\,\operatorname{sat}(s/\phi) + \frac{d_{\mathrm{res}} - g\hat{d}_{\mathrm{res}}}{J_0}
$$

理想滑模到达条件由覆盖总阻力与外扰缩小为覆盖**观测与建模残差**：

$$
J_0\epsilon > \sup\left|d_{\mathrm{res}} - g\hat{d}_{\mathrm{res}}\right|
$$

这允许在不牺牲抗扰能力的前提下降低滑模切换增益 $\epsilon$，从而缓解抖振。注意 $\epsilon$ 仍需覆盖启动瞬态、突发阶跃扰动、参数失配及执行器滞后期间的瞬时估计误差。

---

## 4. 整定与工程注意事项

1. **分阶段接入**：① 冻结纯 SMC 基线（`eso_gain = 0, B = 0, tau_c = 0`）；② 开启 LESO 只观测（`eso_gain = 0`），检查 `leso.z3` 符号、量级及无角度跨圈尖峰；③ 逐步提高 `eso_gain` 至 `1.0`，再引入已辨识的 `B, tau_c` 并按需下调 $\epsilon$。
2. **惯量失配非对称性**：离散延迟与执行器滞后下，**大幅高估名义惯量（$J_0 > J_a$，即低估 $b_0 = 1/J_0$）会迅速侵蚀闭环稳定裕度**；保守略估小 $J_0$ 则更稳健。
3. **连续角度与摩擦阈值**：输入角度必须连续展开（无 $\pm\pi$ 跳变）；库仑平滑阈值 $v_c$ 不宜过小，因为零速斜率 $\tau_{c,0}/v_c$ 过大会放大速度测量噪声。

---

## 5. 闭环消融基准结果

以下数据直接来自本项目 [`tests/sim_benchmark.cpp`](tests/sim_benchmark.cpp)（1 kHz 控制周期，1 ms 控制延迟，2 ms 一阶执行器滞后，IMU 噪声 $\sigma_\theta = 4\times 10^{-4}\,\mathrm{rad},\; \sigma_\omega = 0.015\,\mathrm{rad/s}$，$J = 0.008\,\mathrm{kg\cdot m^2},\; B = 0.015\,\mathrm{N\cdot m\cdot s/rad}$）：

### 场景 1：正弦跟踪 + 阶跃外扰（$0.6\,\mathrm{rad}\,@\,0.8\,\mathrm{Hz}$，$\tau_c = 0.08\,\mathrm{N\cdot m}$，$d_{\mathrm{ext}} = +0.25 / -0.20\,\mathrm{N\cdot m}$，$\omega_o = 150\,\mathrm{rad/s}$）

| 控制方案 | 跟踪 RMS 误差 | 峰值误差 | 力矩总变差 TV/s |
| --- | ---: | ---: | ---: |
| Pure SMC | `0.4314°` | `0.8366°` | `19.49` |
| SMC + Nominal Drag | `0.3731°` | `0.5909°` | `19.20` |
| SMC + Pure-Inertia LESO | `0.0652°` | `0.3883°` | `24.69` |
| **SMC + Nominal Drag + Residual LESO** | **`0.0548°`** | `0.3919°` | `24.42` |

### 场景 2：低速过零换向摩擦突刺（$d_{\mathrm{ext}} = 0$，$\tau_c = 0.12\,\mathrm{N\cdot m}$，$\omega_o = 100\,\mathrm{rad/s}$）

| 控制方案 | 跟踪 RMS 误差 | 峰值误差 | 力矩总变差 TV/s |
| --- | ---: | ---: | ---: |
| Pure SMC | `0.2947°` | `0.3273°` | `19.28` |
| SMC + Pure-Inertia LESO | `0.0486°` | `0.2454°` | `20.55` |
| **Nominal Drag (100%) + Residual LESO** | **`0.0077°`** | **`0.0461°`** | `20.18` |
| Nominal Drag (50% 估小) + Residual LESO | `0.0260°` | `0.1443°` | `19.97` |
| Nominal Drag (150% 估大) + Residual LESO | `0.0233°` | `0.1221°` | `20.53` |

### 场景 3：动基座摩擦速度坐标对照（父轴 $\dot{\psi} = 2.0\,\mathrm{rad/s}$，$\tau_c = 0.12\,\mathrm{N\cdot m}$，$\omega_o = 100\,\mathrm{rad/s}$）

| 控制方案 | 跟踪 RMS 误差 | 峰值误差 | 力矩总变差 TV/s |
| --- | ---: | ---: | ---: |
| Pure-Inertia LESO | `0.0055°` | `0.0215°` | `20.54` |
| Nominal Drag（误用惯性角速度 $\omega$） | `0.0484°` | `0.2543°` | `20.29` |
| **Nominal Drag（正确关节相对速度 $\dot{q}$）** | **`0.0048°`** | **`0.0168°`** | `20.35` |

---

## 6. 参考文献

1. G. Herbst & R. Madonski, *"Tuning and Implementation Variants of Discrete-Time ADRC,"* [arXiv:2211.07309v2](https://arxiv.org/abs/2211.07309v2), 2022.
2. G. Herbst, *"Transfer Function Analysis and Implementation of Active Disturbance Rejection Control,"* *Control Theory and Technology*, 2021, [DOI: 10.1007/s11768-021-00031-5](https://doi.org/10.1007/s11768-021-00031-5) · [arXiv:2011.01044v3](https://arxiv.org/abs/2011.01044v3).
3. G. Herbst, *"Practical Active Disturbance Rejection Control: Bumpless Transfer, Rate Limitation and Incremental Algorithm,"* [arXiv:1908.04610v1](https://arxiv.org/abs/1908.04610v1), 2019.
4. W.-H. Chen, J. Yang, L. Guo, & S. Li, *"Disturbance-Observer-Based Control and Related Methods—An Overview,"* *IEEE Trans. Industrial Electronics*, 63(2), 1083–1095, 2016, [DOI: 10.1109/TIE.2015.2478397](https://doi.org/10.1109/TIE.2015.2478397).
5. C. Canudas de Wit, H. Olsson, K. J. Åström, & P. Lischinsky, *"A New Model for Control of Systems with Friction,"* *IEEE Trans. Automatic Control*, 40(3), 419–425, 1995, [DOI: 10.1109/9.376053](https://doi.org/10.1109/9.376053).
6. X. Che, D. Tian, P. Jia, Y. Gao, & Y. Ren, *"Terminal Sliding Mode Control with a Novel Reaching Law and Sliding Mode Disturbance Observer for Inertial Stabilization Imaging Sensor,"* *Sensors*, 20(11), 3107, 2020, [DOI: 10.3390/s20113107](https://doi.org/10.3390/s20113107).
7. X. Wang, B. Wang, H. Ye, K. Liu, & W. Hua, *"Backstepping Sliding Mode Control for Turntable Friction Compensation Using Stribeck Model and Extended State Observer,"* *IEEE CIEEC*, 3039–3044, 2022, [DOI: 10.1109/CIEEC54735.2022.9846836](https://doi.org/10.1109/CIEEC54735.2022.9846836).
8. H. Li & J. Yu, *"Anti-Disturbance Control Based on Cascade ESO and Sliding Mode Control for Gimbal System of Double Gimbal CMG,"* *IEEE Access*, 8, 5644–5654, 2020, [DOI: 10.1109/ACCESS.2019.2963079](https://doi.org/10.1109/ACCESS.2019.2963079).
