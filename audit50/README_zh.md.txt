# WTBTB60 — 一体化背靠背（BTB）变流器自定义模型说明

> **1MW 高空风力发电系统（S500 机型，多机等效并联）背靠背一体化机电暂态模型**
>
> 对齐论文《高空风能发电系统多时间尺度动态建模与参数辨识》（杨焌棋 5.30 初稿）第 2/3/4 章。
> 支持 **PSS/E 35.5 与 36.2 双版本**，均已编译出 `dsusr.dll` 并在对应版本实测通过
> 2 ms 步长无故障稳定 + 三相短路穿越验证。
>
> **当前模型布局：`IC=1 IT=1 NI=6 NC=42 NS=9 NV=34`**
> （能量分布层次1+2+3 + 额定功率限幅已全部并入，见 §8/§9。）

---

## 目录

1. [模型概述](#1-模型概述)
2. [物理链路](#2-物理链路)
3. [气动模型](#3-气动模型)
4. [MPPT 与机侧控制](#4-mppt-与机侧控制)
5. [机侧双工况（rect_mode）](#5-机侧双工况rect_mode)
6. [直流环节与 chopper](#6-直流环节与-chopper)
7. [网侧换流器与 LVRT](#7-网侧换流器与-lvrt)
8. [能量分布三层（风廓线 / 高度寻优 / 湍流）](#8-能量分布三层风廓线--高度寻优--湍流)
9. [额定功率限幅（区域3 等效变桨）](#9-额定功率限幅区域3-等效变桨)
10. [状态方程汇总](#10-状态方程汇总)
11. [数据结构与记录格式](#11-数据结构与记录格式)
12. [关键参数默认值与标定点](#12-关键参数默认值与标定点)
13. [文件清单](#13-文件清单)
14. [标定](#14-标定)
15. [编译](#15-编译)
16. [验证结论](#16-验证结论)
17. [已知踩坑](#17-已知踩坑)

---

## 1. 模型概述

`WTBTB60` 把 **机侧换流器、直流环节、chopper、网侧换流器、LVRT** 全部写进同一个 USER
自定义模型，形成「机侧 + 直流 + 网侧全闭环」的一体化背靠背模型。

核心特点：

- **对外只有一个网侧电流注入接口**（T-entry `TTBTB60`，coordinated call 网络电流注入），
  机侧 / 直流 / 网侧都在模型内部闭环，**机侧不存在交流孤岛，因此并网点（PCC）无需 swing 平衡节点**，
  一台模型即一台完整风机，可直接多机并列接入。
- **气动**：转矩系数 CT 插值表（S500 涵道式机型平台特性，非 Heier 经验 Cp）。
- **MPPT**：最优叶尖速比法（`λ_opt = 8.75`）+ 转速外环 PI + 电流内环一阶滞后。
- **机侧双工况**：可控整流（MPPT + 弱磁）或 二极管不控整流（平均值模型）。
- **直流 + chopper**：`C_dc` 电容 + 平滑泄放 chopper（无滞环）。
- **网侧**：控 `V_dc` + `Q`，含 **LVRT** 低压限功 + 无功支撑。
- **可选气动-电气耦合**：俯仰角二阶系统 + 等效风速修正（默认关）。
- **能量分布三层**（2026-11-17/18 加入，见 §8）：
  层次1 风廓线幂律 + 密度随高度递减；层次2 高度状态 + 风功率密度升降寻优；
  层次3 湍流脉动（确定性谐波叠加）+ Weibull 风速分布统计。
- **额定功率限幅**（区域3 等效变桨，见 §9）：风速超额定后按 `P_rated/P_aero_raw` 削减转矩，
  把捕获功率钳在 1 MW。

### 与旧版 WTPMSG60 的区别

旧版 `WTPMSG60`（已归档至 `legacy_pmsg/`）是「定速并网」PMSG：转速被电网锁在同步速，
气动功率靠功角 `δ_e` 调节，无变流器、无 MPPT。`WTBTB60` 则让转子**真实变速积分**，
机侧功率经直流电容到网侧换流器，`H`/`D` 重新成为真实物理量。

---

## 2. 物理链路

```
风速(随高度z) → 气动(CT 插值) → PMSG(变速) → 机侧换流器(MPPT+弱磁 / 二极管) → 直流(C_dc + chopper)
   (层次1+3)      (层次1密度缩放)                                     │
                                                                       ▼
电流注入 PCC ←────────────────────────────── 网侧换流器(控 V_dc + Q, LVRT)
```

1MW 等效并联规则（论文 S500 单台 ~20 kW，N=50 台并联）：

| 量 | 规则 | 等效值 |
|---|---|---|
| 电压等级 / 反电动势 | 不变 | 1600 V 线电压峰值 |
| 转速 | 不变 | 7500 rpm |
| 阻抗 Rs / Ld / Lq | ÷ N | Rs=0.002 Ω，Ld=Lq=0.05 mH |
| 惯量 J | × N | 1.0 kg·m² |
| 转矩系数 CT 表 | × N | 见 §3 |

极对数 P = 5，额定 1 MW。

---

## 3. 气动模型

对齐论文 2.2.1（式 2.4/2.5）。转矩系数 CT **仅与叶尖速比 λ 有关**（定桨距 β=0）：

```
Tm   = CT(λ) · v²          （发电机高速侧驱动转矩）
λ    = ωm · R_eff / v      （折算到高速侧的叶尖速比）
R_eff = R / G              （折算到发电机高速侧的等效半径，0.15 m）
```

CT 表由论文表 2.3 静态出力反推（12.5 m/s 风速，含 S500 涵道式**平台特性**），共 17 个离散点
线性插值。传统 Heier 经验 Cp 公式对涵道式 S500 不适用（论文已论证），故弃用。

> CT 表数据与插值实现见 `wt_btb_core.f90` 的 `LAM_TAB` / `CT_TAB` / `btb_ct()`。

**能量分布层次1 的高度依赖（2026-11-17 加入）**：气动转矩按当前高度空气密度缩放——

```
rho(z) = rho0 − k_rho·z            （线性密度递减，k_rho=1.194e-4，下限钳 0.05·rho0）
v(z)   = v_ref·(z/z_ref)^shear     （风廓线幂律，shear≈1/7）
T_drive = (rho(z)/rho0) · CT(λ) · v(z)²
```

CT 表在标准海平面密度 `rho0=1.225` 下标定，故按 `rho(z)/rho0` 缩放。（风廓线/密度/湍流详见 §8。）

**可选气动-电气耦合**（ICON `coupling=1`，默认 0）：
俯仰角二阶系统（论文 4.3.3）+ 等效风速修正（论文 4.4.1，每偏离来流 10° 等效风速 +1%）。

---

## 4. MPPT 与机侧控制

对齐论文 2.3.1.1（MPPT）+ 2.4.2（转速外环 PI）。可控整流（`rect_mode=1`）控制链：

```
ω_ref  = λ_opt · v / R_eff                      （最优叶尖速比法，λ_opt=8.75）
e_ω    = ωm − ω_ref                             （负反馈，转速偏高→增大制动转矩 iq）
iq_ref = Kp_w · e_ω + Ki_w · x_w                （转速外环 PI）
d(iq)/dt = (iq_ref − iq) / T_i                  （电流内环一阶滞后，T_i=5 ms）
```

弱磁控制（论文 2.3.3）：当 `ωe·ψf > Vdc/√3` 时，`id_ref = (Vdc/√3 − ωe·ψf)/(ωe·Ld) < 0` 降磁链，
否则 `id_ref = 0`。表贴式（Ld=Lq）电磁转矩 `Te = 1.5·P·ψf·iq`。

dq 电压与电磁功率（发电机惯例，发出为正）：

```
ud = Rs·id − ωe·Lq·iq
uq = Rs·iq + ωe·Ld·id + ωe·ψf        （ωe = P·ωm）
Pe = 1.5·(ud·id + uq·iq)             Pcu = 1.5·Rs·(id² + iq²)
```

---

## 5. 机侧双工况（rect_mode）

| rect_mode | 工况 | 模型 | 说明 |
|---|---|---|---|
| 1（默认） | 可控整流 | MPPT 转速 + 转速外环 PI + 电流内环一阶滞后 + 弱磁 | 论文 2.3.3 / 3.3.1 机电暂态简化 |
| 2 | 不控整流 | 二极管平均值模型 | 论文 3.2.2/3.2.3 |

不控整流（rect_mode=2）：

```
Vdc = α·V_LLN_peak − (3/π)·ωe·Ls·Idc            （α=1.660，式 3.22）
Te  = (3/√2)·β·P·ψf·Idc − (3/√6)·β·P·Ls·Idc²   （β=0.840，式 3.23）
```

给定 `ωm` 与 `Vdc` 反解 `Idc`（二极管截止时 `Idc=0`），再求 `Te`/`Pe`。

---

## 6. 直流环节与 chopper

```
C_dc · V_dc · dV_dc/dt = Pe − P_gsc − P_chopper
```

chopper 平滑泄放（无滞环，避免开关振荡）：

```
P_chopper = V_dc²/R_chop · clamp((V_dc − V_chop_off)/(V_chop_on − V_chop_off), 0, 1)
```

`V_chop_on = 2200 V`（1.10 pu）、`V_chop_off = 2060 V`（1.03 pu）、`R_chop = 4 Ω`
（1 MW @ 2 kV 全泄放）。

---

## 7. 网侧换流器与 LVRT

```
P_gsc = Kp_vdc·(V_dc − V_dc_ref) + Ki_vdc·x_pi      dx_pi/dt = V_dc − V_dc_ref
Q_gsc = Q_ref
```

**LVRT**（并网点电压 `V_pcc < V_lvrt = 0.90 pu` 时）：

```
P_gsc = min(P_gsc, P_lvrt_max · (V_pcc/V_lvrt))     （故障期限有功）
Q_gsc = Q_ref + K_lvrt·(V_lvrt − V_pcc)             （无功支撑）
```

`V_pcc → 0` 时 `P_gsc → 0`，盈余功率由 chopper 吸收，`V_dc` 不越限。

---

## 8. 能量分布三层（风廓线 / 高度寻优 / 湍流）

2026-11-17/18 加入，把「高空」特色（风随高度变化、最优运行高度、湍流统计）显式并入模型。

### 8.1 层次1：风廓线幂律 + 密度随高度递减

```
rho(z) = rho0 − k_rho·z            k_rho = 1.194e-4 kg/(m³·m)
v(z)   = v_ref·(z/z_ref)^shear     shear = 1/7（幂律风切变）
```

CT 表在 `rho0=1.225` 下标定，气动转矩按 `rho(z)/rho0` 缩放（见 §3）。
CON 存的是**参考高度风速** `v_ref`（由运行高度 `z_op` 处风速反推：`v_ref = v_wind·(z_op/z_ref)^(−shear)`）。

### 8.2 层次2：高度状态 + 风功率密度升降寻优

风功率密度（WPD）`WPD(z) = ½·rho(z)·v(z)³` 在最优高度 `z*` 处取极大：

```
z* = 3·shear·rho0 / (k_rho·(1 + 3·shear))   （dWPD/dz = 0）
≈ 3.08 km（默认参数）
```

`opt_z=1` 时高度状态 `z`（STATE K+7）以一阶惯性向 `z*` 爬升：

```
tau_z · dz/dt = z* − z        （垂直惯性时间常数 tau_z=60 s）
```

到达高度上下限（`z_min`/`z_max`）且继续越界时停住。`opt_z=0` 时 `z` 固定在 `z_op`。

### 8.3 层次3：湍流脉动 + Weibull 统计

**湍流强度随高度衰减**（IEC 经验公式）：

```
I(z) = i_ref·(z_ref/z)^(1/7)
```

**确定性谐波叠加湍流脉动**（`turb_mode=1` 时，可复现、适合 PSS/E 动态）：

```
v_turb(t) = I(z)·v_mean·√(2/N) · Σ_{k=1..N} sin(2π·f_k·t + φ_k)     N = 8
f_k ∈ [turb_f_min, turb_f_max] 对数等距，相位 φ_k 固定
```

脉动 RMS = `I(z)·v_mean`。有效风速 `v_eff = v_geo + v_turb`（`turb_mode=0` 时 `v_turb=0`，
向后兼容）。时间状态 `t`（STATE K+8，`dt/dt=1`）供谐波相位使用。

**Weibull 风速分布采样**（场景生成，`calibrate_btb.py` 侧）：

```
F(v) = 1 − exp(−(v/A)^k)      v = A·(−ln(1−u))^(1/k)，u~U(0,1)
E[v] = A·Γ(1 + 1/k)           A = v_mean / Γ(1 + 1/k)（weibull_from_mean）
```

`weibull_sample(k, A, n, seed)` 生成以 `v_mean` 为均值的风速场景，作 `calibrate(vwind=...)` 输入。

---

## 9. 额定功率限幅（区域3 等效变桨）

层次2 高度寻优后，3 km 处风功率密度比 500 m 高约 60%，MPPT 会把捕获功率推到超额定
（实测 `Pe` 从 1.04 MW 爬到 ~1.67 MW）。额定功率限幅在**可控整流 MPPT 工况**
（`rect_mode=1` 且 `pitch_mode=1`）下，用**转矩削减系数**等效变桨，把捕获功率钳在额定：

```
若 P_aero_raw > P_rated：
    k_pitch = P_rated / P_aero_raw          （等效增大桨距角、降低 Cp）
    T_drive = T_drive · k_pitch
    P_aero  = P_rated
```

稳态等价于「转速环仍控 `ω → min(ω_opt, ω_rated)`，电磁转矩自动 = `P_rated/ω`」。
`omega_rated = 785.398 rad/s`（7500 rpm）为额定转速上限。
实测：`opt_z=1` 爬升后 `pitch_mode=0` 时 `Pe≈1.67 MW`，`pitch_mode=1` 时 `Pe≈1.0016 MW`（限幅系数 `k_pitch≈0.61`）。

> 该实现用 `k_pitch` 代替变桨角，**无需 Cp-λ-β 曲面**，稳态等价；代价是丢失了变桨的动态过程。

---

## 10. 状态方程汇总

**9 个状态**：`ωm, V_dc, x_pi, x_w, θ, θ̇, iq, z, t`

```
x(1) ωm   :  J·dωm/dt = T_drive − Te − B·ωm
x(2) V_dc :  C_dc·V_dc·dV_dc/dt = Pe − P_gsc − P_chopper
x(3) x_pi :  dx_pi/dt = V_dc − V_dc_ref           （网侧 V_dc PI 积分）
x(4) x_w  :  dx_w/dt = ωm − ω_ref                 （转速外环 PI 积分）
x(5) θ    :  dθ/dt = θ̇                            （俯仰角，仅 coupling=1）
x(6) θ̇    :  dθ̇/dt = b0·v² − a1·θ̇ − a2·θ         （俯仰二阶，仅 coupling=1）
x(7) iq   :  d(iq)/dt = (iq_ref − iq)/T_i         （电流内环一阶滞后）
x(8) z    :  tau_z·dz/dt = z* − z                 （高度寻优，仅 opt_z=1）
x(9) t    :  dt/dt = 1                            （仿真时钟，供层次3 湍流）
```

不控整流（rect_mode=2）时 `x(4)`、`x(7)` 恒为 0（无转速环/电流环）。

---

## 11. 数据结构与记录格式

USRMDL 记录（POM 第 18 章）：`BUSID 'USRMDL' ID 'WTBTB60' IC IT NI NC NS NV`

**本模型：`IC=1  IT=1  NI=6  NC=42  NS=9  NV=34`**（T-entry `TTBTB60`，`IT=1` coordinated call）。

### 11.1 ICON（6 个）

| # | 符号 | 含义 | 默认 |
|---|---|---|---|
| 1 | pole_pairs | 极对数 | 5 |
| 2 | rect_mode | 机侧工况：1=可控整流 2=不控整流 | 1 |
| 3 | coupling | 气动-电气耦合：0=关 1=开 | 0 |
| 4 | opt_z | 高度寻优：0=固定高度 1=能量密度寻优 | 0 |
| 5 | pitch_mode | 额定功率限幅：0=关 1=等效变桨 | 0 |
| 6 | turb_mode | 湍流脉动：0=关 1=确定性谐波叠加 | 0 |

### 11.2 CON（42 个）

| # | 符号 | 含义 | 单位 | 默认值 |
|---|---|---|---|---|
| 1 | Rs | 定子电阻 | Ω | 0.002 |
| 2 | Ld | d 轴电感 | H | 5e-5 |
| 3 | Lq | q 轴电感 | H | 5e-5 |
| 4 | ψf | 永磁磁链 | Wb | 0.2352 |
| 5 | J | 发电机惯量 | kg·m² | 1.0 |
| 6 | B | 机械阻尼 | N·m/(rad/s) | 0 |
| 7 | ρ0 | 海平面空气密度（CT 表基准） | kg/m³ | 1.225 |
| 8 | R_eff | 折算高速侧等效半径 R/G | m | 0.15 |
| 9 | v_ref | 参考高度风速（由 z_op 处风速反推） | m/s | 7.148 |
| 10 | C_dc | 直流电容 | F | 0.01 |
| 11 | V_dc_ref | 直流电压参考 | V | 2000 |
| 12 | R_chop | chopper 电阻 | Ω | 4.0 |
| 13 | V_chop_on | chopper 开通阈值 | V | 2200 |
| 14 | V_chop_off | chopper 关断阈值 | V | 2060 |
| 15 | Kp_vdc | 直流电压 PI 比例 | W/V | 1000 |
| 16 | Ki_vdc | 直流电压 PI 积分 | W/(V·s) | 10000 |
| 17 | Q_ref | 网侧无功参考 | var | 0 |
| 18 | V_lvrt | LVRT 电压阈值 | pu | 0.90 |
| 19 | K_lvrt | LVRT 无功支撑增益 | var/pu | 5e5 |
| 20 | P_lvrt_max | LVRT 有功上限 | W | 2e5 |
| 21 | I_max | 换流器电流限幅 | pu | 1.1 |
| 22 | **Kp_w** | **转速外环比例** | A/(rad/s) | **10** |
| 23 | **Ki_w** | **转速外环积分** | A/(rad/s²) | **220** |
| 24 | T_i | 电流内环时间常数 | s | 5e-3 |
| 25 | α | 二极管整流电压系数 | — | 1.660 |
| 26 | β | 二极管整流转矩系数 | — | 0.840 |
| 27 | a1 | 俯仰二阶阻尼 | — | 0.015779 |
| 28 | a2 | 俯仰二阶刚度 | — | 0.000749 |
| 29 | b0 | 俯仰风速激励 | — | −2.8e-5 |
| 30 | k_veff | 等效风速增益 | 1/度 | 0.001 |
| 31 | z_ref | 风廓线参考高度 | m | 10 |
| 32 | z_op | 运行高度（层次1 固定 / 层次2 初值） | m | 500 |
| 33 | shear | 风切变指数 α（幂律） | — | 1/7≈0.1429 |
| 34 | k_rho | 空气密度递减率 | kg/(m³·m) | 1.194e-4 |
| 35 | tau_z | 高度寻优惯性时间常数 | s | 60 |
| 36 | z_min | 高度下限 | m | 10 |
| 37 | z_max | 高度上限 | m | 8000 |
| 38 | P_rated | 额定电磁功率 | W | 1e6 |
| 39 | omega_rated | 额定转速（7500 rpm） | rad/s | 785.398 |
| 40 | i_ref | 参考高度湍流强度 | — | 0.10 |
| 41 | turb_f_min | 湍流谱下限频率 | Hz | 0.05 |
| 42 | turb_f_max | 湍流谱上限频率 | Hz | 1.0 |

> ⚠️ **Kp_w / Ki_w 必须用论文第 37 页最终值 10 / 220**，不得用旧值 500 / 11000（2 ms 失稳元凶，见 §17）。

### 11.3 STATE（9 个）

| # | 符号 | 含义 | 单位 |
|---|---|---|---|
| 1 | ωm | 发电机机械角速度 | rad/s |
| 2 | V_dc | 直流电压 | V |
| 3 | x_pi | 网侧 V_dc PI 积分 | V·s |
| 4 | x_w | 转速外环 PI 积分 | rad |
| 5 | θ | 俯仰角 | deg |
| 6 | θ̇ | 俯仰角速率 | deg/s |
| 7 | iq | 电流内环滞后状态 | A |
| 8 | z | 运行高度（层次2 状态） | m |
| 9 | t | 仿真时钟（层次3 湍流相位） | s |

### 11.4 VAR（34 个）

| # | 符号 | 含义 | # | 符号 | 含义 |
|---|---|---|---|---|---|
| 1 | id | d 轴电流 (A) | 18 | — | 占位（0） |
| 2 | iq | q 轴电流 (A) | 19 | omega_ref | 转速参考 (rad/s) |
| 3 | Te | 电磁转矩 (N·m) | 20 | id_ref | d 轴电流参考 (A) |
| 4 | Pe | 机侧功率 (W) | 21 | iq_ref | q 轴电流参考 (A) |
| 5 | Pcu | 铜耗 (W) | 22 | Idc | 二极管直流电流 (A) |
| 6 | T_drive | 气动驱动转矩 (N·m) | 23 | theta | 俯仰角 (deg) |
| 7 | lambda | 叶尖速比 | 24 | v_eff | 有效风速 (m/s) |
| 8 | P_aero | 气动功率 (W) | 25 | CT | 转矩系数 (N·m·s²/m²) |
| 9 | P_gsc | 网侧有功 (W) | 26 | rho | 当前高度空气密度 (kg/m³) |
| 10 | Q_gsc | 网侧无功 (var) | 27 | v_geo | 几何风速 (m/s) |
| 11 | P_chopper | chopper 功率 (W) | 28 | z | 运行高度 (m) |
| 12 | f_e | 电频率 (Hz) | 29 | z_star | 最优高度 (m) |
| 13 | residual | 功率平衡残差 (W) | 30 | WPD | 风功率密度 (W/m²) |
| 14–17 | — | 占位（0） | 31 | k_pitch | 额定限幅系数 |
| — | — | — | 32 | P_aero_raw | 限幅前气动功率 (W) |
| — | — | — | 33 | v_turb | 湍流脉动 (m/s) |
| — | — | — | 34 | I_z | 湍流强度 |

---

## 12. 关键参数默认值与标定点

标定点（`calibrate_btb.py`，`vwind=12.5 m/s @ z_op=500 m`，`opt_z=0`，1MW 等效尺度）：

| 量 | 可控整流（rect_mode=1） | 不控整流（rect_mode=2, Vdc_ref=1400） |
|---|---|---|
| λ | 8.7500 | 9.3832 |
| CT | 9.613 | 8.757 |
| ωm | 729.167 rad/s | 781.935 rad/s |
| f_e | 580.25 Hz | 622.24 Hz |
| T_drive | 1428.8 N·m | 1301.6 N·m |
| P_aero | 1.0418 MW | 1.0178 MW |
| iq | 810.0 A | —（二极管） |
| Pe | 1.0438 MW | 0.9484 MW |
| V_dc | 2000 V | 1400 V |
| P_gsc | 1.0438 MW | 0.9484 MW |
| H_eq | 0.266 s | 0.306 s |

能量分布标定点（`z_op=500 m`，两工况相同）：

| 量 | 值 | 说明 |
|---|---|---|
| rho(500m) | 1.1653 kg/m³ | =1.225 − 1.194e-4×500 |
| v_ref(10m) | 7.148 m/s | =12.5/(500/10)^(1/7) |
| z* | 3078 m | 风功率密度最优高度 |
| WPD(500m) | 1138.0 W/m² | ½ρv³ |

DYR 记录示例（bus 50，machine 1，可控整流）：

```
50 'USRMDL' '1' 'WTBTB60' 1 1 6 42 9 34
5 1 0 0 0 0
0.002 5e-5 5e-5 0.2352 1 0 1.225 0.15 7.148 0.01 2000 4 2200 2060 \
1000 10000 0 0.9 500000 200000 1.1 10 220 0.005 1.66 0.84 \
0.015779 0.000749 -2.8e-5 0.001 10 500 0.142857 1.194e-4 60 10 8000 \
1000000 785.398 0.10 0.05 1.0 /
```

---

## 13. 文件清单

整理后目录结构（`Cases/HAWG/custom_model/V36/`）：

```
V36/
├── wt_btb_core.f90        # 核心物理模块（纯 Fortran，无 PSS/E 依赖，含能量分布三层）
├── WTBTB60.f90            # PSS/E 36.2 接口（USE PSSDM, VINDP）
├── WTBTB60_35.f90         # PSS/E 35.5 接口（INCLUDE 'COMON4.INS'）
├── calibrate_btb.py       # 标定脚本（纯 Python，反推自洽 CON，含 Weibull 采样）
├── build_dsusr_36.sh      # 一键编译 36.2 dsusr.dll
├── build_dsusr_35.sh      # 一键编译 35.5 dsusr_35.dll
├── dsusr.def              # DLL 导出表
├── dsusr.dll              # 36.2 编译产物（导出 WTPMSG60/WTBTB60 等）
├── dsusr_35.dll           # 35.5 编译产物
├── libifcoremd.dll        # Intel Fortran 运行时（动态 CRT 依赖）
├── libmmd.dll             # Intel Fortran 运行时（动态 CRT 依赖）
├── README_zh.md           # 本文档
├── 使用说明_新手向.md      # 新手科普向使用说明
├── legacy_pmsg/           # 旧版 WTPMSG60（定速并网 PMSG + Heier Cp）全套
└── archive/               # 备份(.bak) + 编译中间产物(.obj/.mod) + 过时脚本
```

- `legacy_pmsg/`：旧版 `WTPMSG60` 模型源码、标定/验证脚本与最小算例 `.sav`。构建脚本仍会把它
  一并编进 `dsusr.dll`（导出 `WTPMSG60`/`TTPMSG60` 符号，供兼容/对比），故不可删除。
- `archive/`：历史备份（`.bak`）、编译中间产物（`.obj`/`.mod`/`__genmod.*`，重编译会自动在构建目录再生）、
  过时脚本。

> 运行/验证脚本与算例 `.sav` 位于 `D:\software\dsusr_load36\`（纯 ASCII 路径，规避中文路径破坏 MSVC）。
> 该目录开发过程中积累的临时诊断产物已归入其 `_archive/` 子目录。

---

## 14. 标定

```bash
cd V36
python calibrate_btb.py          # 打印两种工况标定点 + DYR 记录
```

```python
from calibrate_btb import calibrate, record, diagnose

pt = calibrate(vwind=12.5, rect_mode=1)                 # 可控整流（MPPT+弱磁）
pt = calibrate(rect_mode=2, vdc_ref=1400)               # 不控整流（二极管）
pt = calibrate(opt_z=1, tau_z=60.0)                     # 开启高度寻优
pt = calibrate(pitch_mode=1)                            # 开启额定功率限幅
pt = calibrate(turb_mode=1, i_ref=0.14,
               turb_f_min=0.2, turb_f_max=2.0)          # 开启湍流脉动
print(record(50, "1", pt))                              # 生成 bus 50 machine 1 的 DYR 记录
print(diagnose(pt))
```

### 14.1 任意容量标定（n_units 等效并联缩放）

BTB 用 `n_units`（S500 单机等效并联台数）做容量标定。基准 `n_units=50` 对应 1MW
（标定稳态 `Pe≈1.04 MW @ 12.5 m/s`），`Pe` 与 `n_units` **严格线性**，因此要把一台
大容量机器 1:1 等效成一台 BTB，只需反推台数：

```python
base = calibrate(vwind=12.5, rect_mode=1, n_units=50)   # Pe≈1.0438 MW
n = 50.0 * 570.0 / (base['pe'] / 1e6)                   # 目标 570MW -> n≈27304 台
pt = calibrate(vwind=12.5, rect_mode=1, n_units=n)      # 等效 570MW 的 BTB
```

缩放时 `k = n_units/50`，对标定参数做**完整等效并联缩放**（缺一不可，否则故障穿越发散）：
`Rs/Ld/Lq ÷k`、`J ×k`、`CT 表 ×k`、`P_rated ×k`，以及直流/网侧功率尺度
`C_dc ×k、R_chop ÷k、Kp_vdc ×k、Ki_vdc ×k、P_lvrt_max ×k`。`q_ref` 是运行点设定不随容量缩放。

**一键替换工具** `replace_awe.py` 已内置此能力：`scan` 不再有「偏大」标签，
`replace` 默认按原机器出力 P 反推 `n_units`，也可 `--prated` 显式指定：

```bash
python replace_awe.py scan    /path/to/xxx.sav                 # 全部标「可换」
python replace_awe.py replace /path/to/xxx.sav --bus 38 --prated 570 --check
```

**动态闭环已实测通过**：bus38（原 570MW）标定成 570MW BTB 后 `strt_2` 闭合、潮流收敛。

Weibull 场景采样：

```python
from calibrate_btb import weibull_from_mean, weibull_sample
k, A = weibull_from_mean(12.5, k=2.0)     # 由平均风速反推尺度参数 A≈14.10
samples = weibull_sample(k, A, n=1000, seed=42)   # 采样 1000 个风速场景
```

标定逻辑与 `wt_btb_core.btb_init` 严格一致：可控整流直接取 MPPT 稳态
`ωm = λ_opt·v/R_eff`（含 `omega_rated` 上限），由机械平衡反推 `iq`，`x_w = iq/Ki_w`、
`x_pi = Pe/Ki_vdc`；不控整流用 Newton 迭代求解机械平衡转速。输入 `vwind` 视为
运行高度 `z_op` 处风速，层次1 由 `z_op` 反推 `v_ref` 存 CON。

---

## 15. 编译

编译产物为 PSS/E 动态模型 DLL。需 Intel oneAPI Fortran（ifx）+ MSVC Build Tools 2022。

```bash
cd V36
bash build_dsusr_36.sh    # 产出 dsusr.dll（36.2）
bash build_dsusr_35.sh    # 产出 dsusr_35.dll（35.5）
```

| 项 | 36.2（`build_dsusr_36.sh`） | 35.5（`build_dsusr_35.sh`） |
|---|---|---|
| 接口源 | `WTBTB60.f90`（`USE PSSDM`） | `WTBTB60_35.f90`（`INCLUDE 'COMON4.INS'`） |
| 旧版 PMSG 源 | `legacy_pmsg/WTPMSG60.f90` + `wt_pmsg_core.f90` | `legacy_pmsg/WTPMSG60_35.f90` + `wt_pmsg_core.f90` |
| 链接库 | `pssdm.lib` | `PSSENG.LIB PTIUTILS.LIB CRUTCH.LIB DSMDL.LIB DSTBL.LIB` |
| 产物 | `dsusr.dll` | `dsusr_35.dll` |

编译后把 `dsusr.dll` + `libifcoremd.dll` + `libmmd.dll` 放到运行工作目录（35.5 需
`psspy.addmodellibrary('dsusr_35.dll')` 显式加载）。

> ⚠️ 构建脚本用**动态 CRT**（`/libs:dll`），因此产物依赖 `libifcoremd.dll`/`libmmd.dll`（已一并拷贝）。
> 若改用静态 CRT（`/libs:static`）可去掉该依赖，DLL 更自包含。

---

## 16. 验证结论

全部实测通过（运行目录 `D:\software\dsusr_load36\`，隔离目录 `D:\software\dsusr_btb36\`）。

### 16.1 隔离物理自洽（纯 Python，无 PSS/E）

`_sim_final.py`：稳态 `f(x0)=0` 精确成立；显式欧拉 @2 ms 无扰动回稳。

### 16.2 PSS/E 双版本动态验证

| 版本 | 脚本 | 结果 |
|---|---|---|
| 36.2 | `verify_btb_min.py` | `strt_2 ierr=0`、无故障 `run(0→1s) ierr=0`、bus2 三相短路穿越通过 |
| 35.5 | `verify_btb_35.py` | `addmodellibrary ierr=0`、`strt_2 ierr=0`、`run ierr=0`、bus2 穿越通过 |
| 36.2 | `verify_btb_bus50.py` | bus50（PCC 点）三相短路穿越通过 |

### 16.3 bus50 短路 LVRT 行为（`verify_btb_bus50.py`）

故障期间：`V_pcc→0.0012 pu`、`P_gsc` 被 LVRT 限到 ~0、`Q_gsc` 注入 0.449 Mvar 无功支撑、
`P_chopper` 泄放 1.09 MW 使 `V_dc` 封顶 2188 V（<2200 阈值）、`valid=1 / err=0` 全程有效；
清除后约 0.9 s 恢复 `V_dc=2000 V、P_gsc` 稳态。

### 16.4 能量分布三层 + 额定限幅（`verify_btb_energy.py` / `verify_btb_layer3.py`）

- **层次1**（`opt_z=0`）：z 恒定 500 m，`rho=1.1653`、`v_geo=12.5`、`WPD=1138`、`Pe=1.0438 MW` —— 向后兼容正确。
- **层次2**（`opt_z=1`，`tau_z=30s` 加速演示）：z 从 500 m 一阶爬升到 `z*=3078 m`，与解析
  `z(t)=z*−(z*−z0)e^(−t/tau_z)` 逐点吻合（误差<0.1%）；WPD 1138→1825 W/m²（+60%）。
- **额定限幅**（`pitch_mode=1`）：爬升后 `Pe` 从 ~1.67 MW 钳到 ~1.0016 MW（`k_pitch≈0.61`）。
- **层次3**（`turb_mode=1`）：36.2 与 35.5 双版本**逐位一致** —— `turb=0` 时 `v_turb=0`、
  `Pe=1.0438 MW`（向后兼容）；`turb=1` 时 `v_turb` 确定性振荡 ±2.2 m/s、`I_z=0.0801` 恒定、
  时间状态 `t` 正确推进，`Pe` 随 `v_eff` 脉动。

---

## 17. 已知踩坑

### 17.1 2 ms 步长发散（已根治）

模型扩展为多状态（新增电流内环一阶滞后 `T_i=5 ms`）后，在 `DELT=0.002` 下曾复现 `error 1` 发散。
根因链：

1. 轻阻尼复模态（阻尼比≈0.216），显式欧拉 @2 ms 下 `|1+λΔt|≈1.154 > 1` → 失稳；Heun @2 ms 则稳定。
2. 速度外环增益 `Kp_w=500, Ki_w=11000` 过高，与 `T_i=5 ms` 内环滞后耦合产生该轻阻尼模态。
3. 论文第 37 页最终外环参数为 **Kp_w=10、Ki_w=220**，隔离仿真实测稳定。

**结论：速度环 PI 必须用论文值 10/220。** 若未来再增状态或提高带宽，应先跑隔离仿真复核稳定域。

### 17.2 故障单位与网络收敛

三相短路用 `psspy.dist_3phase_bus_fault(ibus, node, units, basekv, values)`，`units` 决定 `values` 单位
（1=MVA 导纳、2=mhos 导纳、3=ohms 阻抗）。旧写法 `units=1` 的纯虚大导纳加在发电机母线上会造成
Y 矩阵病态、故障窗口每步 `Network not converged`。**统一改用 `units=3` + 有限故障电阻 `R=0.01 Ω`**
（准金属性，故障点电压 ~0.3%），实测 `nc=0` 完全收敛且物理量几乎一致。

### 17.3 编译调用约定

`/iface:cvf` 必不可少（PSS/E 官方工程模板 `CallingConvention=CVF`）。不设时 character 参数
（`MACHID`/`BADMID`/`PROGRESS` 的 `DBUF01`）跨模块传递的隐藏长度参数顺序与库不一致，
会导致 `strt_2` 栈破坏（访问违例）。

### 17.4 dyntools 读 .out 通道

`dyntools.CHNF(path, outvrsn=0)` 的 `get_data()` 返回 `(cid, chmap, data)` 三元组，
`data` 为 `{通道号: 数组}` 字典（含 `data['time']`），通道号从 `chmap`（`{通道号: 名称}`）映射。
不要用 `get_headers()`（不存在）。

### 17.5 时间状态 `t` 的「初始条件 suspect」提示

层次3 引入时间状态 `t`（`dt/dt=1`）后，`strt_2` 会报
`Initial conditions suspect`（`DSTATE=1.0 vs STATE=0.0` 于 K+8）。这是时间状态导数恒为 1 的**预期现象**，
`strt_2 ierr=0`，不影响初始化正确性。

---

*文档更新于 2026-11-18，随模型整理同步更新。旧版 WTPMSG60 说明见 `legacy_pmsg/`。*
