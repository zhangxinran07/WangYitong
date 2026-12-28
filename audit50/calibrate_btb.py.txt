#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
calibrate_btb.py — WTBTB60 一体化 BTB 模型标定脚本（PSS/E 36.2 / 35.5 通用）

纯 Python 标准库，无 PSS/E 依赖。给定物理参数，反推自洽的 USRMDL CON，
标定逻辑与 wt_btb_core.f90 的 btb_init 严格一致。

对齐《高空风能发电系统多时间尺度动态建模与参数辨识》第 2/3/4 章：
  气动：转矩系数 CT 插值表（非 Heier Cp，S500 涵道式平台特性），
        T_drive = CT(lambda)*v_eff^2，lambda = omega_m * R_eff / v
  机侧 rect_mode=1 可控整流：MPPT 最优叶尖速比法 omega_ref=lambda_opt*v/R_eff，
        转速外环 PI -> iq，弱磁 id<0，电流内环简化为受控电流源，
        Te = 1.5*P*psi_f*iq，Pe = 1.5*(ud*id+uq*iq)
  机侧 rect_mode=2 不控整流：二极管平均值模型
        Vdc = alpha*V_LLN_peak - 3/pi*omega_e*Ls*Idc
        Te  = 3/sqrt2*beta*P*psi_f*Idc - 3/sqrt6*beta*P*Ls*Idc^2
  直流：C_dc*V_dc*dV_dc/dt = Pe - P_gsc - P_chopper（chopper 平滑泄放）
  网侧：控 V_dc + Q，LVRT 低压限功 + 无功支撑
  气动-电气耦合（coupling=1）：俯仰角二阶系统 + 等效风速修正

1MW 等效并联（S500 单台 ~20kW，N=50 台并联）：阻抗 Rs/Ld/Lq ÷N，惯量 J ×N，
  转矩系数 CT 表 ×N，电压/转速/磁链不变。额定 1MW，极对数 P=5。

CON 布局（42 项，与 WTBTB60.f90 / WTBTB60_35.f90 一致）：
  0 Rs 1 Ld 2 Lq 3 psi_f 4 J 5 B 6 rho0 7 R_eff 8 v_ref
  9 C_dc 10 V_dc_ref 11 R_chop 12 V_chop_on 13 V_chop_off
  14 Kp_vdc 15 Ki_vdc 16 Q_ref 17 V_lvrt 18 K_lvrt 19 P_lvrt_max 20 I_max
  21 Kp_w 22 Ki_w 23 T_i 24 alpha 25 beta 26 a1 27 a2 28 b0 29 k_veff
  30 z_ref 31 z_op 32 shear 33 k_rho 34 tau_z 35 z_min 36 z_max
  37 P_rated 38 omega_rated 39 i_ref 40 turb_f_min 41 turb_f_max
ICON 布局（6 项）：0 pole_pairs 1 rect_mode 2 coupling 3 opt_z
                   4 pitch_mode 5 turb_mode

能量分布（层次1 + 层次2 + 层次3，与 wt_btb_core.f90 一致）：
  层次1 风廓线幂律 + 密度随高度：
    rho(z) = rho0 - k_rho*z      v(z) = v_ref*(z/z_ref)^shear
    T_drive = (rho/rho0)*CT(lam)*v(z)^2（CT 表在 rho0 下标定）
  层次2 高度寻优（opt_z=1）：风功率密度 WPD=1/2*rho*v^3 最大高度
    z* = 3*shear*rho0/(k_rho*(1+3*shear)) ≈ 3.08 km
  层次3 湍流 + Weibull（turb_mode=1 动态叠加，Weibull 场景采样见辅助函数）：
    I(z) = i_ref*(z_ref/z)^(1/7)，v_turb(t)=I(z)*v*Σ 谐波
  标定输入 vwind 视为「运行高度 z_op 处风速」，CON 存反推的参考高度风速 v_ref。

关键点：BTB 模型对外只有一个电流注入接口（网侧换流器），机侧/直流/网侧
        全部在模型内闭环，机侧不存在交流孤岛，因此并网点(PCC)无需 swing。
"""

import math
import random
import struct

PI = math.pi
SQRT2 = math.sqrt(2.0)
SQRT3 = math.sqrt(3.0)
SQRT6 = math.sqrt(6.0)

LAMBDA_OPT = 8.75

# S500 气动转矩系数 CT 插值表（论文表 2.3 反推，等效 1MW = 50x 单台）
LAM_TAB = [0.0, 3.7819, 4.8865, 5.4508, 6.2552, 6.9996, 7.6599, 8.2602,
           8.7765, 9.2327, 9.4969, 9.6049, 9.7010, 9.7730, 9.8451, 9.9051,
           10.0131]
CT_TAB = [0.0, 12.590, 14.617, 13.949, 12.646, 11.631, 10.828, 10.181,
          9.582, 9.109, 8.491, 7.916, 7.363, 6.916, 6.514, 6.164, 5.561]


def FP32(x):
    return struct.unpack("f", struct.pack("f", float(x)))[0]


def ct_of(lam):
    """转矩系数 CT(lam) 线性插值（与 wt_btb_core.btb_ct 一致）。"""
    if not math.isfinite(lam):
        return 0.0
    if lam <= LAM_TAB[0]:
        return 0.0
    if lam >= LAM_TAB[-1]:
        return CT_TAB[-1]
    for i in range(len(LAM_TAB) - 1):
        if LAM_TAB[i] <= lam <= LAM_TAB[i + 1]:
            w = (lam - LAM_TAB[i]) / (LAM_TAB[i + 1] - LAM_TAB[i])
            return CT_TAB[i] + w * (CT_TAB[i + 1] - CT_TAB[i])
    return CT_TAB[-1]


def aero(r_eff, vwind, omega_m, rho_ratio=1.0, ct_scale=1.0):
    """气动：返回 (t_drive, lam, ct)，T_drive = rho_ratio * ct_scale * CT(lam)*v^2。

    rho_ratio = rho/rho0，CT 表在标准海平面密度 rho0 下标定，
    按当前高度密度 rho 缩放（能量分布层次1）。
    ct_scale = 并联台数缩放系数（S500 多机等效并联，CT 表随台数线性放大）。
    """
    if omega_m <= 0.0 or vwind <= 0.0:
        return 0.0, 0.0, 0.0
    lam = omega_m * r_eff / vwind
    ct = ct_of(lam) * ct_scale
    t_drive = rho_ratio * ct * vwind ** 2
    return t_drive, lam, ct


def machine_ctrl(rs, ld, lq, psi_f, poles, vdc_ref, omega_m, iq):
    """可控整流给定 iq，反解 id(弱磁)/ud/uq/te/pe/pcu/we。"""
    we = poles * omega_m
    v_ph_max = vdc_ref / SQRT3
    if we * psi_f > v_ph_max:
        id_ = (v_ph_max - we * psi_f) / (we * ld)
        if id_ > 0.0:
            id_ = 0.0
    else:
        id_ = 0.0
    ud = rs * id_ - we * lq * iq
    uq = rs * iq + we * ld * id_ + we * psi_f
    te = 1.5 * poles * (psi_f * iq + (ld - lq) * id_ * iq)
    pe = 1.5 * (ud * id_ + uq * iq)
    pcu = 1.5 * rs * (id_ ** 2 + iq ** 2)
    return id_, ud, uq, te, pe, pcu, we


def machine_diode(alpha, beta, ld, psi_f, poles, vdc, omega_m):
    """不控整流二极管平均值模型：反解 Idc，返回 (idc, te, pe, we)。"""
    we = poles * omega_m
    v_lln_peak = we * psi_f
    denom = (3.0 / PI) * we * ld
    idc = (alpha * v_lln_peak - vdc) / denom if denom > 1e-12 else 0.0
    if idc < 0.0:
        idc = 0.0
    te = (3.0 / SQRT2) * beta * poles * psi_f * idc \
        - (3.0 / SQRT6) * beta * poles * ld * idc ** 2
    if te < 0.0:
        te = 0.0
    pe = vdc * idc
    return idc, te, pe, we


def weibull_sample(k, A, n=1, seed=None):
    """Weibull 风速分布采样（CDF 反演法，能量分布层次3 场景生成辅助）。

    两参数 Weibull 累积分布  F(v) = 1 - exp(-(v/A)^k)，
    反演得  v = A * (-ln(1-u))^(1/k)，u ~ U(0,1)。

    参数
      k    形状参数（无量纲；k=2 为 Rayleigh，典型 1.5~3）
      A    尺度参数（m/s；约等于平均风速，精确关系见 weibull_from_mean）
      n    采样个数
      seed 随机种子（None=不固定，传整数可复现）

    返回
      n==1 时返回 float，否则返回 list[float]（单位 m/s）。
    """
    if k <= 0.0 or A <= 0.0:
        raise ValueError("Weibull 参数需 k>0 且 A>0")
    if n < 1:
        raise ValueError("n 需 >= 1")
    rng = random.Random(seed)
    out = [A * (-math.log(1.0 - rng.random())) ** (1.0 / k) for _ in range(n)]
    return out[0] if n == 1 else out


def weibull_from_mean(v_mean, k=2.0):
    """由平均风速反推 Weibull 尺度参数 A。

    Weibull 均值 E[v] = A * Gamma(1 + 1/k)，故 A = v_mean / Gamma(1+1/k)。
    k=2（Rayleigh）时 Gamma(1.5)=sqrt(pi)/2，A = 2*v_mean/sqrt(pi) ≈ 1.128*v_mean。

    返回 (k, A)。配合 weibull_sample 生成以 v_mean 为均值的风速场景；
    生成场景的 v 可作为 calibrate(vwind=...) 的输入（10min 平均风 / 参考高度风）。
    """
    if v_mean <= 0.0 or k <= 0.0:
        raise ValueError("v_mean>0 且 k>0")
    A = v_mean / math.gamma(1.0 + 1.0 / k)
    return k, A


def calibrate(vwind=12.5, rect_mode=1, coupling=0, *,
              n_units=50, rs=0.002, ld=5.0e-5, lq=5.0e-5, psi_f=0.2352,
              inertia=1.0, damping=0.0, poles=5,
              rho0=1.225, r_eff=0.15,
              z_ref=10.0, z_op=500.0, shear=1.0 / 7.0, k_rho=1.194e-4,
              tau_z=60.0, z_min=10.0, z_max=8000.0, opt_z=0,
              kp_w=10.0, ki_w=220.0, t_i=5.0e-3,
              alpha=1.660, beta=0.840,
              c_dc=0.01, vdc_ref=2000.0, r_chop=4.0,
              v_chop_on=2200.0, v_chop_off=2060.0,
              kp_vdc=1000.0, ki_vdc=10000.0, q_ref=0.0,
              v_lvrt=0.90, k_lvrt=5.0e5, p_lvrt_max=2.0e5, i_max=1.1,
              a1=0.015779, a2=0.000749, b0=-0.000028, k_veff=0.001,
              p_rated=1.0e6, omega_rated=785.398, pitch_mode=0,
              turb_mode=0, i_ref=0.10, turb_f_min=0.05, turb_f_max=1.0):
    """
    标定 1MW 高空风力发电系统（S500 多机等效并联）稳态运行点。

    输入 vwind 视为「运行高度 z_op 处风速」；层次1 由 z_op 反推参考高度
    风速 v_ref = vwind/(z_op/z_ref)^shear 存入 CON，并计算该高度空气密度
    rho = rho0 - k_rho*z_op，气动转矩按 rho/rho0 缩放。
    层次3 湍流参数（turb_mode/i_ref/turb_f_min/turb_f_max）仅写入 CON/ICON，
    供动态仿真（wt_btb_core 的 btb_turb）使用，标定稳态不叠加脉动。

    返回 dict：con(42 项)、icons(6 项) 与诊断量（含能量分布、湍流）。
    """
    if vwind <= 0.0:
        raise ValueError("vwind must be > 0")
    if rect_mode not in (1, 2):
        raise ValueError("rect_mode must be 1 (ctrl) or 2 (diode)")
    if z_ref <= 0.0 or z_op <= 0.0 or z_min <= 0.0 or z_max <= z_min:
        raise ValueError("invalid altitude bounds")
    if opt_z not in (0, 1):
        raise ValueError("opt_z must be 0 (fixed) or 1 (optimize)")
    if turb_mode not in (0, 1):
        raise ValueError("turb_mode must be 0 (off) or 1 (harmonic)")
    if i_ref < 0.0 or turb_f_min <= 0.0 or turb_f_max <= turb_f_min:
        raise ValueError("turbulence params invalid: i_ref>=0, 0<turb_f_min<turb_f_max")

    # ---- 并联台数缩放（S500 单机 ~20kW，n_units 台等效并联）----
    # 基准 50 台 = 1MW；放大到 n_units 台时：阻抗 Rs/Ld/Lq ÷k、惯量 J ×k、
    # 转矩系数 CT ×k（aero 的 ct_scale），电压/转速/磁链不变，额定功率 ×k。
    k = n_units / 50.0
    if k <= 0.0:
        raise ValueError("n_units must be > 0")
    rs = rs / k
    ld = ld / k
    lq = lq / k
    inertia = inertia * k
    p_rated = p_rated * k
    # ---- 直流环节 + 网侧功率尺度随并联台数缩放 ----
    # 每台 S500 自带直流电容/chopper/网侧换流器，n_units 台等效并联：
    #   总电容 C_dc ×k、chopper 泄放能力 ×k(等效 R_chop÷k)、网侧 PI 增益 ×k、
    #   LVRT 有功上限 ×k。V_dc/电压阈值/转速/磁链不变。
    #   q_ref 是运行点设定(如 PF=0.9 → Q=P·tan(acos0.9))，由调用方显式给定，
    #   不在此自动缩放。
    #   关键：若不缩放 chopper 泄放与 LVRT 限幅，10MW 故障穿越时直流母线
    #   净注入 ~8.8MW 会在 0.1s 内把 V_dc 推发散(积分失败 error 1)。
    c_dc = c_dc * k
    r_chop = r_chop / k
    kp_vdc = kp_vdc * k
    ki_vdc = ki_vdc * k
    p_lvrt_max = p_lvrt_max * k

    # ---- 能量分布层次1：运行高度 -> 密度与风速（与 btb_rho/btb_vwind 一致）----
    z0 = min(max(z_op, z_min), z_max)
    rho = rho0 - k_rho * z0
    if rho < 0.05 * rho0:
        rho = 0.05 * rho0
    v_geo = vwind                          # 运行高度处风速（用户输入）
    v_ref = vwind / (z0 / z_ref) ** shear  # 反推参考高度风速（存 CON）
    rho_ratio = rho / rho0
    # 层次2：WPD 最优高度 z*（与 btb_zstar 一致）
    den = k_rho * (1.0 + 3.0 * shear)
    z_star = (3.0 * shear * rho0 / den) if den > 1e-12 else z_op
    wpd = 0.5 * rho * v_geo ** 3
    # 层次3：湍流强度随高度 I(z) = i_ref*(z_ref/z)^(1/7)（与 btb_turb_i 一致）
    i_z = i_ref * (z_ref / z0) ** (1.0 / 7.0) if z0 > 0 else 0.0

    omega_ref = 0.0
    id_ref = iq_ref = idc = 0.0

    if rect_mode == 1:
        # ---- 可控整流：MPPT 稳态 omega_m = omega_ref（含额定转速上限）----
        omega_m = LAMBDA_OPT * v_geo / r_eff
        if pitch_mode == 1 and omega_m > omega_rated:
            omega_m = omega_rated
        omega_ref = omega_m
        t_drive, lam, ct = aero(r_eff, v_geo, omega_m, rho_ratio, ct_scale=k)
        p_aero_raw = t_drive * omega_m
        k_pitch = 1.0
        # 额定功率限幅（区域3 等效变桨，与 btb_init 一致）
        if pitch_mode == 1 and p_aero_raw > p_rated:
            k_pitch = p_rated / p_aero_raw
            t_drive = t_drive * k_pitch
        # 机械平衡 -> Te = T_drive - B*omega_m
        te = t_drive - damping * omega_m
        iq = te / (1.5 * poles * psi_f)
        id_, ud, uq, te, pe, pcu, we = machine_ctrl(
            rs, ld, lq, psi_f, poles, vdc_ref, omega_m, iq)
        id_ref, iq_ref = id_, iq
        x_pi = pe / ki_vdc          # 稳态 P_gsc = Ki*x_pi = Pe
        x_w = iq / ki_w             # 转速环积分稳态 iq = Ki_w*x_w
        idc = 0.0
    else:
        # ---- 不控整流：Newton 求解机械平衡（从 MPPT 转速出发，确保二极管导通）----
        om_cond = vdc_ref / (alpha * poles * psi_f)   # 二极管导通阈值
        omega_m = LAMBDA_OPT * v_geo / r_eff
        if omega_m < om_cond:
            omega_m = om_cond * 1.01
        for _ in range(60):
            t_drive, lam, ct = aero(r_eff, v_geo, omega_m, rho_ratio, ct_scale=k)
            idc0, te0, pe0, _ = machine_diode(alpha, beta, ld, psi_f, poles,
                                              vdc_ref, omega_m)
            f = t_drive - te0 - damping * omega_m
            if abs(f) < 1.0e-6:
                break
            om_p = omega_m + max(1.0e-4, 1.0e-6 * omega_m)
            t_drive_p, _, _ = aero(r_eff, v_geo, om_p, rho_ratio, ct_scale=k)
            _, te_p, _, _ = machine_diode(alpha, beta, ld, psi_f, poles,
                                          vdc_ref, om_p)
            fp = (t_drive_p - te_p - damping * om_p - f) / (om_p - omega_m)
            if abs(fp) < 1.0e-12:
                break
            delta = f / fp
            maxstep = 0.5 * omega_m                 # 限步，防止过冲跌回非导通区
            if abs(delta) > maxstep:
                delta = math.copysign(maxstep, delta)
            omega_m -= delta
            if omega_m < om_cond:
                omega_m = om_cond * 1.01
        t_drive, lam, ct = aero(r_eff, v_geo, omega_m, rho_ratio, ct_scale=k)
        idc, te, pe, we = machine_diode(alpha, beta, ld, psi_f, poles,
                                        vdc_ref, omega_m)
        f = t_drive - te - damping * omega_m
        if abs(f) > 1.0e-4 or idc <= 0.0:
            raise ValueError("diode-rect Newton 未收敛/未导通：|f|=%.3e Idc=%.1f"
                             % (abs(f), idc))
        id_ = 0.0; iq = 0.0; pcu = 0.0
        ud = 0.0; uq = 0.0
        x_pi = pe / ki_vdc
        x_w = 0.0
        p_aero_raw = t_drive * omega_m
        k_pitch = 1.0

    f_e = we / (2.0 * PI)
    p_aero = t_drive * omega_m
    resid_torque = t_drive - te - damping * omega_m
    resid_power = p_aero - pe - pcu - damping * omega_m ** 2
    vdc = vdc_ref
    p_gsc = pe

    con = [FP32(x) for x in (rs, ld, lq, psi_f, inertia, damping,
                             rho0, r_eff, v_ref,
                             c_dc, vdc_ref, r_chop, v_chop_on, v_chop_off,
                             kp_vdc, ki_vdc, q_ref,
                             v_lvrt, k_lvrt, p_lvrt_max, i_max,
                             kp_w, ki_w, t_i, alpha, beta,
                             a1, a2, b0, k_veff,
                             z_ref, z_op, shear, k_rho, tau_z, z_min, z_max,
                             p_rated, omega_rated,
                             i_ref, turb_f_min, turb_f_max)]
    return {
        "vwind": vwind, "rect_mode": rect_mode, "coupling": coupling,
        "poles": poles, "n_units": n_units, "k": k,
        "omega_m": omega_m, "lambda": lam, "ct": ct,
        "t_drive": t_drive, "p_aero": p_aero,
        "id": id_ref, "iq": iq_ref, "te": te, "pe": pe, "pcu": pcu,
        "ud": ud, "uq": uq, "we": we, "f_e": f_e,
        "vdc": vdc, "x_pi": x_pi, "p_gsc": p_gsc,
        "idc": idc, "omega_ref": omega_ref, "id_ref": id_ref, "iq_ref": iq_ref,
        "resid_torque": resid_torque, "resid_power": resid_power,
        "H_equiv": 0.5 * inertia * omega_m ** 2 / 1.0e6,
        # 能量分布
        "rho": rho, "rho0": rho0, "v_geo": v_geo, "v_ref": v_ref,
        "z_op": z_op, "z_ref": z_ref, "shear": shear, "k_rho": k_rho,
        "z_star": z_star, "wpd": wpd, "opt_z": opt_z,
        "p_rated": p_rated, "omega_rated": omega_rated, "pitch_mode": pitch_mode,
        "k_pitch": k_pitch, "p_aero_raw": p_aero_raw,
        # 层次3 湍流
        "turb_mode": turb_mode, "i_ref": i_ref,
        "turb_f_min": turb_f_min, "turb_f_max": turb_f_max, "i_z": i_z,
        "con": con,
        "icons": [poles, rect_mode, coupling, opt_z, pitch_mode, turb_mode],
    }


def record(bus, machine_id, point):
    """生成 USRMDL 记录（IC=1 IT=1 NI=6 NC=42 NS=9 NV=34）。"""
    header = "%s 'USRMDL' '%s' 'WTBTB60' 1 1 6 42 9 34" % (bus, machine_id)
    icons = " ".join(str(x) for x in point["icons"])
    cons = " ".join("%.12g" % x for x in point["con"])
    return "%s\n%s\n%s /\n" % (header, icons, cons)


def diagnose(point):
    """打印标定结果诊断，并做物理合理性检查。"""
    p = point
    mode = "可控整流(MPPT+弱磁)" if p["rect_mode"] == 1 else "不控整流(二极管)"
    lines = []
    lines.append("  Vwind@z_op=%.1f m/s  z_op=%.0f m  机侧=%s  lambda=%.4f  CT=%.3f" %
                 (p["vwind"], p["z_op"], mode, p["lambda"], p["ct"]))
    lines.append("    [能量分布] rho=%.4f kg/m3  v_ref=%.3f m/s@%dm  z*=%.0f m  WPD=%.1f W/m2"
                 % (p["rho"], p["v_ref"], p["z_ref"], p["z_star"], p["wpd"]))
    if p["pitch_mode"] == 1:
        lines.append("    [额定限幅] P_rated=%.3f MW  omega_rated=%.1f rad/s  k_pitch=%.4f  P_aero_raw=%.4f MW"
                     % (p["p_rated"] / 1e6, p["omega_rated"], p["k_pitch"],
                        p["p_aero_raw"] / 1e6))
    if p["turb_mode"] == 1:
        lines.append("    [层次3 湍流] I_ref=%.3f  I(z_op)=%.4f  f=%.3f~%.2f Hz"
                     % (p["i_ref"], p["i_z"], p["turb_f_min"], p["turb_f_max"]))
    lines.append("    omega_m=%.3f rad/s  f_e=%.2f Hz  omega_ref=%.3f rad/s" %
                 (p["omega_m"], p["f_e"], p["omega_ref"]))
    lines.append("    T_drive=%.1f N*m  P_aero=%.4f MW  Te=%.1f N*m" %
                 (p["t_drive"], p["p_aero"] / 1e6, p["te"]))
    lines.append("    iq=%.1f A  id=%.1f A  Pe=%.4f MW  P_copper=%.1f W" %
                 (p["iq"], p["id"], p["pe"] / 1e6, p["pcu"]))
    lines.append("    V_dc=%.0f V  x_pi=%.3f V*s  P_gsc=%.4f MW  H_eq=%.3f s" %
                 (p["vdc"], p["x_pi"], p["p_gsc"] / 1e6, p["H_equiv"]))
    lines.append("    [自检] 转矩残差=%.3e N*m  功率残差=%.3e W" %
                 (p["resid_torque"], p["resid_power"]))
    warn = []
    if p.get("p_rated", 1.0e6) > 0 and \
       abs(p["pe"] - p["p_rated"]) / p["p_rated"] > 0.15:
        warn.append("Pe=%.3f MW 偏离额定 %.3f MW 超 15%%" %
                    (p["pe"] / 1e6, p["p_rated"] / 1e6))
    if not (0.6e3 <= p["omega_m"] <= 1.1e3):
        warn.append("omega_m=%.1f rad/s 偏离论文 MPPT 区间(600~735 rad/s)" %
                    p["omega_m"])
    if p["f_e"] > 1.0e3:
        warn.append("f_e=%.1f Hz 偏高（7500rpm/5 对极对应 625Hz 附近）" %
                    p["f_e"])
    for w in warn:
        lines.append("  [警告] %s" % w)
    return "\n".join(lines)


if __name__ == "__main__":
    print("=" * 76)
    print("WTBTB60 一体化 BTB 模型标定（S500 多机等效并联 1MW）")
    print("=" * 76)
    print("  [1] 可控整流（SVPWM 升压，Vdc_ref=2000V，MPPT 转速）：")
    print(diagnose(calibrate(rect_mode=1)))
    print()
    print("  [2] 不控整流（二极管被动整流，Vdc_ref=1400V，额定转速）：")
    print(diagnose(calibrate(rect_mode=2, vdc_ref=1400.0)))
    print()
    print("DYR 记录（bus 50, machine 1, 可控整流）：")
    print(record(50, "1", calibrate(rect_mode=1)))
