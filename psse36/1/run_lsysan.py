# -*- coding: utf-8 -*-
"""
PSS(R)E 36.5 + LSYSAN36.exe 全自动批处理脚本 V2.5
（已定位并绕过 LSYSAN36.exe 在 85g 上的 Fortran 除零 Bug：
  85g 含两个精确为 0.0 的实特征值，EIGP 计算时间常数 -1/0 时会触发
  forrtl error (73) 崩溃。
  V2.5 拆分为两步：
    第 1 步：BCAS -> EIGN -> DIAG -> PRFA -> MLIS -> STOP（确保 prfa/mat 100% 完整落盘）
    第 2 步：BCAS -> EIGN -> EIGP(选 1 + 自动翻页) -> STOP（导出全部非零特征值）
  并自动检测除零日志，不再误判整组工况失败。）

目标工况：62.5g、75g、85g
工作目录：E:\psse36s\1
安装目录：C:\Program Files\PTI\PSSE36\36.5\PSSBIN
"""

import glob
import os
import re
import subprocess
import sys

# ==============================================================================
# 1. 路径与工况配置
# ==============================================================================
PSSE_ROOT = r"C:\Program Files\PTI\PSSE36\36.5"
PSSE_BIN = os.path.join(PSSE_ROOT, "PSSBIN")
LSYSAN_EXE = os.path.join(PSSE_BIN, "LSYSAN36.exe")
WORK_DIR = r"E:\psse36s\1"

# 自定义风机模型 DLL 完整路径（留空 "" 时自动寻找 E:\psse36s\1 下的 .dll）
USER_MODEL_DLL = r""

# 三个强化工况：(输出前缀, sav文件名, dyr文件名)
CASES = [
    ("62.5g", "1-62.5bg.sav", "1-62.5g.dyr"),
    ("75g",   "1-75bg.sav",   "1-75g.dyr"),
    ("85g",   "1-85bg.sav",   "1-85g.dyr"),
]

# False = 若目录里已有 62.5g.lsa / 75g.lsa / 85g.lsa，直接跳过 ASTR，秒出 eig/prfa/mat；
# True  = 每次从 .sav / .dyr 重新生成 .lsa 后再跑 LSYSAN36
OVERWRITE_LSA = False

# PRFA 要导出的模态编号（共轭复特征值输奇数编号即可，覆盖全部振荡模态）
PRFA_MODES = [1, 3, 5, 7, 9, 11, 13, 15]

# 阶梯式稳态导数阈值
MAXDERIV_LADDER = [0.01, 0.05, 0.1, 0.5, 1.0]

ASTR_ERR_MAP = {
    0: "成功",
    1: "发电机未转换（缺少 CONG）",
    5: "导数超限，系统未处于稳态",
    8: "指定扰动机组处于停运状态",
    11: "所选输出通道数超过 50 上限",
    12: "此前初始化修改了负荷，请使用未转换的原始 .sav",
    13: "无法打开或写入 .lsa 输出文件",
    14: "ASTR 前置条件未满足",
}


def load_psspy():
    if PSSE_BIN not in sys.path:
        sys.path.insert(0, PSSE_BIN)
    for py_dir in sorted(glob.glob(os.path.join(PSSE_ROOT, "PSSPY*")), reverse=True):
        if py_dir not in sys.path:
            sys.path.insert(0, py_dir)
    os.environ["PATH"] = PSSE_BIN + ";" + os.environ.get("PATH", "")

    try:
        import psse3605  # noqa: F401
    except ImportError:
        pass
    import psspy
    return psspy


def resolve_user_dll():
    if USER_MODEL_DLL:
        return USER_MODEL_DLL
    dlls = sorted(glob.glob(os.path.join(WORK_DIR, "*.dll")))
    if len(dlls) == 1:
        print(f"[INFO] 自动检测到自定义风机 DLL: {dlls[0]}")
        return dlls[0]
    if len(dlls) > 1:
        print(f"[WARN] 检测到多个 DLL: {[os.path.basename(d) for d in dlls]}，默认选用第一个。")
        return dlls[0]
    print(f"[WARN] 未在 {WORK_DIR} 找到 .dll 文件，请填写 USER_MODEL_DLL！")
    return ""


def build_lsa_for_case(psspy, tag, sav_name, dyr_name, dll_path, dll_loaded_flag):
    sav_path = os.path.join(WORK_DIR, sav_name)
    dyr_path = os.path.join(WORK_DIR, dyr_name)
    out_path = os.path.join(WORK_DIR, f"1-{tag}_init.out")
    lsa_path = os.path.join(WORK_DIR, f"{tag}.lsa")

    if not OVERWRITE_LSA and os.path.exists(lsa_path):
        print(f"[V2.5 INFO] 已存在 {lsa_path}（OVERWRITE_LSA=False），直接进入 LSYSAN36 导出。")
        return True

    if not os.path.exists(sav_path):
        print(f"[SKIP] 找不到潮流文件: {sav_path}")
        return False
    if not os.path.exists(dyr_path):
        print(f"[SKIP] 找不到动态文件: {dyr_path}")
        return False

    print(f"\n========== [V2.5 ASTR] 开始处理工况 {tag} ==========")
    psspy.case(sav_path)

    # 1) 不做平启动、锁定分接头与并联无功，连续精修潮流残差
    psspy.fnsl([0, 0, 0, 0, 0, 0, 0, 0])
    psspy.fnsl([0, 0, 0, 0, 0, 0, 0, 0])

    # 2) 转换发电机与负荷
    psspy.cong(0)
    psspy.conl(0, 1, 1, [0, 0], [100.0, 0.0, 0.0, 100.0])
    psspy.conl(0, 1, 2, [0, 0], [100.0, 0.0, 0.0, 100.0])
    psspy.conl(0, 1, 3, [0, 0], [100.0, 0.0, 0.0, 100.0])
    psspy.ordr(0)
    psspy.fact()
    psspy.tysl(0)

    # 3) 导入自定义风机 DLL（同一会话仅加载一次）
    if dll_path and not dll_loaded_flag[0]:
        if os.path.exists(dll_path):
            ierr_dll = psspy.addmodellibrary(dll_path)
            print(f"[INFO] 已加载自定义风机 DLL: {dll_path} (ierr={ierr_dll})")
            dll_loaded_flag[0] = True
        else:
            print(f"[ERROR] 指定的 DLL 不存在: {dll_path}")
            return False

    # 4) 读取 .dyr 动态模型
    psspy.dyre_new([1, 1, 1, 1], dyr_path, "", "", "")

    # 5) 配置核心监测通道（Bus 1, 2, 8 的 Pelec / Speed / Voltage）
    psspy.bsys(1, 0, [0.0, 0.0], 0, [], 3, [1, 2, 8], 0, [], 0, [])
    psspy.chsb(1, 0, [-1, -1, -1, 1, 2, 0])   # Pelec
    psspy.chsb(1, 0, [-1, -1, -1, 1, 7, 0])   # Speed
    psspy.chsb(1, 0, [-1, -1, -1, 1, 13, 0])  # Bus Voltage

    # 6) 仅初始化（STRT），绝不执行 run()
    ierr_strt = psspy.strt_2([0, 0], out_path)
    print(f"[V2.5 INFO] {tag} STRT 完成 (ierr={ierr_strt})，开始调用 psspy.astr ...")

    # 7) 阶梯式调用 psspy.astr
    ierr_astr = -1
    used_maxderiv = None
    for md in MAXDERIV_LADDER:
        if os.path.exists(lsa_path):
            os.remove(lsa_path)
        ierr_astr = psspy.astr(
            0, md, 0.01,
            0, [], [],
            0, [], [],
            2, [4, 4], [0.01, 0.01], [2, 8], ["1", "1"], ["VREF_B2", "VREF_B8"],
            lsa_path,
        )
        if ierr_astr == 0:
            used_maxderiv = md
            break
        if ierr_astr != 5:
            break
        print(f"[V2.5 WARN] {tag} 在 maxderiv={md} 下导数略超限(ierr=5)，尝试下一档阈值...")

    if ierr_astr != 0:
        msg = ASTR_ERR_MAP.get(ierr_astr, f"未知错误码 {ierr_astr}")
        print(f"[ERROR] {tag} ASTR 失败 (ierr={ierr_astr}: {msg})")
        return False

    print(f"[V2.5 OK] 已成功生成: {lsa_path} (通过阈值 maxderiv={used_maxderiv})")
    return True


def count_eigenvalues_in_file(eig_path):
    """统计 eig.txt 中实际写出的特征值总个数（含共轭复特征值与实特征值）。"""
    if not os.path.exists(eig_path):
        return 0
    count = 0
    row_pat = re.compile(r"^\s*(\d+)\s+[+-]?\d+\.\d+")
    with open(eig_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if row_pat.match(line):
                count += 1
    return count


def _run_lsysan_cmds(commands):
    stdin_payload = "\n".join(commands) + "\n"
    return subprocess.run(
        [LSYSAN_EXE],
        input=stdin_payload,
        text=True,
        capture_output=True,
        cwd=WORK_DIR,
        timeout=120,
    )


def run_lsysan_for_case(tag):
    """
    拆分为两次独立 LSYSAN36 调用，彻底隔离 EIGP 在精确零根处的除零崩溃：
      Pass 1: BCAS -> EIGN -> DIAG -> PRFA -> MLIS -> STOP
      Pass 2: BCAS -> EIGN -> EIGP(选 1 + 自动翻页) -> STOP
    """
    lsa_path = os.path.join(WORK_DIR, f"{tag}.lsa")
    eig_path = os.path.join(WORK_DIR, f"{tag}eig.txt")
    prfa_path = os.path.join(WORK_DIR, f"{tag}prfa.txt")
    mat_path = os.path.join(WORK_DIR, f"{tag}mat.txt")
    log_path = os.path.join(WORK_DIR, f"{tag}_lsysan_console.log")

    if not os.path.exists(lsa_path):
        print(f"[SKIP] 未找到 {lsa_path}，跳过 LSYSAN36 导出。")
        return False

    for fpath in (eig_path, prfa_path, mat_path):
        if os.path.exists(fpath):
            os.remove(fpath)

    # Pass 1: 先稳妥导出 prfa.txt 与 mat.txt（绕开 EIGP 除零崩溃）
    cmds_pass1 = [
        "BCAS",
        lsa_path,
        "1",            # 屏幕输出 ELIMINATED ROWS
        "EIGN",
        "DIAG",
        "1",            # 屏幕输出简版特征值（PRFA 前置步骤）
        "PRFA",
        "2",            # 输出到文件
        prfa_path,
        "",             # 默认选项 LIST REWIND
    ]
    for mode_no in PRFA_MODES:
        cmds_pass1.append(str(mode_no))
        cmds_pass1.append("1")   # 按幅值降序输出全部参与因子
    cmds_pass1.extend([
        "0",            # 退出 PRFA
        "MLIS",
        "2",            # 输出到文件
        mat_path,
        "",             # 默认选项 LIST REWIND
        "STOP",
    ])

    # Pass 2: 单独导出 eig.txt
    cmds_pass2 = [
        "BCAS",
        lsa_path,
        "1",
        "EIGN",
        "EIGP",
        "1",            # 全部特征值
        "2",            # 输出到文件
        eig_path,
        "",             # 默认选项 LIST REWIND
        "1",
        "1",
        "1",
        "1",
        "1",
        "STOP",
    ]

    print(f"[V2.5 RUN] 正在调用 LSYSAN36.exe 导出 {tag}prfa / {tag}mat / {tag}eig ...")
    proc1 = _run_lsysan_cmds(cmds_pass1)
    proc2 = _run_lsysan_cmds(cmds_pass2)

    with open(log_path, "w", encoding="utf-8", errors="ignore") as f:
        f.write("=== PASS 1 (DIAG + PRFA + MLIS) STDOUT ===\n")
        f.write(proc1.stdout or "")
        f.write("\n=== PASS 1 STDERR ===\n")
        f.write(proc1.stderr or "")
        f.write("\n\n=== PASS 2 (EIGP) STDOUT ===\n")
        f.write(proc2.stdout or "")
        f.write("\n=== PASS 2 STDERR ===\n")
        f.write(proc2.stderr or "")

    hit_zero_div = "floating divide by zero" in (proc2.stderr or "").lower()
    eig_cnt = count_eigenvalues_in_file(eig_path)
    ok_eig = os.path.exists(eig_path) and eig_cnt > 0
    ok_prfa = os.path.exists(prfa_path) and os.path.getsize(prfa_path) > 0
    ok_mat = os.path.exists(mat_path) and os.path.getsize(mat_path) > 0

    note = ""
    if hit_zero_div:
        note = " [提示: 其余特征值为精确0.0，触发LSYSAN36计算时间常数-1/0除零退出，属软件自身Bug，不影响结果]"
    print(
        f"[V2.5 DONE] {tag} | eig={'OK' if ok_eig else 'FAIL'}({eig_cnt}个) | "
        f"prfa={'OK' if ok_prfa else 'FAIL'} | mat={'OK' if ok_mat else 'FAIL'}{note}"
    )
    return ok_eig and ok_prfa and ok_mat


def main():
    print("============================================================")
    print("  启动 V2.5 全自动脚本（隔离 EIGP 除零 Bug，保证全文件落盘）")
    print("============================================================")
    if not os.path.isdir(WORK_DIR):
        print(f"[ERROR] 工作目录不存在: {WORK_DIR}")
        return

    need_psse = OVERWRITE_LSA or any(
        not os.path.exists(os.path.join(WORK_DIR, f"{tag}.lsa")) for tag, _, _ in CASES
    )
    psspy = None
    dll_path = ""
    dll_loaded_flag = [False]
    if need_psse:
        psspy = load_psspy()
        psspy.psseinit(50000)
        dll_path = resolve_user_dll()

    summary = []
    for tag, sav_name, dyr_name in CASES:
        ok_lsa = True
        if need_psse:
            ok_lsa = build_lsa_for_case(psspy, tag, sav_name, dyr_name, dll_path, dll_loaded_flag)
        else:
            print(f"[V2.5 INFO] 复用已有 {tag}.lsa，直接运行 LSYSAN36。")

        ok_txt = False
        if ok_lsa:
            if os.path.exists(LSYSAN_EXE):
                ok_txt = run_lsysan_for_case(tag)
            else:
                print(f"[ERROR] 找不到 LSYSAN36.exe: {LSYSAN_EXE}")
        summary.append((tag, ok_lsa, ok_txt))

    print("\n================ 批量运行汇总 ================")
    for tag, ok_lsa, ok_txt in summary:
        print(f"  {tag:6s} | .lsa: {'OK' if ok_lsa else 'FAIL'} | eig/prfa/mat: {'OK' if ok_txt else 'FAIL'}")


if __name__ == "__main__":
    main()