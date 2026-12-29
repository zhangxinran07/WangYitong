# WangYitong · 默认 50 Hz

**[下载 50 Hz 算例、代码及 PSS/E 对照输出](https://github.com/zhangxinran07/WangYitong/releases/download/v1.2.0/WangYitong-50Hz.zip)** · [50 Hz 建模说明](model50Hz/README.md) · [试验数据](model50Hz/results.csv)

17 节点孤立微电网，50% 风电出力。自 v1.2.0 起仿真默认基频为 50 Hz。两处柴油机各按 50 台 360 kVA 等值，额定 1500 rpm，保持每处 18 MVA 和 12 MW 出力。小扰动主频约 6.10 Hz、阻尼约 1.32%（2 ms 步长），原 60 Hz 文献组为 6.01 Hz、4.02%。两种基频下原储能设置均出现长时无功偏移。结果依赖整套轴系惯量和控制参数假设。

请用 [grid50Hz.sav](model50Hz/grid50Hz.sav) 配 [grid50Hz.dyr](model50Hz/grid50Hz.dyr) 与 psse36/dsusr.dll。重算使用 Python 3.12、PSS/E 36.2.1。离线分析使用 NumPy、SciPy 和 Matplotlib。

~~~powershell
# 50 Hz 仿真
python -X utf8 run_grid.py
# 需要重跑 50 Hz 和 60 Hz 配对试验时
python -X utf8 run_grid.py --compare
# 使用归档通道复核，免启动 PSS/E
python -X utf8 grid_review.py
~~~

![50 Hz 与 60 Hz 的时域对照](model50Hz/compare.png)

## 以下为历史 60 Hz 工况

历史资料中 50% 均指风电占比。旧的柴油机文献算例和 six_、audit_ 系列研究代码对应 60 Hz。新版历史复现入口为 diesel_benchmark.py --legacy-60 或 rerun50.py --legacy-60。所有仿真请在副本中运行。

王一同 · 17 节点孤立微电网 · 50% 风电工况 · PSS/E 36.2.1

[下载完整归档 WangYitong.zip](https://github.com/zhangxinran07/WangYitong/releases/tag/v1.1.0) · [机组参数与试验说明](diesel50/模型说明与对照.md) · [完整对照表](diesel50/comparison.csv) · [6 Hz 复核表](diesel50/frequency_checks.csv)

[新增的 6 Hz 对照试验](diesel50/six_hz.md) · [逐项结果](diesel50/six_hz.csv)

### 6 Hz 是怎么来的

BUS2 施加 0.25 MW 并联电导脉冲，1.0 s 投入，1.1 s 撤除。两台柴油机各供 12 MW，三座风场各供 8 MW。系统额定频率仍是 60 Hz。表中频率是两台机组转速差的早期主振荡频率，阻尼比由 1.2–4.8 s 的时域数据估算。

| 机组及控制 | 两机总轴系惯性常数 H（每处） | 频率 | 阻尼比 |
|---|---:|---:|---:|
| 原模型 oldP | 1.5000 s | 2.888 Hz | 14.00% |
| 原模型只改 H，oldH | 0.7359 s | 4.284 Hz | 14.90% |
| 文献模型保留原 H，slowH | 1.5000 s | 4.295 Hz | 13.78% |
| 完整文献模型 benchP | 0.7359 s | 6.010 Hz | 4.02% |

假定同步转矩系数和振型近似不变，线性摆动方程给出频率随 1/√H 变化的粗估值 2.888 × √(1.5/0.7359) ≈ 4.12 Hz。直接改 H 的仿真为 4.28 Hz。固定 H 也能观察到显著变化。同步转矩、电磁暂态和控制器会影响模态，不能按这四个点推算各因素的独立贡献率。

**在这套模型中可以确认约 6 Hz 的相对摆动。** 分别用两机转速、功角、电功率、机械功率的差值拟合，得到 6.0097、6.0097、6.0102、6.0100 Hz。1.2–2.95 s 的转速差正向过零周期中位数对应 6.003 Hz。将两机电功率投影到拟合的转速极点，1.2–3.0 s 的相位差绝对值约 171°，支持这两组电源在该频率下反向交换有功。减半扰动为 6.008 Hz，缩短积分步长为 5.994 Hz。检查程序只读取现有输出。

常规大电网的区间振荡和机组本地低频振荡通常低于此频率。这里对两组小机组作同调等值，频率分类需结合孤网规模和控制。仅凭时域主频不能确认新旧主分量对应同一条特征根，也不能证明目标机组确有该模态。当前模型采用单质量轴系，未描述多质量扭振。下一步应核对真实机型、总惯量、变压器和并机控制，处理风机初始化提示，再做特征值连续跟踪及左右特征向量参与因子分析。高频分量的出现不等于旧的低频分量消失。

![短时与长时对照](diesel50/compare.png)

### 如何使用历史数据

公开 ZIP 收录项目代码、算例、原始输出和试验日志。已去除本机账号路径和文档作者元数据。论文及厂家资料请用报告内来源链接，Intel Fortran 运行时请使用已授权安装环境。仓库主分支用于浏览代码、模型和分析结果。目录结构相同。解压前可用 Release 旁的 SHA-256 核验，解压后可核对包内 MANIFEST.sha256。二进制算例及用户模型库请在受信任的本机 PSS/E 环境使用。

| 入口 | 内容 |
|---|---|
| [psse36](psse36/) | 原始算例、动态参数、风机库、归档输出和文件说明。原脚本标注版本 36.5 |
| [audit50](audit50/) | 设备参数核查、潮流复算与来源。下载后本地打开 参数核查.html |
| [diesel50](diesel50/) | 新机组 diesel50.sav 配 diesel50.dyr。储能对照另配 diesel50_mq01.dyr |
| [rerun50](rerun50/) | study 为原机诊断，literature、litExtra、reload50 为主试验、交叉试验和回载。pilot 为探索组 |
| [results](results/) 与 channels | 原始波形复核、线性分析、通道缓存 |
| [复核与下一轮实验](复核与下一轮实验.md) · [原模型诊断](50%25工况-柴油机与储能诊断.md) | 前期研究记录及已知限制 |

在 Windows 上解压并进入项目目录。分析环境使用 Python 3.12、NumPy、SciPy 和 Matplotlib。以下命令只处理已有输出，不启动 PSS/E。

~~~powershell
python -X utf8 check_six_hz.py
python -X utf8 compare_diesel.py
python -X utf8 -m unittest -q test_50 test_review
~~~

重新仿真需要已授权的 PSS/E 环境及 psse3602、psspy、dyntools 和用户库所需运行时。请在工作副本运行，程序会更新相应试验目录的输出。先运行 diesel_benchmark.py --legacy-60，再运行 compare_diesel.py 和 check_six_hz.py。切勿用原始 SAV 搭配新 DYR，源阻抗和有功限值已经同步修改。

**建模边界。** 每处 18 MVA 假定为 45 台 400 kVA 同调机组，电磁、轴系及控制参数取自不同论文和厂家资料。实际台数、并联分担、升压变漏抗和励磁限制仍需核实。50% 表示名义有功出力占比。短路和小扰动分开分析，储能 mq=0.01 只作对照。不得把 6 Hz 或建议参数直接用作设备定值。
