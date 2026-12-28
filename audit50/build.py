import csv,re,pathlib,math
from pathlib import Path
def section(f,k):
 s=Path(f+'.raw').read_text(encoding='utf8',errors='replace')
 v=s.split('BEGIN '+k+' DATA')[1].split('0 / END OF '+k+' DATA')[0]
 return [[(float(x) if re.fullmatch(r'[-+0-9.Ee]+',x.strip()) else x.strip()) for x in r] for r in csv.reader((l for l in v.splitlines() if l.strip() and not l.startswith('@')),quotechar="'",skipinitialspace=True)]
def dyn(f):
 s=Path(f).read_text()
 d={}
 for l in s.split('/'):
  if not l.strip(): continue
  a=re.split('[,\\s]+',l.replace("'","").strip())
  if a[1]=='USRMDL':d[int(a[0]),a[3]]=list(map(float,a[10:]))
  else:d[int(a[0]),a[1]]=list(map(float,a[3:]))
 return d

import json,sys,os
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,str(Path.cwd().parent))
from audit_diesel import params
from review50 import analyze,OUT,table
from rerun50 import BASE
dd=dyn(BASE)
mem=json.load(open('loaded.json'))
flow=json.load(open('flow.json'))
start={'GENSAL':(1,0,0),'SEXS':(151,0,0),'DEGOV':(163,0,0),'REGFMA1':(183,19,2),'REGCA1':(201,21,1),'REECA1':(215,22,6),'WTBTB60':(25,1,6)}
buses={'GENSAL':[2,8],'SEXS':[2,8],'DEGOV':[2,8],'REGFMA1':[1],'REGCA1':[4],'REECA1':[4],'WTBTB60':[15,16,17]}
mapping={}
rows=[]
def add(group,model,bus,field,key,val,unit,flag,note,source,detail=''):
 rows.append([group,model,str(bus),field,key,str(val),unit,flag,note,source,detail])
logdir=OUT/'diesel28'
jobs=json.loads((logdir/'jobs.json').read_text())
log=(logdir/'psse.log').read_text(errors='replace').replace('\r','')
results={c['tag']:analyze(logdir,c,log) for c in jobs}
assert len(results)==57 and all(not r['unconverged'] and r['Hz'] for r in results.values())
table(logdir/'results.csv',list(results.values()))
for model,block in params.items():
 for i,(name,lo,hi) in enumerate(block):
  for j,v in enumerate([lo,hi]):
   tag=name+str(j)
   meta=json.loads((logdir/(tag+'.json')).read_text())
   for b in ['2','8']:
    assert abs(meta['machine'][b+{'GENSAL':'GEN','SEXS':'EXC','DEGOV':'GOV'}[model]][i]-v)<1e-5
    if name=='Xdpp':assert abs(complex(meta['zsorce'][meta['bus'].index(int(b))]).imag-v)<1e-5
def block(model,lines):
 c,m,n=start[model]
 desc=[v.split('|') for v in lines.strip().splitlines()]
 for pos,bus in enumerate(buses[model]):
  values=dd[bus,model]
  assert len(desc)==len(values),(model,len(desc),len(values))
  for i,(field,unit,flag,note) in enumerate(desc):
   addr=('ICON',m+n*pos+i) if i<n else ('CON',c+(len(values)-n)*pos+i-n)
   assert addr not in mapping
   mapping[addr]=field
   value=values[i]
   assert math.isclose(value,mem[addr[0]][addr[1]-1],rel_tol=2e-6,abs_tol=1e-12),(addr,field,value,mem[addr[0]][addr[1]-1])
   detail=''
   if model in params:
    name,lo,hi=params[model][i]
    pair=[results[name+str(k)] for k in (0,1)]
    detail='；'.join(f"{x:g} → {z['Hz']:.3f} Hz / {z['zeta_pct']:.2f}% / {z['tau_s']:.3f} s" for x,z in zip((lo,hi),pair))
   offset=('M' if i<n else 'J')+('+'+str(i if i<n else i-n) if i not in (0,n) else '')
   group='柴油机' if model in params else {1:'构网储能',4:'无功补偿'}.get(bus,'风机')
   src='WTBTB60 源码 368–421 行' if model=='WTBTB60' else '模型手册 PDF '+dict(GENSAL='56',SEXS='325',DEGOV='364',REGFMA1='791–793',REGCA1='781–782',REECA1='815–818')[model]
   add(group,model,bus,field,offset+' · '+addr[0]+str(addr[1]),f'{value:.12g}',unit,flag,note,src,detail)

block('GENSAL',"""
T′do 直轴暂态开路时间|s|优先核实|3 s 满足正值约束，须与励磁回路、实测开路衰减匹配。不要代用带载暂态时间常数。
T″do 直轴次暂态开路时间|s|优先核实|50 ms 可作假设，未见证明与交轴相等的试验。25% 组另填 30 ms。
T″qo 交轴次暂态开路时间|s|优先核实|机间阻尼敏感。25% 组为 25 ms，需核对凸极转子阻尼绕组和交轴数据。
H 惯性常数|s|优先核实|每台按 18 MVA 折算动能 27 MJ。应合计柴油机、飞轮、发电机及折算轴系惯量。25% 组另填 3 s。
D 显式速度阻尼|p.u.|待标定|非负。检查和调速器、机械损耗、电磁阻尼的重复。置零后仍有约 13.49% 阻尼。
Xd 直轴同步电抗|p.u.|待标定|大于 X′d，满足参数次序。核饱和口径，厂家值须换到 18 MVA 机基准。
Xq 交轴同步电抗|p.u.|优先核实|Xq/Xd 约 0.944，凸极性差异小。需确认转子结构和试验值。25% 组为 1.0。
X′d 直轴暂态电抗|p.u.|优先核实|0.25 位于 Xd 和 X″d 之间。与 X″d 相差仅 0.05，对该差值很敏感，需成组校准。
X″d=X″q 次暂态电抗|p.u.|优先核实|与 SAV 的 ZX 一致。GENSAL 强制两轴相等。试验中同步修改源电抗，避免虚假失配。
Xl 漏抗|p.u.|待标定|0.12 小于 X″d，顺序合理。区分本体、升压变和线路漏抗。
S(1.0) 饱和点|比例|待标定|饱和系数取正，需从同一发电机空载曲线计算。
S(1.2) 饱和点|比例|待标定|大于 S(1.0)，两点递增。小扰动不敏感不能代替空载曲线。
""")
block('SEXS',"""
TA/TB 超前滞后比|比值|待标定|首项是比值。与 TB 合得 TA=1 s，不应把 0.1 当作 TA 秒数。
TB 滞后时间|s|优先核实|10 s 为慢环节。需核对 AVR 型式，5 s 输出无法检验完整恢复。
K 励磁增益|p.u.|待标定|乘 TA/TB 后高频补偿段增益约 10。25% 工况另填 200。用端电压阶跃辨识。
TE 励磁时间|s|待标定|正值，与机电振荡时间尺度接近。25% 组另填 0.05 s。
EMIN 励磁下限|EFD p.u.|优先核实|零下限假定无负励磁，核对整流方式及灭磁。不能替代欠励限制器。
EMAX 励磁上限|EFD p.u.|优先核实|短路后本机输出曾触及 4。需核对强励倍数、允许持续时间及过励保护。
""")
block('DEGOV',"""
T1 控制箱时间|s|待标定|与 T2 共同构成二阶分母，建议用转速响应拟合。
T2 控制箱时间|s|待标定|T1=T2=0.02 时按手册分母可得约 6.89 Hz 阻尼振荡频率，勿混入两机摆动。
T3 控制箱零点|s|待标定|提供相位超前。应与 T1、T2 同时拟合，核对实际控制器。
K 调速器增益|p.u.|优先核实|手册标为 1/R，倒数为 0.20。执行机构有积分环节，不能把倒数直接当作实机稳态调差率，更不宜直接改成 20。
T4 执行机构零点|s|待标定|影响调速相位，需机械功率轨迹和燃油控制数据。
T5 执行机构极点|s|待标定|取正，核对执行机构实测时间常数。
T6 执行机构快速极点|s|优先核实|5 ms 仅为主步长 2.5 倍。改变步长应同时验证延时实现。
TD 发动机延时|s|需处理|24 ms 在 1 ms 步长需 24 格，超出手册 12 格延迟表。2 ms 为边界。两侧试验取 16、20 ms，均小于基准。
TMAX 扭矩上限|p.u.|优先核实|近额定转速时对应 19.8 MW，高于潮流 PT 18 MW。确认短时过载额定与燃油上限。
TMIN 扭矩下限|p.u.|优先核实|0 与潮流 PB 3.6 MW 口径不同。区分瞬时减油下限和持续最低稳定负荷。
""")
block('REGFMA1',"""
Vflag 调压位置|开关|优先核实|1 调端电压。切到 0 调内部电压后本机 60 s 未滑极。控制方式取决于装置。
QVflag 给定量|开关|优先核实|0 使用无功给定。核 Qref 初值、无功方向和单机调压分工。
Tpf 有功滤波|s|待标定|10 ms，与 2 ms 步长比为 5，需核实采样滤波。
Tqf 无功滤波|s|待标定|检查滤波延时与电压调节的相位裕度。
Tvf 电压滤波|s|待标定|应按端电压测量链核实。
Imax 瞬时电流上限|p.u.|优先核实|1.5 仅作暂态过流假设。补可维持时间和有功无功优先级。
Emax 内电势上限|p.u.|待标定|大于初始内电势，需核对直流电压和调制裕度。
Emin 内电势下限|p.u.|待标定|零下限仅是模型边界，核低压闭锁。
Pmax 放电上限|p.u.|一致|20 MVA 上对应 20 MW，与 PT 相符。满有功不能同时满无功。
Pmin 充电下限|p.u.|一致|对应 −20 MW，与 PB 相符。需另查 SOC 和功率持续时间。
Qmax 无功上限|p.u.|优先核实|对应 18 Mvar，SAV 为 20。原参数下达到动态上限。核 P–Q 能力曲线。
Qmin 无功下限|p.u.|优先核实|对应 −18 Mvar，SAV 为 −20。吸收无功能力需单独标定。
mp 有功频率下垂|p.u.|待标定|0.05 为试验假设。按 60 Hz 对应每标幺有功约 3 Hz，核并列调频分配。
mq 无功电压下垂|p.u.|需处理|原值下出现无功漂移和滑极。限幅前实测 ΔVcmd≈+0.05ΔQf。核版本、符号及给定。0.01 仅作诊断组。
Kpp 有功限幅比例|p.u.|待标定|限幅路径增益。需在充放电触限工况核对。
Kip 有功限幅积分|模型值|待标定|正值。检查退出饱和后的恢复。
Kpq 无功限幅比例|p.u.|优先核实|3 与手册示例 0.1 差异大。单改为 0.1 仍滑极，需结合无功环核查。
Kiq 无功限幅积分|模型值|优先核实|正值。触限后检查积分饱和和退出。
Kpv 电压控制比例|模型值|待标定|端电压环在用，比例小，需配合 Kiv 校准。
Kiv 电压控制积分|模型值|优先核实|从 5.86 改为 1 后仍滑极，需与 BUS4 和柴油机 AVR 做联合整定。
""")
block('REGCA1',"""
Lvplsw 低压有功逻辑|开关|一致|关闭，与零有功补偿用途相容。
Tg 变流器时间|s|待标定|20 ms 为等效响应，需有阶跃数据支持。
Rrpwr 恢复斜率|p.u./s|条件项|LVPL 关闭，正常无功补偿工况不据此判断性能。
Brkpt LVPL 高点|p.u.|条件项|高点大于 Zerox。低压有功逻辑关闭。
Zerox LVPL 低点|p.u.|条件项|与高点次序正确，LVPL 关闭。
Lvpl1 低压增益|p.u.|条件项|LVPL 关闭，复用到非零有功设备时重新核实。
Volim 高压无功门槛|p.u.|优先核实|1.2 高于 REECA1 的 Vup，查两段高压控制是否协调。
Lvpnt1 低压有功高点|p.u.|条件项|大于低点。零有功工况影响有限。
Lvpnt0 低压有功低点|p.u.|条件项|小于高点。零有功工况影响有限。
Iolim 高压无功电流限值|p.u.|优先核实|负号符合手册，绝对值大于 REECA1 的 1.05，需检查实际限流次序。
Tfltr 低压测量滤波|s|条件项|正值。当前低压有功逻辑未启用。
Khv 高压补偿增益|模型值|待标定|按过压试验标定吸收无功的速度和方向。
Iqrmax 无功爬坡上限|p.u./s|优先核实|99 对应约 10 ms 可变 1 p.u.，近似快速放开，需核设备。
Iqrmin 无功爬坡下限|p.u./s|优先核实|−99 与上限对称，需核故障清除后的恢复斜率。
Accel 迭代加速系数|系数|一致|0.7 满足 0 < Accel ≤ 1。属于求解参数。
""")
block('REECA1',"""
控制母线号|节点|一致|0 为本地 BUS4 控制。
PFFLAG 功率因数模式|开关|一致|0 避免零有功设备采用恒功率因数控制。
VFLAG 控制目标|开关|优先核实|0 选择电压，需和 BUS1、柴油机的调压目标协调。
QFLAG 调节方式|开关|优先核实|1 启用电压或无功调节。改 0 虽未立即滑极但储能无功触限。
PFLAG 转速相关|开关|一致|无功补偿设备不需要有功跟随转速。
PQFLAG 限流优先级|开关|一致|0 无功优先，符合补偿用途。
Vdip 欠压触发|p.u.|待标定|低于正常电压，按低压支撑要求核对。
Vup 过压触发|p.u.|待标定|高于正常电压，需核对与 Volim 的配合。
Trv 电压滤波|s|待标定|20 ms，需纳入闭环相位校核。
dbd1 死区下界|p.u.|一致|负号正确，死区宽度仍需按设备核对。
dbd2 死区上界|p.u.|一致|与下界对称。
Kqv 故障无功增益|模型值|待标定|按电压跌落深度和注入电流轨迹核实。
Iqh1 注入电流上界|p.u.|一致|与总电流上限比较量级相容，注意与已有无功叠加。
Iql1 注入电流下界|p.u.|一致|符号和上下限次序正确。
Vref0 初始给定|p.u.|一致|0 表示按初始端电压初始化。
Iqfrz 故障后保持值|p.u.|条件项|Thld=0，无额外保持期。
Thld 恢复保持|s|待标定|0 立即恢复，检查清除瞬间无功突变。
Thld2 有功限幅保持|s|条件项|无额外保持，装置潮流有功为零。
Tp 有功滤波|s|条件项|正值，有功通道作用有限。
QMax 无功上限|p.u.|待标定|约 10.01 Mvar，接近 SAV 10。不同控制模式下须核实际生效环节。
QMin 无功下限|p.u.|待标定|约 −10.01 Mvar。原仿真出现超过该幅值的无功，查限幅所在支路。
VMAX 调压上限|p.u.|一致|高于初始 1.02，需核触限策略。
VMIN 调压下限|p.u.|一致|低于初始 1.02，需核触限策略。
Kqp 无功比例|模型值|条件项|当前选电压控制。若切换至 Q 控制需复查零增益。
Kqi 无功积分|模型值|条件项|当前选电压控制。切 Q 模式前核参数完整性。
Kvp 电压比例|模型值|优先核实|5 与本地储能调压共同作用，需联合扫参。
Kvi 电压积分|模型值|优先核实|40 改 4 后 22 s 内未滑极，但储能到无功下限。
Vbias 电压偏置|p.u.|一致|无额外偏置。不能替代无功分配。
Tiq 电流延时|s|待标定|需结合 Tg 核实是否重复计入。
dPmax 上升率|p.u./s|条件项|正号正确，当前有功近零。
dPmin 下降率|p.u./s|条件项|负号正确，当前有功近零。
PMAX 有功上限|p.u.|优先核实|0.05 对应 0.5 MW，SAV 的 PT 为 0。核是否仅为软件余量。
PMIN 有功下限|p.u.|一致|0 与潮流下限一致。关注初始化近零电流舍入。
Imax 总电流上限|p.u.|优先核实|1.05 为电流约束，不等于 10 Mvar 固定无功上限。
Tpord 功率指令滤波|s|条件项|正值。装置以无功调节为主。
"""+''.join(f"V{ch}{i} 曲线电压点|p.u.|一致|四点严格递增，覆盖 0.10 到 1.20 p.u.。\\nI{ch}{i} 对应电流|p.u.|待标定|四点均为 1.05，等效平坦上限。核是否符合实际低压限流。\\n" for ch in 'qp' for i in range(1,5)).replace('\\n','\n'))

block('WTBTB60',"""
pole_pairs 极对数|对|一致|5 与 S500 等效源码一致。额定转速对应机侧约 625 Hz，独立于电网基频。
rect_mode 整流|开关|一致|1 可控整流，转速和电流环投入。
coupling 气电耦合|开关|条件项|0 关闭，俯仰参数不参与该工况。
opt_z 高度寻优|开关|条件项|0 固定高度，不宜据此研究高度寻优。
pitch_mode 额定限制|开关|需处理|0 表示不钳位。每站 8 MW 已高于 7.664 MW 标称参数，须先统一气动容量和潮流。不能直接开限幅。
turb_mode 湍流开关|开关|条件项|0 固定风，模型时钟仍以 1 s/s 积分。K+8 的非零导数有明确来源。
Rs 定子电阻|Ω|一致|与 1 MW 等效模板按 1/k 缩放一致。k 约 7.664。
Ld 直轴电感|H|一致|按并联数量除以 k，保持电气时间尺度。
Lq 交轴电感|H|一致|等于 Ld，按非凸极永磁机假设。
ψf 磁链|Wb|一致|沿用单机磁链。不是柴油机参数。
J 等效转动惯量|kg·m²|一致|采用机械惯量，按 k 放大。不能与 GENSAL 的 H 混用。
阻尼系数|N·m·s/rad|待标定|忽略机械损耗，核机械效率及折算轴端。
ρ0 参考密度|kg/m³|待标定|标准大气假设。沙漠与高海拔场景需换实测温压。
R_eff 等效半径|m|一致|为折算的 R/G，不是叶轮实际半径。
v_ref 参考风速|m/s|待标定|按目标功率反标的参考高度风速，不能替代实测。
Cdc 直流电容|F|一致|按 1 MW 模板乘 k，核电容储能。
Vdc_ref 直流母线|V|一致|与等效单机电压一致。
Rchop 泄放电阻|Ω|一致|按并联比例除以 k，核连续能量能力。
Vchop_on 开启阈值|V|一致|高于关闭电压，对应 1.10 p.u.。
Vchop_off 退出阈值|V|一致|介于额定和开启阈值之间。
Kp_vdc 电压比例|W/V|一致|随场站规模乘 k，匹配标定脚本。
Ki_vdc 电压积分|W/(V·s)|一致|随场站规模乘 k，匹配标定脚本。
Qref 无功给定|var|一致|与正常潮流零无功相符。故障支撑另算。
Vlvrt 穿越门槛|p.u.|待标定|低于 0.9 进入穿越逻辑，需并网曲线支撑。
Klvrt 无功支撑|var/p.u.|优先核实|绝对增益 500000 在各容量组相同。核是否应随并联规模变动，避免标幺支撑随渗透率变。
Plvrt_max 故障有功|W|一致|按 1 MW 模板 0.2 MW 乘 k，电压跌落时还按电压折减。
Imax 电流上限|p.u.|优先核实|按 11.493 MVA 而非 7.664 MW 换算。需统一过流、变流器容量及风场机组数。
Kp_w 转速比例|A/(rad/s)|优先核实|各容量组相同，电流使用绝对量，核并联等效后的带宽。
Ki_w 转速积分|A/rad|优先核实|源码 iq_ref 含 Ki_w·x_w，核积分状态基准以及多机等效。
Ti 机侧电流滞后|s|优先核实|5 ms。K+6 导数 −0.074862 A/s 对应电流差约 −0.000374 A。应核浮点量化与初值。
α 整流电压系数|系数|条件项|可控整流下不使用二极管支路。
β 整流转矩系数|系数|条件项|仅不控整流支路使用。
a1 俯仰阻尼项|模型值|条件项|气电耦合关闭。
a2 俯仰刚度项|模型值|条件项|气电耦合关闭。
b0 风速激励项|模型值|条件项|气电耦合关闭。
k_veff 有效风速|1/度|条件项|气电耦合关闭。
z_ref 参考高度|m|一致|与 10 m 参考风速配合使用。
z_op 工作高度|m|待标定|固定 500 m，需场景资料。
shear 风切变|指数|待标定|1/7 为幂律假设，跨场景复用需证据。
k_rho 密度梯度|kg/m⁴|待标定|线性随高度降低，需核当地大气。
τz 高度响应|s|条件项|高度寻优关闭。
z_min 高度下限|m|一致|低于 500 m 工作点。
z_max 高度上限|m|条件项|模型搜索边界，不能作为实际许可飞行高度。
P_rated 额定与缩放|W|需处理|参与气动 CT 缩放。潮流 8 MW 高出约 4.38%。未启用限幅，须确认是缩放因子还是额定值。
ω_rated 额定转速|rad/s|条件项|约 7500 rpm，pitch_mode=0 时未施加该上限。
i_ref 湍流强度|比例|条件项|湍流关闭，当前不影响输入。
fmin 湍流频率下限|Hz|条件项|低于上限，湍流关闭。
fmax 湍流频率上限|Hz|条件项|湍流关闭。即使开启，设定上限低于约 2.89 Hz 两机模态。
""")
assert len(mapping)==286
assert all((k,i) in mapping for k,vs in mem.items() for i in range(1,len(vs)+1))

def net(kind,bus,field,val,unit,status,note,src='50.raw · 1-50b.sav 导出'):
 add('潮流与网络',kind,bus,field,'—',val,unit,status,note,src)
net('系统','全网','SBASE / 基频','100 / 60','MVA / Hz','优先核实','按原 IEEE 系统为 60 Hz。若目标为中国 50 Hz，重建基准、转速及线路参数，不能只改输出换算。')
net('系统','全网','负荷动态转换','100% I / 100% Z','有功 / 无功','优先核实','有功恒流，无功恒阻抗。未见电机、UPS 或可中断负荷动态模型，故障恢复与实际场景可能不同。','psse50_worker.py · CONL')
net('系统','全网','积分步长','2','ms','优先核实','覆盖 DEGOV 延迟边界。快环节另做收敛验证。','audit_diesel.py')
net('系统','全网','ASTR 阈值','0.01','状态导数','需处理','严格 ASTR 返回 5。结合 K+8 时钟和 K+6 电流残差处理，不统一抬到 1。','主试验 psse.log')
for row in section('50','BUS'):
 b=int(row[0]);net('母线',b,'电压基准 / 类型 / 幅值 / 相角',' / '.join(str(row[i]) for i in (2,3,7,8)),'kV / 类型 / p.u. / °','优先核实' if b in (2,8) else '一致',
 f'保存值在正常电压范围 {row[10]}–{row[9]} p.u. 内。'+('69 kV 为系统母线，补发电机端额定电压及升压变压器折算。' if b in (2,8) else '类型 1 负荷、2 发电、3 平衡。'))
for row in section('50','LOAD'):
 b=int(row[0]);x,y=row[5:7];pf=x/math.hypot(x,y)
 net('负荷',b,'PL / QL',f'{x:g} / {y:g}','MW / Mvar','优先核实' if b>=12 else '一致',
     f'功率因数 {pf:.4f}。'+(f'若取 0.90，则 Q 应为 {x*math.tan(math.acos(.9)):.3f} Mvar。若已补偿需注明。' if b>=12 else '与 0.90 近似一致。')+'原始 IP、IQ、YP、YQ 均为零。')
for row in section('50','GENERATOR'):
 b=int(row[0]);w=b>=15
 def g(field,idx,unit,status,note): net('电源',b,field,' / '.join(f'{row[i]:g}' for i in idx),unit,status,note)
 g('PG / QG',[2,3],'MW / Mvar','一致',f'保存值。视在功率 {math.hypot(row[2],row[3]):.3f} MVA。复算值见跨工况表。')
 g('MBASE',[9],'MVA','优先核实' if b!=4 else '待标定',('每站 8 MW、MBASE 11.493、P_rated 7.664 MW、PT 30 MW，四种口径需说明。' if w else '作为参数折算基准。额定容量、过载能力和保护需独立核实。'))
 g('PT / PB',[17,18],'MW','需处理' if w else '优先核实','30 MW 大于设备 MBASE，不能直接用于调度。' if w else ('接近额定转速的调速器上下限不同。满载时还需留出无功裕度。' if b in (2,8) else '需与有功限值及控制模式对应。'))
 g('QT / QB',[4,5],'Mvar','优先核实','仅为潮流区间。'+('正常 Q=0，故障无功另核。' if w else '需根据运行点检查 P–Q 能力曲线和限流。'))
 g('ZR / ZX',[10,11],'p.u.','一致' if b in (2,8) else '待标定','ZX 匹配 X″d，电阻忽略。' if b in (2,8) else ('用户模型电流注入有 Norton 补偿，不能直接解读为线路电抗。' if w else '核并网电抗器实际数据，避免与显式线路重复。'))
 g('VS / IREG',[6,7],'p.u. / 节点','优先核实','多装置采用 1.02 p.u. 本地设定，查无功分配。' if not w else '恒无功时 VS 不等于实际端电压。')
 g('RT / XT / GTAP',[12,13,14],'p.u.','待标定','未配置隐式升压变。'+('BUS1 符合 REGFMA1 接口要求。' if b==1 else '对照一次接线。'))
for x in section('50','BRANCH'):
 b=f'{int(x[0])}–{int(x[1])}'
 net('线路',b,'R / X / B',' / '.join(f'{z:g}' for z in x[3:6]),'p.u.','优先核实' if x[5] or not x[3] else '待标定',
 ('1 p.u. 充电约 %.2f Mvar。核线路长度及电压基准。'%(100*x[5]) if x[5] else ('电阻及充电均取零，确认是否仅为等效电抗。' if x[3]==0 else '按 100 MVA 折算，需实际线路长度和导线。'))+'12 组热额定均未填。')
tr=section('50','TRANSFORMER')
for i in range(0,len(tr),4):
 x,y,z,t=tr[i:i+4];b=f'{int(x[0])}–{int(x[1])}'
 net('变压器',b,'R / X / S基准 / 两侧分接',f'{y[0]:g} / {y[1]:g} / {y[2]:g} / {z[0]:g}∶{t[0]:g}','p.u. / MVA','优先核实','CZ=1，阻抗按系统基准，100 MVA 不是设备铭牌。无铜损、无励磁支路、热额定缺失。'+('本支路为 BUS8 接入通道，影响同步转矩。' if b=='7–8' else ''))
sc=[]
for tag,u in flow.items():
 f=tag if 'step' not in tag else 'base'+tag[0]
 g=u['corrected']; c=dyn('../psse36/'+('1/1-'+f if not f.startswith('base') else 'base/'+f[-1]+'s')+'.dyr')
 rate=[round(c[b,'WTBTB60'][43]/1e6,4) for b in (15,16,17)]
 vals=[math.hypot(z[1],z[2]) for z in [g[1],g[3]]]
 notes=[]
 if tag=='25':notes.append('两机视在功率超过 MBASE，另有 7 项柴油机参数改变')
 if g[1][4]>g[1][3]:notes.append('柴油机 PT 大于机基准容量')
 if u['initial']!=0:notes.append('保存状态码非零，先重解')
 if abs(u['saved'][0][1]-g[0][1])>.1:notes.append('平衡机有功明显变化')
 if tag=='85':notes.append('两机均达 PB 下限')
 if tag=='base1':notes.append('各风场分配为 6、12、6 MW，区别于 50% 组')
 if tag=='50':notes.append('主工况，详见参数表')
 sc.append([tag,'%.2f'%sum(r[5] for r in section(f,'LOAD')),f"{u['initial']} → {u['final']}",f"{u['saved'][0][1]:.3f} → {g[0][1]:.3f}",f'{g[1][1]:g} / {g[3][1]:g}',f'{vals[0]:.3f} / {vals[1]:.3f}',f'{g[1][4]:g} / {g[1][5]:g}',' / '.join(f'{z[1]:g}' for z in g[-3:]),' / '.join(map(str,rate)),'。'.join(notes) or '复算收敛'])
diesel=[]
for model,block_ in params.items():
 for i,(name,lo,hi) in enumerate(block_):
  ref=next(x for x in rows if x[1]==model and x[2]=='2' and x[4].endswith('CON'+str(start[model][0]+i)))
  a,b=[results[name+str(k)] for k in (0,1)]
  diesel.append([model,ref[3],ref[5],ref[6],lo,hi,a['Hz'],b['Hz'],a['zeta_pct'],b['zeta_pct'],a['tau_s'],b['tau_s'],round(abs(a['zeta_pct']-b['zeta_pct']),3)])
diesel.sort(key=lambda v:-v[-1])
print('rows',len(rows),'loaded',len(mapping),'cases',len(sc))

sheets=[
[['类别','模型','母线','参数','编号','原值','单位','判断','依据与处理建议','来源','单项试验'],rows],
[['模型','参数','原值','单位','值 A','值 B','A Hz','B Hz','A 阻尼 %','B 阻尼 %','A τ 秒','B τ 秒','阻尼差绝对值（百分点）'],diesel],
[['工况','负荷 MW','求解码 前→后','平衡机 MW 前→后','柴发 MW','柴发 MVA','柴发 PT / PB（MW）','各风场 MW','各风场 P_rated（MW）','核查事项'],sc]]
with open('../rerun50/xd_pair/results.csv',encoding='utf-8-sig') as f:
 paired=[[r[k] for k in ['tag','Xdp','Xdpp','gap','Hz','zeta_pct','tau_s']] for r in csv.DictReader(f)]
assert len(paired)==9
sheets.append([['编号','X′d','X″d=ZX','间距 p.u.','频率 Hz','阻尼比 %','时间常数 s'],paired])
html=Path('template.html').read_text(encoding='utf8').replace('DATA_JSON',json.dumps(sheets,ensure_ascii=False))
Path('参数核查.html').write_text(html,encoding='utf8')

