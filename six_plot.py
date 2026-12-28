import csv
from compare_diesel import dest
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'axes.spines.top':False,
  'axes.spines.right':False,'axes.edgecolor':'#b5c7ce','axes.labelcolor':'#305263',
  'xtick.color':'#415563','ytick.color':'#415563','font.size':10})
def rows(name):
    with open(dest/name,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
tr={r['tag']:r for r in rows('six_hz.csv') if r['case']=='sixHz'}
an=[r for r in rows('explicit_delay.csv') if r['A_source']=='fixed100']
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.2))
fig.subplots_adjust(left=.08,right=.975,top=.75,bottom=.165,wspace=.28)
ink='#19364b'; col='#007976'; red='#ba5135'
fig.text(.045,.90,'50% 风电工况   |   接入电抗和发动机延时的影响',fontsize=16,color=ink,weight='bold')
for ax,title in [(a,'两处柴油机各串入相同电抗'),(b,'调速器延时增加，早期阻尼降低')]:
    ax.grid(axis='y',alpha=.25)
    ax.set_title(title,loc='left',pad=10,color=ink,fontsize=11)
xs=[0,3,6,9,12]
for label,tag,c in [('新机组','n',col),('原机组','o',red)]:
    a.plot(xs,[float(tr[tag+str(x)]['Hz']) for x in xs],'-o',color=c,label=label)
a.set(xlabel='附加电抗（%，各机 18 MVA 基准）',ylabel='振荡频率（Hz）',xticks=xs,ylim=(2,6.5))
b.plot([float(x['delay_ms']) for x in an],[float(x['zeta_pct']) for x in an],ls='--',color=red,label='显式时延计算（静态风电）')
xs=[2,4,8,12,16.7,20,24]
b.plot(xs,[float(tr['delay'+str(round(x*10))]['pct']) for x in xs],'-o',color=col,label='PSS/E 时域（动态风电）')
b.set(xlabel='发动机延时（ms）',ylabel='阻尼比（%）',xticks=[2,8,12,16.7,20,24],ylim=(1.8,9.1))
for ax in [a,b]:ax.legend(frameon=False,loc='best',fontsize=9)
fig.savefig(dest/'six_hz.png',dpi=125)

