"""Quality gates and plots. Run in a new process after read50.py."""
import json
import gzip
import sys
import re
from check_response import pencil, table, np
from rerun50 import OUT
from run_lsysan import find_exe, run_case


def data(path):
    with gzip.open(path) as fp:
        raw=json.load(fp)
    keep=np.r_[np.diff(raw['time'])>0,True]
    d={k:np.asarray(v)[keep] for k,v in raw.items()}
    if np.any(np.diff(d['time'])<=0) or not all(np.isfinite(x).all() for x in d.values()):
        raise ValueError(path)
    return d


def analyze(f,cfg,log):
    tag=cfg['tag']
    part=log.split('BEGIN_JOB '+tag+'\n')[1].split('END_JOB '+tag+'\n')[0]
    meta=json.loads((f/(tag+'.json')).read_text())
    gov=meta['machine'].get('2GOV')
    ratio=gov[7]/meta['dt'] if gov else None
    failures=part.lower().count('network not converged')
    row=dict(group=f.name,tag=tag,event=cfg['event'],step_ms=round(1000*meta['dt'],5),
             changes=json.dumps(cfg['changes']),init_suspect='initial conditions suspect' in part.lower(),
             unconverged=failures,delay_steps=round(ratio,3) if ratio else '',
             status='',Hz='',zeta_pct='',sigma='',tau_s='',angle_change_max_deg='',slip_s='',
             max_abs_Q2_after2_Mvar='',end_deg='',span_s='',end_Q1_Mvar='',end_Q4_Mvar='')
    if cfg['event']=='astr':
        ierr=int(re.search('ASTR_RESULT '+re.escape(tag)+r' (\d+)',part).group(1))
        row['status']='ASTR rejected, ierr='+str(ierr) if ierr else 'diagnostic only, tol='+str(cfg.get('tol',.01))
        if not ierr:
            report=run_case(find_exe(),f/(tag+'.lsa'),f/(tag+'_diag'))
            table(f/(tag+'_diag')/'diagnostic_only.csv',[report])
        return row
    if failures:
        row['status']='REJECT network'
        return row
    d=data(f/(tag+'.json.gz'))
    t=d['time']
    if t[-1]<cfg.get('end',5.)-.005:
        raise RuntimeError(f'{tag} ended early')
    w=d['SPD2']-d['SPD8']
    a=d['ANGL2']-d['ANGL8']
    diff=abs(a-a[0])
    slips=t[diff>=360]
    row.update(span_s=round(t[-1],3),angle_change_max_deg=round(max(diff),5),end_deg=round(a[-1],4),
               slip_s=round(slips[0],4) if slips.size else '',
               max_abs_Q2_after2_Mvar=round(max(abs(d['VARS2'][t>2]))*100,4),
               end_Q1_Mvar=round(100*d['VARS1'][-1],4) if 'VARS1' in d else '',
               end_Q4_Mvar=round(100*d['VARS4'][-1],4) if 'VARS4' in d else '')
    flags=[]
    if row['init_suspect']:
        flags.append('init warning')
    if ratio and ratio>12.001:
        flags.append('delay>12 steps')
    if slips.size:
        flags.append('relative slip')
    if row['max_abs_Q2_after2_Mvar']>12:
        flags.append('Q2 outside load-flow limits')
    if cfg['event']!='quiet':
        if np.ptp(w[t<.95])>1e-5 or np.ptp(w[(t>1.2)&(t<2)])<1e-6:
            flags.append('insufficient signal or initial drift')
        else:
            fit=pencil(t,w,1.2)
            if fit:
                freq,zeta=fit
                sigma=-2*np.pi*freq*zeta/np.sqrt(10000-zeta*zeta)
                row.update(Hz=freq,zeta_pct=zeta,sigma=round(sigma,4),tau_s=round(-1/sigma,4))
            else:
                flags.append('no decaying candidate')
    row['status']=' | '.join(flags) or 'review'
    return row


def plot(lookup,dest):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c6d1d5',
                         'ytick.color':'#30495b','xtick.color':'#30495b','font.size':10})
    teal='#007974'
    red='#b5452d'
    ink='#18384c'
    def get(tag):
        return data(lookup[tag]/(tag+'.json.gz'))
    fig,axes=plt.subplots(3,1,figsize=(11,9.0))
    fig.subplots_adjust(top=.86,left=.102,right=.96,bottom=.09,hspace=.60)
    fig.text(.065,.944,'50% 风电工况   |   早期摆动衰减后，原模型仍会滑极',color=ink,weight='bold',fontsize=17)
    fig.text(.065,.896,'PSS/E 36.2.1    ·    仅改变 BUS1 构网储能的无功下垂系数    ·    两台柴油机参数相同',color='#516c7d',fontsize=11)
    for ax in axes:
        ax.grid(axis='y',color='#e6edef')
        ax.set_axisbelow(True)
    for tag,c,label in [('traceP',red,'原参数   mq = 0.05'),('mq01small',teal,'对照   mq = 0.01')]:
        d=get(tag)
        t=d['time']
        k=(t>1.1)&(t<3.3)
        axes[0].plot(t[k],60000*(d['SPD2']-d['SPD8'])[k],c=c,lw=2.5 if c==red else 1.7,
                     ls='-' if c==red else '--',label=label)
    axes[0].set(xlim=(1.1,3.3),ylabel='转速差（mHz）')
    axes[0].legend(loc='upper right',frameon=False,ncol=2)
    axes[0].set_title('小脉冲撤除后  |  两组转速差几乎重合，阻尼比都约 14%',loc='left',color=ink,pad=9)
    for tag,c in [('trace',red),('mq01',teal)]:
        d=get(tag)
        t=d['time']
        a=d['ANGL2']-d['ANGL8']
        sel=(t>=1.2)&(t<=22)
        axes[1].plot(t[sel],d['VARS2'][sel]*100,c=c,lw=1.9)
        axes[2].plot(t[sel],a[sel]-a[0],c=c,lw=1.9)
    for ax in axes[1:]:
        ax.set_xlim(1.2,22)
        ax.set_xticks([2,5,8,11,14,17,20,22])
        ax.axvline(5,c='#8c9fa8',ls=':',lw=1.3)
    axes[1].axhline(-12,ls='--',color='#8c9fa8',lw=1)
    axes[1].text(1.55,-16,'潮流下限 −12 Mvar',color='#546b7a')
    axes[1].set_ylabel('无功（Mvar）')
    axes[1].set_title('BUS14 短路清除后  |  原参数下，BUS2 柴油机持续吸收无功',loc='left',color=ink,pad=9)
    axes[2].axhline(360,c='#82959e',ls='--',lw=1)
    axes[2].text(5.3,180,'归档记录在 5 s 结束',color='#526d7f')
    axes[2].text(10.0,380,'约 16 s 越过 360°',color=red)
    axes[2].set_ylim(-30,465)
    axes[2].set_ylabel('相对角变化（°）')
    axes[2].set_title('同一次短路  |  BUS2 与 BUS8 的相对功角变化，按故障前初值归零',loc='left',color=ink,pad=9)
    axes[2].set_xlabel('仿真时间（s）')
    fig.text(.066,.016,'步长 2 ms。小脉冲为 BUS2 并联电导，额定电压下 0.25 MW。两种扰动都在 1.0 s 施加、1.1 s 撤除。',color='#526d7f',fontsize=9)
    fig.savefig(dest/'comparison.png',dpi=155)
    plt.close(fig)


if __name__=='__main__':
    names=sys.argv[1:] or ['study']
    rows=[]
    lookup={}
    dest=OUT/('study' if names==['study'] else 'analysis')
    dest.mkdir(exist_ok=True)
    for name in names:
        folder=OUT/name
        log=(folder/'psse.log').read_text(errors='replace').replace('\r','')
        for cfg in json.loads((folder/'jobs.json').read_text()):
            rows.append(analyze(folder,cfg,log))
            lookup[cfg['tag']]=folder
    table(dest/'results.csv',rows)
    plot(lookup,dest)
    print(len(rows),'cases reviewed. See',dest)
    for row in rows:
        if row['slip_s'] or 'REJECT' in row['status'] or row['event']=='astr':
            print(row['tag'],row['slip_s'],row['status'])
