"""Validate PSS/E readbacks and analyse channels using the actual base frequency."""
from compare_diesel import modes, data, np, table, OUT
from run_grid import DEST, G50, R50
from pathlib import Path
import json,sys,shutil,re

def measure(c,m,log,folder,d):
    tag=c['tag']; hz=m['frequency']
    assert hz==c['expected_hz']
    section=log.split('BEGIN_JOB '+tag+'\n')[1].split('END_JOB '+tag+'\n')[0]
    assert 'network not converged' not in section.lower(),tag
    assert len(m['voltage'])==17 and .95<min(m['voltage'])<=max(m['voltage'])<1.05
    for bus in [2,8,15,16,17]:
        i=m['bus'].index(bus)
        assert abs(m['PGEN'][i]-(12 if bus in (2,8) else 8))<1e-5
        if bus>8:continue
        assert m['MBASE'][i]==18 and abs(m['PMAX'][i]-14.4)<1e-5
        vals=m['machine']
        for name,k in [('GEN','G'),('GOV','V'),('COMP','C'),('EXC','E')]:
            exp=c['profile'][k]
            if k=='E':
                assert vals[str(bus)+'EXC_FLAGS']==exp[:2]
                exp=exp[2:]
            np.testing.assert_allclose(vals[str(bus)+name],exp,atol=1.e-8,rtol=2.e-6)
        z=complex(m['zsorce'][i])
        assert abs(z.imag-c['profile']['G'][10])<1e-6
        if c['variant']=='full':
            assert abs(z.real-R50)<1e-6
            np.testing.assert_allclose(c['profile']['G'],G50)
    assert vals['2GOV'][7]/m['dt']<=12.001
    if c['event']=='astr':
        assert 'ASTR_RESULT '+tag+' 5' in section and 'WTBTB60' in section
        return
    t=d['time']; w=(d['SPD2']-d['SPD8'])*hz
    a=d['ANGL2']-d['ANGL8'];a-=a[0]
    assert t[-1]>=c['end']-.01 and np.ptp(w[t<.95])<.0005
    slip=t[np.abs(a)>=360]
    post=(t>=1.101)&(t<2)
    row=dict(tag=tag,group=folder.name,variant=c['variant'],event=c['event'],system_Hz=hz,
             H_s=round(vals['2GEN'][4],7),TD_ms=round(1000*vals['2GOV'][7],4),
             step_ms=round(1000*m['dt'],5),mq=c['changes'].get('mq',.05),end_s=round(t[-1],3),
             init_warning='initial conditions suspect' in section.lower(),
             Vmin0=round(min(m['voltage']),6),Vmax0=round(max(m['voltage']),6),
             Pslack=round(m['PGEN'][0],6),Q2=round(m['QGEN'][1],5),Q8=round(m['QGEN'][3],5),
             speed_peak_Hz_1101_2s=round(max(abs(w[post])),7),angle_max_deg=round(max(abs(a)),6),
             angle_end_deg=round(a[-1],6),slip_s=round(slip[0],4) if len(slip) else '',
             Q1_start_Mvar=round(100*d['VARS1'][0],5),Q1_end_Mvar=round(100*d['VARS1'][-1],5),
             Q4_end_Mvar=round(100*d['VARS4'][-1],5),Hz='',zeta_pct='',tau_s='',residual='',alt_Hz='',alt_pct='',
             ANGL_Hz='',POWR_Hz='',PMEC_Hz='')
    if c['event']=='shunt':
        main,res=modes(d,1.2,4.8,.01,8)
        alt,_=modes(d,1.13,3.35,.005,12)
        weight,f,z,sig=main[0]
        row.update(Hz=f,zeta_pct=z,tau_s=round(-1/sig,4) if sig<0 else '',residual=res,
                   alt_Hz=alt[0][1],alt_pct=alt[0][2])
        for ch in ('ANGL','POWR','PMEC'):
            dd={'time':t,'SPD2':d[ch+'2'],'SPD8':d[ch+'8']}
            row[ch+'_Hz']=modes(dd,1.2,4.8,.01,8)[0][0][1]
    return row

def review(name):
    f=OUT/name; dest=DEST if name=='grid_compare' else DEST/'latest'
    dest.mkdir(exist_ok=True,parents=True)
    rows=[]; wave={}; replay=[]
    for folder in [f,OUT/(name+'_reload')]:
        assert 'finished' in (folder/'RUN_STATUS.txt').read_text()
        log=(folder/'psse.log').read_text(errors='replace').replace('\r','')
        for c in json.loads((folder/'jobs.json').read_text()):
            k=c['tag'];m=json.loads((folder/(k+'.json')).read_text())
            d=data(folder/(k+'.json.gz')) if c['event']!='astr' else None
            row=measure(c,m,log,folder,d)
            if row is None:continue
            if k.startswith('reload'):
                original=wave['grid50'+k[-1]]
                diffs={s:float(max(abs(d[s]-original[s][:len(d[s])]))) for s in ('time','SPD2','SPD8','ANGL2','ANGL8','VOLT2','VOLT8','VOLT14','VARS1')}
                for s,val in diffs.items():
                    assert val<({'time':1e-6,'SPD':2e-6,'VOLT':1e-4,'ANGL':.005,'VARS':.001}[re.sub('[0-9]','',s)]), (s,val)
                replay.append(dict(tag=k,**diffs))
            wave[k]=d;rows.append(row)
    table(dest/'results.csv',rows)
    table(dest/'replay_delta.csv',replay)
    for stem,fn in [('grid50P.sav','grid50Hz.sav'),('grid50P.dyr','grid50Hz.dyr'),
                     ('grid50P_solved.raw','grid50Hz.raw'),('share50P.dyr','grid50Hz_mq01.dyr')]:
        shutil.copyfile(f/stem,DEST/fn)
    assert float((DEST/'grid50Hz.raw').read_text().splitlines()[1].split('/')[0].split(',')[5])==50
    if name=='grid_compare':plot(wave,rows,dest)
    print('Verified',len(rows),'time-domain runs plus strict ASTR check, output',dest)

def plot(d,rows,dest):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'axes.spines.top':False,
      'axes.spines.right':False,'axes.edgecolor':'#bdd0d6','axes.labelcolor':'#36526a',
      'xtick.color':'#415563','ytick.color':'#415563','font.size':10})
    ink='#16344c';blue='#006e78';red='#bf5633';purple='#775390'
    fig,axes=plt.subplots(3,1,figsize=(11.6,9.8))
    fig.subplots_adjust(left=.11,right=.964,top=.84,bottom=.102,hspace=.59)
    fig.text(.06,.947,'50% 风电工况   |   50 Hz 机组的相对摆动衰减更慢',color=ink,fontsize=18,weight='bold')
    fig.text(.06,.897,'━  50 Hz   ·   H = 0.568 s',color=blue,fontsize=11)
    fig.text(.352,.897,'━  60 Hz   ·   H = 0.736 s',color=red,fontsize=11)
    fig.text(.65,.897,'┄  50 Hz   ·   储能 mq = 0.01 对照',color=purple,fontsize=11)
    lookup={r['tag']:r for r in rows}
    for i,(title,unit,lim) in enumerate([
      ('小扰动撤除后的两机转速差   |   主频分别为 6.10 和 6.01 Hz','转速差（mHz）',(1.1,4.8)),
      ('BUS14 三相短路清除后的两机转速差   |   50 Hz 组的初期峰值更大','转速差（Hz）',(1.1,3.6)),
      ('短路后的储能无功   |   两种基频下，原下垂设置均使无功升到约 18 Mvar','BUS1 无功（Mvar）',(1.1,60))]):
        ax=axes[i];ax.grid(axis='y',alpha=.22)
        ax.set_title(title,loc='left',color=ink,pad=8,fontsize=11.5,weight='bold')
        ax.set_ylabel(unit);ax.set_xlabel('仿真时间（s）',labelpad=1);ax.set_xlim(lim)
        for key,c in [('grid60',red),('grid50',blue)]+([('share50',purple)] if i==2 else []):
            k=key+('P' if i==0 else 'F');o=d[k];t=o['time']
            y=(o['SPD2']-o['SPD8'])*lookup[k]['system_Hz']*(1000 if i==0 else 1) if i<2 else 100*o['VARS1']
            hit=(t>=1.101)&(t<=lim[1]+.001)
            ax.plot(t[hit],y[hit],lw=1.6,color=c,ls='--' if key=='share50' else '-')
    fig.text(.064,.022,'同一 100 ms 扰动，1.0 s 投入、1.1 s 撤除。主对照的储能 mq = 0.05。转速差按各自系统基频折算。',color=ink,fontsize=10)
    fig.savefig(dest/'compare.png',dpi=135)
    plt.close(fig)

if __name__=='__main__':review(sys.argv[1] if len(sys.argv)>1 else 'grid_compare')

