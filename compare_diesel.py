from review50 import data,OUT,np,table
from check_response import load
import json
def modes(d,start=1.106,stop=2.5,dt=.005,rank=12):
    t=d['time']
    y=d['SPD2']-d['SPD8']
    yy=np.interp(np.arange(start,stop,dt),t,y)
    h=np.lib.stride_tricks.sliding_window_view(yy,len(yy)//3+1)
    u,s,vh=np.linalg.svd(h[:,:-1],full_matrices=False)
    r=min(rank,np.count_nonzero(s>1.e-9*s[0]))
    z=np.linalg.eigvals((u[:,:r].T@h[:,1:]@vh[:r].T)/s[:r])
    poles=np.log(z[abs(z)>1e-10].astype(complex))/dt
    poles=poles[(poles.real<30)&(poles.real>-350)]
    X=np.exp(np.outer(np.arange(len(yy))*dt,poles))
    coeff=np.linalg.lstsq(X,yy,rcond=None)[0]
    res=np.linalg.norm(yy-(X@coeff).real)/np.linalg.norm(yy-yy.mean())
    out=[]
    for j,p in enumerate(poles):
        f=p.imag/(2*np.pi)
        if .3<f<30:
            weight=np.linalg.norm(2*(coeff[j]*X[:,j]).real)/np.linalg.norm(yy-yy.mean())
            out.append((round(weight,4),round(f,4),round(-100*p.real/abs(p),3),round(p.real,3)))
    return sorted(out,reverse=True),round(res,5)

from rerun50 import SRC,ROOT
import shutil
dest=ROOT/'diesel50'
def verify(folder,c,log):
    tag=c['tag']
    assert ('END_JOB '+tag+'\n') in log
    part=log.split('BEGIN_JOB '+tag+'\n')[1].split('END_JOB '+tag+'\n')[0]
    assert 'network not converged' not in part.lower()
    if 'Initial conditions suspect:' in part:
        flagged=part.split('Initial conditions suspect:')[1].split('Channel output')[0]
        assert 'WTBTB60' in flagged and all(s not in flagged for s in ('GENSAL','GENTPJ1','DC4B','DEGOV','COMP','SEXS'))
    m=json.loads((folder/(tag+'.json')).read_text())
    assert m['frequency']==60
    for bus in (2,8):
        i=m['bus'].index(bus)
        assert m['MBASE'][i]==18 and abs(m['PGEN'][i]-12)<1e-5
        for k,vals in c.get('profile',{}).items():
            name={'G':'GEN','E':'EXC','V':'GOV','C':'COMP'}[k]
            if k=='G':
                assert abs(complex(m['zsorce'][i])-complex(.015625,vals[10]))<1e-6
                assert abs(m['PMAX'][i]-14.4)<1.e-6
            if k=='E':
                assert m['machine'][str(bus)+'EXC_FLAGS']==vals[:2]
                vals=vals[2:]
            np.testing.assert_allclose(m['machine'][str(bus)+name],vals,rtol=2e-6,atol=1.e-9)
        assert m['machine'][str(bus)+'GOV'][7]/m['dt']<=12.001
    return m

def power_fit(d,p):
    t=d['time']
    sel=(t>=1.2)&(t<=2.7)
    x=t[sel]-1.2
    a=np.exp(p*x)
    M=np.column_stack((np.ones(len(x)),x,x*x,a.real,-a.imag))
    def fit(k):
        v=(d[k+'2']-d[k+'8'])[sel]
        y=np.linalg.lstsq(M,v,rcond=None)[0]
        return complex(*y[-2:]),round(np.linalg.norm(v-M@y)/np.linalg.norm(v-np.mean(v)),4)
    w,r=fit('SPD')
    mech,e=fit('PMEC')
    return round((mech/w).real,4),r,e

def main():
    rows=[]; windows=[]; curves={}
    for group in ['archive','literature','litExtra','reload50']:
        folder=OUT/group
        if group=='archive':
            jobs=[dict(tag='archive',event='fault',end=5)]
        else:
            assert 'finished' in (folder/'RUN_STATUS.txt').read_text()
            log=(folder/'psse.log').read_text(errors='replace').replace('\r','')
            jobs=json.loads((folder/'jobs.json').read_text())
        for c in jobs:
            tag=c['tag'];event=c['event']
            if group=='archive':
                d=load(SRC/'1/1-50.out')
                dt=1.; h=1.5;gv=5.
            else:
                m=verify(folder,c,log)
                d=data(folder/(tag+'.json.gz'))
                dt=round(m['dt']*1000,5)
                h=round(m['machine']['2GEN'][4 if c.get('ngen')==16 else 3],5)
                gv=round(m['machine']['2GOV'][3],4)
            if group=='reload50':
                for k in d:
                    np.testing.assert_equal(d[k],curves[tag][k][:len(d[k])])
            else:curves[tag]=d
            t=d['time']; w=d['SPD2']-d['SPD8']; a=d['ANGL2']-d['ANGL8']; a-=a[0]
            assert t[-1]>c.get('end',5.)-.01 and np.ptp(w[t<.95])<1.e-5
            slip=t[abs(a)>=360]
            row=dict(group=group,tag=tag,event=event,dt_ms=dt,H_s=h,Kgov=gv,end_s=round(t[-1],3),
                slip_s=round(slip[0],4) if len(slip) else '',peak_rel_Hz_1101_2=round(max(abs(w[(t>=1.101)&(t<2)]))*60,7),
                angle_peak_deg=round(max(abs(a)),5),angle_end_deg=round(a[-1],5),
                Q1_end_Mvar=round(d['VARS1'][-1]*100,5) if 'VARS1' in d else '',
                Q4_end_Mvar=round(d['VARS4'][-1]*100,5) if 'VARS4' in d else '',
                Hz='',zeta_pct='',sigma='',tau_s='',Re_Pm_over_w='',spd_resid='',Pm_resid='')
            if event!='quiet':
                for start,stop,interval,rank in [(1.2,4.8,.01,8),(1.2,4.8,.01,12),(1.13,3.35,.005,12)]:
                    fit,res=modes(d,start,stop,interval,rank)
                    for order,(weight,f,z,alpha) in enumerate(fit[:3],1):
                        windows.append(dict(group=group,tag=tag,start=start,stop=stop,rank=rank,order=order,Hz=f,zeta_pct=z,sigma=alpha,weight=weight,resid=res))
                        if rank==8 and order==1 and (event=='shunt' or tag in ['archive','oldF','old01F']):
                            row.update(Hz=f,zeta_pct=z,sigma=alpha,tau_s=round(-1/alpha,4) if alpha<0 else '')
                            if event=='shunt':
                                row['Re_Pm_over_w'],row['spd_resid'],row['Pm_resid']=power_fit(d,complex(alpha,2*np.pi*f))
            rows.append(row)
    assert len(rows)==40
    table(dest/'comparison.csv',rows)
    table(dest/'modes.csv',windows)
    for src,fn in [('benchF.sav','diesel50.sav'),('benchF.dyr','diesel50.dyr'),('coordF.dyr','diesel50_mq01.dyr')]:
        shutil.copyfile(OUT/'literature'/src,dest/fn)
    print('Validated 39 PSS/E runs plus archive, both saved-case replays match.')
    plot(curves,rows)

def plot(d,rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.edgecolor':'#c5d3d7','axes.labelcolor':'#37566a',
                         'xtick.color':'#415563','ytick.color':'#415563','font.size':10})
    ink='#163550'
    gray='#718193'
    red='#b94f34'
    blue='#006e7b'
    purple='#7757a1'
    fig,axes=plt.subplots(4,1,figsize=(11.5,12.7))
    fig.subplots_adjust(left=.105,right=.96,bottom=.082,top=.88,hspace=.65)
    fig.text(.06,.952,'50% 风电工况  |  更换柴油机后，早期摆动更快、衰减更慢',fontsize=18,weight='bold',color=ink)
    for i,(s,col) in enumerate([('王一同原始归档',purple),('原模型重跑',red),('新柴油机',blue),('新柴油机 + 储能 mq=0.01',gray)]):
        fig.text([.061,.28,.487,.659][i],.917,'━━  '+s,fontsize=11,color=col)
    for i,(ax,title,unit,lim) in enumerate(zip(axes,
             ['小扰动撤除后的两机转速差    |    原模型 2.89 Hz，新模型 6.01 Hz',
              'BUS14 短路清除后的两机转速差    |    新模型出现多个相近频率分量',
              '同一短路后的相对功角变化    |    原模型约 16 s 越过 360°',
              '同一短路后的储能无功    |    仅换柴油机后，无功仍停在约 18 Mvar'],
             ['转速差（mHz）','转速差（Hz）','相对功角变化（°）','BUS1 无功（Mvar）'],
             [(1.1,3.6),(1.1,3.6),(1.1,22),(1.1,60)])):
        ax.grid(axis='y',alpha=.23)
        ax.set_title(title,loc='left',color=ink,fontsize=12,pad=9,weight='bold')
        ax.set_ylabel(unit)
        ax.set_xlabel('仿真时间（s）',labelpad=2)
        ax.set_xlim(lim)
        if i==2:ax.axhline(360,color=gray,lw=.8,ls='--')
        series=[[('oldP',red),('benchP',blue)],[('benchF',blue),('oldF',red),('archive',purple)],
                [('oldF',red),('benchF',blue),('coordF',gray)],[('oldF',red),('benchF',blue),('coordF',gray)]][i]
        for k,col in series:
            obj=d[k]; t=obj['time']
            if i<2:y=(obj['SPD2']-obj['SPD8'])*(60000 if i==0 else 60)
            elif i==2:
                y=obj['ANGL2']-obj['ANGL8'];y-=y[0]
            else:y=100*obj['VARS1']
            ok=(t>=1.101)&(t<=lim[1]+.001)
            if k=='oldF' and i>=2:ok &= t<=16.04
            ax.plot(t[ok],y[ok],color=col,lw=1.6,ls='--' if k in ['archive','coordF'] else '-')
    fig.text(.065,.025,'小扰动为 BUS2 投入 0.25 MW 并联电导。两项扰动均从 1.0 s 持续至 1.1 s。原模型长时曲线截到首次滑极附近。',fontsize=10,color=ink)
    fig.savefig(dest/'compare.png',dpi=145)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(11.5,4.5))
    fig.subplots_adjust(left=.084,right=.975,top=.73,bottom=.18,wspace=.26)
    fig.text(.05,.90,'相同的发电机和励磁系统，改变惯量和调速器',fontsize=16,weight='bold',color=ink)
    fig.text(.05,.81,'━━  原 DEGOV 参数',color=red,fontsize=11)
    fig.text(.30,.81,'━━  文献 DEGOV 参数',color=blue,fontsize=11)
    for i,(key,label) in enumerate([('zeta_pct','阻尼比（%）'),('tau_s','振幅降至 1/e 的时间（s）')]):
        for code,col in [('o',red),('v',blue)]:
            a=[r for r in rows if r['group']=='litExtra' and r['tag'][0]==code]
            ax[i].plot([r['H_s'] for r in a],[r[key] for r in a],'-o',c=col,lw=2)
            ax[i].set_xlabel('总惯性常数 H（s）')
            ax[i].set_ylabel(label)
            ax[i].grid(axis='y',alpha=.2)
            ax[i].set_xticks([.6,.7359,.9,1.1,1.3,1.5],['0.60','0.736','0.90','1.10','1.30','1.50'])
    fig.savefig(dest/'cross.png',dpi=140)
    plt.close(fig)
if __name__=='__main__':main()

