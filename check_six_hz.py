"""Independent channel and inertia checks on the saved PSS/E trajectories."""
from compare_diesel import data, modes, OUT, dest, np, table

def main():
    rows=[]
    for tag in ('oldP','oldH','slowH','benchP','gen','origGov','onlyGov','fine','half','other','coordP'):
        d=data(OUT/'literature'/(tag+'.json.gz'))
        t=d['time']
        row={'tag':tag}
        for channel in ('SPD','ANGL','POWR','PMEC'):
            # Fit channels independently, retaining the strongest pair in each fit.
            proxy={'time':t, 'SPD2':d[channel+'2'],'SPD8':d[channel+'8']}
            poles,err=modes(proxy,1.2,4.8,.01,8)
            strength,f,z,sigma=poles[0]
            row.update({channel+'_Hz':f,channel+'_zeta_pct':z,channel+'_sigma':sigma,
                        channel+'_residual':err})
        # Independent timing check by positive-going zero crossings of relative speed.
        w=d['SPD2']-d['SPD8']
        i=np.flatnonzero((t[:-1]>=1.2)&(t[1:]<=2.95)&(w[:-1]<=0)&(w[1:]>0))
        times=t[i]-w[i]*(t[i+1]-t[i])/(w[i+1]-w[i])
        row['crossing_Hz']=round(1/np.median(np.diff(times)),4) if len(times)>2 else ''
        # Project both individual electrical power traces at the measured speed pole.
        take=(t>=1.2)&(t<3.)
        x=t[take]-1.2
        pole=row['SPD_sigma']+2j*np.pi*row['SPD_Hz']
        a=np.exp(pole*x)
        M=np.column_stack([x**j for j in range(4)]+[a.real,-a.imag])
        def phasor(k):
            y=np.linalg.lstsq(M,d[k][take],rcond=None)[0]
            return complex(*y[-2:])
        row['power_phase_abs_deg']=round(abs(np.angle(phasor('POWR2')/phasor('POWR8'),deg=True)),2)
        rows.append(row)
    table(dest/'frequency_checks.csv',rows)
    b=next(r for r in rows if r['tag']=='benchP')
    assert max(abs(b[k+'_Hz']-b['SPD_Hz']) for k in ('ANGL','POWR','PMEC'))<.01
    assert abs(b['crossing_Hz']-b['SPD_Hz'])<.1
    print('Inertia-only approximation',rows[0]['SPD_Hz']*np.sqrt(1.5/.7359))
    print('New model',b)

if __name__=='__main__':main()
