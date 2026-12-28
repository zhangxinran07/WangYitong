"""Diagnostic nonlinear eigenvalue calculation with the explicit DEGOV transport delay."""
from six_review import parse_matrix,OUT,data,np,table,dest
from diesel_benchmark import gov
from scipy.optimize import root

def close_loop(A,L,delay,torque,H,seed):
    # A is the exported fixed-Pm matrix. Add Pm feedback to d(speed)/dt.
    speed=[next(i-1 for i,v in L.items() if v.startswith(str(b)+' ') and v.endswith('GENTPJ1 K+4')) for b in (2,8)]
    def residual(pair):
        s=complex(*pair)
        T1,T2,T3,K,T4,T5,T6=gov[:7]
        G=-K*(1+s*T3)*(1+s*T4)*np.exp(-s*delay)/((1+s*T1+s*s*T1*T2)*s*(1+s*T5)*(1+s*T6))
        B=A.astype(complex)
        for i,pm0 in zip(speed,torque):
            B[i,i]+=(G+pm0)/(2*H)
        diff=s-min(np.linalg.eigvals(B),key=lambda z:abs(z-s))
        return [diff.real,diff.imag]
    sol=root(residual,seed,tol=1.e-10)
    if not sol.success or np.linalg.norm(sol.fun)>1.e-7:raise ValueError(sol)
    return sol.x

def main():
    rows=[]
    f=OUT/'sixStatic'
    d=data(f/'fixed0.json.gz')
    pm=[float(d['PMEC'+str(bus)][0]) for bus in (2,8)]
    import json
    meta=json.loads((f/'fixed0.json').read_text())
    assert all(abs(meta['machine'][str(b)+'GEN'][4]-.7359)<1e-6 for b in [2,8])
    for tag in ['fixed100','fixed10']:
        A,L=parse_matrix(f/(tag+'mat.txt'))
        assert not any('DEGOV' in l for l in L.values())
        # Track only the local oscillatory branch; this is not a full delay spectrum.
        x=[-3.,39.]
        for ms in [2,4,6,8,10,12,14,16,16.7,18,20,22,24]:
            x=close_loop(A,L,ms/1000,pm,.7359,x)
            rows.append(dict(A_source=tag,delay_ms=ms,sigma=round(x[0],6),Hz=round(x[1]/(2*np.pi),5),
                             zeta_pct=round(-100*x[0]/np.linalg.norm(x),5)))
    table(dest/'explicit_delay.csv',rows)
if __name__=='__main__':main()

