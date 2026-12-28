"""Paired sensitivity tests of all 28 dynamic constants. Original case unchanged."""
import subprocess,sys
import rerun50 as r

params={
'GENSAL': [('Tdo1',2.4,3.6),('Tdo',.04,.06),('Tqo',.04,.06),('H',1.2,1.8),('D',.4,.6),
           ('Xd',1.71,2.16),('Xq',1.36,1.78),('Xdp',.225,.30),('Xdpp',.16,.22),
           ('Xl',.096,.144),('S10',.08,.12),('S12',.24,.36)],
'SEXS':[('ratio',.08,.12),('TB',8,12),('Ka',80,120),('TE',.08,.12),('Emin',-.2,.2),('Emax',3.2,4.8)],
'DEGOV':[('T1',.016,.024),('T2',.016,.024),('T3',.12,.18),('Kgov',4,6),('T4',.08,.12),
         ('T5',.024,.036),('T6',.004,.006),('Td',.016,.02),('Tmax',.9,1.2),('Tmin',-.05,.1)]}

def main():
    cases=[r.job('control','shunt',dt=.002)]
    for model,fields in params.items():
        for i,(name,a,b) in enumerate(fields):
            r.FIELDS[name]=(model,i)
            for j,val in enumerate((a,b)):
                kw={'diesel_zx':val} if name=='Xdpp' else {}
                cases.append(r.job(name+str(j),'shunt',dt=.002,changes={name:val},**kw))
    r.run(cases,'diesel28')
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),'diesel28'],check=True)

if __name__=='__main__':
    main()
