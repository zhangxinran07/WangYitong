"""Offline regression checks on the paired grid-frequency study."""
import csv,unittest,re
from run_grid import DEST,G50,DEFAULT_HZ,H50,r,case
from math import isclose

def block(file,name):
    a=file.read_text(encoding='ascii').split('BEGIN '+name+' DATA')[1].split('0 / END OF '+name+' DATA')[0]
    return [s.split(',') for s in a.splitlines() if s.strip() and not s.startswith('@')]

class TestBaseFrequency(unittest.TestCase):
    def test_defaults(self):
        self.assertEqual(DEFAULT_HZ,50)
        self.assertEqual(case('trial')['expected_hz'],50)
        self.assertAlmostEqual(H50,.7359*(50/60)**2*400/360)
        self.assertEqual(G50[10],.16)
        t=(DEST/'grid50Hz.dyr').read_text(encoding='ascii')
        self.assertEqual(t.count("'GENTPJ1'"),2)
        self.assertEqual(t.count("'WTBTB60'"),3)
        self.assertEqual(t,case('trial')['custom_dyr'])
        self.assertEqual((DEST/'grid50Hz_mq01.dyr').read_text(encoding='ascii'),case('trial',mq=.01)['custom_dyr'])

    def test_network(self):
        a=r.ROOT/'audit50/50.raw';b=DEST/'grid50Hz.raw'
        for src,hz in [(a,60),(b,50)]:
            self.assertEqual(float(src.read_text().splitlines()[1].split('/')[0].split(',')[5]),hz)
        for group,count in [('BRANCH',19),('TRANSFORMER',16),('LOAD',11)]:
            before,after=block(a,group),block(b,group)
            self.assertEqual(len(before),count);self.assertEqual(len(after),count)
            for i,(old,new) in enumerate(zip(before,after)):
                if group=='BRANCH':
                    self.assertEqual(float(old[3]),float(new[3]))
                    for k in (4,5,20,22):
                        self.assertAlmostEqual(float(new[k]),float(old[k])*5/6,delta=6.e-6)
                elif group=='TRANSFORMER' and i%4==1:
                    self.assertAlmostEqual(float(new[1]),float(old[1])*5/6,delta=6.e-6)
                elif group=='LOAD':
                    self.assertEqual([float(v) for v in old[5:7]],[float(v) for v in new[5:7]])
        for v in block(b,'GENERATOR'):
            idx=int(v[0])
            self.assertAlmostEqual(float(v[11]),{1:.05*5/6,2:.16,4:.10*5/6,8:.16}.get(idx,1.),places=6)
            if idx in [2,8]:
                self.assertAlmostEqual(float(v[10]),.02025)
                self.assertEqual(float(v[2]),12.)

    def test_time_data(self):
        with (DEST/'results.csv').open(encoding='utf-8-sig') as f: rows={r['tag']:r for r in csv.DictReader(f)}
        self.assertEqual(len(rows),26)
        for label,hz in [('grid50',50),('grid60',60),('share50',50),('share60',60)]:
            for s in 'PFQ':
                z=rows[label+s]
                self.assertEqual(float(z['system_Hz']),hz)
                self.assertGreaterEqual(float(z['end_s']),59.99)
                self.assertFalse(z['slip_s'])
            self.assertLess(float(rows[label+'Q']['angle_max_deg']),.001)
        self.assertLess(abs(float(rows['reloadP']['Hz'])-float(rows['grid50P']['Hz'])),.01)
        for k in ['grid50P','grid60P']:
            for ch in ['ANGL','POWR','PMEC']:
                self.assertLess(abs(float(rows[k]['Hz'])-float(rows[k][ch+'_Hz'])),.01)
if __name__=='__main__':unittest.main()

