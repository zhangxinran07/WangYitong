"""Regression checks on the completed PSS/E 36.2.1 reference run."""
import unittest
import csv
from review50 import data, np
from rerun50 import OUT, BASE, variant
import re

S=OUT/'study'


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (S/'results.csv').open(encoding='utf-8-sig') as f:
            cls.rows={r['tag']:r for r in csv.DictReader(f)}

    def test_mq_only(self):
        split=lambda s: re.findall(r"[^,\s/]+",s)
        base=split(BASE.read_text(encoding='ascii'))
        trial=split(variant({'mq':.01}))
        self.assertEqual(len(base),len(trial))
        self.assertEqual([(i,float(a),float(b)) for i,(a,b) in enumerate(zip(base,trial)) if a!=b],
                         [(16,.05,.01)])
        self.assertEqual(split((S/'mq01.dyr').read_text()),trial)

    def test_monitoring(self):
        self.assertEqual(len(self.rows),14)
        self.assertTrue(all(r['unconverged']=='0' for r in self.rows.values()))
        self.assertIn('ierr=5',self.rows['strict']['status'])
        self.assertTrue(all(r['init_suspect']=='True' for r in self.rows.values()))
        self.assertEqual(self.rows['ms1']['delay_steps'],'24.0')
        self.assertLess(float(self.rows['steady']['angle_change_max_deg']),.001)

    def test_slip(self):
        for tag,sec in [('ms1',16.05),('trace',16.02),('traceP',34.53)]:
            self.assertAlmostEqual(float(self.rows[tag]['slip_s']),sec,delta=.2)
        for tag in ['mq01','mq01small']:
            self.assertFalse(self.rows[tag]['slip_s'])
            self.assertGreaterEqual(float(self.rows[tag]['span_s']),59.99)
            self.assertLess(float(self.rows[tag]['angle_change_max_deg']),8)

    def test_damping(self):
        z=lambda k:float(self.rows[k]['zeta_pct'])
        self.assertAlmostEqual(z('traceP'),14,delta=.2)
        self.assertAlmostEqual(z('traceP'),z('mq01small'),delta=.15)
        self.assertGreater(z('bare'),12)
        self.assertGreater(z('q100')-z('q025'),5)

    def test_controller(self):
        for tag,mq in [('traceP',.05),('mq01',.01)]:
            d=data(S/(tag+'.json.gz'))
            sel=(d['time']>1.5)&(d['time']<(22 if tag=='traceP' else 4))
            err=d['VCMD']-d['VCMD'][0]-mq*(d['QFILT']-d['QFILT'][0])
            self.assertLess(max(abs(err[sel])),2e-6)
            if tag=='traceP':
                t=d['time']
                k=(t>15)&(t<20)
                growth=np.polyfit(t[k],np.log(abs(d['QFILT'][k]-d['QFILT'][0])),1)[0]
                self.assertAlmostEqual(growth,.71,delta=.04)


if __name__=='__main__':
    unittest.main()
