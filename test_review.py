"""在完成三步复核后，运行 python -m unittest -v test_review。"""
import tempfile
import unittest
from pathlib import Path

from check_response import ROOT, OUT, load, pencil, diesel_settings
from run_lsysan import TAGS, parse_eig, parse_matrix, diesel_mode
import numpy as np


class ReviewTests(unittest.TestCase):
    def test_headers_are_not_results(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)/'empty.txt'
            p.write_text('EIGENVALUES:\n NO.    REAL    IMAG    DAMP    FREQ\n')
            with self.assertRaises(ValueError):
                parse_eig(p)
            with self.assertRaises(ValueError):
                parse_matrix(p)

    def test_modes_match_original(self):
        for tag, expected in zip(TAGS, (5, 5, 5, 5, 7, 9)):
            with self.subTest(tag=tag):
                orig = parse_eig(ROOT/'psse36/1'/f'{tag}eig.txt')
                run = OUT/'lsysan'/tag
                roots = parse_eig(run/'eig.txt')
                A, labels = parse_matrix(run/'mat.txt')
                self.assertEqual(len(roots), len(orig))
                self.assertEqual(len(roots), len(A))
                pole, phase, _, _ = diesel_mode(A, labels)
                self.assertEqual(min(roots, key=lambda k: abs(pole-roots[k])), expected)
                self.assertLess(abs(orig[expected]-roots[expected]), .01)
                self.assertGreater(phase, 170)
                if tag=='85':
                    self.assertGreater(roots[40].real, 11)
                    self.assertGreater(roots[48].real, .5)

    def test_known_signal(self):
        t = np.arange(0, 5, .001)
        y = 0.02 + np.exp(-2*t)*np.cos(2*np.pi*2.3*t)
        freq, zeta = pencil(t,y,1.3)
        self.assertAlmostEqual(freq,2.3,places=3)
        self.assertAlmostEqual(zeta, 200/np.hypot(2,2*np.pi*2.3),places=2)
        self.assertIsNone(pencil(t,0*t,1.3))

    def test_channels(self):
        paths = list((ROOT/'psse36').glob('*/*.out'))
        self.assertEqual(len(paths),23)
        for p in paths:
            d = load(p)
            t = d['time']
            self.assertTrue(np.all(np.diff(t)>0))
            sel = (t>1.35)&(t<2.5)
            angle = d['ANGL2']-d['ANGL8']
            speed = d['SPD2']-d['SPD8']
            base = np.linalg.lstsq(speed[sel,None],np.gradient(angle[sel],t[sel]),rcond=None)[0][0]/360
            self.assertAlmostEqual(base,60,delta=.1)
            if p.stem=='1-50':
                for key in ('SPD','ANGL','VOLT'):
                    for start in (1.2,1.3,1.5):
                        hz,_ = pencil(t,d[key+'2']-d[key+'8'],start)
                        self.assertAlmostEqual(hz,2.74,delta=.04)

    def test_case_inputs(self):
        cases = [diesel_settings(ROOT/'psse36/1'/f'1-{tag}.dyr') for tag in TAGS]
        self.assertNotEqual(cases[0], cases[1])
        self.assertTrue(all(c == cases[1] for c in cases[2:]))


if __name__ == '__main__':
    unittest.main()
