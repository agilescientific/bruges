import unittest
import numpy as np
from numpy import array

from bruges.filters import sinc
from bruges.filters import ricker
from bruges.filters import sweep
from bruges.filters import berlage
from bruges.filters import ormsby
from bruges.filters import ormsby_fft


class WaveletTest(unittest.TestCase):
    """
    Tests wavelets.
    """
    def taper(self, l):
        w = np.zeros(l)
        w[int(l/4):-int(l/4)] = 1
        return w

    def test_sinc(self):
        x = array([-0.        ,  0.        ,  0.        ,  0.        , -0.15321277,
                   -0.1887466 ,  0.17251039,  0.72943393,  1.        ,  0.72943393,
                    0.17251039, -0.1887466 , -0.15321277,  0.        ,  0.        ,
                    0.        , -0.        ])
        y, t = sinc(0.064, 0.004, np.arange(50, 100), taper=self.taper)
        self.assertTrue(np.allclose(x, y[3]))

    def test_ricker(self):
        x = array([0.88273185, 0.90950743, 0.9330604 , 0.95324475, 0.96993473,
                   0.9830259 , 0.99243608, 0.99810603, 1.        , 0.99810603,
                   0.99243608, 0.9830259 , 0.96993473, 0.95324475, 0.9330604 ,
                   0.90950743, 0.88273185])
        y, t = ricker(0.064, 0.004, np.arange(1, 10))
        self.assertTrue(np.allclose(x, y[1]))

    def test_sweep(self):
        x = array([-4.05494502e-21,  1.98145073e-03,  4.47812005e-03, -2.92402444e-02,
                   -4.51870411e-02,  7.71109377e-04, -2.19384783e-01,  1.55666436e-01,
                    1.00000000e+00,  1.55666436e-01, -2.19384783e-01,  7.71109377e-04,
                   -4.51870411e-02, -2.92402444e-02,  4.47812005e-03,  1.98145073e-03,
                   -4.05494502e-21])
        y, t = sweep(0.064, 0.004, [10, 100])
        self.assertTrue(np.allclose(x, y))

    def test_berlage(self):
        x = array([ 0.00000000e+00,  0.00000000e+00,  0.00000000e+00, -0.00000000e+00,
                   -0.00000000e+00, -0.00000000e+00, -0.00000000e+00, -0.00000000e+00,
                    0.00000000e+00,  2.89837052e-01,  9.13081427e-01,  1.00000000e+00,
                    5.34807890e-01,  4.23728793e-17, -2.85099378e-01, -3.05622598e-01,
                    -1.94302026e-01])
        y, t = berlage(0.064, 0.004, 25)
        self.assertTrue(np.allclose(x, y))

    def test_ormsby(self):
        x = array([ 0.03109604, -0.05796127, -0.15655105, -0.06436394, -0.06901495,
                   -0.39791603, -0.37263257,  0.43754754,  1.        ,  0.43754754,
                   -0.37263257, -0.39791603, -0.06901495, -0.06436394, -0.15655105,
                   -0.05796127,  0.03109604])
        y, t = ormsby(0.064, 0.004, [10, 20, 60, 80])
        self.assertTrue(np.allclose(x, y))

    def test_ormsby_fft_length(self):
        f = [[5, 10, 40, 60], [8, 15, 50, 80]]
        for n in (64, 65):
            for sym in (False, True):
                with self.subTest(n=n, sym=sym):
                    w, t = ormsby_fft(n * 0.002, 0.002, f, sym=sym)
                    size = 65 if sym else n
                    self.assertEqual(w.shape, (2, size))
                    self.assertEqual(t.shape, (size,))
                    self.assertEqual(t[32], 0)
                    np.testing.assert_array_equal(w[:, 32], [1., 1.])
                    if size == 65:
                        np.testing.assert_allclose(w, w[:, ::-1], atol=1e-12)

    def test_ormsby_fft_one_sample(self):
        f = [5, 10, 40, 60]
        for sym in (False, True):
            with self.subTest(sym=sym):
                w, t = ormsby_fft(0.002, 0.002, f, sym=sym)
                self.assertEqual(w.shape, (1,))
                self.assertEqual(t.shape, (1,))
                bank, _ = ormsby_fft(0.002, 0.002, [f, f], sym=sym)
                self.assertEqual(bank.shape, (2, 1))
                np.testing.assert_array_equal(bank, [[1.], [1.]])


if __name__ == '__main__':
    suite = unittest.TestLoader().loadTestsFromTestCase(WaveletTest)
    unittest.TextTestRunner(verbosity=2).run(suite)
