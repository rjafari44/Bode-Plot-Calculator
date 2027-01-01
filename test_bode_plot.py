"""Run with:  python3 -m unittest"""

import unittest

import matplotlib
matplotlib.use('Agg')       # Draw without opening a window
import numpy as np

from bode_plot import BodeWindow, System, classify_filter, find_margins, parse_expression, read_transfer_function, stability


def make(num, den):
    return System(parse_expression(num), parse_expression(den))


class Parsing(unittest.TestCase):
    def test_valid_inputs(self):
        for text, expected in {
            's + 5': [1, 5],
            '5s + 1': [5, 1],                   # The 5 belongs to s, not to the whole expression
            '0.2s + 2': [0.2, 2],
            '-3s^2 + s': [-3, 1, 0],
            's^5 + 5s^4 + 3s + 1': [1, 5, 0, 0, 3, 1],
            '0.2(s + 10)(s + 2)': [0.2, 2.4, 4],
            '0.2*(s+10)': [0.2, 2],
            '2s(s + 1)': [2, 2, 0],
            '(s + 1)^2': [1, 2, 1],
            '-(s - 1)': [-1, 1],
            '(s/10 + 1)': [0.1, 1],
            '(s**2 + 2s + 5)(s + 1)': [1, 3, 7, 5],
        }.items():
            with self.subTest(text):
                np.testing.assert_allclose(parse_expression(text), expected)

    def test_typos_are_rejected(self):
        for text in ('', 's +', '(s + 1', 'x + 1', '(s + 1) + 5', 's2 + 1', 's^1.5'):
            with self.subTest(text), self.assertRaises(Exception):
                parse_expression(text)


class WholeTransferFunction(unittest.TestCase):
    def test_valid_inputs(self):
        for text, num, den in (
            ('10/(s + 5)', [10], [1, 5]),
            ('H(s) = 10 / (s + 5)', [10], [1, 5]),
            ('50/(s(s + 1)(s + 5))', [50], [1, 6, 5, 0]),
            ('(s^2 + 100)/(s^2 + 6s + 100)', [1, 0, 100], [1, 6, 100]),
            ('1/(s/10 + 1)', [1], [0.1, 1]),
            ('K/(s + 5)', [1], [1, 5]),
            ('-K/(s + 5)', [-1], [1, 5]),
            ('K(s + 10)/(s(s + 2))', [1, 10], [1, 2, 0]),
            ('5K(s + 1)/(s + 2)', [5, 5], [1, 2]),
            ('(10/(s + 5))', [10], [1, 5]),
        ):
            with self.subTest(text):
                result = read_transfer_function(text)
                np.testing.assert_allclose(result[0], num)
                np.testing.assert_allclose(result[1], den)
        self.assertEqual(read_transfer_function('s + 5'), ([1, 5], None))

    def test_typos_are_rejected(self):
        for text in ('', '10/', '/(s + 5)', '1/s/2', '10/(s + 5', '10)/(s + 5)', '(s + K)/(s + 1)', 's + K', '1/(Ks + 1)', '0/(s + 1)'):
            with self.subTest(text), self.assertRaises(ValueError):
                read_transfer_function(text)

    def test_gain_only_shifts_the_magnitude(self):
        w = np.logspace(-1, 2, 50)
        num, den = read_transfer_function('50/(s(s + 1)(s + 5))')
        mag, phase = System(num, den).bode(w)
        louder, same_phase = System(num, den, gain=10).bode(w)
        np.testing.assert_allclose(louder, mag + 20)
        np.testing.assert_allclose(same_phase, phase)


class Analysis(unittest.TestCase):
    def test_classification(self):
        for num, den, expected in (
            ('1', 's + 5', 'Low-Pass'),
            ('100', 's^2 + 3s + 100', 'Low-Pass with a Resonant Peak'),
            ('s^2', 's^2 + 14.14s + 100', 'High-Pass'),
            ('4s', 's^2 + 4s + 100', 'Band-Pass'),
            ('s^2 + 100', 's^2 + 6s + 100', 'Notch / Band-Stop'),
            ('s - 5', 's + 5', 'All-Pass'),
            ('0.2(s + 10)', 's(s + 2)', 'Integrator / Low-Pass'),
            ('1', '(s + 1)^5', 'Low-Pass'),
        ):
            with self.subTest(f'{num} / {den}'):
                self.assertEqual(classify_filter(make(num, den)), expected)

    def test_stability(self):
        self.assertEqual(stability(make('1', 's + 1')), 'Stable')
        self.assertEqual(stability(make('1', 's(s + 1)')), 'Marginally Stable')
        self.assertEqual(stability(make('1', 's - 1')), 'Unstable')

    def test_margins(self):
        # K / (s(s+1)(s+5)) reaches -180 degrees at sqrt(5) rad/s, where the gain is K/30
        phase_margin, gain_margin = find_margins(make('50', 's(s + 1)(s + 5)'))
        self.assertAlmostEqual(gain_margin[0], -20 * np.log10(50 / 30), places=2)
        self.assertAlmostEqual(gain_margin[1], np.sqrt(5), places=3)
        self.assertAlmostEqual(phase_margin[0], -10.53, places=1)
        self.assertEqual(find_margins(make('1', 's + 5')), (None, None))


class Window(unittest.TestCase):
    def test_dragging_a_pole_moves_its_mirror_image(self):
        window = BodeWindow(make('100', 's^2 + 4s + 100'))
        pole = next(p for p in window.system.poles if p.imag > 0)

        class Mouse:
            inaxes = window.map_ax
            xdata, ydata = pole.real, pole.imag
        window.grab(Mouse)
        Mouse.xdata, Mouse.ydata = -5, 6
        window.drag(Mouse)
        window.drop(Mouse)
        self.assertEqual(sorted(window.system.poles, key=lambda p: p.imag), [-5 - 6j, -5 + 6j])


if __name__ == '__main__':
    unittest.main()
