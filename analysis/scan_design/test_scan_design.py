"""Synthetic numerical and scheduling tests, with no environmental observations."""

import unittest

import numpy as np

from scan_design import Profile, Timing, best_by_fraction, escape, exit_cdf, schedule, score, select
from fit_predict import age_integral, pooled_wind_medians, weighted_medians


class ScanDesignTest(unittest.TestCase):
    def setUp(self):
        ages = np.array([0., 5., 10., 20., 100.])
        self.point = Profile(ages, np.array([0., .5, 1., 1.4, 1.9]),
                             np.array([0., 100.]), np.array([0., 10000.]), np.asarray(6.))
        self.draws = Profile(ages, np.tile(self.point.stale, (3, 1)), self.point.wind_grid,
                             np.tile(self.point.clock, (3, 1)), np.full(3, 6.))
        self.timing = Timing(100, .05, .2, 30)

    def test_full_field_reduces_exactly_to_fixed(self):
        g, escaped = score(self.draws, self.timing, 1., 1, .5, paired=True)
        np.testing.assert_array_equal(g, np.zeros(3))
        np.testing.assert_array_equal(escaped, np.zeros(3))

    def test_staleness_integrates_and_uses_zero_acf_tail(self):
        np.testing.assert_allclose(age_integral([4., 8.], [.5, 0.], np.array([0., 4., 8., 16.])),
                                   [0, .5, 1., 1.5])

    def test_exact_weighted_even_median(self):
        np.testing.assert_array_equal(weighted_medians(np.array([1, 3, 9]), np.array([[1, 0, 1], [0, 1, 3]])),
                                      [5, 9])

    def test_wind_bootstrap_repeats_whole_block(self):
        result = pooled_wind_medians([np.array([1., 9.]), np.array([3., 5., 7.])],
                                      np.array([[1, 1], [0, 2], [1, 0]]))
        np.testing.assert_array_equal(result, [5, 5, 5])

    def test_escape_increases_with_time_and_narrows_with_roi(self):
        self.assertLess(escape(self.point, 2., .25, 40., .5), escape(self.point, 8., .25, 40., .5))
        self.assertGreater(escape(self.point, 8., .25, 40., .5), escape(self.point, 8., .75, 40., .5))
        self.assertEqual(float(escape(self.point, 8., .25, 40., 0.)), 0)

    def test_two_series_match_at_switch(self):
        result = exit_cdf(np.array([1. - 1e-8, 1., 1. + 1e-8]), 1.)
        np.testing.assert_allclose(result, .62922257, atol=2e-8)

    def test_fallback_cycle_must_fit_after_warmup(self):
        t = Timing(100, .05, 0., 11.)
        gains, k = best_by_fraction(self.point, t, .5, fractions=[.5, 1.], k_values=[1., np.inf])
        self.assertEqual(k[0], np.inf)
        self.assertEqual(gains[1], 0.)
        roi, horizon, escape_horizon = schedule(t, .5, np.inf)
        self.assertEqual((roi, horizon, escape_horizon), (2.5, np.inf, 6.))

    def test_budget_below_full_scan(self):
        report = select(self.point, self.draws, Timing(100, .05, .2, 4.), .5)
        self.assertEqual(report["status"], "full_scan_exceeds_budget")

    def test_paired_identical_draws_match_point(self):
        g, escape_fraction = score(self.point, self.timing, .25, 3, .5)
        draw_g, draw_escape = score(self.draws, self.timing, .25, 3, .5, paired=True)
        np.testing.assert_allclose(draw_g, g)
        np.testing.assert_allclose(draw_escape, escape_fraction)


if __name__ == "__main__":
    unittest.main()
