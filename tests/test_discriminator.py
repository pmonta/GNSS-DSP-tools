import unittest

import numpy as np

from gnsstools import discriminator


class FllAtanTest(unittest.TestCase):
  def test_phase_steps(self):
    # A data bit can reverse either prompt without changing the frequency.
    for start, step in [(80, 20), (-80, -20), (10, 20), (10, -20), (90, 5), (90, -5)]:
      previous = 1j if start==90 else np.exp(1j*np.deg2rad(start))
      current = np.exp(1j*np.deg2rad(start + step))
      for a in (current, -current):
        for b in (previous, -previous):
          with self.subTest(start=start, step=step, a=a, b=b):
            self.assertAlmostEqual(discriminator.fll_atan(a, b), np.deg2rad(step))

  def test_no_phase_reference(self):
    # Trackers initialize the previous prompt to zero.
    self.assertEqual(discriminator.fll_atan(1+0j, 0j), 0)
    self.assertEqual(discriminator.fll_atan(0j, 1+0j), 0)


if __name__=='__main__':
  unittest.main()
