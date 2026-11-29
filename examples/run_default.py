"""
Working example: run the app's default scenario with the standalone solver (no browser).

    python examples/run_default.py

Inputs are the web app's default slider values. The expected output is listed in the
README ("Working example"); the browser app shows the same numbers for the same inputs.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from solver import runout  # noqa: E402

# the app's default inputs
VOLUME = 10000.0      # release volume V (m^3)
WIDTH = 20.0          # channel width b (m)
THETA1_DEG = 30.0     # upper-reach slope (degrees)
PHI_DEG = 20.0        # friction angle (degrees)
XI = 500.0            # Voellmy turbulence coefficient (m/s^2)

res = runout.run_runout(VOLUME, WIDTH, THETA1_DEG, PHI_DEG, XI)

print(f"Inputs: V = {VOLUME:,.0f} m^3, b = {WIDTH:g} m, theta_1 = {THETA1_DEG:g} deg, "
      f"phi = {PHI_DEG:g} deg, xi = {XI:g} m/s^2")
print(f"Release block:            {res['release_length']:.1f} m long x {runout.H0:g} m deep")
print(f"Front stopped:            {res['stopped']}, at t = {res['t_final']:.1f} s")
print(f"Runout (front position):  {res['runout']:.1f} m")
print(f"Peak front speed:         {res['peak_front_speed']:.2f} m/s")
print(f"Peak Froude number:       {res['peak_froude']:.2f}")
print(f"Max deposit thickness:    {res['max_deposit_thickness']:.1f} m (approximate)")
print(f"Outflow through outlet:   {100 * res['outflow_fraction']:.1f} %")
print(f"Mass balance error:       {abs(res['mass_error']):.1e}")
