"""Run from the Brewster repository root to reproduce the documentation figure."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import TPmod


press = np.logspace(-4, 2.4, 64)  # Increasing pressure, in bar.

# Type 2: alpha1, alpha2, logP1, logP3, T3
pars = np.array([0.5, 0.2, -1.0, 1.5, 1800.0])
temperature = TPmod.set_prof(2, None, press, pars)

if np.any(temperature <= 100.0):
    raise ValueError("Example profile reaches the 100 K floor; choose other parameters.")

fig, ax = plt.subplots(figsize=(4.5, 5))
ax.plot(temperature, press, color="#0072B2", lw=2)
for logp, label in [(pars[2], "logP1"), (pars[3], "logP3")]:
    ax.axhline(10.0**logp, color="0.5", ls=":", lw=1)
    ax.text(temperature.min(), 10.0**logp * 0.8, label, fontsize=9, color="0.3")
ax.set_yscale("log")
ax.invert_yaxis()
ax.set_xlabel("Temperature / K")
ax.set_ylabel("Pressure / bar")
ax.set_title("Type 2 profile")
fig.tight_layout()

output = Path("docs/source/_static/pt_type2_example.png")
fig.savefig(output, dpi=180)
print(f"Saved {output}; T range {temperature.min():.0f}-{temperature.max():.0f} K")
