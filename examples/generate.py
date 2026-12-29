"""Regenerate the synthetic benchmark XRD scan (angles in degrees, intensities in counts)."""

from pathlib import Path

import numpy as np

PEAKS = [(24.37, 0.32, 940), (43.18, 0.50, 620), (65.23, 0.70, 450)]


def synthetic() -> tuple[np.ndarray, np.ndarray]:
    """Build a three-peak Gaussian scan with curved background and seeded Gaussian noise."""
    x = np.linspace(10, 80, 3501)
    y = 75 + 0.048 * (x - 53) ** 2 + 40 * np.exp(-(x - 10) / 12)
    for center, width, height in PEAKS:
        y += height * np.exp(-4 * np.log(2) * ((x - center) / width) ** 2)
    return x, y + np.random.default_rng(42).normal(0, 1.8, len(x))


if __name__ == "__main__":
    out_path = Path(__file__).with_name("synthetic.xy")
    with out_path.open("w", newline="\n") as f:
        np.savetxt(
            f,
            np.column_stack(synthetic()),
            fmt="%.6f",
            header="2Theta (deg)   Intensity (counts)",
        )
