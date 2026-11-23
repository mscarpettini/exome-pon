"""Numerical methods extracted from the exome CNV thesis."""

import numpy as np
from scipy.fft import fft, fftfreq


def spectral_profile(counts: np.ndarray) -> np.ndarray:
    n = len(counts)
    if n < 10:
        return np.empty(0)
    power = np.abs(fft(counts - counts.mean())[:n // 2]) ** 2
    total = power.sum()
    if total:
        power /= total
    freq = fftfreq(n)[:n // 2]
    return power[(freq > 0.1) & (freq <= 0.3)]


def correlation(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 2 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def bootstrap_counts(donors: np.ndarray, interval_order: np.ndarray,
                     draws: int, seed: int) -> np.ndarray:
    """Sample each interval in the thesis traversal order, then restore file order."""
    rng = np.random.default_rng(seed)
    result = np.empty(donors.shape[1], dtype=np.int64)
    # Bound the temporary index and draw matrices for exome-sized inputs.
    chunk = max(1, 65536 // draws)
    for offset in range(0, len(interval_order), chunk):
        intervals = interval_order[offset:offset + chunk]
        sampled_donors = rng.integers(donors.shape[0], size=(len(intervals), draws))
        sampled = donors[sampled_donors, intervals[:, None]]
        result[intervals] = np.rint((sampled / draws).sum(axis=1)).astype(np.int64)
    return result
