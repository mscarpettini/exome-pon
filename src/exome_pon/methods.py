"""Numerical methods extracted from the exome CNV thesis."""

import numpy as np
from scipy.fft import fft, fftfreq


def spectral_profile(counts: np.ndarray) -> np.ndarray:
    """Return mid-band Fourier power for counts in genomic interval order.

    Each capture interval contributes one observation. The band is
    0.1 < f ≤ 0.3 cycles per interval, so its periods span 10/3 ≤ T < 10
    intervals. For example, f = 0.2 corresponds to one cycle every 5 intervals.
    Power is normalized over the retained half-spectrum before band selection.
    Fewer than ten input intervals yield an empty array.
    """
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
    """Return Pearson's correlation for two aligned, equal-length vectors.

    For fewer than two pairs or a constant vector, the coefficient is
    undefined and the result is NaN.
    """
    if len(a) < 2 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def bootstrap_counts(donors: np.ndarray, interval_order: np.ndarray,
                     draws: int, seed: int) -> np.ndarray:
    """Generate one integer count per interval from a donor-by-interval matrix.

    Visit columns in the supplied interval_order. At each column, draw donor
    counts independently with replacement using the sample seed. Divide each
    draw by the number of draws before summing, as in the thesis. Round to
    the nearest integer (ties to even) and return counts in input column order.
    """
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
