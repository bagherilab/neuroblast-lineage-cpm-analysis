"""Statistical tests used in the paper."""

import numpy as np
from scipy.stats import beta, norm


def clopper_pearson(count: int, total: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact confidence interval for a proportion."""
    low = beta.ppf(alpha / 2, count, total - count + 1) if count > 0 else 0.0
    high = beta.ppf(1 - alpha / 2, count + 1, total - count) if count < total else 1.0
    return float(low), float(high)


def cochran_armitage(counts: list[int], totals: list[int]) -> tuple[float, float]:
    """Test for a trend in proportions across ordered, evenly spaced groups. Returns z and p."""
    counts, totals = np.asarray(counts, dtype=float), np.asarray(totals, dtype=float)
    score = np.arange(len(counts))
    overall = counts.sum() / totals.sum()
    trend = (score * (counts - totals * overall)).sum()
    variance = overall * (1 - overall) * ((totals * score**2).sum() - (totals * score).sum() ** 2 / totals.sum())
    z = trend / np.sqrt(variance)
    return float(z), float(2 * norm.sf(abs(z)))


def format_p(p: float) -> str:
    return f"p = {p:.1e}" if p < 0.001 else f"p = {p:.3f}"
