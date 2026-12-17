"""Statistics against known answers."""

import pytest

from analysis import stats


@pytest.mark.parametrize("count, total, low, high", [(0, 10, 0, 0.3085), (5, 10, 0.1871, 0.8129), (10, 10, 0.6915, 1)])
def test_exact_interval(count, total, low, high):
    assert stats.clopper_pearson(count, total) == pytest.approx((low, high), abs=1e-4)


def test_trend():
    # R: prop.trend.test(c(10, 15, 25), c(50, 50, 50)) gives X-squared = 10.125
    z, p = stats.cochran_armitage([10, 15, 25], [50, 50, 50])
    assert z == pytest.approx(10.125**0.5, abs=0.02)
    assert p == pytest.approx(0.00146, abs=1e-4)
    assert stats.cochran_armitage([5, 5, 5], [50, 50, 50])[1] == pytest.approx(1)
