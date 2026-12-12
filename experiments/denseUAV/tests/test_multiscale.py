import pytest

from experiments.denseUAV.multiscale_report import mcnemar_mid_p, wilson


def test_wilson_interval():
    lo, hi = wilson(9, 48)
    assert lo == pytest.approx(0.1019, abs=1e-4)  # hand-computed
    assert hi == pytest.approx(0.3194, abs=1e-4)
    assert wilson(0, 10)[0] == pytest.approx(0.0)
    assert wilson(10, 10)[1] == pytest.approx(1.0)


def test_mcnemar_mid_p():
    # b = 0, c = 5: exact two-sided p = 2 / 32, mid-p subtracts P(X = 0) once more
    assert mcnemar_mid_p(0, 5) == pytest.approx(2 * (1 / 32 - 0.5 / 32))
    assert mcnemar_mid_p(3, 3) == pytest.approx(1.0)
    assert mcnemar_mid_p(0, 0) == 1.0
    assert mcnemar_mid_p(2, 7) == mcnemar_mid_p(7, 2)
