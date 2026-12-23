import numpy as np
import pytest

from experiments.single_scale.lambda_sweep import sweep as S


def test_pick_uses_the_ratio_and_its_limits():
    g, a = np.array([[1., 3.], [4., 9.]]), np.array([[9., 3.], [5., 0.]])
    assert S.pick(g, a, 0)[1:] == (0, 0)
    assert S.pick(g, a, 1)[1:] == (0, 1)
    assert S.pick(g, a, float('inf'))[1:] == (1, 1)


def test_balance_pools_every_pair():
    m = [(np.array([[2., 4.]]), np.array([[1., 1.]]), None), (np.array([[6.]]), np.array([[4.]]), None)]
    assert S.balance(m) == 4


def test_leave_one_out_never_uses_the_held_out_image():
    errors = {0.: dict(a=1., b=100., c=1.), 1.: dict(a=100., b=1., c=100.)}
    chosen, loo = S.leave_one_out(errors, [0., 1.], ['a', 'b', 'c'])
    assert chosen['b'] == 0. and loo['b'] == 100.  # the images a and c prefer 0, although b prefers 1
    assert S.best_ratio(errors, [0., 1.], ['a', 'b', 'c']) == 0.


def test_a_wrong_baseline_stops(monkeypatch):
    known = [dict(image='x.JPG', multiple='1.0', centre_error_m='5.0', reference_index='3')]
    monkeypatch.setattr(S, 'read_csv', lambda path: known)
    good = dict(n=1, at10=1, at20=1, median=5.0, max=5.0)
    assert S.check_current('rung_sac_1', {'x': (0, 0, 3)}, {'x': 5.0}, good) == 0
    for picks, errors, expected in (({'x': (0, 0, 3)}, {'x': 5.1}, good), ({'x': (0, 0, 2)}, {'x': 5.0}, good),
                                    ({'x': (0, 0, 3)}, {'x': 5.0}, good | dict(at10=0))):
        with pytest.raises(SystemExit):
            S.check_current('rung_sac_1', picks, errors, expected)
