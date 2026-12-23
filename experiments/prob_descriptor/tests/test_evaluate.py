import numpy as np
import pytest

from experiments.prob_descriptor.evaluate import auc, compare, selection_key, settings, summarize

GRID = dict(center_sigma_px=[0, 1], correlation_length_px=[0, 2], floor_fraction=[.1])


def row(image, multiple, score, error, setting='a'):
    return dict(image=image, multiple=multiple, score=score, error_m=error, setting=setting)


def test_settings_are_unique_and_cover_every_variant():
    ids = [o['id'] for o in settings(GRID)]
    assert len(ids) == len(set(ids)) == 2 + 2 + 4
    assert 'baseline_s0' in ids


def test_search_takes_the_smallest_score_and_missing_images_fail():
    rows = [row('x', .8, -5., 30.), row('x', .9, -7., 3.), row('y', .9, 1., 4.)]
    r = summarize(rows, ['x', 'y', 'z'], .8)['a']
    assert r['search'] == {'x': 3., 'y': 4., 'z': np.inf}
    assert r['fixed'] == {'x': 30., 'y': np.inf, 'z': np.inf}
    assert r['robust'] == pytest.approx(2 / 6)


def test_selection_puts_20_m_successes_before_medians():
    a = dict(search={1: 19., 2: 19.}, fixed={1: 19., 2: 19.})
    b = dict(search={1: 1., 2: 25.}, fixed={1: 1., 2: 1.})
    assert selection_key(a) < selection_key(b)


def test_auc_and_comparison():
    correct = np.array([True, True, False])
    assert auc([3, 2, 1], correct) == 1 and auc([1, 1, 1], correct) == .5
    assert auc([1, 2], np.array([True, True])) is None
    base = dict(search={1: 5., 2: 50.}, fixed={1: 5., 2: 5.}, single=np.array([[5.], [50.]]))
    new = dict(search={1: 5., 2: 5.}, fixed={1: 50., 2: 5.}, single=np.array([[5.], [5.]]))
    c = compare(base, new)
    assert c['search'] == dict(gained=1, lost=0) and c['fixed'] == dict(gained=0, lost=1)
    assert c['single_change'] == .5
