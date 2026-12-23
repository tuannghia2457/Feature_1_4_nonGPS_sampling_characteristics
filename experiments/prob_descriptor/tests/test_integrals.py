import numpy as np
import pytest

from core.common import paper_example_fields
from core.descriptor import compute_integral_descriptor
from experiments.prob_descriptor import integrals as I
from experiments.prob_descriptor.matching import gaussian_score, posterior_mass, squared_distance

EDGES = np.linspace(0, 20, 5)
CENTER = np.array([32.3, 30.8])


@pytest.fixture
def fields():
    rng = np.random.default_rng(1)
    p = I.blur(rng.random((64, 66)), 2)
    p = np.clip((p - p.min()) / np.ptp(p), 0, 1)
    return p, .2 + .6 * I.blur(rng.random(p.shape), 1)


def test_zero_blur_with_phi_is_the_core_descriptor():
    rgb = np.random.default_rng(0).integers(0, 256, (200, 210, 3))
    phi, g = paper_example_fields(rgb)
    edges = np.linspace(0, 80, 5)
    for center in ([101.2, 97.7], [30.0, 190.0]):  # the second disk is clipped by the image
        geom, app, _ = compute_integral_descriptor(center, phi, g, edges)
        mean, jitter, _ = I.describe([center], phi, g, edges, [0], [0])
        np.testing.assert_allclose(mean[0, 0], [geom, app], rtol=0, atol=1e-10)
        assert not jitter.any()


def expected(field, s, center=CENTER, edges=EDGES):
    return I.mean_sums(I.soften([field], s), center, edges, s, I.polar_nodes(edges))[0]


@pytest.mark.parametrize('s', [0, 1, 3])
def test_linear_monotone_bounded_and_l1_stable(fields, s):
    p, g = fields
    q = p ** 2  # q <= p
    mu = lambda f: expected(f, s)
    np.testing.assert_allclose(mu(.3 * p + .7 * q), .3 * mu(p) + .7 * mu(q), atol=1e-10)
    assert (mu(q) <= mu(p) + 1e-12).all() and (mu(q) >= 0).all()
    size = I.bin_sums([np.ones_like(p)], CENTER, EDGES)[0] if s == 0 else I.bin_areas(EDGES)
    assert (mu(p) <= size + 1e-9).all()
    assert (mu(g * p) <= g.max() * mu(p) + 1e-6).all()
    # A soft bin sees outside A_i, so the bound uses the whole-domain L1 norm; bins together also obey it.
    assert np.abs(mu(p) - mu(q)).sum() <= np.abs(p - q).sum() * (1 + 1e-6)


def test_soft_bins_conserve_mass():
    p = np.zeros((64, 66))
    p[30:35, 28:36] = .7  # far inside the disk, so no mass can leave it
    for s in (0, 1, 2):
        nodes = I.polar_nodes(EDGES, .35)  # the quadrature error falls with the node spacing
        assert I.mean_sums(I.soften([p], s), CENTER, EDGES, s, nodes)[0].sum() == pytest.approx(p.sum(), rel=2e-3)


def test_soft_integral_is_lipschitz_in_the_center_and_the_hard_sum_jumps(fields):
    p, _ = fields
    shift = np.array([.8, -.6])
    for s in (1, 2, 6):
        change = np.abs(expected(p, s) - expected(p, s, CENTER + shift))
        assert (change <= 1.02 * I.lipschitz_bound(EDGES, s)).all()
    tiny = 1e-6 * shift
    corner = np.array([32.5, 30.5])  # on a pixel centre: the smallest move changes the bin of whole pixels
    assert np.abs(expected(p, 0, corner) - expected(p, 0, corner + tiny)).max() > .01
    assert np.abs(expected(p, 1, corner) - expected(p, 1, corner + tiny)).max() < 1e-3
    assert (I.lipschitz_bound(EDGES, 6) <= I.lipschitz_bound(EDGES, 0)).all()


def test_mean_and_variance_match_monte_carlo_for_independent_pixels():
    """At the size used in the experiments: R = 80 px, 20 px rings."""
    rng = np.random.default_rng(2)
    p = I.blur(rng.random((180, 184)), 4)
    p = np.clip((p - p.min()) / np.ptp(p), 0, 1)
    g = .2 + .6 * I.blur(rng.random(p.shape), 1)
    edges, center, s, n = np.linspace(0, 80, 5), np.array([91.3, 89.8]), 2.0, 1500
    mean, jitter, occupancy = I.describe([center], p, g, edges, [s], [0])
    nodes = I.polar_nodes(edges)
    draws = np.empty((n, 2, 64))
    for k in range(n):  # order 0: each pixel is a unit square with its own crown state
        z = (rng.random(p.shape) < p).astype(float)
        draws[k] = I.soft_sums([z, g * z], center + s * rng.standard_normal(2), nodes, 64, order=0)
    var = jitter[0, 0] + occupancy[0, 0]
    error = np.abs(draws.mean(0) - mean[0, 0]) / np.sqrt(draws.var(0) / n)
    assert error.max() < 4.5  # 128 comparisons
    ratio = var / draws.var(0)
    assert np.abs(np.median(ratio) - 1) < .05
    assert (ratio > .75).all() and (ratio < 1.25).all()


def test_correlated_variance_matches_monte_carlo():
    """Constant p and a thresholdless Gaussian field with the same covariance: only second moments matter."""
    rng = np.random.default_rng(3)
    length, n = 2.0, 5000
    root = np.full((64, 66), .5)
    expected = I.occupancy_variance([root], CENTER, EDGES, [length])[0, 0]
    # exp(-r^2 / 2 l^2) is the autocorrelation of white noise blurred with sigma l / sqrt(2).
    sigma = length / np.sqrt(2)
    impulse = np.zeros((33, 33))
    impulse[16, 16] = 1
    scale = np.sqrt((I.blur(impulse, sigma) ** 2).sum())
    draws = np.stack([I.bin_sums([.5 * I.blur(rng.standard_normal((96, 98)), sigma)[16:-16, 16:-16] / scale],
                                 CENTER, EDGES)[0] for _ in range(n)])
    ratio = expected / draws.var(0)
    assert np.abs(np.median(ratio) - 1) < .05
    assert (ratio > .85).all() and (ratio < 1.15).all()


def test_variance_is_nonnegative_grows_with_correlation_and_vanishes_when_certain(fields):
    p, g = fields
    root = np.sqrt(p * (1 - p))
    v = I.occupancy_variance([root, g * root], CENTER, EDGES, [0, 1, 2, 4])
    assert (v >= 0).all() and (np.diff(v, axis=0) >= -1e-12).all()
    certain = (p > .5).astype(float)
    _, _, occupancy = I.describe([CENTER], certain, g, EDGES, [0], [0, 2])
    assert not occupancy.any()


def test_crown_model_recovers_a_mixture_and_is_increasing():
    rng = np.random.default_rng(4)
    values = np.r_[rng.normal(2, 1.5, 40000), rng.normal(10, 1.5, 60000)]
    model = I.fit_crown_model(values)
    assert model['mean_low'] == pytest.approx(2, abs=.05) and model['mean_high'] == pytest.approx(10, abs=.05)
    assert model['sigma'] == pytest.approx(1.5, abs=.03) and model['crown_weight'] == pytest.approx(.6, abs=.01)
    assert (np.diff(I.logistic(np.linspace(-5, 20, 50), model['slope'], model['midpoint'])) >= 0).all()


def test_scores():
    rng = np.random.default_rng(5)
    q, r = rng.random((3, 2, 64)), rng.random((4, 2, 64))
    zero = np.zeros_like
    # Equal variances: the Gaussian score orders pairs exactly like D_W.
    floor = np.full((2, 64), .3)
    a = squared_distance(q, r, (1, .5))
    b = gaussian_score(q, r, zero(q), zero(r), floor, (1, .5))
    np.testing.assert_allclose(b, a / .3 + 1.5 * 64 * np.log(.3))
    points = np.array([[0., 0], [1, 0], [50, 0]])
    assert posterior_mass([0, 0, 0], points, 0, 5) == pytest.approx(2 / 3)
    assert posterior_mass([0, 0, 2000], points, 0, 5) == pytest.approx(1)


def test_hard_bins_jump_under_rounding_error_and_soft_bins_do_not():
    """Seen on DJI_0040: pixel centres on a 45 degree sector edge change bin when the vertex moves 1e-12 px."""
    p, edges = np.ones((180, 180)), np.linspace(0, 80, 5)
    a = np.array([90.625, 90.375])
    b = a + [1e-12, 0]
    assert np.abs(expected(p, 0, a, edges) - expected(p, 0, b, edges)).max() > 5
    assert np.abs(expected(p, 1, a, edges) - expected(p, 1, b, edges)).max() < 1e-6
