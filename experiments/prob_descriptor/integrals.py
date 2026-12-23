"""Probabilistic Voronoi-integral descriptor: mean and variance of integrals of a random crown field.

Z(x) in {0, 1} says whether pixel x is crown, p(x) = P(Z(x) = 1 | image), and the vertex position is
c + delta with delta ~ N(0, s^2 I). The random integrals of bin A_i are
    G_i = sum_x 1[x - c - delta in A_i] Z(x),        H_i = the same sum with g(x) Z(x).
Means: E G_i = integral over A_i of (N_s * p)(c + u) du (the Gaussian is symmetric), and E H_i the same
with g p. For s > 0 this integral uses a polar midpoint rule on a cubic interpolant, not a sum over pixels:
assigning whole pixels to bins would keep the jumps that averaging over delta removes. Variance: law of total variance, the expected variance given delta plus the variance over
delta. Crown covariance (second-order model): Cov(Z(x), Z(y)) = sqrt(v(x) v(y)) exp(-|x-y|^2 / (2 l^2)),
v = p (1 - p). Coordinates and bins are those of `core.bins`; the area of a pixel is 1 px^2.
"""

import numpy as np
from scipy import ndimage as ndi
from skimage import color, filters

from core.bins import N_THETA, assign_bins
from experiments.rung_sac.reference_grid import ANALYSIS_GSD_M
from gvd_uav.image_io import SegmentationParams

TRUNCATE = 3.0  # correlation radius in units of l
NODES, WEIGHTS = np.polynomial.hermite_e.hermegauss(3)  # quadrature for N(0, 1) along each axis
WEIGHTS = WEIGHTS / WEIGHTS.sum()


def crown_feature(rgb):
    """The smoothed -a* channel that `rung_sac.build_database.valid_otsu` thresholds."""
    return ndi.gaussian_filter(-color.rgb2lab(rgb.astype(float) / 255)[..., 1],
                               SegmentationParams().feature_sigma_m / ANALYSIS_GSD_M)


def fit_crown_model(values, iterations=500, tolerance=1e-7):
    """Two Gaussians with one shared variance, by EM from the Otsu split.

    A shared variance makes the crown posterior a logistic function, increasing in the feature.
    """
    counts, edges = np.histogram(values, bins=1024)
    x = (edges[:-1] + edges[1:]) / 2
    high = (x > filters.threshold_otsu(values)).astype(float)
    if not (counts * high).sum() or not (counts * (1 - high)).sum():
        raise ValueError('The crown feature has a single class')
    previous = None
    for step in range(iterations):
        n1, n0 = (counts * high).sum(), (counts * (1 - high)).sum()
        m1, m0 = (counts * high * x).sum() / n1, (counts * (1 - high) * x).sum() / n0
        var = (counts * (high * (x - m1) ** 2 + (1 - high) * (x - m0) ** 2)).sum() / counts.sum()
        slope = (m1 - m0) / var
        middle = (m1 + m0) / 2 - np.log(n1 / n0) / slope
        high = logistic(x, slope, middle)
        current = np.array([m0, m1, var, n1 / counts.sum()])
        if previous is not None and np.abs(current - previous).max() < tolerance:
            break
        previous = current
    return dict(slope=float(slope), midpoint=float(middle), mean_low=float(m0), mean_high=float(m1),
                sigma=float(np.sqrt(var)), crown_weight=float(n1 / counts.sum()), iterations=step + 1)


def logistic(x, slope, midpoint):
    return 1 / (1 + np.exp(-np.clip(slope * (x - midpoint), -60, 60)))


def crown_probability(rgb, valid):
    """p on the pixel grid, zero on invalid pixels, and the fitted model."""
    feature = crown_feature(rgb)
    model = fit_crown_model(feature[valid])
    return np.where(valid, logistic(feature, model['slope'], model['midpoint']), 0.0), model


def blur(field, s):
    """N_s * field with zero outside the image; s = 0 returns the field itself."""
    return field if s == 0 else ndi.gaussian_filter(field, s, mode='constant', truncate=4.0)


def patch(shape, center, edges):
    """Slices of the disk's bounding box and the bin label of each of its pixels (-1 outside)."""
    h, w = shape
    (cx, cy), radius = center, edges[-1]
    c0, c1 = (int(np.clip(v, 0, w)) for v in (np.floor(cx - radius), np.ceil(cx + radius)))
    r0, r1 = (int(np.clip(v, 0, h)) for v in (np.floor(h - cy - radius), np.ceil(h - cy + radius)))
    cells = assign_bins(np.arange(c0, c1)[None, :] + .5, h - np.arange(r0, r1)[:, None] - .5, center, edges)[2]
    return np.s_[r0:r1, c0:c1], cells


def bin_sums(fields, center, edges):
    """Sums of each field over the hard bins, shape (fields, bins)."""
    window, cells = patch(fields[0].shape, center, edges)
    inside, count = cells >= 0, (len(edges) - 1) * N_THETA
    return np.stack([np.bincount(cells[inside], weights=f[window][inside], minlength=count) for f in fields])


def polar_nodes(edges, step=0.7):
    """Midpoint nodes u in every bin, about `step` px apart, with their areas and bin labels."""
    xy, area, label = [], [], []
    for ring, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        n = max(4, int(np.ceil((b - a) / step)))
        dr = (b - a) / n
        for r in a + dr * (np.arange(n) + .5):
            m = max(3, int(np.ceil(r * 2 * np.pi / N_THETA / step)))
            theta = 2 * np.pi * (np.arange(N_THETA * m) + .5) / (N_THETA * m)
            xy.append(np.column_stack([r * np.cos(theta), r * np.sin(theta)]))
            area.append(np.full(N_THETA * m, r * dr * 2 * np.pi / (N_THETA * m)))
            label.append(ring * N_THETA + np.arange(N_THETA * m) // m)
    return np.concatenate(xy), np.concatenate(area), np.concatenate(label)


def soft_sums(splines, center, nodes, bins, order=3):
    """Area integrals over the bins; at order 3 `splines` holds cubic spline coefficients."""
    xy, area, label = nodes
    h = splines[0].shape[0]
    where = np.array([h - (center[1] + xy[:, 1]) - .5, center[0] + xy[:, 0] - .5])
    return np.stack([np.bincount(label, minlength=bins, weights=area * ndi.map_coordinates(
        f, where, order=order, mode='constant', prefilter=False)) for f in splines])


def soften(fields, s):
    """What `mean_sums` needs: the fields themselves at s = 0, else spline coefficients of the blurred ones."""
    return fields if s == 0 else [ndi.spline_filter(blur(f, s), order=3, mode='mirror') for f in fields]


def mean_sums(softened, center, edges, s, nodes):
    """Expected bin integrals, shape (fields, bins); at s = 0 exactly the pixel sums of `core.descriptor`."""
    return bin_sums(softened, center, edges) if s == 0 else soft_sums(softened, center, nodes,
                                                                      (len(edges) - 1) * N_THETA)


def correlate(a, length):
    """sum_y exp(-|x-y|^2 / (2 l^2)) a(y) with each axis cut at 3 l; separable, zero outside the array."""
    if length == 0:
        return a
    t = np.arange(-int(TRUNCATE * length), int(TRUNCATE * length) + 1)
    kernel = np.exp(-t ** 2 / (2 * length ** 2))
    for axis in (0, 1):
        a = ndi.correlate1d(a, kernel, axis=axis, mode='constant')
    return a


def occupancy_variance(roots, center, edges, lengths):
    """Variance of the bin sums at a fixed centre, shape (lengths, fields, bins).

    `roots` are standard deviations per pixel: sqrt(v) for G and g sqrt(v) for H. Every term is
    nonnegative, so a longer correlation never lowers the variance.
    """
    window, cells = patch(roots[0].shape, center, edges)
    out = np.zeros((len(lengths), len(roots), (len(edges) - 1) * N_THETA))
    for i, box in enumerate(ndi.find_objects(cells + 1)):  # a bin clipped away entirely has no box
        if box is None:
            continue
        member = cells[box] == i
        for k, root in enumerate(roots):
            a = root[window][box] * member
            for j, length in enumerate(lengths):
                out[j, k, i] = (a * correlate(a, length)).sum()
    return out


def center_variance(fields, center, edges, s, nodes):
    """Variance over delta of the area integrals of the mean fields, by 9-node quadrature.

    The integrals treat p as a surface (bilinear), so whole pixels crossing a bin edge add no noise.
    """
    bins = (len(edges) - 1) * N_THETA
    if s == 0:
        return np.zeros((len(fields), bins))
    values = np.stack([soft_sums(fields, np.asarray(center) + s * np.array([u, v]), nodes, bins, order=1)
                       for u in NODES for v in NODES])
    weights = np.outer(WEIGHTS, WEIGHTS).ravel()[:, None, None]
    mean = (weights * values).sum(0)
    return (weights * (values - mean) ** 2).sum(0)


def describe(centers, p, g, edges, sigmas, lengths):
    """Means (n, S, 2, bins), centre variances (n, S, 2, bins), occupancy variances (n, L, 2, bins).

    The occupancy variance is taken at delta = 0 instead of averaged over delta.
    """
    edges = np.asarray(edges, dtype=float)
    bins = (len(edges) - 1) * N_THETA
    fields = (p, g * p)
    softened, nodes, coarse = [soften(fields, s) for s in sigmas], polar_nodes(edges), polar_nodes(edges, 1.4)
    root = np.sqrt(np.clip(p * (1 - p), 0, None))
    roots = (root, g * root)
    n = len(centers)
    mean, jitter = np.empty((n, len(sigmas), 2, bins)), np.empty((n, len(sigmas), 2, bins))
    occupancy = np.empty((n, len(lengths), 2, bins))
    for i, c in enumerate(centers):
        for j, s in enumerate(sigmas):
            mean[i, j] = mean_sums(softened[j], c, edges, s, nodes)
            jitter[i, j] = center_variance(fields, c, edges, s, coarse)
        occupancy[i] = occupancy_variance(roots, c, edges, lengths)
    return mean, jitter, occupancy


def bin_areas(edges):
    edges = np.asarray(edges, dtype=float)
    return np.repeat(np.pi * np.diff(edges ** 2) / N_THETA, N_THETA)


def lipschitz_bound(edges, s):
    """Bound on |mu_i(c + h) - mu_i(c)| / |h| for p <= 1, in the continuum.

    The bin perimeter bounds the hard integral too; the Gaussian bound is smaller only for large s.
    """
    edges = np.asarray(edges, dtype=float)
    perimeter = np.repeat(2 * np.diff(edges) + 2 * np.pi / N_THETA * (edges[1:] + edges[:-1]), N_THETA)
    return perimeter if s == 0 else np.minimum(perimeter, bin_areas(edges) * np.sqrt(2 / np.pi) / s)
