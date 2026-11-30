"""Depth-adjusted spatial rankings with a shared wild-bootstrap null."""
import numpy as np

from .methods import knn_weights


def depth_residuals(counts, exposure):
    """Fit constant relative abundance and gene-wise NB variance."""
    counts = np.asarray(counts, dtype=float)
    exposure = np.asarray(exposure, dtype=float)
    if exposure.shape != (len(counts),) or np.any(exposure <= 0):
        raise ValueError("One positive exposure per location is required.")
    mean = exposure[:, None] * (counts.sum(0) / exposure.sum())
    error = counts - mean
    dispersion = np.maximum(0, (error ** 2 - mean).sum(0)
                            / np.maximum((mean ** 2).sum(0), 1e-12))
    return error / np.sqrt(np.maximum(mean + dispersion * mean ** 2, 1e-12))


def multiscale_svg(residuals, coordinates, rng, pilot_draws=24, null_draws=79):
    """Standardize four routes by gene, then calibrate their maximum jointly.

    Spot multipliers are shared across genes and routes. Tail probabilities
    are approximate and depend on the adequacy of the residual null.
    """
    graph = knn_weights(coordinates, 6).tocsr()
    windows = [knn_weights(coordinates, k).tocsr() for k in (8, 24, 64)]
    energy = residuals ** 2
    total = np.maximum(energy.sum(0), 1e-12)
    denominators = [np.sqrt(np.maximum(w.multiply(w) @ energy, 1e-12)) for w in windows]

    def statistics(values):
        broad = (values * (graph @ values)).sum(0) / total
        focal = [np.max(np.abs(w @ values) / d, axis=0) for w, d in zip(windows, denominators)]
        return np.stack([broad, *focal])

    def draw():
        signs = rng.choice([-1., 1.], size=(len(residuals), 1))
        return statistics(residuals * signs)

    pilot = np.stack([draw() for _ in range(pilot_draws)])
    center = pilot.mean(0)
    scale = np.maximum(pilot.std(0, ddof=1), 1e-8)
    observed = (statistics(residuals) - center) / scale
    joint = observed.max(0)
    exceedances = np.zeros(joint.shape, dtype=int)
    for _ in range(null_draws):
        null = ((draw() - center) / scale).max(0)
        exceedances += null >= joint
    return observed, joint, (1 + exceedances) / (1 + null_draws)


def calibrated_moran(counts, exposure, coordinates, rng, null_draws=199, *, focal=False):
    """Refit an exposure-offset count model for each parametric null draw.

    Estimate dispersion separately above and below median exposure to allow
    different count variances in shallow and deep locations. With focal=True,
    also return a jointly calibrated scan of neighboring residual products.
    """
    graph = knn_weights(coordinates, 6).tocsr()
    exposure_total = exposure.sum()
    shallow = exposure <= np.median(exposure)
    depth_groups = (shallow, ~shallow)
    windows = [knn_weights(coordinates, k).tocsr() for k in (8, 24)] if focal else []

    def fit(values):
        mean = exposure[:, None] * (values.sum(0) / exposure_total)
        error = values - mean
        dispersion = np.empty_like(mean)
        for group in depth_groups:
            if group.any():
                dispersion[group] = np.maximum(1e-6, (error[group]**2 - mean[group]).sum(0)
                                               / np.maximum((mean[group]**2).sum(0), 1e-12))
        residuals = error / np.sqrt(np.maximum(mean + dispersion * mean**2, 1e-12))
        return mean, dispersion, residuals

    def score(values):
        products = values * (graph @ values)
        energy = np.maximum((values**2).sum(0), 1e-12)
        broad = products.sum(0) / energy
        local = [np.max(window @ products, axis=0) * len(values) / energy for window in windows]
        return np.stack([broad, *local])

    mean, dispersion, residuals = fit(counts)
    observed = score(residuals)
    size = 1 / dispersion
    probability = size / (size + mean)
    def draw():
        return score(fit(rng.negative_binomial(size, probability))[2])

    # Independent pilot draws put the broad and local statistics on comparable scales.
    if focal:
        pilot = np.stack([draw() for _ in range(32)])
        center = pilot.mean(0)
        scale = np.maximum(pilot.std(0, ddof=1), 1e-8)
        joint_observed = ((observed - center) / scale).max(0)
        joint_exceed = np.zeros(counts.shape[1], dtype=int)
    exceed = np.zeros(counts.shape[1], dtype=int)
    for _ in range(null_draws):
        null = draw()
        exceed += null[0] >= observed[0]
        if focal:
            joint_exceed += ((null - center) / scale).max(0) >= joint_observed
    broad = (observed[0], (1 + exceed) / (1 + null_draws))
    if focal:
        return broad, (joint_observed, (1 + joint_exceed) / (1 + null_draws))
    return broad
