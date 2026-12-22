"""Pointwise paired bootstrap for the CaloSD mean and sample SD/mean comparisons."""
import numpy as np

MARGINS = {"mean": 0.01, "resolution": 0.03}
REPLICAS = 3000


def verdict(low, high, margin):
    if low > -margin and high < margin:
        return "within"
    if low > margin or high < -margin:
        return "outside"
    return "inconclusive"


def shifts(left, right, seed):
    """Columns are observables. Each replica resamples the same events for all columns."""
    a, b = [np.asarray(x, dtype=float) for x in (left, right)]
    if a.shape != b.shape or a.ndim != 2 or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("Invalid paired sample")
    n, m = a.shape
    if n < 2:
        raise ValueError("Need at least two events")
    means = np.stack((a.mean(0), b.mean(0)))
    widths = np.stack((a.std(0, ddof=1), b.std(0, ddof=1)))
    # Bootstrap counts multiply centred sums and sums of squares in bounded batches.
    both = np.column_stack((a, b))
    centre = both.mean(axis=0)
    centred = both - centre
    moments = np.column_stack((centred, centred**2))
    rng = np.random.default_rng(seed)
    draws = []
    with np.errstate(divide="ignore", invalid="ignore"):
        for start in range(0, REPLICAS, 100):
            weights = rng.multinomial(n, np.full(n, 1/n), size=min(100, REPLICAS-start))
            first, second = np.split(weights @ moments, 2, axis=1)
            mu = centre + first/n
            sd = np.sqrt(np.maximum(0, (second - first**2/n)/(n-1)))
            draws.append(np.stack((mu, sd/mu), axis=1))
        replicas = np.concatenate(draws).reshape(REPLICAS, 2, 2, m)
        stats = np.stack((means, widths/means))
        changes = replicas[:, :, 1]/replicas[:, :, 0] - 1
        central = stats[:, 1]/stats[:, 0] - 1
    results = []
    for i in range(m):
        delta = b[:, i] - a[:, i]
        row = dict(events=n, paired_difference=float(delta.mean()), paired_sem=float(delta.std(ddof=1)/np.sqrt(n)))
        for j, (metric, margin) in enumerate(MARGINS.items()):
            for k, label in enumerate(("legacy", "post")):
                x = stats[j, k, i]
                row[label+"_"+metric] = float(x) if np.isfinite(x) else None
                r = replicas[:, j, k, i]
                row[label+"_"+metric+"_se"] = float(r.std(ddof=1)) if np.isfinite(r).all() else None
            value, boot = central[j, i], changes[:, j, i]
            lo = hi = compatible = None
            status = "unassessed"
            if n >= 30 and np.isfinite(boot).all() and np.isfinite(value) and np.all(means[:, i] > 0):
                lo, hi = map(float, np.percentile(boot, [2.5, 97.5]))
                compatible = lo <= 0 <= hi
                status = verdict(lo, hi, margin)
            row.update({metric+"_shift": float(value) if np.isfinite(value) else None,
                        metric+"_low": lo, metric+"_high": hi, metric+"_compatible": compatible,
                        metric+"_verdict": status})
        results.append(row)
    return results
