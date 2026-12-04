"""Small statistics helpers shared by the open-model pipelines (bootstrap intervals and centroid accuracy)."""
import numpy as np


def ci_rel(d, b, rng, n=5000):
    m = len(d); v = []; mb = b.mean()
    for _ in range(n): i = rng.integers(0, m, m); v.append(d[i].mean() / b[i].mean())
    return [float(x) for x in np.percentile(v, [2.5, 97.5])]


def ci_abs(d, rng, n=5000):
    m = len(d); v = [d[rng.integers(0, m, m)].mean() for _ in range(n)]; return [float(x) for x in np.percentile(v, [2.5, 97.5])]


def centroid_acc(P, Yf, ref):
    Pc = P - ref; Yc = Yf - ref; Pn = Pc / np.maximum(np.linalg.norm(Pc, axis=1, keepdims=True), 1e-9); Yn = Yc / np.maximum(np.linalg.norm(Yc, axis=1, keepdims=True), 1e-9); D = 1 - Pn @ Yn.T; n = len(P); dd = np.diag(D)
    return float(np.mean([(dd[i] < np.delete(D[i], i)).mean() for i in range(n)]))
