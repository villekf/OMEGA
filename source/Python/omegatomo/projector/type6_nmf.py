"""Nonnegative depth decomposition of a sampled type-6 PSF."""

import numpy as np


def factor_psf(lattice, rank):
    """Return spatial kernels and depth coefficients with conserved plane sums."""
    a = np.asarray(lattice, dtype=np.float64).reshape(len(lattice), -1)
    if not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError('Finite type6PSFRank requires a finite nonnegative PSF.')
    good = np.flatnonzero(a.sum(axis=1))
    shape = lattice.shape[1:]
    if not len(good):
        return np.zeros((1, *shape)), np.zeros((len(a), 1))
    if rank >= min(len(good), a.shape[1]):
        if len(good) <= a.shape[1]:
            c = np.zeros((len(a), len(good)))
            c[good, np.arange(len(good))] = 1
            return lattice[good], c
        return np.eye(a.shape[1]).reshape(-1, *shape), a

    # Initialize at evenly spaced depths, then alternate nonnegative
    # least-squares updates one component at a time (HALS).
    b = a[good[np.linspace(0, len(good) - 1, rank).astype(int)]].copy()
    b /= np.linalg.norm(b, axis=1, keepdims=True)
    c = np.zeros((len(a), rank))
    for _ in range(60):
        gram = b @ b.T
        target = a @ b.T
        for k in range(rank):
            residual = target[:, k] - np.einsum('ij,j->i', c, gram[:, k])
            c[:, k] = np.maximum(0, c[:, k] + residual / max(gram[k, k], 1e-20))
        gram = c.T @ c
        target = c.T @ a
        for k in range(rank):
            residual = target[k] - np.einsum('i,ij->j', gram[k], b)
            b[k] = np.maximum(0, b[k] + residual / max(gram[k, k], 1e-20))
        b /= np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-20)

    mass = c @ b.sum(axis=1)
    # Disjoint supports can leave an entire depth unrepresented.
    missing = good[mass[good] == 0]
    if len(missing):
        k = b.sum(axis=1).argmax()
        c[missing, k] = 1
        mass[missing] = b[k].sum()
    c[good] *= (a[good].sum(axis=1) / mass[good])[:, None]
    return b.reshape(rank, *shape), c
