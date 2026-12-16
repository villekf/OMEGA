"""Sample a physical SPECT PSF table for the PyTorch type-6 projector."""

from collections import OrderedDict
from numbers import Integral, Real
from threading import RLock

import numpy as np


def has_type6_psf_table(options):
    """Recognize the physical table input used by the pure SPECT type-6 operators."""
    if not getattr(options, 'SPECT', False) or options.projector_type not in (6, 66):
        return False
    spacing = getattr(options, 'gFilterSpacing', None)
    if spacing is None or not np.size(spacing):
        return False
    table = getattr(options, 'gFilter', None)
    if table is None:
        return False
    if isinstance(table, (list, tuple)):
        # Type 6 also accepts a list of precomputed, image-grid filter banks.
        return bool(table) and not any(np.ndim(entry) == 3 for entry in table)
    return bool(np.size(table))


def validate_type6_psf_options(options):
    if not options.useTorch or options.useAF or not (options.useMetal or (options.useCUDA and options.useCuPy)):
        raise ValueError('A custom type-6 PSF table requires PyTorch MPS or CUDA.')
    if options.type6PSFViewBatch is not None and (
        not isinstance(options.type6PSFViewBatch, Integral) or options.type6PSFViewBatch < 1
    ):
        raise ValueError('type6PSFViewBatch must be None or a positive integer.')
    if options.type6PSFMode not in ('dense', 'crop', 'rank1'):
        raise ValueError("type6PSFMode must be 'dense', 'crop', or 'rank1'.")
    rank = getattr(options, 'type6PSFRank', np.inf)
    if (isinstance(rank, bool) or not isinstance(rank, Real) or not rank > 0
            or (rank != np.inf and rank != int(rank))):
        raise ValueError('type6PSFRank must be a positive integer or positive infinity.')
    if rank != np.inf and (options.type6PSFMode != 'dense' or not getattr(options, 'type6PSFUseFFT', True)):
        raise ValueError("Finite type6PSFRank requires type6PSFMode='dense' and FFT enabled.")
    type6_cache_mib(options)
    if options.type6PSFMode == 'crop' and (
        not np.isfinite(options.type6PSFAxialRadiusMM) or options.type6PSFAxialRadiusMM < 0
    ):
        raise ValueError('type6PSFAxialRadiusMM must be non-negative and finite.')


def type6_cache_mib(options):
    budget = getattr(options, 'type6Cache', None)
    if budget is not None and (not isinstance(budget, Real) or not np.isfinite(budget) or budget < 0):
        raise ValueError('type6Cache must be None or a non-negative finite size in MiB.')
    return budget


class Type6PSFCache:
    """Bound device storage for view kernels, rotation grids, and CT factors."""

    def __init__(self, budget_mib=None):
        self.budget = None if budget_mib is None else int(budget_mib * 2**20)
        self.bytes = 0
        self.queues = [OrderedDict() for _ in range(3)]
        self.usage = [0, 0, 0]
        self.geometry = {}
        self.lock = RLock()

    @staticmethod
    def _auto_budget(like):
        import torch

        if like.is_cuda:
            free, _ = torch.cuda.mem_get_info(like.device)
        elif like.device.type == 'mps' and hasattr(torch.mps, 'recommended_max_memory'):
            free = torch.mps.recommended_max_memory() - torch.mps.driver_allocated_memory()
        else:
            return 2048 * 2**20
        return max(0, min(13 * 2**30, free // 2))

    def get_geometry(self, key, build):
        with self.lock:
            if key not in self.geometry:
                self.geometry[key] = build()
            return self.geometry[key]

    def get(self, key, like, build):
        import torch

        with self.lock:
            if self.budget is None:
                self.budget = self._auto_budget(like)
            if not self.budget:
                return build()
            stream = torch.cuda.current_stream(like.device).cuda_stream if like.is_cuda else None
            kind = key[0]
            key = (key, like.device, like.dtype, stream)
            for queue in self.queues:
                if key in queue:
                    queue.move_to_end(key)
                    return queue[key][0]

            value = build()
            tensors = value if isinstance(value, tuple) else (value,)
            size = sum(t.numel() * t.element_size() for t in tensors)
            if kind in ('psf-depth', 'psf-frequency-table', 'detector-ids', 'detector-matrices'):
                priority = 2
            elif kind in ('rotation-grid', 'ct-source') and self.usage[1] + size <= self.budget // 2:
                priority = 1
            elif kind in ('packed-ct', 'ct') and self.usage[1] + size <= self.budget // 3:
                # Keep a stable set across cyclic sweeps while leaving room for
                # the current subset's forward and backward passes.
                priority = 1
            else:
                priority = 0
            if size + sum(self.usage[priority + 1:]) > self.budget:
                return value
            for level in range(priority + 1):
                queue = self.queues[level]
                while queue and self.bytes + size > self.budget:
                    _, (_, removed) = queue.popitem(last=False)
                    self.usage[level] -= removed
                    self.bytes -= removed
            self.queues[priority][key] = (value, size)
            self.usage[priority] += size
            self.bytes += size
            return value


def type6_psf_lattice(options, volume):
    """Reuse the in-plane interpolation, then sample each view's depth planes."""

    table = options.gFilter
    du, dv, _ = map(float, options.gFilterSpacing)
    dy, dz = float(options.dy[volume]), float(options.dz[volume])

    def build_lattice():
        from scipy.ndimage import map_coordinates

        ry = int(np.ceil((table.shape[0] + 1) * du / (2 * dy)))
        rz = int(np.ceil((table.shape[1] + 1) * dv / (2 * dz)))
        trans = np.arange(-ry, ry + 1) * dy / du + (table.shape[0] - 1) / 2
        axial = np.arange(-rz, rz + 1) * dz / dv + (table.shape[1] - 1) / 2
        coords = np.meshgrid(trans, axial, np.arange(table.shape[2], dtype=float), indexing='ij')
        values = map_coordinates(table, coords, order=1, mode='grid-constant',
                                 output=np.float64).transpose(2, 0, 1)
        return np.ascontiguousarray(np.pad(values, ((1, 1), (0, 0), (0, 0))))

    return options._type6_psf_cache.get_geometry(('psf-lattice', dy, dz), build_lattice)


def type6_depth_coordinates(options, volume, views, nx, planes):
    """Fractional table indices. Invalid depths select the zero padding plane."""
    dx = float(options.dx[volume])
    front = (options.blurPlanesF.ravel()[views].astype(np.float64) - int(options.Nx[0]) / 2) * float(options.dx[0])
    depth = (np.arange(nx) + .5 - nx / 2) * dx - front[..., None]
    # The table starts midway through the collimator.
    coordinates = (depth + float(options.colLxy) / 2) / float(options.gFilterSpacing[2]) + 1
    valid = (depth > 0) & (coordinates > 0) & (coordinates < planes - 1)
    return np.where(valid, coordinates, 0.)


def type6_psf_weights(options, volume, view, nx):
    lattice = type6_psf_lattice(options, volume)
    ry, rz = (size // 2 for size in lattice.shape[1:])
    coordinates = type6_depth_coordinates(options, volume, view, nx, len(lattice))
    valid = coordinates > 0
    weights = np.zeros((nx, *lattice.shape[1:]), dtype=lattice.dtype)
    positions = coordinates[valid]
    lower = np.floor(positions).astype(np.intp)
    fraction = (positions - lower)[:, None, None]
    weights[valid] = lattice[lower] * (1 - fraction) + lattice[lower + 1] * fraction
    if options.type6PSFMode == 'crop':
        radius = min(rz, int(np.ceil(options.type6PSFAxialRadiusMM / float(options.dz[volume]))))
        cropped = weights[:, :, rz - radius:rz + radius + 1]
        total = weights.sum(axis=(1, 2), keepdims=True)
        kept = cropped.sum(axis=(1, 2), keepdims=True)
        if not np.any((total > 0) & (kept == 0)):
            weights = cropped * np.divide(total, kept, out=np.ones_like(total), where=kept > 0)

    if not (np.any(weights[:, :ry]) or np.any(weights[:, ry + 1:])):
        weights = weights[:, ry:ry + 1]
    if options.type6PSFMode == 'rank1' and min(weights.shape[1:]) > 1:
        left, singular, right = np.linalg.svd(weights, full_matrices=False)
        return left[:, :, :1] * singular[:, :1, None], right[:, :1, :]
    return (weights,)


def sample_type6_psf(options, volume, view, nx, like):
    import torch

    factors = type6_psf_weights(options, volume, view, nx)
    return tuple(torch.as_tensor(np.ascontiguousarray(factor), dtype=like.dtype, device=like.device)
                 for factor in factors)


def type6_measurement_correction(options, name, timestep, subset):
    """Select the host correction for the active frame and subset."""
    names = {
        'd_maskFP': 'maskFP', 'd_norm': 'normalization',
        'd_attenuation': 'vaimennus', 'd_scatter': 'corrVector',
    }
    raw = np.asarray(getattr(options, names[name]))
    if not raw.size:
        return raw.reshape(-1)
    if name == 'd_maskFP' and options.maskFPZ in (1, options.nHeads):
        # Keep each backend's existing layout for resident detector masks.
        return raw.ravel(order='F' if options.useMetal else 'C')
    value = raw.ravel(order='F')
    frame0_size = int(options.nTotMeas[options.subsets])
    pixels = int(options.nRowsD) * int(options.nColsD)
    if name == 'd_maskFP':
        index = timestep * options.subsets + subset
        return value[int(options.nMeas[index]) * pixels:int(options.nMeas[index + 1]) * pixels]
    if value.size == pixels or (name == 'd_norm' and options.normZ == options.nHeads):
        return value
    index = subset if options.Nt > 1 and value.size == frame0_size else timestep * options.subsets + subset
    return value[int(options.nTotMeas[index]):int(options.nTotMeas[index + 1])]
