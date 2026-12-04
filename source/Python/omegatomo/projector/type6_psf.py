"""Sample a physical SPECT PSF table for the PyTorch type-6 projector."""

from collections import OrderedDict
from numbers import Integral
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
    if not isinstance(options.type6PSFViewBatch, Integral) or options.type6PSFViewBatch < 1:
        raise ValueError('type6PSFViewBatch must be a positive integer.')
    if options.type6PSFMode not in ('dense', 'crop', 'rank1'):
        raise ValueError("type6PSFMode must be 'dense', 'crop', or 'rank1'.")
    if not np.isfinite(options.type6PSFCacheMB) or options.type6PSFCacheMB < 0:
        raise ValueError('type6PSFCacheMB must be non-negative and finite.')
    if options.type6PSFMode == 'crop' and (
        not np.isfinite(options.type6PSFAxialRadiusMM) or options.type6PSFAxialRadiusMM < 0
    ):
        raise ValueError('type6PSFAxialRadiusMM must be non-negative and finite.')


class Type6PSFCache:
    """Bound device storage for view kernels, rotation grids, and CT factors."""

    def __init__(self, budget_mib):
        self.budget = int(budget_mib * 2**20)
        self.bytes = 0
        self.entries = OrderedDict()
        self.geometry = {}
        self.lock = RLock()

    def get_geometry(self, key, build):
        with self.lock:
            if key not in self.geometry:
                self.geometry[key] = build()
            return self.geometry[key]

    def get(self, key, like, build):
        if not self.budget:
            return build()
        import torch

        # Device work that prepares CT factors is ordered on the launch stream.
        stream = torch.cuda.current_stream(like.device).cuda_stream if like.is_cuda else None
        key = (key, like.device, like.dtype, stream)
        with self.lock:
            if key in self.entries:
                self.entries.move_to_end(key)
                return self.entries[key][0]
            value = build()
            tensors = value if isinstance(value, tuple) else (value,)
            size = sum(tensor.numel() * tensor.element_size() for tensor in tensors)
            if size > self.budget:
                return value
            while self.bytes + size > self.budget:
                _, (_, old_size) = self.entries.popitem(last=False)
                self.bytes -= old_size
            self.entries[key] = (value, size)
            self.bytes += size
            return value


def type6_psf_weights(options, volume, view, nx):
    """Reuse the in-plane interpolation, then sample each view's depth planes."""
    from scipy.ndimage import map_coordinates

    table = options.gFilter
    du, dv, dd = map(float, options.gFilterSpacing)
    dx, dy, dz = (float(pitch[volume]) for pitch in (options.dx, options.dy, options.dz))

    def build_lattice():
        ry = int(np.ceil((table.shape[0] + 1) * du / (2 * dy)))
        rz = int(np.ceil((table.shape[1] + 1) * dv / (2 * dz)))
        trans = np.arange(-ry, ry + 1) * dy / du + (table.shape[0] - 1) / 2
        axial = np.arange(-rz, rz + 1) * dz / dv + (table.shape[1] - 1) / 2
        coords = np.meshgrid(trans, axial, np.arange(table.shape[2], dtype=float), indexing='ij')
        values = map_coordinates(table, coords, order=1, mode='grid-constant',
                                 output=np.float64).transpose(2, 0, 1)
        return np.ascontiguousarray(np.pad(values, ((1, 1), (0, 0), (0, 0))))

    lattice = options._type6_psf_cache.get_geometry(('psf-lattice', dy, dz), build_lattice)
    ry, rz = (size // 2 for size in lattice.shape[1:])
    front = (float(options.blurPlanesF.ravel()[view]) - options.Nx[0] / 2) * float(options.dx[0])
    depth = (np.arange(nx) + .5 - nx / 2) * dx - front
    # The table's depth origin is the ODRT ray start, midway through the collimator.
    coordinates = (depth + float(options.colLxy) / 2) / dd + 1
    valid = (depth > 0) & (coordinates > 0) & (coordinates < lattice.shape[0] - 1)
    weights = np.zeros((nx, *lattice.shape[1:]), dtype=lattice.dtype)
    positions = coordinates[valid]
    lower = np.floor(positions).astype(np.intp)
    fraction = (positions - lower)[:, None, None]
    weights[valid] = lattice[lower] * (1 - fraction) + lattice[lower + 1] * fraction
    if options.type6PSFMode == 'crop':
        radius = min(rz, int(np.ceil(options.type6PSFAxialRadiusMM / dz)))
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
