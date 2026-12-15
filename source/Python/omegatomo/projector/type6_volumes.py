"""Pack aligned transverse slabs for the custom PyTorch rotation projector."""
from copy import copy
from itertools import combinations

import numpy as np


class _MergedCache:
    """Keep the original memory budgets, but isolate changed geometry keys."""

    def __init__(self, cache):
        self.cache = cache

    def get_geometry(self, key, build):
        if key[0] == 'psf-lattice':
            return self.cache.get_geometry(key, build)
        return self.cache.get_geometry(('side-slabs', key), build)

    def get(self, key, like, build):
        return self.cache.get((key[0], 'side-slabs', key[1:]), like, build)


def _side_layout(options):
    """Return a common XYZ lattice and four disjoint ZYX slices, or None."""
    from .projfunctions import _type6_padding_z, _type6_rotation_grid

    pitch = np.column_stack((options.dx, options.dy, options.dz))[3:]
    origins = np.column_stack((options.bx, options.by, options.bz))[3:].astype(float)
    sizes = np.column_stack((options.Nx, options.Ny, options.Nz))[3:].astype(int)
    if not np.all(pitch == pitch[0]) or np.any(pitch <= 0):
        return None
    origin = origins.min(axis=0)
    offsets = (origins - origin) / pitch[0]
    starts = np.rint(offsets).astype(int)
    if not np.allclose(starts, offsets, atol=1e-4, rtol=0):
        return None
    ends = starts + sizes
    if np.any(starts[:, 2]) or np.any(ends[:, 2] != ends[0, 2]):
        return None
    for i, j in combinations(range(4), 2):
        if np.all(starts[i] < ends[j]) and np.all(starts[j] < ends[i]):
            return None
    shape = ends.max(axis=0)
    # Opposite slabs must span the full width or height. Avoid introducing
    # a larger radial grid or changing the CT map extent at an empty corner.
    full_y = (starts[:, 1] == 0) & (ends[:, 1] == shape[1])
    if not (full_y[0] and full_y[1] and starts[0, 0] == 0 and ends[1, 0] == shape[0]):
        return None
    if not (np.all(starts[2:, 0] == ends[0, 0]) and np.all(ends[2:, 0] == starts[1, 0])
            and starts[2, 1] == 0 and ends[3, 1] == shape[1]):
        return None
    merged = _geometry(options, shape, origin)
    if _type6_rotation_grid(merged, 3) != _type6_rotation_grid(options, 3):
        return None
    padding = _type6_padding_z(merged, 3)
    if any(_type6_padding_z(options, v) != padding for v in range(3, 7)):
        return None
    slices = [tuple(slice(a, b) for a, b in zip(start[::-1], end[::-1]))
              for start, end in zip(starts, ends)]
    return shape, origin, slices


def _geometry(options, shape, origin):
    merged = copy(options)
    merged.nMultiVolumes = 3
    for name, value in zip(('Nx', 'Ny', 'Nz', 'bx', 'by', 'bz'), (*shape, *origin)):
        values = np.asarray(getattr(options, name))[:4].copy()
        values[3] = value
        setattr(merged, name, values)
    for name in ('dx', 'dy', 'dz'):
        setattr(merged, name, np.asarray(getattr(options, name))[:4])
    merged._type6_psf_cache = _MergedCache(options._type6_psf_cache)
    return merged


def _layout(options):
    if (options.nMultiVolumes != 6 or options.type6PSFMode != 'dense'
            or not getattr(options, 'type6PSFMergeSides', True)):
        return options, None
    layout = options._type6_psf_cache.get_geometry('side-layout', lambda: _side_layout(options))
    if layout is None:
        return options, None
    shape, origin, slices = layout
    merged = _geometry(options, shape, origin)
    # Apply the original packed BP masks after unpacking the gradient.
    merged.useMaskBP = False
    return merged, slices


def forward_volumes(options, images, output, subset, timestep):
    from .projfunctions import _type6_torch_ops, type6_forward

    active, slices = _layout(options)
    if slices:
        low = output.new_zeros((int(active.Nz[3]), int(active.Ny[3]), int(active.Nx[3])))
        for image, region in zip(images[3:], slices):
            low[region] = image.reshape(low[region].shape)
        images = [*images[:3], low.flatten()]
    ops = _type6_torch_ops(active)
    for volume, image in enumerate(images):
        type6_forward(active, image, output, volume, subset, timestep, ops=ops)
    return output


def backward_volumes(options, data, subset, timestep):
    from .projfunctions import _type6_torch_ops, type6_backward

    active, slices = _layout(options)
    ops = _type6_torch_ops(active)
    outputs = []
    for volume in range(int(active.nMultiVolumes) + 1):
        shape = tuple(int(axis[volume]) for axis in (active.Nz, active.Ny, active.Nx))
        output = data.new_zeros(shape)
        type6_backward(active, data, output.view(-1), volume, subset, timestep, ops=ops)
        outputs.append(output)
    if slices:
        low = outputs.pop()
        outputs.extend(low[region].contiguous() for region in slices)
        if options.useMaskBP:
            original = _type6_torch_ops(options)
            outputs = [original.apply_bp_mask(image, v, timestep, subset)
                       for v, image in enumerate(outputs)]
    return [image.flatten() for image in outputs]
