"""Batched PyTorch rotation and convolution for physical type-6 PSF tables."""

from typing import NamedTuple

import numpy as np

import torch
from torch.nn import functional as F


def _trim_lattice(lattice):
    """Remove only paired zero borders to preserve the PSF center."""
    support = np.any(lattice, axis=0)
    slices = []
    for axis, length in enumerate(support.shape):
        occupied = np.flatnonzero(support.any(axis=1 - axis))
        margin = min(occupied[0], length - 1 - occupied[-1]) if occupied.size else length // 2
        slices.append(slice(margin, length - margin))
    return lattice[:, slices[0], slices[1]]


def _fft_extent(window, length, kernel):
    # An interior window already includes a full radius on both sides.
    # Circular wraparound there cannot reach a detector sample.
    pad = kernel // 2 if window.start == 0 or window.stop == length else 0
    return max(kernel, window.stop - window.start + pad)


class _Basis(NamedTuple):
    kernels: torch.Tensor
    coefficients: torch.Tensor


def _inverse(product, size, direct):
    if (direct and product.is_cuda and not torch.version.hip and not torch.is_grad_enabled()
            and product.dtype == torch.complex64 and product.is_contiguous()):
        from .type6_cufft import inverse
        return inverse(product, size)
    return torch.fft.irfft2(product, s=size, norm='forward')


class Type6ViewBatches:
    def __init__(self, options, ops, volume, timestep, subset, start, count):
        from .projfunctions import _type6_path_weight

        self.options = options
        self.ops = ops
        self.direct = getattr(options, 'type6PSFUseCuFFT', False)
        rank = getattr(options, 'type6PSFRank', np.inf)
        self.rank = int(rank) if volume == 0 and rank != np.inf else None
        self.volume = volume
        self.timestep = timestep
        self.subset = subset
        self.start = start
        self.stop = start + count
        self.nx, self.ny, self.nz = (int(size[volume]) for size in (options.Nx, options.Ny, options.Nz))
        self.gx, self.gy = ops.rotation_grid(volume)
        self.gz, self.pad_lo, self.pad_hi = ops.axial_grid(volume)
        self.use_attenuation = options.attenuation_correction and options.CTAttenuation
        self.scale = _type6_path_weight(options, volume, start, self.nx)
        # Limit the size of each rotated workspace on large grids.
        requested = options.type6PSFViewBatch
        self.adaptive = requested is None and bool(getattr(options, 'nMultiVolumes', 0))
        if requested is None:
            if self.rank:
                requested = 48 if self.adaptive else 16
            else:
                requested = (96 if volume else 32) if self.adaptive else 8
        workspace = 2**27 if self.rank else 2**25
        self.batch = min(requested, max(1, workspace // (self.gz * self.gy * self.gx)))

    def __iter__(self):
        for start in range(self.start, self.stop, self.batch):
            yield range(start, min(start + self.batch, self.stop))

    def _view_key(self, views):
        # Gates can repeat the same views at different global indices. Both
        # rotation and CT sampling depend on angle and lateral panel shift.
        if getattr(self.options, 'Nt', 1) == 1:
            return views.start, views.stop
        span = slice(views.start, views.stop)
        angles = np.asarray(self.options.swivelAngles).ravel()[span]
        shifts = np.asarray(self.options.blurPlanes2F).ravel()[span]
        return angles.tobytes(), shifts.tobytes()

    def _ct_frame(self):
        if getattr(self.options, 'Nt', 1) == 1:
            return 0
        from .projfunctions import _type6_attenuation_map_extent
        cache = self.options._type6_psf_cache
        frame_size = cache.get_geometry(
            'ct-frame-size', lambda: int(np.prod(_type6_attenuation_map_extent(self.options)[3:])),
        )
        return 0 if np.size(self.options.vaimennus) == frame_size else self.timestep

    def _grid(self, views, like):
        def build():
            theta = like.new_tensor([
                self.ops.rotation_affine(float(self.options.swivelAngles[view]), self.volume, view,
                                         self.gx, self.gy, self.nx, self.ny)
                for view in views
            ])
            return F.affine_grid(theta, (len(views), self.nz, self.gy, self.gx), align_corners=False)

        key = ('rotation-grid', self.volume, self._view_key(views))
        return self.options._type6_psf_cache.get(key, like, build)

    def _filters(self, views, like):
        from .type6_psf import type6_psf_weights

        def build():
            kernels = [type6_psf_weights(self.options, self.volume, view, self.gx)[0] for view in views]
            width = max(k.shape[1] for k in kernels)
            height = max(k.shape[2] for k in kernels)
            packed = np.zeros((len(views), self.gx, 1, width, height), dtype=np.float32)
            for view, kernel in enumerate(kernels):
                ny, nz = kernel.shape[1:]
                y, z = (width - ny) // 2, (height - nz) // 2
                packed[view, :, 0, y:y + ny, z:z + nz] = kernel
            return like.new_tensor(packed.reshape(-1, 1, width, height))

        key = ('packed-psf', self.volume, views.start, views.stop,
               self.options.type6PSFMode, self.options.type6PSFAxialRadiusMM)
        return self.options._type6_psf_cache.get(key, like, build)

    def _attenuation(self, views, like, axial, trans):
        from .projfunctions import _type6_attenuation_mode

        half = getattr(self.options, 'type6PSFHalfCT', False) and like.dtype == torch.float32
        key = ('packed-ct', self.volume, self._ct_frame(), self._view_key(views), half,
               axial.start, axial.stop, trans.start, trans.stop, _type6_attenuation_mode(self.options))

        def build():
            factors = self.ops.batched_attenuation_factors(self.volume, self.timestep, views, like, axial, trans)
            return factors.half() if half else factors

        return self.options._type6_psf_cache.get(key, like, build)

    @staticmethod
    def _blur(images, weights):
        views, nz, ny, nx = images.shape
        inputs = images.permute(0, 3, 2, 1).reshape(1, views * nx, ny, nz)
        outputs = F.conv2d(inputs, weights, groups=views * nx,
                           padding=(weights.shape[2] // 2, weights.shape[3] // 2))
        return outputs.reshape(views, nx, ny, nz).permute(0, 3, 2, 1)

    def _fft_plan(self, like):
        from .type6_psf import type6_psf_lattice

        dense_fft = (like.device.type in ('cuda', 'mps') and like.dtype == torch.float32
                     and self.options.type6PSFMode == 'dense' and getattr(self.options, 'type6PSFUseFFT', True))
        if not (self.rank or dense_fft):
            return None
        lattice = type6_psf_lattice(self.options, self.volume)
        ky, kz = lattice.shape[1:]
        # Coarse multiresolution volumes can amortize a smaller FFT
        # across many views when fused frequency products are available.
        coarse = self.volume > 0 and self._fused(like)
        if not self.rank and ky * kz < (128 if coarse else 512):
            return None
        if self.volume:
            lattice = self.options._type6_psf_cache.get_geometry(
                ('trimmed-lattice', self.volume), lambda: _trim_lattice(lattice))
            ky, kz = lattice.shape[1:]
        axial, trans = self._detector_window((ky, kz), like)
        ny, nz = trans.stop - trans.start, axial.stop - axial.start
        # The central "same" output only needs one radius of zero padding.
        sy = ((max(ny + ky // 2, ky) + 7) // 8) * 8
        # For batched multiresolution cuFFT, 44 rows avoids the workspace
        # and batch-size penalty of padding a 41–44 row transform to 48.
        if (self.adaptive or self.rank) and like.is_cuda and self._fused(like) and sy == 48 and max(ny + ky // 2, ky) <= 44:
            sy = 44
        sz = ((max(nz + kz // 2, kz) + 7) // 8) * 8
        if self.volume:
            from .type6_tuning import _smooth
            sy = _smooth(_fft_extent(trans, self.gy, ky), (2, 3, 5, 7, 11))
            sz = 2 * _smooth((_fft_extent(axial, self.gz, kz) + 1) // 2, (2, 3, 5, 7))
        if like.device.type == 'mps':
            from .type6_metal import supports_fft
            if not supports_fft((sy, sz)):
                if self.rank:
                    raise ValueError('MPS does not support this FFT size for finite type6PSFRank.')
                return None
        if not self.rank and (like.is_cuda and self._fused(like) and self.options.type6PSFViewBatch is None
                and getattr(self.options, 'type6PSFAutoTune', False) and ny and nz
                and self.gx <= 512 and len(lattice) * sy * (sz // 2 + 1) < 2**30):
            from .type6_tuning import tune
            key = ('fft-plan', like.device, self.volume, self.gx, self.gy, self.gz, ny, nz,
                   lattice.shape, sy, sz, self.stop - self.start, self.use_attenuation, self.direct)
            self.batch, (sy, sz) = self.options._type6_psf_cache.get_geometry(
                key, lambda: tune(self, like, ny, nz, lattice.shape, (sy, sz)))
        return lattice, axial, trans, (sy, sz)

    def _fused(self, like):
        if torch.is_grad_enabled():
            return False
        if like.device.type == 'mps':
            return getattr(self.options, 'type6PSFUseMetalKernels', False)
        return like.is_cuda and not torch.version.hip and getattr(self.options, 'type6PSFUseTriton', False)

    def _plans(self, like):
        plan = self._fft_plan(like)
        if plan:
            lattice, axial, trans, size = plan
            limit = (2**25) // ((self.rank or self.gx) * size[0] * size[1])
            if self.rank:
                limit = max(1, limit)
            if (self.rank or self.adaptive) and limit:
                self.batch = min(self.batch, limit)
        for views in self:
            if plan and len(views) <= limit:
                weights = self._spectrum(views, like, lattice, size)
                yield views, axial, trans, weights, size
            else:
                weights = self._filters(views, like)
                az, tr = self._detector_window(weights.shape[-2:], like)
                yield views, az, tr, weights, None

    def _spectrum(self, views, like, lattice, size):
        from .type6_psf import type6_depth_coordinates

        cache = self.options._type6_psf_cache

        kernels = lattice
        if self.rank:
            from .type6_nmf import factor_psf
            kernels, coefficients = cache.get_geometry(
                ('nmf', self.volume, self.rank), lambda: factor_psf(lattice, self.rank))

        def build():
            # The FFT is linear. Transform the small depth table once instead
            # of transforming a full bank of interpolated kernels per view.
            table = torch.as_tensor(np.asarray(kernels, dtype=np.float32), device=like.device)
            ky, kz = lattice.shape[1:]
            padded = F.pad(table, (0, size[1] - kz, 0, size[0] - ky))
            # Normalize the cached table once so both inverse FFTs can skip scaling.
            return torch.fft.rfft2(padded.roll((-(ky // 2), -(kz // 2)), (-2, -1)), norm='forward')

        table = cache.get(('psf-frequency-table', self.volume, size, self.rank), like, build)
        if self.rank:
            def interpolate_coefficients():
                pos = type6_depth_coordinates(self.options, self.volume, slice(views.start, views.stop),
                                              self.gx, len(lattice))
                lower = pos.astype(np.intp)
                fraction = (pos - lower)[..., None]
                values = coefficients[lower] * (1 - fraction) + coefficients[lower + 1] * fraction
                return torch.as_tensor(values.astype(np.float32), device=like.device)

            key = ('psf-depth', self.volume, views.start, views.stop, self.gx, 'nmf', self.rank)
            return _Basis(table, cache.get(key, like, interpolate_coefficients))

        def depth_lookup():
            positions = type6_depth_coordinates(self.options, self.volume, slice(views.start, views.stop),
                                                self.gx, len(lattice)).ravel()
            # Split double precision coordinates on the host, including on MPS.
            lower = positions.astype(np.int32)
            fractions = (positions - lower).astype(np.float32)
            return (torch.as_tensor(lower, device=like.device),
                    torch.as_tensor(fractions, device=like.device))

        # Depth depends on collimator distance, not just angle and panel shift.
        key = ('psf-depth', self.volume, views.start, views.stop, self.gx, len(lattice))
        indices, fractions = cache.get(key, like, depth_lookup)
        if (self._fused(like) and self.gx <= 512 and table.numel() < 2**30
                and len(views) <= 65535):
            return table, indices, fractions
        if like.device.type == 'mps':
            from .type6_metal import interpolate
            return interpolate(table, indices, fractions).view(len(views), self.gx, size[0], -1)
        lower = indices.long()
        fraction = fractions.to(table.dtype)[:, None, None]
        spectrum = torch.lerp(table.index_select(0, lower), table.index_select(0, lower + 1), fraction)
        return spectrum.view(len(views), self.gx, size[0], -1)

    @staticmethod
    def _fft_forward(images, spectrum, size, direct=False):
        n, nz, ny, depth = images.shape
        if isinstance(spectrum, _Basis):
            # Mix depths before the FFT so only one transform per basis kernel is needed.
            images = torch.bmm(images.reshape(n, nz * ny, depth), spectrum.coefficients)
            images = images.view(n, nz, ny, -1)
            spectrum = spectrum.kernels
        transformed = torch.fft.rfft2(images.permute(0, 3, 2, 1), s=size)
        # Sum over depth before the inverse transform. FP is cross-correlation.
        if isinstance(spectrum, tuple):
            if transformed.device.type == 'mps':
                from .type6_metal import frequency_product
            else:
                from .type6_triton import frequency_product
            product = frequency_product(transformed, *spectrum, adjoint=False)
        else:
            product = (transformed * spectrum.conj()).sum(1)
        planes = _inverse(product, size, direct)
        return planes[:, :ny, :nz].transpose(1, 2)

    @staticmethod
    def _fft_adjoint(planes, spectrum, size, direct=False):
        n, nz, ny = planes.shape
        coefficients = None
        if isinstance(spectrum, _Basis):
            spectrum, coefficients = spectrum
        transformed = torch.fft.rfft2(planes.transpose(1, 2), s=size)
        if isinstance(spectrum, tuple):
            if transformed.device.type == 'mps':
                from .type6_metal import frequency_product
            else:
                from .type6_triton import frequency_product
            product = frequency_product(transformed, *spectrum, adjoint=True)
        else:
            product = transformed[:, None] * spectrum
        images = _inverse(product, size, direct)
        images = images[:, :, :ny, :nz].permute(0, 3, 2, 1)
        if coefficients is not None:
            images = torch.bmm(images.reshape(n, nz * ny, -1), coefficients.transpose(1, 2))
            images = images.view(n, nz, ny, -1)
        return images

    def _detector_window(self, kernel_shape, like):
        def build():
            axial, trans = self.ops.detector_matrices(like, self.volume, (self.gy, self.gz))
            bounds = []
            for matrix in (axial, trans):
                nonzero = matrix.any(dim=0).nonzero().flatten().cpu()
                bounds.append((int(nonzero[0]), int(nonzero[-1]) + 1) if nonzero.numel() else (0, 0))
            return bounds

        key = (self.volume, self.gz, self.gy, like.device, like.dtype)
        bounds = self.options._type6_psf_cache.get_geometry(('detector-support', *key), build)

        def with_halo(start, stop, radius, size):
            if start == stop:
                return slice(0, 0)
            return slice(max(0, start - radius), min(size, stop + radius))

        # The tent interpolation reads only its occupied rows. The convolution
        # can bring neighboring voxels into those rows within the PSF halo.
        axial = with_halo(*bounds[0], kernel_shape[1] // 2, self.gz)
        trans = with_halo(*bounds[1], kernel_shape[0] // 2, self.gy)
        return axial, trans

    def forward(self, image):
        projections = []
        for views, axial, trans, weights, size in self._plans(image):
            if axial.start == axial.stop or trans.start == trans.stop:
                projections.append(image.new_zeros((len(views), self.gz, self.gy)))
                continue
            grid = self._grid(views, image)[:, trans]
            source = image.unsqueeze(0).expand(len(views), -1, -1, -1)
            rotated = F.grid_sample(source, grid, align_corners=False)
            if self.pad_lo or self.pad_hi:
                rotated = F.pad(rotated, (0, 0, 0, 0, self.pad_lo, self.pad_hi))
            rotated = rotated[:, axial]
            if self.use_attenuation:
                factors = self._attenuation(views, image, axial, trans)
                if (size and not self.rank and image.is_cuda and self._fused(image)
                        and len(views) * size[0] <= 65535):
                    from .type6_triton import pack
                    rotated = pack(rotated, factors, size)
                else:
                    rotated = rotated * factors
            if size:
                projection = self._fft_forward(rotated, weights, size, self.direct)
                projection = projection[:, :axial.stop - axial.start, :trans.stop - trans.start]
            else:
                projection = self._blur(rotated, weights).sum(dim=3)
            projection = projection * self.scale
            if axial.start or axial.stop != self.gz or trans.start or trans.stop != self.gy:
                projection = F.pad(projection, (trans.start, self.gy - trans.stop,
                                                axial.start, self.gz - axial.stop))
            projections.append(projection)
        return torch.cat(projections)

    def backward(self, data):
        result = data.new_zeros((self.nz, self.ny, self.nx))
        for views, axial, trans, weights, size in self._plans(data):
            if axial.start == axial.stop or trans.start == trans.stop:
                continue
            planes = data[views.start - self.start:views.stop - self.start, axial, trans]
            if size:
                blurred = self._fft_adjoint(planes * self.scale, weights, size, self.direct)
            else:
                smeared = (planes * self.scale).unsqueeze(3).expand(-1, -1, -1, self.gx)
                blurred = self._blur(smeared, weights.flip((-2, -1)))
            grid = self._grid(views, data)[:, trans]
            if self.use_attenuation:
                factors = self._attenuation(views, data, axial, trans)
                # The fused transpose writes directly into the unpadded image.
                # Discard axial padding only after the transpose convolution.
                if (size and self._fused(data)
                        and axial.start <= self.pad_lo and axial.stop >= self.pad_lo + self.nz
                        and grid.stride(-1) == 1 and grid.stride(-2) == 2
                        and result.numel() < 2**31):
                    if data.device.type == 'mps':
                        from .type6_metal import scatter_add
                    else:
                        from .type6_triton import scatter_add
                    region = slice(self.pad_lo - axial.start, self.pad_lo - axial.start + self.nz)
                    scatter_add(blurred[:, region], factors[:, region], grid, result)
                    continue
                blurred = blurred * factors
            if axial.start or axial.stop != self.gz:
                blurred = F.pad(blurred, (0, 0, 0, 0, axial.start, self.gz - axial.stop))
            grid = grid.contiguous()
            cropped = blurred[:, self.pad_lo:self.pad_lo + self.nz]
            # Input values are unused when only the transpose into the image is requested.
            source = data.new_empty((len(views), self.nz, self.ny, self.nx))
            back, _ = torch.ops.aten.grid_sampler_2d_backward.default(
                cropped, source, grid, 0, 0, False, [True, False],
            )
            result.add_(back.sum(dim=0))
        return result
