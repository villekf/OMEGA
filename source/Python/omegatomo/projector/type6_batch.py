"""Batched PyTorch rotation and convolution for physical type-6 PSF tables."""

import numpy as np

import torch
from torch.nn import functional as F


class Type6ViewBatches:
    def __init__(self, options, ops, volume, timestep, subset, start, count):
        from .projfunctions import _type6_path_weight

        self.options = options
        self.ops = ops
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
        self.batch = min(options.type6PSFViewBatch, max(1, (2**25) // (self.gz * self.gy * self.gx)))

    def __iter__(self):
        for start in range(self.start, self.stop, self.batch):
            yield range(start, min(start + self.batch, self.stop))

    def _grid(self, views, like):
        def build():
            theta = like.new_tensor([
                self.ops.rotation_affine(float(self.options.swivelAngles[view]), self.volume, view,
                                         self.gx, self.gy, self.nx, self.ny)
                for view in views
            ])
            return F.affine_grid(theta, (len(views), self.nz, self.gy, self.gx), align_corners=False)

        key = ('rotation-grid', self.volume, views.start, views.stop)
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
        from os import environ

        key = ('packed-ct', self.volume, self.timestep, views.start, views.stop,
               axial.start, axial.stop, trans.start, trans.stop, environ.get('TYPE6_ATTCONV', '2'))
        return self.options._type6_psf_cache.get(
            key, like,
            lambda: self.ops.batched_attenuation_factors(self.volume, self.timestep, views, like, axial, trans),
        )

    @staticmethod
    def _blur(images, weights):
        views, nz, ny, nx = images.shape
        inputs = images.permute(0, 3, 2, 1).reshape(1, views * nx, ny, nz)
        outputs = F.conv2d(inputs, weights, groups=views * nx,
                           padding=(weights.shape[2] // 2, weights.shape[3] // 2))
        return outputs.reshape(views, nx, ny, nz).permute(0, 3, 2, 1)

    def _detector_window(self, weights, like):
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
        axial = with_halo(*bounds[0], weights.shape[3] // 2, self.gz)
        trans = with_halo(*bounds[1], weights.shape[2] // 2, self.gy)
        return axial, trans

    def forward(self, image):
        projections = []
        for views in self:
            weights = self._filters(views, image)
            axial, trans = self._detector_window(weights, image)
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
                rotated = rotated * self._attenuation(views, image, axial, trans)
            projection = self._blur(rotated, weights).sum(dim=3) * self.scale
            if axial.start or axial.stop != self.gz or trans.start or trans.stop != self.gy:
                projection = F.pad(projection, (trans.start, self.gy - trans.stop,
                                                axial.start, self.gz - axial.stop))
            projections.append(projection)
        return torch.cat(projections)

    def backward(self, data):
        result = data.new_zeros((self.nz, self.ny, self.nx))
        for views in self:
            weights = self._filters(views, data)
            axial, trans = self._detector_window(weights, data)
            if axial.start == axial.stop or trans.start == trans.stop:
                continue
            planes = data[views.start - self.start:views.stop - self.start, axial, trans]
            smeared = (planes * self.scale).unsqueeze(3).expand(-1, -1, -1, self.gx)
            blurred = self._blur(smeared, weights.flip((-2, -1)))
            if self.use_attenuation:
                blurred = blurred * self._attenuation(views, data, axial, trans)
            if axial.start or axial.stop != self.gz:
                blurred = F.pad(blurred, (0, 0, 0, 0, axial.start, self.gz - axial.stop))
            grid = self._grid(views, data)[:, trans].contiguous()
            cropped = blurred[:, self.pad_lo:self.pad_lo + self.nz]
            # Input values are unused when only the transpose into the image is requested.
            source = data.new_empty((len(views), self.nz, self.ny, self.nx))
            back, _ = torch.ops.aten.grid_sampler_2d_backward.default(
                cropped, source, grid, 0, 0, False, [True, False],
            )
            result.add_(back.sum(dim=0))
        return result
