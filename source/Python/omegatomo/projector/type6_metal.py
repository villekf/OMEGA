"""MPS implementations of dense type-6 spectral filtering and CT-weighted BP."""
from functools import lru_cache

import torch


@lru_cache(maxsize=32)
def supports_fft(size):
    """Older MPS builds may lack real FFTs or reject a particular FFT size."""
    try:
        probe = torch.zeros((1, *size), dtype=torch.float32, device='mps')
        torch.fft.irfft2(torch.fft.rfft2(probe), s=size)
    except NotImplementedError:
        return False
    except RuntimeError as error:
        if not any(word in str(error).lower() for word in ('unsupported', 'not supported', 'not implemented')):
            raise
        return False
    return True


def interpolate(table, indices, fractions):
    # MPS cannot store float64 positions. Keep the two components real
    # through interpolation to avoid relying on complex lerp/index_select.
    pairs = torch.view_as_real(table)
    lower = pairs.index_select(0, indices)
    upper = pairs.index_select(0, indices + 1)
    return torch.view_as_complex(torch.lerp(lower, upper, fractions[:, None, None, None]).contiguous())


def _library(source, **constants):
    from .mps_backend import _compile_shader_cached

    if not hasattr(torch.mps, 'compile_shader'):
        raise RuntimeError('type6PSFUseMetalKernels requires torch.mps.compile_shader. '
                           'Disable it to use the PyTorch MPS path.')
    defines = ''.join(f'#define {name} {value}\n' for name, value in constants.items())
    return _compile_shader_cached(torch, '#include <metal_stdlib>\nusing namespace metal;\n' + defines + source,
                                  'type-6')


_FREQUENCY = """
inline float2 filter_at(device const float2 *table, device const int *indices,
                        device const float *fraction, uint row, uint bin) {
    uint i = uint(indices[row]) * BINS + bin;
    return mix(table[i], table[i + BINS], fraction[row]);
}

kernel void psf_forward(device const float2 *src [[buffer(0)]],
                        device const float2 *table [[buffer(1)]],
                        device const int *indices [[buffer(2)]],
                        device const float *fraction [[buffer(3)]],
                        device float2 *dst [[buffer(4)]],
                        uint id [[thread_position_in_grid]]) {
    uint bin = id % BINS;
    uint start = (id / BINS) * DEPTH;
    float2 sum = float2(0.0f);
    for (uint row = start; row < start + DEPTH; ++row) {
        float2 h = filter_at(table, indices, fraction, row, bin);
        float2 x = src[row * BINS + bin];
        sum += float2(dot(x, h), x.y * h.x - x.x * h.y);
    }
    dst[id] = sum;
}

kernel void psf_adjoint(device const float2 *src [[buffer(0)]],
                        device const float2 *table [[buffer(1)]],
                        device const int *indices [[buffer(2)]],
                        device const float *fraction [[buffer(3)]],
                        device float2 *dst [[buffer(4)]],
                        uint id [[thread_position_in_grid]]) {
    uint bin = id % BINS;
    uint row = id / BINS;
    float2 h = filter_at(table, indices, fraction, row, bin);
    float2 x = src[(row / DEPTH) * BINS + bin];
    dst[id] = float2(x.x * h.x - x.y * h.y, x.x * h.y + x.y * h.x);
}
"""


def frequency_product(source, table, indices, fractions, *, adjoint):
    views = source.shape[0]
    depth = indices.numel() // views
    height, width = source.shape[-2:]
    shape = (views, depth, height, width) if adjoint else (views, height, width)
    output = source.new_empty(shape)
    lib = _library(_FREQUENCY, DEPTH=depth, BINS=height * width)
    kernel = lib.psf_adjoint if adjoint else lib.psf_forward
    kernel(torch.view_as_real(source.contiguous()), torch.view_as_real(table.contiguous()),
           indices, fractions, torch.view_as_real(output), threads=(output.numel(),))
    return output


_SCATTER = """
kernel void ct_scatter(device const float *values [[buffer(0)]],
                       device const FACTOR *factors [[buffer(1)]],
                       device const float2 *grid [[buffer(2)]],
                       device atomic_float *dst [[buffer(3)]],
                       uint id [[thread_position_in_grid]]) {
    uint z = (id / PLANE) % NZ;
    uint view = id / (PLANE * NZ);
    float2 uv = grid[view * PLANE + id % PLANE];
    float2 p = ((uv + 1.0f) * float2(NX, NY) - 1.0f) * 0.5f;
    int2 base = int2(floor(p));
    float2 f = p - float2(base);
    float value = values[id] * float(factors[id]);
    for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
            int2 q = base + int2(i, j);
            if (q.x >= 0 && q.x < NX && q.y >= 0 && q.y < NY) {
                float weight = (i ? f.x : 1.0f - f.x) * (j ? f.y : 1.0f - f.y);
                uint index = (z * NY + uint(q.y)) * NX + uint(q.x);
                atomic_fetch_add_explicit(dst + index, value * weight, memory_order_relaxed);
            }
        }
    }
}
"""


def scatter_add(values, factors, grid, output):
    nz, ny, nx = output.shape
    lib = _library(_SCATTER, NX=nx, NY=ny, NZ=nz, PLANE=grid.shape[1] * grid.shape[2],
                   FACTOR='half' if factors.dtype == torch.float16 else 'float')
    lib.ct_scatter(values.contiguous(), factors.contiguous(), grid.contiguous(), output,
                   threads=(values.numel(),))
