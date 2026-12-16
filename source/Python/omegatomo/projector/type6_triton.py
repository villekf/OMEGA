"""Optional CUDA scatter transpose for the batched type-6 projector."""
import torch
import triton
import triton.language as tl
from triton.language.extra.cuda import libdevice


@triton.jit
def _scatter(values, factors, grid, output, count, nx: tl.constexpr, ny: tl.constexpr,
             nz: tl.constexpr, gx: tl.constexpr, rows: tl.constexpr,
             sv, sz, sy, sx, av, az, ay, ax, gv, gy,
             BLOCK: tl.constexpr):
    idx = tl.program_id(0) * BLOCK + tl.arange(0, BLOCK)
    valid = idx < count
    x = idx % gx
    y = idx // gx % rows
    z = idx // (gx * rows) % nz
    v = idx // (gx * rows * nz)
    offset = v * gv + y * gy + x * 2
    u = tl.load(grid + offset, valid, 0.)
    w = tl.load(grid + offset + 1, valid, 0.)
    px = ((u + 1.) * nx - 1.) * 0.5
    py = ((w + 1.) * ny - 1.) * 0.5
    ix = tl.floor(px).to(tl.int32)
    iy = tl.floor(py).to(tl.int32)
    fx = px - ix
    fy = py - iy
    value = tl.load(values + v * sv + z * sz + y * sy + x * sx, valid, 0.)
    value *= tl.load(factors + v * av + z * az + y * ay + x * ax, valid, 0.)
    for j in tl.static_range(2):
        for i in tl.static_range(2):
            inside = valid & (ix + i >= 0) & (ix + i < nx) & (iy + j >= 0) & (iy + j < ny)
            weight = (fx if i else 1. - fx) * (fy if j else 1. - fy)
            tl.atomic_add(output + (z * ny + iy + j) * nx + ix + i, value * weight, inside, sem="relaxed")


def scatter_add(values, factors, grid, output):
    nz, ny, nx = output.shape
    _, _, rows, gx = values.shape
    count = values.numel()
    with torch.cuda.device(output.device):
        _scatter[(triton.cdiv(count, 256),)](
            values, factors, grid, output, count, nx, ny, nz, gx, rows,
            *values.stride(), *factors.stride(), *grid.stride()[:2], BLOCK=256,
        )


@triton.jit
def _frequency_product(source, table, indices, fractions, target,
                       depth: tl.constexpr, bins: tl.constexpr, adjoint: tl.constexpr,
                       D: tl.constexpr, B: tl.constexpr):
    # Each forward tile reduces one view across depth. The transpose broadcasts
    # a detector spectrum over a smaller tile of output depth planes.
    view = tl.program_id(2)
    d = tl.program_id(1) * D + tl.arange(0, D)
    f = tl.program_id(0) * B + tl.arange(0, B)
    row = view * depth + d
    valid = (d[:, None] < depth) & (f[None, :] < bins)
    lower = tl.load(indices + row, d < depth, 0)
    fraction = tl.load(fractions + row, d < depth, 0.)[:, None]
    k = (lower[:, None] * bins + f[None, :]) * 2
    ar = tl.load(table + k, valid, 0.)
    ai = tl.load(table + k + 1, valid, 0.)
    br = tl.load(table + k + 2 * bins, valid, 0.)
    bi = tl.load(table + k + 2 * bins + 1, valid, 0.)
    real = ar + fraction * (br - ar)
    imag = ai + fraction * (bi - ai)
    plane = (view * bins + f) * 2
    voxel = (row[:, None] * bins + f[None, :]) * 2
    if adjoint:
        x = tl.load(source + plane, f < bins, 0.)[None, :]
        y = tl.load(source + plane + 1, f < bins, 0.)[None, :]
        tl.store(target + voxel, x * real - y * imag, valid)
        tl.store(target + voxel + 1, x * imag + y * real, valid)
    else:
        x = tl.load(source + voxel, valid, 0.)
        y = tl.load(source + voxel + 1, valid, 0.)
        tl.store(target + plane, tl.sum(x * real + y * imag, 0), f < bins)
        tl.store(target + plane + 1, tl.sum(y * real - x * imag, 0), f < bins)


def frequency_product(source, table, indices, fractions, *, adjoint):
    views = source.shape[0]
    height, width = source.shape[-2:]
    depth = indices.numel() // views
    shape = (views, depth, height, width) if adjoint else (views, height, width)
    output = source.new_empty(shape)
    d, b = (8, 128) if adjoint else (triton.next_power_of_2(depth), 32)
    bins = height * width
    grid = (triton.cdiv(bins, b), triton.cdiv(depth, d), views)
    with torch.cuda.device(source.device):
        _frequency_product[grid](
            torch.view_as_real(source.contiguous()), torch.view_as_real(table.contiguous()),
            indices, fractions, torch.view_as_real(output), depth, bins, adjoint, d, b,
        )
    return output


@triton.jit
def _transmission(accumulated, output, count, depth: tl.constexpr, dx, BLOCK: tl.constexpr):
    idx = tl.program_id(0) * BLOCK + tl.arange(0, BLOCK)
    valid = idx < count
    current = tl.load(accumulated + idx, valid, 0.)
    previous = tl.load(accumulated + idx - 1, valid & (idx % depth != 0), 0.)
    t = dx * (current - previous)
    small = tl.abs(t) < 1.e-4
    safe = tl.where(small, 1., t)
    average = tl.where(small, 1. - t * (0.5 - t * (1. / 6. - t / 24.)),
                       -libdevice.expm1(-safe) / safe)
    tl.store(output + idx, tl.exp(-dx * previous) * average, valid)


def transmission(accumulated, dx):
    output = torch.empty_like(accumulated)
    with torch.cuda.device(output.device):
        _transmission[(triton.cdiv(output.numel(), 256),)](
            accumulated, output, output.numel(), output.shape[-1], dx, BLOCK=256,
        )
    return output


@triton.jit
def _ct_rays(source, grid, output, dx, nx: tl.constexpr, ny: tl.constexpr,
             nz: tl.constexpr, rows: tl.constexpr, depth: tl.constexpr,
             gv, gy, BLOCK: tl.constexpr):
    ray = tl.program_id(0)
    z = ray // rows % nz
    x = tl.arange(0, BLOCK)
    valid = x < depth
    offset = (ray // (rows * nz)) * gv + (ray % rows) * gy + 2 * x
    px = ((tl.load(grid + offset, valid, 0.) + 1.) * nx - 1.) * 0.5
    py = ((tl.load(grid + offset + 1, valid, 0.) + 1.) * ny - 1.) * 0.5
    ix = tl.floor(px).to(tl.int32)
    iy = tl.floor(py).to(tl.int32)
    fx, fy = px - ix, py - iy
    value = tl.full((BLOCK,), 0., tl.float32)
    for j in tl.static_range(2):
        for i in tl.static_range(2):
            inside = valid & (ix + i >= 0) & (ix + i < nx) & (iy + j >= 0) & (iy + j < ny)
            weight = (fx if i else 1. - fx) * (fy if j else 1. - fy)
            value += weight * tl.load(source + (z * ny + iy + j) * nx + ix + i, inside, 0.)
    previous = tl.cumsum(value, 0) - value
    t = dx * value
    small = tl.abs(t) < 1.e-4
    safe = tl.where(small, 1., t)
    average = tl.where(small, 1. - t * (0.5 - t * (1. / 6. - t / 24.)),
                       -libdevice.expm1(-safe) / safe)
    tl.store(output + ray * depth + x, tl.exp(-dx * previous) * average, valid)


def ct_rays(source, grid, dx):
    nz, ny, nx = source.shape
    views, rows, depth, _ = grid.shape
    output = source.new_empty((views, nz, rows, depth))
    with torch.cuda.device(source.device):
        _ct_rays[(views * nz * rows,)](
            source.contiguous(), grid, output, dx, nx, ny, nz, rows, depth,
            *grid.stride()[:2], BLOCK=triton.next_power_of_2(depth),
        )
    return output


@triton.jit
def _pack(src, ct, out, nz: tl.constexpr, ny: tl.constexpr, nx: tl.constexpr,
          h: tl.constexpr, w: tl.constexpr, sv, sz, sy, sx, av, az, ay, ax,
          X: tl.constexpr, Z: tl.constexpr):
    x = tl.program_id(0) * X + tl.arange(0, X)
    z = tl.program_id(1) * Z + tl.arange(0, Z)
    v = tl.program_id(2) // h
    y = tl.program_id(2) % h
    mask = (z[:, None] < nz) & (x[None, :] < nx) & (y < ny)
    a = tl.load(src + v * sv + y * sy + z[:, None] * sz + x[None, :] * sx, mask, 0.)
    b = tl.load(ct + v * av + y * ay + z[:, None] * az + x[None, :] * ax, mask, 0.)
    dest = ((v * nx + x[:, None]) * h + y) * w + z[None, :]
    tl.store(out + dest, tl.trans(a * b), (x[:, None] < nx) & (z[None, :] < w))


def pack(src, ct, size):
    """Multiply by transmission and write zero-padded contiguous FFT planes."""
    views, nz, ny, nx = src.shape
    h, w = size
    out = src.new_empty((views, nx, h, w))
    with torch.cuda.device(src.device):
        _pack[(triton.cdiv(nx, 32), triton.cdiv(w, 32), views * h)](
            src, ct, out, nz, ny, nx, h, w, *src.stride(), *ct.stride(), X=32, Z=32,
        )
    return out.permute(0, 3, 2, 1)
