"""Measure dense type-6 CUDA FFT candidates once per geometry."""
from statistics import median

import torch


def _smooth(n, primes):
    while True:
        rest = n
        for p in primes:
            while rest % p == 0:
                rest //= p
        if rest == 1:
            return n
        n += 1


def _measure(op, like, batch, ny, nz, size, planes):
    from .type6_triton import pack

    depth = op.gx
    x = like.new_ones((batch, nz, ny, depth))
    data = x[..., 0]
    table = x.new_ones((planes, size[0], size[1] // 2 + 1), dtype=torch.complex64)
    indices = torch.arange(batch * depth, device=x.device, dtype=torch.int32) % (planes - 1)
    spectrum = table, indices, x.new_full((batch * depth,), 0.5)

    def pair():
        image = pack(x, x, size) if op.use_attenuation else x
        op._fft_forward(image, spectrum, size, op.direct)
        op._fft_adjoint(data, spectrum, size, op.direct)

    for _ in range(2):
        pair()
    events = [torch.cuda.Event(enable_timing=True) for _ in range(6)]
    for event in events:
        event.record()
        pair()
    events[-1].synchronize()
    return median(a.elapsed_time(b) for a, b in zip(events, events[1:])) / batch


def _batch_candidates(count, cap, coarse):
    if cap < 1:
        return []
    choices = [n for n in range(8, cap + 1, 8) if count % n == 0] or [cap]
    candidates = choices[::-2][:2]
    if coarse and candidates[0] > 240:
        smaller = max((n for n in choices if n <= 240), default=0)
        if smaller and smaller not in candidates:
            candidates.append(smaller)
    return candidates


def tune(op, like, ny, nz, shape, fallback):
    planes, ky, kz = shape
    count = op.stop - op.start
    h = max(ny + ky // 2, ky)
    w = max(nz + kz // 2, kz)
    heights = {_smooth(h, (2, 3, 5, 7, 11)), fallback[0]}
    widths = {2 * _smooth((w + 1) // 2, (2, 3, 5)), fallback[1]}
    results = []
    with torch.cuda.device(like.device):
        free, _ = torch.cuda.mem_get_info()
        for sy in sorted(heights):
            for sz in sorted(widths):
                volume = op.gx * op.gy * op.gz
                fft = op.gx * sy * sz
                cap = min(count, 2880 if op.volume else 240, 65535 // sy,
                          2**25 // fft, 2**27 // volume,
                          free // (2 * (32 * fft + 8 * volume)))
                for batch in _batch_candidates(count, cap, op.volume > 0):
                    try:
                        cost = _measure(op, like, batch, ny, nz, (sy, sz), planes)
                    except torch.cuda.OutOfMemoryError:
                        continue
                    results.append((cost, batch, (sy, sz)))
    return min(results)[1:] if results else (op.batch, fallback)
