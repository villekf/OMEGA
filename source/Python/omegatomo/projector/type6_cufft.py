"""Optional destructive C2R transforms of disposable CUDA spectra."""
import ctypes as ct
from functools import lru_cache
from math import prod
from threading import RLock
import sys
import warnings

import torch

_lock = RLock()


@lru_cache(maxsize=1)
def _library():
    # Resolve the library loaded by the current PyTorch CUDA runtime.
    major = int(torch.version.cuda.split('.')[0])
    soname = {11: 10, 12: 11, 13: 12}.get(major)
    if soname is None:
        return None
    name = f'cufft64_{soname}.dll' if sys.platform == 'win32' else f'libcufft.so.{soname}'
    try:
        return ct.CDLL(name)
    except OSError:
        return None


def _check(status):
    if status:
        raise RuntimeError(f'cuFFT returned status {status}')


class _Plan:
    def __init__(self, device, stream, batch, h, w):
        self.lib = _library()
        self.device = device
        handle = ct.c_int()
        _check(self.lib.cufftCreate(ct.byref(handle)))
        self.handle = handle
        _check(self.lib.cufftSetAutoAllocation(handle, 0))
        workspace = ct.c_size_t()
        dims = (ct.c_int * 2)(h, w)
        # CUFFT_C2R, contiguous planes with default strides.
        _check(self.lib.cufftMakePlanMany(handle, 2, dims, None, 1, 0, None, 1, 0,
                                         0x2c, batch, ct.byref(workspace)))
        _check(self.lib.cufftSetStream(handle, ct.c_void_p(stream)))
        self.workspace = workspace.value

    def __del__(self):
        if hasattr(self, 'handle') and not sys.is_finalizing():
            with torch.cuda.device(self.device):
                self.lib.cufftDestroy(self.handle)


@lru_cache(maxsize=32)
def _plan(device, stream, batch, h, w):
    if _library() is not None:
        try:
            return _Plan(device, stream, batch, h, w)
        except (AttributeError, RuntimeError) as error:
            warnings.warn(f'Using PyTorch inverse FFT after plan creation failed: {error}')
    return None


def inverse(product, size):
    """Consume a contiguous complex64 product. Its contents may be overwritten."""
    with torch.cuda.device(product.device), _lock:
        stream = torch.cuda.current_stream()
        plan = _plan(product.device, stream.cuda_stream, prod(product.shape[:-2]), *size)
        if plan is None:
            return torch.fft.irfft2(product, s=size, norm='forward')
        work = product.new_empty(plan.workspace, dtype=torch.uint8)
        out = product.new_empty((*product.shape[:-2], *size), dtype=torch.float32)
        _check(plan.lib.cufftSetWorkArea(plan.handle, ct.c_void_p(work.data_ptr())))
        # Once execution starts the input cannot be reused for a retry.
        _check(plan.lib.cufftExecC2R(plan.handle, ct.c_void_p(product.data_ptr()),
                                    ct.c_void_p(out.data_ptr())))
        return out
