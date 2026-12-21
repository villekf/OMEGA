# -*- coding: utf-8 -*-
"""
Loader of the native OMEGA reconstruction libraries.

The reconstruction libraries (HIP_matrixfree_lib, CUDA_matrixfree_lib, OpenCL_matrixfree_lib, CPU_matrixfree_lib and their
uint16/uint8 variants) are compiled for one OMEGA version and export omegaVersion(), see libHeader.h. loadOmegaLibrary loads the
first usable library of a list of candidates and skips libraries that cannot be loaded (e.g. the HIP library on a machine without
ROCm) or that were built for another OMEGA version (e.g. libraries compiled by the user that survived a package upgrade).

Copyright (C) 2026 Ville-Veikko Wettenhovi

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see <https://www.gnu.org/licenses/>.
"""

import ctypes
import os
import re


def _encodeVersion(versionString):
    """
    Encodes a version string as major * 1000000 + minor * 1000 + patch, the value returned by omegaVersion() of the native
    libraries. Only the first three integer components are used, missing or unparsable components are 0.

    Parameters
    ----------
    versionString : str
        Version string, e.g. '2.3.0'.

    Returns
    -------
    int
        Encoded version.
    """
    parts = [int(p) for p in re.findall(r'\d+', str(versionString))[:3]]
    parts += [0] * (3 - len(parts))
    return parts[0] * 1000000 + parts[1] * 1000 + parts[2]


def _decodeVersion(code):
    """Returns the version string 'major.minor.patch' of an encoded version."""
    return '%d.%d.%d' % (code // 1000000, (code // 1000) % 1000, code % 1000)


def loadOmegaLibrary(libdir, names):
    """
    Loads the first usable OMEGA reconstruction library of `names` from `libdir`.

    A candidate is skipped (with a printed note naming the file and the reason, if another candidate follows) if its file does not
    exist, it cannot be loaded (OSError, e.g. the HIP runtime is missing on a machine without ROCm), or it was built for another OMEGA
    version than omegatomo.__version__ (omegaVersion() missing = built by an older version, or built without version information).

    Parameters
    ----------
    libdir : str
        Directory containing the compiled libraries.
    names : list of str
        Library names without the extension, in order of preference, e.g. ['HIP_matrixfree_lib', 'CUDA_matrixfree_lib']. The
        extension is '.dll' on Windows and '.so' elsewhere.

    Returns
    -------
    ctypes.CDLL
        The loaded library.

    Raises
    ------
    RuntimeError
        If no candidate is usable. The message lists every candidate and why it was rejected.
    """
    from omegatomo import __version__
    from omegatomo.util.dllpath import addDLLDirectories
    addDLLDirectories()
    expected = _encodeVersion(__version__)
    ext = '.dll' if os.name == 'nt' else '.so'
    rejected = []
    for ii, name in enumerate(names):
        fileName = name + ext
        path = str(os.path.join(libdir, fileName))
        if not os.path.exists(path):
            rejected.append((fileName, 'file not found', False))
            continue
        try:
            lib = ctypes.CDLL(path)
        except OSError as e:
            rejected.append((fileName, 'could not be loaded (' + str(e) + ')', True))
            continue
        versionFcn = getattr(lib, 'omegaVersion', None)
        if versionFcn is None:
            rejected.append((fileName, 'built by an older OMEGA version (no version information)', True))
            continue
        versionFcn.restype = ctypes.c_int
        versionFcn.argtypes = []
        built = int(versionFcn())
        if built == 0:
            rejected.append((fileName, 'built without version information', True))
            continue
        if built != expected:
            rejected.append((fileName, 'built for OMEGA version ' + _decodeVersion(built) + ', this is ' + _decodeVersion(expected), True))
            continue
        # Notes of the skipped candidates are printed only when a later one is usable. A missing file is the normal case (e.g. no HIP
        # build for CUDA users) and is not reported
        for rejFile, reason, notable in rejected:
            if notable:
                print('Note: ' + rejFile + ' ' + reason + ', using ' + fileName + ' instead')
        return lib
    lines = ['No usable OMEGA reconstruction library found in ' + str(libdir) + ':']
    for rejFile, reason, _ in rejected:
        lines.append('  ' + rejFile + ': ' + reason)
    lines.append('Rebuild the libraries with compileOMEGA (or reinstall the omegatomo package).')
    raise RuntimeError('\n'.join(lines))
