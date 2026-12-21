# -*- coding: utf-8 -*-
"""
Created on Thu Mar  7 13:57:46 2024

Copyright (C) 2024-2026 Ville-Veikko Wettenhovi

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
import os
import sys
import copy
import math
import numpy as np

def _hasDisplay():
    """Returns False when a file dialog cannot be shown: no X/Wayland display on Linux, or a non-interactive Windows session
    (session 0: ssh and services, where a dialog would be invisible and wait forever)."""
    if sys.platform == 'win32':
        try:
            import ctypes
            sessionId = ctypes.c_ulong()
            if ctypes.windll.kernel32.ProcessIdToSessionId(ctypes.windll.kernel32.GetCurrentProcessId(), ctypes.byref(sessionId)):
                return sessionId.value != 0
        except (AttributeError, OSError):
            pass
        return True
    if sys.platform == 'darwin':
        return True
    return bool(os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY'))


def _askOpenFile(title, filetypes, optionName):
    """Asks for a file with a dialog. optionName is the option that gives the file without a dialog; it is named in the error
    when the dialog cannot be shown."""
    message = 'Cannot show the file dialog "%s" because no display is available! Set %s instead.' % (title, optionName)
    if not _hasDisplay():
        raise ValueError(message)
    try:
        import tkinter as tk
        from tkinter.filedialog import askopenfilename
    except ImportError:
        raise ValueError(message) from None
    try:
        root = tk.Tk()
    except tk.TclError:
        raise ValueError(message) from None
    root.withdraw()
    nimi = askopenfilename(title=title, filetypes=filetypes)
    root.destroy()
    if len(nimi) == 0:
        raise ValueError("No file selected!")
    return nimi


def _load_array_file(path, mat_key_index='auto'):
    """
    Loads an array stored in a .npy, .npz, or .mat file.

    Parameters
    ----------
    path : str
        Full path to the .npy/.npz/.mat file.
    mat_key_index : 'auto', 'last', or int, optional
        Selects which variable to use when reading a .mat file (ignored for
        .npy/.npz files, which always use the first stored array):
            'auto' - Mirrors the historical attenuation-loading convention:
                     if the first key in the loaded dict is '__header__' the
                     4th key (index 3) is used, otherwise the 1st key
                     (index 0) is used.
            'last' - Uses the last variable in the loaded dict
                     (list(var)[-1]), as used by the various reference
                     image loaders.
            int    - Uses that literal index into the loaded dict's keys.
        The default is 'auto'.

    Returns
    -------
    NumPy array, or None if pymatreader is required but not installed.

    """
    ext = os.path.splitext(path)[1].lower()
    if ext == '.npy':
        return np.load(path, allow_pickle=True)
    elif ext == '.npz':
        apu = np.load(path, allow_pickle=True)
        variables = list(apu.keys())
        return apu[variables[0]]
    elif ext == '.mat':
        try:
            from pymatreader import read_mat
        except ModuleNotFoundError:
            print('pymatreader package not found! Mat-files cannot be loaded. You can install pymatreader package with "pip install pymatreader".')
            return None
        var = read_mat(path)
        keys = list(var)
        if mat_key_index == 'last':
            return np.array(var[keys[-1]])
        elif mat_key_index == 'auto':
            if keys[0] == '__header__':
                return np.array(var[keys[3]])
            else:
                return np.array(var[keys[0]])
        else:
            return np.array(var[keys[mat_key_index]])
    else:
        raise ValueError('Unsupported datatype!')


def _matVariables(var):
    """Returns the variables of a loaded mat-file as a dict (the header entries, such as __header__, are left out)."""
    return {key: value for key, value in var.items()
            if not str(key).startswith('__')}


def _normalizationFromMat(var):
    """
    Selects the normalization coefficients from the variables of a loaded mat-file. As in MATLAB's loadCorrections.m, the variable
    "normalization" is used if the file has it and otherwise the first variable.
    """
    variables = _matVariables(var)
    if 'normalization' in variables:
        return variables['normalization']
    if not variables:
        raise ValueError('The normalization data file does not contain any variables!')
    return next(iter(variables.values()))


def _scatterIsEmpty(scatter):
    """True if no scatter data has been input (None, an empty array or an empty list of arrays)."""
    if scatter is None:
        return True
    if isinstance(scatter, (list, tuple)):
        return len(scatter) == 0
    return np.size(scatter) == 0


def _loadScatterData(options):
    """
    Loads the scatter correction data from a file selected with a file dialog and stores it into options.ScatterC. Mirrors
    MATLAB's loadScatterData.m: in a mat-file the variable SinScatter (sinogram data) or, with raw data,
    scattered_coincidences is used if it exists, otherwise the first variable. The same names are used in npz files, an npy
    file contains the data itself. The Inveon .scn format is not supported.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If no file can be selected (no display or no file selected) or the file cannot be read.

    Returns
    -------
    None.

    """
    path = _askOpenFile(
        'Select scatter correction data',
        (('MAT, NPY and NPZ files', '*.mat *.npy *.npz'), ('All', '*.*')),
        'options.ScatterC',
    )
    ext = os.path.splitext(path)[1].lower()
    if ext == '.mat':
        try:
            from pymatreader import read_mat
        except ModuleNotFoundError:
            raise ValueError(
                'pymatreader package not found! Mat-files cannot be loaded. '
                'You can install pymatreader package with "pip install pymatreader".'
            ) from None
        variables = _matVariables(read_mat(path))
    elif ext == '.npz':
        with np.load(path, allow_pickle=True) as data:
            variables = {key: data[key] for key in data.files}
    elif ext == '.npy':
        variables = {'ScatterC': np.load(path, allow_pickle=True)}
    else:
        raise ValueError('Unsupported datatype! The scatter data has to be in a .mat, .npy or .npz file.')

    if not variables:
        raise ValueError('The scatter data file ' + path + ' does not contain any variables!')
    wanted = 'scattered_coincidences' if options.use_raw_data else 'SinScatter'
    if wanted in variables:
        scatter = variables[wanted]
    else:
        scatter = next(iter(variables.values()))
        if len(variables) > 1:
            print('Warning: The scatter data file contains more than one variable! The first one is used')
    options.ScatterC = scatter if isinstance(scatter, list) else np.asarray(scatter)
    print('Scatter data successfully loaded')


def _simpleitk_attenuation_array(meta_image, get_array_from_image):
    """Convert SimpleITK's reversed array axes to OMEGA's x/y/z[/time] order."""
    array = np.asarray(get_array_from_image(meta_image))
    if array.ndim == 3:
        axes = (2, 1, 0)  # SimpleITK: (z, y, x)
    elif array.ndim == 4:
        axes = (3, 2, 1, 0)  # SimpleITK: (time, z, y, x)
    else:
        raise ValueError(
            'A MetaImage attenuation map must be 3D or 4D (x, y, z, time).'
        )
    return np.asfortranarray(np.transpose(array, axes))


def _grid_overlap_weights(source_n, source_origin, source_step, target_n, target_origin, target_step,
                          extend_edges):
    """Build separable weights for averaging one voxel grid onto another."""
    from scipy.sparse import csr_matrix

    rows, columns, values = [], [], []
    for target_index in range(target_n):
        left = (target_origin + target_index * target_step - source_origin) / source_step
        right = (target_origin + (target_index + 1) * target_step - source_origin) / source_step
        if extend_edges and left < 0.0:
            rows.append(target_index)
            columns.append(0)
            values.append(min(right, 0.0) - left)
        first = max(0, int(np.floor(left)))
        last = min(source_n - 1, int(np.ceil(right)) - 1)
        for source_index in range(first, last + 1):
            overlap = min(right, source_index + 1.0) - max(left, float(source_index))
            if overlap > 0.0:
                rows.append(target_index)
                columns.append(source_index)
                values.append(overlap)
        if extend_edges and right > source_n:
            rows.append(target_index)
            columns.append(source_n - 1)
            values.append(right - max(left, float(source_n)))
    values = np.asarray(values, dtype=np.float64) * source_step / target_step
    return csr_matrix((values, (rows, columns)), shape=(target_n, source_n))


def _resample_image_grid(values, source_shape, source_origin, source_spacing,
                         target_shape, target_origin, target_spacing):
    """Average a 3D or 4D image map onto a centered physical grid."""
    frames = values.reshape(tuple(source_shape) + (-1,), order='F')
    for axis in range(3):
        weights = _grid_overlap_weights(
            source_shape[axis], source_origin[axis], source_spacing[axis],
            target_shape[axis], target_origin[axis], target_spacing[axis], axis == 2,
        )
        moved = np.moveaxis(frames, axis, 0)
        frames = np.moveaxis(np.asarray(weights @ moved.reshape(source_shape[axis], -1)).reshape(
            (target_shape[axis],) + moved.shape[1:]), 0, axis)
    return np.asarray(frames, dtype=values.dtype, order='F')


def _reshape_spect_attenuation(attenuation, spatial_shape, frame_count):
    if attenuation.ndim == 1:
        maps, extra = divmod(attenuation.size, int(np.prod(spatial_shape)))
        if extra or maps not in (1, int(frame_count)):
            raise ValueError('Flattened attenuation must match the image grid for one static frame or Nt dynamic frames.')
        shape = spatial_shape if maps == 1 else spatial_shape + (maps,)
        return attenuation.reshape(shape, order='F')
    if attenuation.ndim == 3 or (attenuation.ndim == 4 and attenuation.shape[3] in (1, int(frame_count))):
        return attenuation
    raise ValueError('SPECT attenuation must contain one static map or Nt dynamic maps.')


def _prepare_image_domain_attenuation(options):
    """Normalize image-domain attenuation to full-FOV, time-contiguous maps.

    A 3D input is static and is stored once. A 4D input uses spatial axes
    ``(x, y, z)`` and a final time axis. Type 6 uses the physical union grid;
    other multi-resolution projectors use packed full-FOV fine and coarse maps.
    """
    attenuation = np.asarray(options.vaimennus, dtype=np.float32)
    multi_resolution = bool(getattr(options, 'useMultiResolutionVolumes', False) and
                            int(getattr(options, 'nMultiVolumes', 0)) > 0)
    same_resolution = False
    type6_projectors = (6, 16, 26, 61, 62, 66)
    if multi_resolution and int(getattr(options, 'projector_type', 0)) in type6_projectors:
        requested_shape = tuple(int(np.asarray(getattr(options, axis)).reshape(-1)[0])
                                for axis in ('NxFull', 'NyFull', 'NzFull'))
        target_shape = tuple(int(v) for v in np.asarray(options.multiResUnionDims).reshape(-1))
        bounds = np.asarray(options.multiResUnionBounds, dtype=np.float64).reshape(3, 2)
        target_origin = bounds[:, 0]
        target_spacing = np.asarray([np.asarray(getattr(options, axis)).reshape(-1)[0]
                                     for axis in ('dx', 'dy', 'dz')], dtype=np.float64)
        source_fov = np.asarray(options.imageAttenuationFineFOV, dtype=np.float64).reshape(3)
        source_spacing = np.asarray(
            getattr(options, 'imageAttenuationFineSpacing', source_fov / np.asarray(requested_shape)),
            dtype=np.float64,
        ).reshape(3)
        shift = np.asarray(getattr(options, 'eFOVShift', (0.0, 0.0, 0.0)), dtype=np.float64).reshape(3).copy()
        if not getattr(options, 'transaxialEFOV', True):
            shift[:2] = 0.0
        if not getattr(options, 'axialEFOV', True):
            shift[2] = 0.0
        offsets = np.asarray([getattr(options, axis, 0.0)
                              for axis in ('oOffsetX', 'oOffsetY', 'oOffsetZ')], dtype=np.float64)
        source_origin = offsets + shift - source_fov / 2.0
        grid = (target_shape, tuple(target_origin), tuple(target_spacing))
        prior = getattr(options, '_type6PreparedAttenuation', None)
        if prior is not None and np.shares_memory(attenuation, prior[0]):
            if prior[1] != grid:
                raise ValueError('Previously prepared attenuation belongs to a different union grid.')
            options.vaimennus = np.asfortranarray(attenuation, dtype=np.float32).ravel(order='F')
            return

        if attenuation.ndim >= 3 and tuple(attenuation.shape[:3]) not in (requested_shape, target_shape):
            from scipy.ndimage import zoom
            factors = tuple(size / source for size, source in zip(requested_shape, attenuation.shape[:3]))
            attenuation = zoom(attenuation, factors + (1.0,) * (attenuation.ndim - 3)).astype(
                attenuation.dtype, copy=False
            )
        if attenuation.ndim in (3, 4):
            map_shape = tuple(attenuation.shape[:3])
            n_frames = attenuation.shape[3] if attenuation.ndim == 4 else 1
            if n_frames not in (1, int(options.Nt)):
                raise ValueError(f'Attenuation must contain one frame or Nt={options.Nt} frames.')
            if map_shape == target_shape and target_shape != requested_shape:
                map_origin = target_origin
                map_spacing = target_spacing
            elif map_shape == requested_shape:
                map_origin = source_origin
                map_spacing = source_spacing
            else:
                raise ValueError('Attenuation dimensions do not match the requested FOV or volume union.')
        elif attenuation.ndim == 1:
            candidates = []
            for shape in (requested_shape, target_shape):
                size = int(np.prod(shape))
                if attenuation.size % size == 0 and attenuation.size // size in (1, int(options.Nt)):
                    candidates.append((shape, attenuation.size // size))
            if not candidates:
                raise ValueError('Flattened attenuation size does not match the requested FOV or volume union.')
            if len(candidates) == 2 and requested_shape != target_shape:
                raise ValueError('Flattened attenuation dimensions are ambiguous; supply a 3D or 4D array.')
            map_shape, n_frames = candidates[0]
            if map_shape == target_shape and target_shape != requested_shape:
                map_origin = target_origin
                map_spacing = target_spacing
            else:
                map_origin = source_origin
                map_spacing = source_spacing
        else:
            raise ValueError('Image-domain attenuation must be a flattened, 3D or 4D map.')

        if (map_shape == target_shape and np.array_equal(map_origin, target_origin)
                and np.array_equal(map_spacing, target_spacing)):
            prepared = attenuation.reshape(tuple(map_shape) + (n_frames,), order='F')
        else:
            prepared = _resample_image_grid(
                attenuation, map_shape, map_origin, map_spacing,
                target_shape, target_origin, target_spacing,
            )
        if n_frames == 1:
            prepared = prepared[..., 0]
        if getattr(options, 'offangle', 0) != 0:
            from skimage.transform import rotate
            if prepared.ndim == 4:
                prepared = np.stack(
                    [rotate(prepared[..., tt], float(options.offangle))
                     for tt in range(prepared.shape[3])],
                    axis=3,
                )
            else:
                prepared = rotate(prepared, float(options.offangle))
        if getattr(options, 'flipImageX', False):
            prepared = np.flip(prepared, axis=1)
        if getattr(options, 'flipImageY', False):
            prepared = np.flip(prepared, axis=0)
        if getattr(options, 'flipImageZ', False):
            prepared = np.flip(prepared, axis=2)
        if (getattr(options, 'attIncm', False)
                and not getattr(options, '_attenuationAlreadyInmm', False)):
            prepared = prepared / np.float32(10.0)
        options.vaimennus = np.asfortranarray(prepared, dtype=np.float32).ravel(order='F')
        options._type6PreparedAttenuation = (options.vaimennus, grid)
        if hasattr(options, '_attenuationAlreadyInmm'):
            del options._attenuationAlreadyInmm
        return

    if multi_resolution:
        if not options.SPECT:
            raise ValueError('Image-domain attenuation for multi-resolution is currently supported only for SPECT.')
        coarse_nominal_spacing = np.asarray([float(np.asarray(getattr(options, axis))[1])
                                             for axis in ('dx', 'dy', 'dz')], dtype=np.float64)
        if np.any(~np.isfinite(coarse_nominal_spacing)) or np.any(coarse_nominal_spacing <= 0.0):
            raise ValueError('Coarse multi-resolution voxel spacings must be positive.')
        n_volumes = int(options.nMultiVolumes) + 1
        spacings = np.column_stack([
            np.asarray(getattr(options, axis), dtype=np.float64).reshape(-1)[:n_volumes]
            for axis in ('dx', 'dy', 'dz')
        ])
        if spacings.shape[0] != n_volumes:
            raise ValueError('Multi-resolution attenuation requires geometry for every active volume.')
        fine_shape = tuple(int(np.asarray(getattr(options, axis)).reshape(-1)[0])
                           for axis in ('NxFull', 'NyFull', 'NzFull'))
        input_fine_shape = fine_shape
        if any(size <= 0 for size in input_fine_shape):
            raise ValueError('The full-FOV fine attenuation grid must have positive dimensions.')
        # Keep the pre-split grid's physical center, support and spacing,
        # which can differ slightly from the central slab after EFOV sizes
        # are rounded to integer voxel counts.
        if hasattr(options, 'imageAttenuationFineSpacing'):
            fine_spacing = np.asarray(options.imageAttenuationFineSpacing, dtype=np.float64).reshape(-1)
        elif hasattr(options, 'imageAttenuationFineFOV'):
            fine_fov = np.asarray(options.imageAttenuationFineFOV, dtype=np.float64).reshape(-1)
            fine_spacing = fine_fov / np.asarray(input_fine_shape, dtype=np.float64)
        else:
            fine_fov = np.asarray([
                float(np.asarray(getattr(options, axis)).reshape(-1)[0])
                for axis in ('FOVa_x', 'FOVa_y', 'axial_fov')
            ], dtype=np.float64)
            fine_spacing = fine_fov / np.asarray(input_fine_shape, dtype=np.float64)
        if np.any(~np.isfinite(fine_spacing)) or np.any(fine_spacing <= 0.0):
            raise ValueError('Fine multi-resolution voxel spacings must be positive.')
        fine_center = np.asarray([
            float(np.asarray(getattr(options, axis)).reshape(-1)[0])
            for axis in ('oOffsetX', 'oOffsetY', 'oOffsetZ')
        ], dtype=np.float64)
        if bool(getattr(options, 'useEFOV', False)):
            shift = np.asarray(getattr(options, 'eFOVShift', (0.0, 0.0, 0.0)),
                               dtype=np.float64).reshape(-1)
            if shift.size != 3 or np.any(~np.isfinite(shift)):
                raise ValueError('The full-FOV attenuation EFOV shift must contain three finite values.')
            fine_center += shift
        if np.any(~np.isfinite(fine_center)):
            raise ValueError('The full-FOV attenuation center must contain three finite values.')
        # At scale 1, float32 geometry calculations can make nominally
        # identical slab spacings differ by a few ulps. Treat these as one
        # grid so the coarse attenuation map does not acquire an extra voxel
        # and a half-voxel shift from ceil-based sizing.
        same_resolution = bool(np.allclose(
            spacings, fine_spacing[None, :], rtol=1.0e-5, atol=1.0e-5
        ))
        volume_dims = np.column_stack([
            np.asarray(getattr(options, axis), dtype=np.float64).reshape(-1)[:n_volumes]
            for axis in ('Nx', 'Ny', 'Nz')
        ])
        volume_origins = np.column_stack([
            np.asarray(getattr(options, axis), dtype=np.float64).reshape(-1)[:n_volumes]
            for axis in ('bx', 'by', 'bz')
        ])
        if volume_dims.shape != (n_volumes, 3) or volume_origins.shape != (n_volumes, 3):
            raise ValueError('Multi-resolution attenuation requires dimensions and origins for every active volume.')
        tile_minimum = np.min(volume_origins, axis=0)
        tile_maximum = np.max(volume_origins + volume_dims * spacings, axis=0)
        tile_extent = 2.0 * np.maximum(np.abs(tile_minimum - fine_center),
                                     np.abs(tile_maximum - fine_center))
        # The projector receives float32 origins and voxel sizes. Their
        # multiply/add rounding can make an extent that is exactly an integer
        # number of fine voxels appear a few ulps larger here; a raw ceil
        # would then pad by two whole voxels to preserve a centered grid.
        # Ignore only that representational error, while retaining padding
        # for any physically meaningful extension beyond the supplied map.
        coordinate_magnitude = np.maximum(np.abs(tile_minimum), np.abs(tile_maximum))
        coordinate_roundoff = 2.0 * np.spacing(coordinate_magnitude.astype(np.float32)).astype(np.float64)
        required_shape = np.ceil(tile_extent / fine_spacing - coordinate_roundoff / fine_spacing).astype(np.int64)
        fine_dims = np.maximum(np.asarray(input_fine_shape, dtype=np.int64), required_shape)
        fine_dims += (fine_dims - np.asarray(input_fine_shape, dtype=np.int64)) % 2
        fine_shape = tuple(int(value) for value in fine_dims)
        fine_extent = fine_dims.astype(np.float64) * fine_spacing
        fine_origin = fine_center - 0.5 * fine_extent
        if same_resolution:
            coarse_shape = fine_shape
            coarse_spacing = fine_spacing
            coarse_origin = fine_origin
        else:
            coarse_shape = tuple(max(1, int(np.ceil(fine_extent[axis] / coarse_nominal_spacing[axis] - 1.0e-10)))
                                 for axis in range(3))
            coarse_spacing = coarse_nominal_spacing
            coarse_origin = fine_center - 0.5 * np.asarray(coarse_shape, dtype=np.float64) * coarse_spacing
        grid_dims = np.asarray((fine_shape, coarse_shape), dtype=np.uint32)
        grid_spacing = np.asarray((fine_spacing, coarse_spacing), dtype=np.float32)
        grid_origin = np.asarray((fine_origin, coarse_origin), dtype=np.float32)
    else:
        fine_shape = tuple(int(np.asarray(getattr(options, axis)).reshape(-1)[0])
                           for axis in ('Nx', 'Ny', 'Nz'))
        input_fine_shape = fine_shape
        coarse_shape = None
        grid_dims = np.asarray((fine_shape,), dtype=np.uint32)
        grid_spacing = np.asarray([[float(np.asarray(getattr(options, axis)).reshape(-1)[0])
                                    for axis in ('dx', 'dy', 'dz')]], dtype=np.float32)
        grid_origin = np.asarray([[float(np.asarray(getattr(options, axis)).reshape(-1)[0])
                                   for axis in ('bx', 'by', 'bz')]], dtype=np.float32)

    if attenuation.ndim == 1:
        attenuation = _reshape_spect_attenuation(attenuation, input_fine_shape, options.Nt)
    if attenuation.ndim == 3:
        frames = attenuation[..., np.newaxis]
        dynamic = False
    elif attenuation.ndim == 4:
        frames = attenuation
        frame_count = int(frames.shape[3])
        if frame_count == 1:
            dynamic = False
        elif frame_count == int(options.Nt):
            dynamic = True
        else:
            raise ValueError(f'A 4D attenuation map must contain one static frame or Nt={options.Nt} frames; got {frame_count}.')
    else:
        raise ValueError('Image-domain attenuation must be a 3D map or a 4D (x, y, z, time) map.')

    # Resample spatially while preserving voxel-center alignment. The affine
    # transform maps output voxel centers onto the input grid; time is handled
    # separately so the final axis is never resampled or flipped.
    if tuple(frames.shape[:3]) != input_fine_shape:
        from scipy.ndimage import affine_transform
        factors = np.asarray(frames.shape[:3], dtype=np.float64) / np.asarray(input_fine_shape, dtype=np.float64)
        matrix = np.diag(factors)
        offset = (factors - 1.0) * 0.5
        frames = np.stack([
            affine_transform(frames[..., tt], matrix, offset=offset, output_shape=input_fine_shape,
                             order=1, mode='nearest', prefilter=False)
            for tt in range(frames.shape[3])
        ], axis=3)

    if multi_resolution:
        # addProjector normally applies these SPECT attenuation transforms to
        # the supplied 3D map. Defer them here so custom operators can prepare
        # the same full-FOV map as built-in reconstruction, including each
        # frame of a time-dependent 4D map.
        if getattr(options, 'offangle', 0) != 0:
            from skimage.transform import rotate
            frames = np.stack([
                rotate(frames[..., tt], float(options.offangle))
                for tt in range(frames.shape[3])
            ], axis=3)
        if getattr(options, 'flipImageX', False):
            frames = np.flip(frames, axis=1)
        if getattr(options, 'flipImageY', False):
            frames = np.flip(frames, axis=0)
        if getattr(options, 'flipImageZ', False):
            frames = np.flip(frames, axis=2)

    if not multi_resolution and options.rotateAttImage != 0:
        frames = np.stack([np.rot90(frames[..., tt], int(options.rotateAttImage))
                           for tt in range(frames.shape[3])], axis=3)
        if tuple(frames.shape[:3]) != input_fine_shape:
            from scipy.ndimage import affine_transform
            factors = np.asarray(frames.shape[:3], dtype=np.float64) / np.asarray(input_fine_shape, dtype=np.float64)
            matrix = np.diag(factors)
            offset = (factors - 1.0) * 0.5
            frames = np.stack([
                affine_transform(frames[..., tt], matrix, offset=offset, output_shape=input_fine_shape,
                                 order=1, mode='nearest', prefilter=False)
                for tt in range(frames.shape[3])
            ], axis=3)
    if not multi_resolution and options.flipAttImageXY:
        frames = np.flip(frames, axis=1)
    if not multi_resolution and options.flipAttImageZ:
        frames = np.flip(frames, axis=2)
    if options.attIncm and not getattr(options, '_attenuationAlreadyInmm', False):
        frames = frames / np.float32(10.0)

    map_frames = []
    for tt in range(frames.shape[3]):
        fine_frame = np.asarray(frames[..., tt], dtype=np.float32)
        if multi_resolution and tuple(fine_frame.shape) != fine_shape:
            pad_before = (np.asarray(fine_shape, dtype=np.int64) - np.asarray(input_fine_shape, dtype=np.int64)) // 2
            pad_after = np.asarray(fine_shape, dtype=np.int64) - np.asarray(input_fine_shape, dtype=np.int64) - pad_before
            fine_frame = np.pad(fine_frame, tuple((int(a), int(b)) for a, b in zip(pad_before, pad_after)),
                                mode='constant', constant_values=0.0)
        fine = np.asfortranarray(fine_frame, dtype=np.float32)
        map_frames.append(fine.ravel(order='F'))
        if multi_resolution:
            if same_resolution:
                coarse = fine
            else:
                from scipy.ndimage import affine_transform
                ratio = coarse_spacing / fine_spacing
                offset = (grid_origin[1].astype(np.float64) - grid_origin[0].astype(np.float64)) / fine_spacing + (ratio - 1.0) * 0.5
                coarse = affine_transform(
                    fine, np.diag(ratio), offset=offset,
                    output_shape=coarse_shape, order=1, mode='constant', cval=0.0,
                    prefilter=False,
                )
            map_frames.append(np.asfortranarray(coarse, dtype=np.float32).ravel(order='F'))

    if not dynamic:
        map_frames = map_frames[: (2 if multi_resolution else 1)]
    options.imageAttenuationGridDims = grid_dims
    options.imageAttenuationGridSpacing = grid_spacing
    options.imageAttenuationGridOrigin = grid_origin
    options.imageAttenuationMapSizes = np.prod(grid_dims, axis=1, dtype=np.uint64)
    options.imageAttenuationFrames = int(options.Nt) if dynamic else 1
    options.imageAttenuationIsMultiResolution = multi_resolution
    options.vaimennus = np.concatenate(map_frames).astype(np.float32, copy=False)
    if hasattr(options, '_attenuationAlreadyInmm'):
        del options._attenuationAlreadyInmm

def _load_reference_image(options, value, resize=True, emptyMessage=None,
                           squareCheck=None, squareOrder='C',
                           squareErrorMsg='Reference image has to be square',
                           squareResizeGuardNz1=False, squareUsesItem=True,
                           elseCheckNdim3=True, elseCheckShape0=True,
                           elseResizeGuardNz1=False,
                           finalize=True, castBeforeAsfortran=False, doAsfortran=True):
    """
    Loads a reference/anatomical-weighting image (from a .npy/.npz/.mat path
    if `value` is a string) and, unless `resize` is False, reshapes a flat/
    column input into a cubic (koko_apu, koko_apu, Nz) volume and/or resizes
    a 3D input to match the current reconstruction size (options.Nx/Ny/Nz).

    This factors out the "load if str, maybe resize to (Nx,Ny,Nz), ravel F
    float32" pattern shared by TVPrepass, APLSPrepass, NLMPrepass, the RDP
    reference image and the IEM referenceImage loading in prepassPhase.
    Every one of those call sites has slightly different quirks (reshape
    order, whether Nx/Ny/Nz are read with `.item()`, whether the resize is
    guarded by Nz > 1, whether shape[0] is checked, whether there even is a
    flat/column-reshape branch, ...) that were written independently; these
    are preserved exactly via the keyword arguments below rather than
    unified, since some may be latent bugs.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    value : str or NumPy array
        The reference image, or a path to load it from.
    resize : bool, optional
        If False, only the string-loading step is performed (used by RDP,
        which never resizes its reference image). The default is True.
    emptyMessage : str or None, optional
        If not None and `value` is an empty string, raises
        ValueError(emptyMessage). If None (the IEM referenceImage site), an
        empty string is instead passed straight to _load_array_file, which
        raises its own "Unsupported datatype!" ValueError.
    squareCheck : None, 'shape1', or 'ndim1_or_shape1', optional
        Selects how a flat/column input is detected for the square-reshape
        branch (TV: 'shape1', APLS: 'ndim1_or_shape1'). None (the default)
        disables this branch entirely, as for NLM, RDP and IEM.
    finalize : bool, optional
        If True (default), performs the final conversion (optionally
        np.asfortranarray, then ravel('F').astype(float32)). If False, the
        possibly reshaped/resized array is returned as-is; used by
        TVPrepass, which still needs the 3D array for its own min/max
        normalization and the TVtype == 1 assembleS() call before raveling
        it itself.
    castBeforeAsfortran : bool, optional
        If True, casts to float32 before np.asfortranarray (TV, APLS). If
        False (the default), the cast happens only in the final
        ravel().astype() step (NLM, RDP, IEM).
    doAsfortran : bool, optional
        If False, skips the np.asfortranarray step entirely (RDP). The
        default is True.

    Returns
    -------
    NumPy array
        The loaded (and, depending on the parameters, reshaped/resized/
        finalized) reference image.

    """
    if isinstance(value, str):
        if emptyMessage is not None and len(value) == 0:
            raise ValueError(emptyMessage)
        value = _load_array_file(value, mat_key_index='last')
    if resize:
        if squareCheck == 'shape1':
            isFlat = value.shape[1] == 1
        elif squareCheck == 'ndim1_or_shape1':
            isFlat = value.ndim == 1 or value.shape[1] == 1
        else:
            isFlat = False
        if isFlat:
            Nz0 = options.Nz[0].item() if squareUsesItem else options.Nz[0]
            Nx0 = options.Nx[0].item() if squareUsesItem else options.Nx[0]
            Ny0 = options.Ny[0].item() if squareUsesItem else options.Ny[0]
            koko_apu = np.sqrt(np.size(value) / Nz0)
            if np.floor(koko_apu) != koko_apu:
                raise ValueError(squareErrorMsg)
            koko_apu = int(koko_apu)
            value = value.reshape((koko_apu, koko_apu, Nz0), order=squareOrder)
            if koko_apu != Nx0 or value.shape[2] != Nz0:
                if not squareResizeGuardNz1 or Nz0 > 1:
                    from skimage.transform import resize as resizeImage
                    print('Resizing reference image')
                    value = resizeImage(value, (Nx0, Ny0, Nz0))
        else:
            Nx0 = options.Nx[0].item()
            Ny0 = options.Ny[0].item()
            Nz0 = options.Nz[0].item()
            if elseCheckNdim3:
                mismatch = value.ndim == 3 and (
                    (elseCheckShape0 and value.shape[0] != Nx0) or
                    value.shape[1] != Ny0 or value.shape[2] != Nz0
                )
            else:
                mismatch = value.shape[1] != Ny0 or value.shape[2] != Nz0
            if mismatch and (not elseResizeGuardNz1 or Nz0 > 1):
                from skimage.transform import resize as resizeImage
                print('Resizing reference image')
                value = resizeImage(value, (Nx0, Ny0, Nz0))
    if finalize:
        if castBeforeAsfortran:
            value = value.astype(dtype=np.float32)
        if doAsfortran:
            value = np.asfortranarray(value)
        value = value.ravel('F').astype(dtype=np.float32)
    return value

def _expandScalarRelaxation(value, options):
    """Expands a scalar relaxation value to the decaying relaxation schedule (one value per iteration), as in prepass_phase.m."""
    iterations = np.arange(1, options.Niter + 1, dtype=np.float64)
    if options.stochasticSubsetSelection:
        valueT = np.ravel(value)[0] / (0.4 / options.subsets * iterations + 1.)
    else:
        valueT = np.ravel(value)[0] / ((iterations - 1.) / 20. + 1.)
    if options.CT and not options.SART and not options.ASD_POCS:
        valueT = valueT / 10000.
    return valueT.astype(np.float32)

def _compute_lambda_vals(niter, subsets, stochastic):
    """
    Vectorized form of the per-iteration relaxation parameter loop used for
    BSREM/RAMLA/MBSREM/MRAMLA/ROSEM(_MAP)/PKMA/SPS/SART/ASD_POCS/SAGA.
    """
    i = np.arange(niter, dtype=np.float64)
    if stochastic:
        # Matches MATLAB prepass_phase.m:134-137: the stochastic branch uses the
        # 1-based iteration counter (lambda(i) = 1/(0.4/subsets*i+1) for i =
        # 1..Niter), unlike the non-stochastic branch below which effectively
        # uses (i-1).
        return 1. / (0.4 / subsets * (i + 1.) + 1.)
    else:
        return 1. / (i / 20. + 1.)

def _pkma_relaxation_values(niter, subsets, rho, delta):
    """
    Vectorized form of the (kk, ll) double loop used for PKMA-style momentum
    coefficients (alpha_PKMA, alphaPrecond, thetaCP). The original loops
    walk oo = 0 .. niter*subsets - 1 in row-major (kk outer, ll inner) order,
    computing 1 + rho*oo / (oo + delta) at each oo; this returns that same
    sequence directly as a function of oo.
    """
    oo = np.arange(niter * subsets, dtype=np.float64)
    return 1. + (rho * oo) / (oo + delta)

def linearizeData(options):
    """
    This function linearizes the input measurement data.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    # The measurement is floored at flat * 1e-6 so that zero or negative (corrected) intensities do not give Inf/NaN.
    # New arrays are created (no in-place operations), the input arrays can belong to the caller
    flat = np.asarray(options.flat, dtype=np.float32)
    def _lin(sino):
        sino = np.asarray(sino).astype(np.float32)
        return np.log(flat / np.maximum(sino, flat * np.float32(1e-6)))
    if isinstance(options.SinM, list):
        options.SinM = [_lin(frame) for frame in options.SinM]
    else:
        options.SinM = _lin(options.SinM)

def _sharesCallerMemory(options, array):
    # Lazy import (recomain imports this module)
    from .recomain import _sharesCallerMemory as shares
    return shares(options, array)


def _nonzeroDivisor(divisor):
    """
    The divisor with the zero elements replaced by one, so that dividing by it leaves the values at the zero elements as
    they are.
    """
    divisor = np.asarray(divisor)
    return np.where(divisor != 0, divisor, divisor.dtype.type(1))


def _divideUnlessZero(options, array, divisor):
    """
    array / divisor with the dtype of the in-place division: done in place, or into a new array if `array` is (a view of)
    the caller's array. The elements where the divisor is zero are not divided: they keep their value.
    """
    divisor = np.asarray(divisor)
    if _sharesCallerMemory(options, array):
        array = array.copy(order='K')
    np.divide(array, divisor, out=array, where=divisor != 0)
    return array


def _normalizeScatterData(options, scatter, normalization):
    """
    _divideUnlessZero for the scatter data when the normalization has a different shape than the scatter data: the normalization
    is flattened by addProjector (one value for each LOR of a time frame), but the scatter data can be shaped as a sinogram, with
    TOF bins and with the time frame as the last dimension. The scatter data is divided in the Fortran order, the normalization
    repeats for each time frame/TOF bin (the slowest dimensions), the shape of the scatter data is kept.
    """
    scatter = np.asarray(scatter)
    normalization = np.asarray(normalization)
    if scatter.shape == normalization.shape or normalization.size == 0 or scatter.size % normalization.size != 0:
        return _divideUnlessZero(options, scatter, normalization)
    nLOR = normalization.size
    divisor = np.reshape(normalization, (nLOR, 1), order='F')
    result = np.array(np.reshape(scatter, (nLOR, scatter.size // nLOR), order='F'), copy=True)
    np.divide(result, divisor, out=result, where=divisor != 0)
    return np.reshape(result, scatter.shape, order='F')


def _perLORFactor(sinM, factor, tofBins, divide):
    """
    Returns the measurement data sinM multiplied (or, with divide, divided) by a
    per-LOR factor (e.g. the normalization coefficients). The factor has one value per
    LOR (non-TOF sinogram size) and is applied to every TOF bin, which is the slowest
    axis of the data.
    """
    sinM = sinM.astype(np.float32)
    factor = np.asarray(factor)
    if tofBins > 1 and factor.size * tofBins == sinM.size:
        shape = sinM.shape
        data = sinM.reshape((factor.size, tofBins), order='F')
        factor = factor.reshape((factor.size, 1), order='F')
        data = data / factor if divide else data * factor
        return data.reshape(shape, order='F')
    factor = np.reshape(factor, sinM.shape, order='F')
    return sinM / factor if divide else sinM * factor


# Algorithms that use the exponential (intensity) model exp(-FP) * flat with CT data. All other algorithms are treated as linear
_CT_COUNT_ALGORITHMS = ('OSEM', 'ROSEM', 'OSL_OSEM', 'ROSEM_MAP', 'RAMLA', 'BSREM', 'RBI', 'OSL_RBI', 'DRAMA', 'MBSREM', 'MRAMLA', 'SPS', 'PKMA', 'SAGA')
_CT_ALGORITHMS = ('OSEM', 'MRAMLA', 'RAMLA', 'RBI', 'ROSEM', 'DRAMA', 'COSEM', 'ECOSEM', 'ACOSEM', 'LSQR', 'CGLS', 'FDK', 'FISTA', 'FISTAL1',
                  'OSL_OSEM', 'MBSREM', 'BSREM', 'OSL_RBI', 'OSL_COSEM', 'ROSEM_MAP', 'PKMA', 'SPS', 'SART', 'ASD_POCS', 'SAGA', 'BB',
                  'PDHG', 'PDHGL1', 'PDDY', 'PDHGKL')


def _ctNormalizationSetup(options):
    """
    Checks the CT normalization (options.normalization_correction is True) and selects how it is applied. The CT normalization
    is a multiplicative factor of each measurement, input only as the array options.normalization: one map of the detector or
    one value for each measurement (the map is tiled to all projections here, before the subset permutation in parseInputs).
    Returns the mode
      0: the data is assumed to be normalized already (options.corrections_during_reconstruction and options.precorrect are
         both False, as with the other corrections), the normalization is not used
      1 (host gain): intensity data, a count-based algorithm (OSEM, etc.) and corrections during reconstruction. The
         normalization is a detector gain of the blank scan, ybar = flat * n * exp(-l), and it is used by the native library
         (permuted to the subset order like the measurements)
      2 (precorrection): options.precorrect, FDK or a linear algorithm (LSQR, PDHG, etc.) with intensity data. The measurements
         are divided by the normalization before the linearization, the normalization is not used by the projectors
      3 (kernel): pre-linearized data with a linear algorithm (also a projection operator without an algorithm). The
         normalization is used in the projector kernels, y = n * (A x)
    The randoms/scatter convention of CT is unchanged: the randoms and scatter estimates are in units of the flat value.
    """
    options._tileCTNormalization()
    if options.Nt > 1:
        raise ValueError('CT normalization is supported only with static data (one time frame)')
    if options.largeDim:
        raise ValueError('CT normalization is not supported with largeDim')
    if options.useEFOV:
        raise ValueError('CT normalization is not supported with extended FOV (options.useEFOV)')
    if options.normalize_scatter:
        raise ValueError('CT normalization is not supported with options.normalize_scatter')
    active = [name for name in _CT_ALGORITHMS if getattr(options, name, False)]
    anyCount = any(name in _CT_COUNT_ALGORITHMS for name in active)
    anyLinear = any(name not in _CT_COUNT_ALGORITHMS for name in active)
    countData = not options.usingLinearizedData
    if len(active) > 0:
        if options.implementation != 2 or options.useCPU:
            raise ValueError('CT normalization is supported only with implementation 2 (OpenCL/CUDA/HIP), not with implementation 4 or with options.useCPU')
        if anyCount and anyLinear:
            raise ValueError('CT normalization supports only one algorithm at a time, but both count-based and linear algorithms are selected')
        if anyCount and not countData:
            raise ValueError('CT normalization with count-based algorithms needs intensity data (options.usingLinearizedData = False), '
                             'the linearized data cannot be used')
    if not options.corrections_during_reconstruction and not options.precorrect:
        return 0
    if options.precorrect or getattr(options, 'FDK', False) or (anyLinear and countData):
        normalization = options.normalization
        if not np.all(np.isfinite(normalization)) or np.any(normalization <= 0):
            raise ValueError('CT normalization has non-positive or non-finite values, but the data is divided by the normalization. Set the '
                             'normalization of dead or missing detector pixels to a positive value and exclude the pixels with the '
                             'forward projection mask (options.maskFP)')
        sinM = options.SinM
        sinMSizes = [np.size(frame) for frame in sinM] if isinstance(sinM, list) else [np.size(sinM)]
        if any(sinMSize != normalization.size for sinMSize in sinMSizes):
            raise ValueError('Size mismatch between the CT measurements and the CT normalization')
        return 2
    if anyCount:
        return 1
    return 3


def _subtractDelayed(sinM, delayed, tofBins):
    """
    Returns the measurement data sinM with the randoms estimate (non-TOF sinogram size)
    subtracted. With TOF data the estimate is divided equally between the TOF bins
    (as in MATLAB's applyScatterRandoms.m).
    """
    sinM = sinM.astype(np.float32)
    delayed = delayed.astype(np.float32)
    if tofBins > 1 and delayed.size * tofBins == sinM.size:
        shape = sinM.shape
        data = sinM.reshape((delayed.size, tofBins), order='F') - delayed.reshape((delayed.size, 1), order='F') / np.float32(tofBins)
        return data.reshape(shape, order='F')
    return sinM - delayed


def _scatterTOFSize(options, scatter):
    """
    Classifies the size of the scatter data in a TOF reconstruction (PET sinograms; raw data, list-mode, index-based
    and SPECT data keep their behaviour). Returns 'none' if the TOF size rules do not apply, 'nonTOF' for a non-TOF
    sinogram (Ndist * Nang * NSinos or TotSinos elements, times the number of time frames) and 'TOF' for a
    TOF-resolved sinogram (the same times TOF_bins). Any other size is an error.
    """
    if (options.TOF_bins <= 1 or options.use_raw_data or options.useIndexBasedReconstruction or options.listmode
            or options.SPECT or np.size(scatter) <= 1):
        return 'none'
    frames = (1, int(options.Nt)) if options.Nt > 1 else (1,)
    nonTOFSizes = {int(options.Ndist) * int(options.Nang) * int(nSinos) * frame
                   for nSinos in (options.NSinos, options.TotSinos) for frame in frames}
    nScatter = int(np.size(scatter))
    if nScatter in nonTOFSizes:
        return 'nonTOF'
    if nScatter in {size * int(options.TOF_bins) for size in nonTOFSizes}:
        return 'TOF'
    raise ValueError('The scatter data has {} elements, which does not match the TOF data. With TOF the scatter data has to be a '
                     'non-TOF sinogram of {} elements (Ndist * Nang * NSinos), or a TOF-resolved sinogram with '
                     'precorrection'.format(nScatter, int(options.Ndist) * int(options.Nang) * int(options.NSinos)))


def _randomsTOFSize(options, randoms):
    """
    Classifies the size of the randoms data (options.SinDelayed) in a TOF reconstruction (PET sinograms; raw data, list-mode,
    index-based or SPECT data and data with one element or none are 'none'): 'nonTOF' for a non-TOF sinogram (one value for each
    LOR, it is divided evenly among the TOF bins), 'TOF' for a TOF-resolved sinogram with the size of the TOF measurements (a
    value for each TOF bin, the TOF bin is the slowest index; it is used as it is). Any other size is 'none' (not touched).
    """
    nRandoms = int(np.size(randoms))
    if (options.TOF_bins <= 1 or options.use_raw_data or options.useIndexBasedReconstruction or options.listmode
            or options.SPECT or nRandoms <= 1):
        return 'none'
    frames = (1, int(options.Nt)) if options.Nt > 1 else (1,)
    nonTOFSizes = {int(options.Ndist) * int(options.Nang) * int(nSinos) * frame
                   for nSinos in (options.NSinos, options.TotSinos) for frame in frames}
    if nRandoms in nonTOFSizes:
        return 'nonTOF'
    if nRandoms in {size * int(options.TOF_bins) for size in nonTOFSizes}:
        return 'TOF'
    return 'none'


def _checkRandomsTOF(options):
    """
    Sets options.randomsTOF for the randoms data: it is set if the randoms are TOF-resolved (see _randomsTOFSize) and
    subtracted during the reconstruction (ordinary Poisson), so that the additive term has a value for each TOF bin
    (TOF-resolved scatter data sets it as well, see _scatterPerTOFBin). TOF-resolved randoms are supported with a single time
    frame, without increased sampling, randoms smoothing, randoms variance reduction and largeDim (the smoothing and the variance
    reduction work on a non-TOF sinogram, also with precorrection).
    """
    options.randomsTOF = False
    if not options.randoms_correction or options.SinDelayed is None or _randomsTOFSize(options, options.SinDelayed) != 'TOF':
        return
    if options.variance_reduction or options.randoms_smoothing:
        raise ValueError('Randoms variance reduction and randoms smoothing are not supported with TOF-resolved randoms data; disable '
                         'them or use a non-TOF randoms sinogram')
    if not options.ordinaryPoisson:
        return
    if options.Nt > 1 or isinstance(options.SinDelayed, (list, tuple)) or options.sampling > 1 or options.largeDim:
        raise ValueError('TOF-resolved randoms data with corrections during reconstruction is supported only with static data (one '
                         'time frame), without increased sampling (options.sampling > 1) and largeDim; use precorrection or a '
                         'non-TOF randoms sinogram')
    options.randomsTOF = True
    print('The randoms data is TOF-resolved and is used as it is in each of the ' + str(int(options.TOF_bins)) + ' TOF bins')


def _randomsPerTOFBin(options, randoms):
    """
    Returns the randoms data (float32 copy) as it is added to the additive term of each TOF bin: a non-TOF sinogram is divided
    evenly among the TOF bins, TOF-resolved randoms (see _randomsTOFSize) are used as they are.
    """
    randoms = randoms.astype(np.float32)
    if options.TOF_bins > 1 and _randomsTOFSize(options, randoms) != 'TOF':
        randoms = randoms / np.float32(options.TOF_bins)
    return randoms


def _scatterPerTOFBin(options, scatter):
    """
    Returns the scatter data (float32 copy) as it is added to the additive term of each TOF bin when the scatter is
    subtracted during the reconstruction: a non-TOF scatter sinogram is divided evenly among the TOF bins (a message is
    printed), TOF-resolved scatter data is used as it is (options.randomsTOF is set, see also _checkRandomsTOF; the TOF bin is the slowest index as
    with the TOF measurements; only the NSinos first sinograms of each bin are kept). TOF-resolved scatter data is
    supported with a single time frame and without increased sampling, scatter smoothing, scatter variance reduction and
    largeDim. The scatter data itself is not modified. List-mode and index-based data ('none' below) has one value for each event,
    in the TOF bin of the event, which is used as it is: no division by the TOF bins.
    """
    kind = _scatterTOFSize(options, scatter)
    if kind == 'TOF':
        if (options.Nt > 1 or isinstance(options.ScatterC, list) or options.sampling > 1 or options.scatter_smoothing
                or options.scatter_variance_reduction or options.largeDim):
            raise ValueError('TOF-resolved scatter data with corrections during reconstruction is supported only with static data (one '
                             'time frame), without increased sampling (options.sampling > 1), scatter smoothing, scatter variance '
                             'reduction and largeDim; use precorrection or a non-TOF scatter sinogram')
        nSinograms = int(options.Ndist) * int(options.Nang)
        if np.size(scatter) == nSinograms * int(options.TotSinos) * int(options.TOF_bins):
            # Keep the NSinos first sinograms of each TOF bin
            scatter = np.reshape(scatter, (nSinograms * int(options.TotSinos), int(options.TOF_bins)), order='F')
            scatter = scatter[:nSinograms * int(options.NSinos), :]
        options.randomsTOF = True
        print('The scatter data is TOF-resolved and is used as it is in each of the ' + str(int(options.TOF_bins)) + ' TOF bins (non-TOF randoms are divided evenly among the TOF bins)')
        return np.ravel(scatter, order='F').astype(np.float32)
    scatter = scatter.astype(np.float32)
    if kind == 'nonTOF':
        print('The scatter data has no TOF bins and is divided evenly among the ' + str(int(options.TOF_bins)) + ' TOF bins')
        scatter /= np.float32(options.TOF_bins)
    return scatter


def _scatterVarianceReduction(options, scatter):
    """
    Returns the scatter data with the 3D fan-sum variance reduction of the randoms (Randoms_variance_reduction) applied, as
    MATLAB's loadCorrections.m does when options.scatter_variance_reduction is set. The scatter data (a list holds the time
    frames) has to be a non-TOF PET sinogram of Ndist * Nang * TotSinos elements for each time frame, in the shape that was
    input; the input is not modified.
    """
    from omegatomo.util.Randoms_variance_reduction import Randoms_variance_reduction
    if isinstance(scatter, list):
        return [_scatterVarianceReduction(options, frame) for frame in scatter]
    scatter = np.asarray(scatter)
    if scatter.size == 0:
        return scatter
    nFrame = int(options.Ndist) * int(options.Nang) * int(options.TotSinos)
    nFrames = scatter.size // nFrame if nFrame > 0 else 0
    if (options.CT or options.SPECT or options.listmode or options.useIndexBasedReconstruction or options.use_raw_data
            or nFrames < 1 or scatter.size != nFrame * nFrames or nFrames > max(int(options.Nt), 1)):
        raise ValueError('Scatter variance reduction is supported only for non-TOF PET sinogram scatter data with Ndist * Nang * TotSinos '
                         '(%d) elements for each time frame, but the scatter data has %d elements! Use a scatter sinogram of that size '
                         'or disable options.scatter_variance_reduction.' % (nFrame, scatter.size))
    flat = np.ravel(scatter, order='F').astype(np.float32)
    reduced = np.empty_like(flat)
    for frame in range(nFrames):
        sinogram = flat[frame * nFrame:(frame + 1) * nFrame].reshape((int(options.Ndist), int(options.Nang), int(options.TotSinos)), order='F')
        reduced[frame * nFrame:(frame + 1) * nFrame] = np.ravel(Randoms_variance_reduction(sinogram, options), order='F')
    return reduced.reshape(scatter.shape, order='F')


def _subtractScatter(options, sinM, scatter):
    """
    Returns the measurement data sinM with the scatter estimate subtracted (precorrection). With TOF data the scatter
    estimate is either TOF-resolved (subtracted as it is) or a non-TOF sinogram, which is divided evenly among the TOF
    bins and subtracted from each bin (a message is printed), as in MATLAB's applyScatterRandoms.m.
    """
    kind = _scatterTOFSize(options, scatter)
    sinM = sinM.astype(np.float32)
    scatter = scatter.astype(np.float32)
    if kind == 'none':
        return sinM - scatter
    if kind == 'TOF':
        if scatter.size != sinM.size:
            raise ValueError('Size mismatch between scatter correction data and measurement data')
        return sinM - np.reshape(scatter, sinM.shape, order='F')
    if scatter.size * options.TOF_bins != sinM.size:
        raise ValueError('Size mismatch between scatter correction data and measurement data')
    print('The scatter data has no TOF bins and is divided evenly among the ' + str(int(options.TOF_bins)) + ' TOF bins')
    if sinM.ndim == 5 and sinM.shape[3] == options.TOF_bins:
        # Dynamic data: (Ndist, Nang, NSinos, TOF, Nt), the TOF bins are not the slowest dimension
        scatter = np.reshape(scatter, sinM.shape[:3] + (1, sinM.shape[4]), order='F')
        return sinM - scatter / np.float32(options.TOF_bins)
    return _subtractDelayed(sinM, scatter, options.TOF_bins)


def _correctionOfFrame(correction, frame, ff, nFrames):
    """
    The randoms/scatter data of time frame ff for the measurement data frame (one entry of a dynamic SinM list). The corrections
    of the dynamic data have the time frame as the last dimension (see _expandFrameCorrections in recomain.py): SinDelayed
    (Ndist, Nang, planes, Nt) and ScatterC (Ndist, Nang, planes, TOF bins, Nt). A flat array of all the frames is also
    split. A list holds the frames. Data without the frame dimension is used as it is for every frame. If the frame has as
    many elements as the measurement frame, it is given the shape of the measurement frame.
    """
    if isinstance(correction, (list, tuple)):
        piece = np.asarray(correction[ff if len(correction) > 1 else 0])
    else:
        correction = np.asarray(correction)
        if nFrames > 1 and correction.ndim >= 2 and correction.shape[-1] == nFrames:
            piece = correction[..., ff]
        elif nFrames > 1 and correction.ndim == 1 and correction.size % nFrames == 0:
            piece = np.reshape(correction, (correction.size // nFrames, nFrames), order='F')[:, ff]
        else:
            piece = correction
    if piece.size == frame.size and piece.shape != frame.shape:
        piece = np.reshape(piece, frame.shape, order='F')
    return piece


def _subtractDelayedFrames(sinM, delayed, tofBins):
    """
    _subtractDelayed for the measurement data of any number of time frames: a list of frames (dynamic data) is subtracted
    frame by frame from the corresponding randoms frames, a single array is subtracted as it is.
    """
    if isinstance(sinM, list):
        return [_subtractDelayed(frame, _correctionOfFrame(delayed, np.asarray(frame), ff, len(sinM)), tofBins)
                for ff, frame in enumerate(sinM)]
    return _subtractDelayed(sinM, _correctionOfFrame(delayed, np.asarray(sinM), 0, 1), tofBins)


def _subtractScatterFrames(options, sinM, scatter):
    """
    _subtractScatter for the measurement data of any number of time frames: a list of frames (dynamic data) is subtracted
    frame by frame from the corresponding scatter frames, a single array is subtracted as it is.
    """
    if isinstance(sinM, list):
        return [_subtractScatter(options, np.asarray(frame), _correctionOfFrame(scatter, np.asarray(frame), ff, len(sinM)))
                for ff, frame in enumerate(sinM)]
    return _subtractScatter(options, sinM, _correctionOfFrame(scatter, np.asarray(sinM), 0, 1))


def _normalizationDims(options):
    """
    Returns the sinogram dimensions (Ndist, Nang, NSinos, TotSinos) that the normalization data are given in. Index-based
    data has these collapsed (see addProjector()), so the values saved before the collapse are used for it.
    """
    dims = getattr(options, '_sinoDims', None)
    if options.useIndexBasedReconstruction and dims is not None:
        return dims
    return (options.Ndist, options.Nang, options.NSinos, options.TotSinos)


def _hasPairTable(options):
    """
    True if a pair normalization table was input (options.normSens without the lookup tables options.sensXY, which the
    conversion of a sinogram normalization stores together with the sinogram), see _checkNormSensTable in proj.py.
    """
    return np.size(getattr(options, 'normSens', np.empty(0))) > 0 and np.size(getattr(options, 'sensXY', np.empty(0))) == 0


def _convertIndexBasedNormalization(options, forSensitivity, isCorrectionFactor=False):
    """
    Converts the normalization of index-based list-mode data into the form used by the reconstruction: one value for each
    event (options.normalization). The normalization can be given either as a sinogram (Ndist * Nang * NSinos elements, or
    Ndist * Nang * TotSinos elements of which the first NSinos planes are used) or as one value for each event. The sinogram
    value of an event is found with the lookup tables of sinogramPairLookup, i.e. the event is placed to the same sinogram
    element as the loaders would place it. Events that are outside the sinogram (radial FOV, ring difference) get the
    value zero.

    A sinogram bin is the sum of all the LORs (detector pair and ring pair) that are placed to it (span > 1, mashing), but
    an index-based event is a single LOR. A sinogram normalization is therefore divided by the number of LORs in its bin
    (or multiplied by it, if it is a correction factor) before it is used. A normalization with one value for each event
    is used as it is, so it has to be given for a single LOR.

    With the sinogram form and forSensitivity set, the sinogram and the lookup tables are also stored in options.normSens,
    options.sensXY, options.sensZ and options.sensBins, which are used to apply the normalization in the sensitivity image
    (all detector pairs, not only the measured events).

    If a pair normalization table was input (options.normSens without options.sensXY, see _checkNormSensTable), the normalization
    must already be given as one value for each event. It is then used as it is and the table is not touched.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data. The normalization has to be already inverted, if it
        was loaded from a file.
    forSensitivity : bool
        If True, the normalization is also used in the sensitivity image if it is computed
        (options.compute_sensitivity_image).
    isCorrectionFactor : bool, optional
        If True, a sinogram normalization is a correction factor that multiplies the data (prefilled normalization in
        the precorrection), so it is multiplied by the number of LORs in the bin instead of dividing by it. The default is
        False (the normalization is a multiplier in the reconstruction).

    Raises
    ------
    ValueError
        If the size of the normalization is incorrect or the sinogram form cannot be used with the current scanner
        settings.

    Returns
    -------
    None.

    """
    from omegatomo.projector.detcoord import sinogramPairLookup
    Ndist, Nang, NSinos, TotSinos = (int(v) for v in _normalizationDims(options))
    nSino = Ndist * Nang * NSinos
    nTot = Ndist * Nang * TotSinos
    if isinstance(options.trIndex, list):
        if len(options.trIndex) > 1:
            raise ValueError('Normalization correction is not supported for dynamic index-based data!')
        trIndex = options.trIndex[0]
        axIndex = options.axIndex[0]
    else:
        trIndex = options.trIndex
        axIndex = options.axIndex
    nEvents = np.size(trIndex) // 2
    normalization = np.asarray(options.normalization).ravel(order='F')
    if _hasPairTable(options):
        # A pair table (options.normSens, see _checkNormSensTable) is used in the sensitivity image, the normalization has to be
        # given for the events and is used as it is: a sinogram is not converted, since that would replace the pair table
        if normalization.size != nEvents:
            raise ValueError('With a pair normalization table (options.normSens) options.normalization has to contain one value for each '
                             'event (%d elements), but it has %d elements! The table is used only in the sensitivity image, a sinogram '
                             'normalization is not converted to the events.' % (nEvents, normalization.size))
        options.normalization = normalization.astype(np.float32)
        return
    if normalization.size == nSino or normalization.size == nTot:
        if options.nLayers > 1:
            raise ValueError('Index-based reconstruction supports a sinogram normalization only with a single layer! Input the normalization '
                             'as one value for each event (%d elements) instead.' % nEvents)
        if options.det_w_pseudo != options.det_per_ring or np.size(options.pseudot) > 0:
            raise ValueError('Index-based reconstruction supports a sinogram normalization only without pseudo detectors and pseudo rings! '
                             'Input the normalization as one value for each event (%d elements) instead.' % nEvents)
        detPerRing = int(options.det_per_ring)
        rings = int(options.rings)
        if (detPerRing // 2) % Nang != 0:
            raise ValueError('The number of sinogram angles (%d) has to divide the number of detectors per ring divided by two (%d) in '
                             'order to use a sinogram normalization!' % (Nang, detPerRing // 2))
        tr = np.asarray(trIndex).reshape(2, -1, order='F').astype(np.int64)
        ax = np.asarray(axIndex).reshape(2, -1, order='F').astype(np.int64)
        if tr.size > 0 and tr.max() >= detPerRing:
            raise ValueError('options.trIndex contains detector indices (maximum %d) that are beyond the number of detectors per ring (%d)!' % (tr.max(), detPerRing))
        if ax.size > 0 and ax.max() >= rings:
            raise ValueError('options.axIndex contains ring indices (maximum %d) that are beyond the number of rings (%d)!' % (ax.max(), rings))
        # A copy: the sinogram is modified in place below and the normalization can be the caller's array
        sinogram = np.array(normalization[:nSino], dtype=np.float32, order='C')
        xyLookup, zLookup = sinogramPairLookup(detPerRing, rings, Ndist, Nang, options.ring_difference, options.span,
                                               options.segment_table, NSinos, options.ndist_side)
        # A sinogram bin is the sum of its LORs (span > 1, mashing) but each event is a single LOR, so the number of
        # LORs in the bin (detector pairs a < b in the radial/angular bin times ordered ring pairs in the plane) is used
        outside = np.uint32(0xFFFFFFFF)
        nz = np.bincount(zLookup[zLookup != outside], minlength=NSinos)
        xyPairs = xyLookup.reshape((detPerRing, detPerRing), order='F')[np.triu_indices(detPerRing, 1)]
        nt = np.bincount((xyPairs[xyPairs != outside] & np.uint32(0x7FFFFFFF)).astype(np.int64), minlength=Ndist * Nang)
        del xyPairs
        sinogram = sinogram.reshape((NSinos, Ndist * Nang))
        for k in range(NSinos):
            count = (nt * nz[k]).astype(np.float32)
            reachable = count > 0
            if isCorrectionFactor:
                sinogram[k, reachable] *= count[reachable]
            else:
                sinogram[k, reachable] /= count[reachable]
        sinogram = sinogram.ravel()
        xy = xyLookup[tr[0] + tr[1] * detPerRing]
        # The rings are exchanged for the events whose detectors are swapped in the sinogram
        flip = (xy & np.uint32(0x80000000)) != 0
        ring1 = np.where(flip, ax[1], ax[0])
        ring2 = np.where(flip, ax[0], ax[1])
        plane = zLookup[ring1 + ring2 * rings]
        inside = (xy != np.uint32(0xFFFFFFFF)) & (plane != np.uint32(0xFFFFFFFF))
        index = (xy & np.uint32(0x7FFFFFFF)).astype(np.int64) + plane.astype(np.int64) * (Ndist * Nang)
        eventNormalization = np.zeros(nEvents, dtype=np.float32)
        eventNormalization[inside] = sinogram[index[inside]]
        options.normalization = eventNormalization
        if options.compute_sensitivity_image and forSensitivity:
            options.normSens = sinogram
            options.sensXY = xyLookup
            options.sensZ = zLookup
            options.sizeNormSens = sinogram.size
            options.sensBins = Ndist * Nang
    elif normalization.size == nEvents:
        # The normalization has been converted by an earlier call with the same options (the sinogram is stored in
        # options.normSens), it is used as it is
        if options.compute_sensitivity_image and forSensitivity and np.size(getattr(options, 'normSens', np.empty(0))) == 0:
            raise ValueError('The sensitivity image of index-based data needs the normalization as a sinogram (%d elements%s) in order to '
                             'apply it to all detector pairs, but one value for each event (%d elements) was input!'
                             % (nSino, '' if nTot == nSino else ', or %d elements of which the first %d are used' % (nTot, nSino), nEvents))
        options.normalization = normalization.astype(np.float32)
    else:
        raise ValueError('The size of the normalization (%d elements) does not match index-based data! It has to be either a sinogram '
                         '(Ndist * Nang * NSinos = %d elements%s) or one value for each event (%d elements).'
                         % (normalization.size, nSino, '' if nTot == nSino else ', or Ndist * Nang * TotSinos = %d elements of which the first %d are used' % (nTot, nSino), nEvents))


def loadCorrections(options):
    """
    This function loads all the corrections related data. It can also perform
    some precorrection steps such as sinogram interpolation or arc correction.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If files are not found.

    Returns
    -------
    None.

    """
    import os
    if options.SPECT and options.scatter_correction and isinstance(options.ScatterC, (list, tuple)):
        # Veriton and SIMIND loaders supply one DEW or two TEW windows.
        # Convert them to the additive scatter estimate before the generic
        # correction code, which consumes an ndarray rather than windows.
        windows = options.ScatterC
        if len(windows) == 1:
            options.ScatterC = np.asfortranarray(windows[0], dtype=np.float32)
        elif len(windows) == 2:
            main_width = float(np.diff(np.asarray(options.eWin).reshape(-1))[0])
            lower_width = float(np.diff(np.asarray(options.eWinL).reshape(-1))[0])
            upper_width = float(np.diff(np.asarray(options.eWinU).reshape(-1))[0])
            if min(main_width, lower_width, upper_width) <= 0:
                raise ValueError('SPECT energy windows must have positive widths.')
            lower, upper = (np.asarray(w, dtype=np.float32) for w in windows)
            if lower.shape != upper.shape:
                raise ValueError('SPECT scatter windows must have matching shapes.')
            options.ScatterC = np.asfortranarray(
                0.5 * (main_width / lower_width * lower + main_width / upper_width * upper),
                dtype=np.float32)
        else:
            raise ValueError('SPECT scatter correction requires one DEW or two TEW windows.')

    from omegatomo.util.matlabRound import matlabRound
    if options.listmode and options.normalization_correction and options.Nt > 1:
        # Mirrors MATLAB's loadCorrections.m (~line 50): normalization for PET list-mode
        # data is a per-detector-pair (or per-crystal-efficiency) table, not a value that
        # can be stored/subset-selected per LOR-event the way corrVector/vaimennus are, so
        # dynamic (Nt > 1) list-mode data -- where options.index is a genuine per-frame
        # list of different-length index arrays (see indices.py's subsetType==1 list-mode
        # branch) -- cannot be handled by the normalization_correction branch below, which
        # (like MATLAB) assumes a uniform options.Ndist*options.Nang*options.TotSinos block
        # per frame. Python previously had no equivalent guard and would silently mis-slice
        # or crash instead of disabling the (unsupported) correction as MATLAB does.
        print('Warning: Normalization correction is not (yet) supported for dynamic list-mode data! Disabling it.')
        options.normalization_correction = False
    if options.reconstruct_trues or options.reconstruct_scatter:
        # Mirrors MATLAB's loadCorrections.m: when trues or scatter data is reconstructed,
        # no randoms/scatter data is loaded or applied (SinDelayed is not read from the file)
        options.randoms_correction = False
        options.scatter_correction = False
    if (options.scatter_correction and not options.CT and not options.SPECT and not (options.listmode and options.subtract_scatter)
            and _scatterIsEmpty(options.ScatterC)):
        # Mirrors MATLAB's loadCorrections.m: the scatter data is loaded from a file if it has not been input. The scatter data of
        # list-mode and index-based data is always input (validated in OMEGAErrorCheck), SPECT scatter is input as the energy windows
        _loadScatterData(options)
    if options.listmode and not options.CT and not options.SPECT and options.scatter_correction and options.subtract_scatter:
        # List-mode and index-based PET data: options.ScatterC is the additive term of each event (measured counts for the LOR and,
        # with TOF data, the TOF bin of the event; validated in OMEGAErrorCheck), used as it is: no TOF_bins division and no sinogram
        # operations (see _scatterTOFSize). It reaches the reconstruction through SinDelayed below. Randoms are not used with
        # list-mode data (the randoms_correction gate in addProjector), a randoms estimate is added into ScatterC by the user
        if options.SinDelayed.size > 1:
            print('Warning: Randoms (options.SinDelayed) are not used with list-mode and index-based data! Add the randoms into options.ScatterC. Ignoring options.SinDelayed.')
            options.SinDelayed = np.empty(0, dtype=np.float32)
        options.ScatterC = np.ravel(options.ScatterC, order='F').astype(np.float32)
    normalization_shape = np.asarray(options.normalization).shape
    options.normZ = int(normalization_shape[2]) if options.SPECT and len(normalization_shape) == 3 else 1
    normalization_indexed_stack = bool(options.SPECT and int(options.normZ) == int(options.nHeads))

    def expand_detector_stack(values, target_shape, timestep=0):
        """Expand a detector-head stack for corrections applied before projection kernels."""
        compact = np.asarray(values).reshape((int(options.nRowsD), int(options.nColsD), int(options.nHeads)), order='F')
        detector_vector = np.asarray(options.DetectorVector, dtype=np.uint32).reshape(-1)
        projection_counts = np.asarray(
            getattr(options, 'nProjectionsPerFrame', [options.nProjections]), dtype=np.int64
        ).reshape(-1)
        if projection_counts.size == int(options.Nt):
            offsets = np.concatenate(([0], np.cumsum(projection_counts, dtype=np.int64)))
            detector_vector = detector_vector[int(offsets[timestep]) : int(offsets[timestep + 1])]
        frame_stride = int(options.nRowsD) * int(options.nColsD)
        if len(target_shape) == 1:
            if int(target_shape[0]) % frame_stride != 0:
                raise ValueError('The detector-indexed normalization cannot be expanded to the correction data shape.')
            n_projections = int(target_shape[0]) // frame_stride
        else:
            n_projections = int(target_shape[2])
        if detector_vector.size < n_projections:
            raise ValueError('DetectorVector is shorter than the projection data used for normalization correction.')
        expanded = compact[:, :, detector_vector[:n_projections]]
        if len(target_shape) == 1:
            return expanded.ravel(order='F')
        while expanded.ndim < len(target_shape):
            expanded = np.expand_dims(expanded, axis=-1)
        return expanded

    if options.attenuation_correction == 1:
        attenuationInmm = False  # True if the attenuation map was generated here (CT DICOM) and is already in 1/mm
        if options.vaimennus.size == 0:
            if options.SPECT and len(options.attenuation_datafile) == 0:
                # SPECT attenuation image from a CT DICOM series (options.fpathCT, options.keV, options.refSPECT)
                from ..fileio.spectCTAttenuation import loadSPECTCTAttenuation
                options.vaimennus = loadSPECTCTAttenuation(options)
                # The CT-derived attenuation map (HU_to_mu) is already in 1/mm
                attenuationInmm = True
            elif len(options.attenuation_datafile) > 0 and os.path.splitext(options.attenuation_datafile)[1].lower() == '.mhd':
                try:
                    from SimpleITK import ReadImage as loadMetaImage
                    from SimpleITK import GetArrayFromImage
                    metaImage = loadMetaImage(options.attenuation_datafile)
                    options.vaimennus = _simpleitk_attenuation_array(metaImage, GetArrayFromImage)
                    apu = np.array(list(metaImage.GetSpacing()))
                    if options.CT_attenuation:
                        if matlabRound(apu[0].item()*100.)/100. > matlabRound(options.FOVa_x[0].item() / (options.Nx[0].item())*100.)/100. or matlabRound(apu[0].item()*100)/100 < matlabRound(options.FOVa_x[0].item() / (options.Nx[0].item())*100.)/100.:
                            options.vaimennus = options.vaimennus * (apu[0].item() / (options.FOVa_x[0].item() / (options.Nx[0].item())))
                except ModuleNotFoundError:
                    print('SimpleITK package not found! MetaImages cannot be loaded. You can install SimpleITK package with "pip install SimpleITK".')
            elif len(options.attenuation_datafile) > 0 and os.path.splitext(options.attenuation_datafile)[1].lower() == '.mat':
                apu = _load_array_file(options.attenuation_datafile, mat_key_index='auto')
                if apu is not None:
                    options.vaimennus = apu.astype(np.float32)
            elif len(options.attenuation_datafile) > 0 and os.path.splitext(options.attenuation_datafile)[1].lower() in ('.npy', '.npz'):
                options.vaimennus = _load_array_file(options.attenuation_datafile)
            else:
                nimi = _askOpenFile('Select attenuation datafile', (('MHD, NPY, NPZ and MAT files','*.mhd *.mat *.npy *.npz'),('All','*.*')), 'options.attenuation_datafile')
                nimiExt = os.path.splitext(nimi)[1].lower()
                if nimiExt == '.mhd':
                    try:
                        from SimpleITK import ReadImage as loadMetaImage
                        from SimpleITK import GetArrayFromImage
                        metaImage = loadMetaImage(nimi)
                        options.vaimennus = _simpleitk_attenuation_array(metaImage, GetArrayFromImage)
                        apu = np.array(list(metaImage.GetSpacing()))
                        if options.CT_attenuation:
                            if matlabRound(apu[0].item()*100.)/100. > matlabRound(options.FOVa_x[0].item() / (options.Nx[0].item())*100.)/100. or matlabRound(apu[0].item()*100)/100 < matlabRound(options.FOVa_x[0].item() / (options.Nx[0].item())*100.)/100.:
                                options.vaimennus = options.vaimennus * (apu[0].item() / (options.FOVa_x[0].item() / (options.Nx[0].item())))
                    except ModuleNotFoundError:
                        print('SimpleITK package not found! MetaImages cannot be loaded. You can install SimpleITK package with "pip install SimpleITK".')
                elif nimiExt == '.mat':
                    apu = _load_array_file(nimi, mat_key_index='auto')
                    if apu is not None:
                        options.vaimennus = apu.astype(np.float32)
                elif nimiExt in ('.npy', '.npz'):
                    options.vaimennus = _load_array_file(nimi)
                else:
                    raise ValueError('Unsupported datatype!')
        defer_multires_attenuation = bool(options.SPECT and options.CT_attenuation and
                                         getattr(options, 'useMultiResolutionVolumes', False) and
                                         int(getattr(options, 'nMultiVolumes', 0)) > 0)
        if options.CT_attenuation and not defer_multires_attenuation:
            spatial_shape = tuple(int(v[0]) for v in (options.Nx, options.Ny, options.Nz))
            if options.SPECT:
                options.vaimennus = _reshape_spect_attenuation(options.vaimennus, spatial_shape, options.Nt)
            if options.vaimennus.ndim == 1:
                size_mismatch = options.vaimennus.shape[0] != options.N[0]
            else:
                size_mismatch = options.vaimennus.shape[:3] != spatial_shape
            if size_mismatch:
                if options.vaimennus.shape[0] != options.N[0]:
                    print('Error: Attenuation data is of different size than the reconstructed image. Attempting resize!')
                    if options.vaimennus.ndim == 1:
                        raise ValueError('The attenuation image should be a 3D volume in order for the resize to work properly!')
                    from scipy.ndimage import zoom
                    factors = tuple(target / source for target, source in zip(spatial_shape, options.vaimennus.shape[:3]))
                    options.vaimennus = zoom(options.vaimennus, factors + (1,) * (options.vaimennus.ndim - 3))
                    if options.vaimennus.shape[:3] != spatial_shape and options.vaimennus.size != options.N[0]:
                        raise ValueError('Error: Attenuation data is of different size than the reconstructed image. Automatic resize failed.')
            transform_shape = spatial_shape + options.vaimennus.shape[3:]
            if options.rotateAttImage != 0:
                atn = np.reshape(options.vaimennus, transform_shape, order='F')
                atn = np.rot90(atn,options.rotateAttImage)
                options.vaimennus = atn
            if options.flipAttImageXY:
                atn = np.reshape(options.vaimennus, transform_shape, order='F')
                atn = np.fliplr(atn)
                options.vaimennus = atn
            if options.flipAttImageZ:
                atn = np.reshape(options.vaimennus, transform_shape, order='F')
                atn = np.flip(atn,2)
                options.vaimennus = atn
        # attIncm (1/cm to 1/mm) applies only to attenuation images. A measurement-domain (sinogram) attenuation
        # correction is unitless and is never scaled. SPECT attenuation is always an image. Data of the size of the reconstructed
        # image is an image as well even if CT_attenuation is False (same test as in parseInputData.m and parseInputs, which switch
        # CT_attenuation to True for it). The attenuation map generated here from the CT DICOM series is already in 1/mm and is
        # never scaled. Rebind, the array can be the caller's
        if options.attIncm and attenuationInmm:
            print('The attenuation map generated from the CT DICOM series is already in 1/mm. attIncm is ignored for it.')
        if isinstance(options.vaimennus, (list, tuple)):
            attenuationFirst = options.vaimennus[0] if len(options.vaimennus) > 0 else np.empty(0)
        else:
            attenuationFirst = options.vaimennus
        attenuationIsImage = (options.CT_attenuation or options.SPECT or
            (np.size(attenuationFirst) == int(np.asarray(options.Nx).ravel()[0]) * int(np.asarray(options.Ny).ravel()[0]) * int(np.asarray(options.Nz).ravel()[0])
             and not (int(options.nRowsD) == int(np.asarray(options.Nx).ravel()[0]) and int(options.nColsD) == int(np.asarray(options.Ny).ravel()[0]))))
        if defer_multires_attenuation:
            # Keep the source grid intact until projector geometry has been
            # split. _prepare_image_domain_attenuation then registers it on
            # the physical multi-resolution grids.
            if attenuationInmm:
                options._attenuationAlreadyInmm = True
        elif options.attIncm and attenuationIsImage and not attenuationInmm:
            options.vaimennus = options.vaimennus / 10.
        options.vaimennus = np.asfortranarray(options.vaimennus)
        if not defer_multires_attenuation:
            options.vaimennus = options.vaimennus.ravel('F').astype(dtype=np.float32)
    # PET normalization precorrection of SinM, applied after the randoms/scatter
    # precorrection below (as in MATLAB, the randoms are subtracted from the measured
    # data before it is normalized)
    deferredNormalization = None
    deferredSPECTNormalization = None
    if options.CT and options.normalization_correction:
        # CT normalization is always the user input array options.normalization (no file lookup or dialog), a multiplicative factor
        # of each measurement. Mode 2: the measurements are divided by it (after the randoms/scatter precorrection below, before the
        # linearization in recomain) and the normalization correction is disabled afterwards, i.e. the normalization is not used by the
        # projectors. Modes 1 and 3 keep it for the native library (permuted to the subset order in parseInputs)
        if _ctNormalizationSetup(options) == 2:
            deferredNormalization = (options.normalization, True)
            options.normalization_correction = False
            options.normalization = np.empty(0, dtype=np.float32)
    if options.normalization_correction:
        normalizationFromFile = False
        # Biograph (Vision) coefficients can be zero (bins without efficiency): these map to zero efficiency
        normalizationZeroSafe = False
        # The sinogram dimensions of the normalization data (index-based data has the dimensions collapsed)
        normNdist, normNang, normNSinos, normTotSinos = _normalizationDims(options)
        if options.normalization.size == 0:
            normalizationFromFile = True
            nimi = ''
            normDataFile = getattr(options, 'normalization_datafile', '')
            hasNormDataFile = normDataFile is not None and len(str(normDataFile)) > 0
            userNormalization = options.use_user_normalization and not options.SPECT
            if hasNormDataFile and not (options.use_user_normalization or options.SPECT):
                raise ValueError('options.normalization_datafile is set, but options.use_user_normalization is False! Set options.use_user_normalization = True to use the file, or empty options.normalization_datafile to use the default normalization file.')
            if hasNormDataFile:
                # The user normalization file is given in options.normalization_datafile, no default file lookup or dialog
                nimi = str(normDataFile)
                if not os.path.isfile(nimi):
                    raise FileNotFoundError('The normalization data file ' + nimi + ' does not exist')
            elif userNormalization:
                # As in MATLAB, a user normalization skips the default normalization file
                nimi = _askOpenFile('Select normalization datafile', (('NRM, N, PTD, NPY, NPZ and MAT files','*.nrm *.n *.ptd *.mat *.npy *.npz'),('All','*.*')), 'options.use_user_normalization = True and options.normalization_datafile')
            else:
                normdir = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', '..', '..', '..', 'mat-files')) + "/" +  options.machine_name + '_normalization_' + str(normNdist) + 'x' + str(normNang) + '_span' + str(options.span) + '.mat'
                if os.path.exists(normdir):
                    try:
                        from pymatreader import read_mat
                        var = read_mat(normdir)
                        options.normalization = np.array(_normalizationFromMat(var),order='F')
                    except ModuleNotFoundError:
                        print('pymatreader package not found! Mat-files cannot be loaded. You can install pymatreader package with "pip install pymatreader".')
                else:
                    normdir = os.path.join(os.path.dirname(options.fpath), options.machine_name + '_normalization_' + str(normNdist) + 'x' + str(normNang) + '_span' + str(options.span) + '.mat')
                    if os.path.exists(normdir):
                        try:
                            from pymatreader import read_mat
                            var = read_mat(normdir)
                            options.normalization = np.array(_normalizationFromMat(var),order='F')
                        except ModuleNotFoundError:
                            print('pymatreader package not found! Mat-files cannot be loaded. You can install pymatreader package with "pip install pymatreader".')
                    else:
                        if options.SPECT:
                            nimi = _askOpenFile('Select normalization datafile', (('NRM, N, PTD, NPY, NPZ and MAT files','*.nrm *.n *.ptd *.mat *.npy *.npz'),('All','*.*')), 'options.normalization_datafile')
                        else:
                            raise FileNotFoundError('Normalization correction selected, but no normalization data found! Input the coefficients in options.normalization, or set options.use_user_normalization = True and give the file in options.normalization_datafile.')
            if len(nimi) > 0:
                nimiExt = os.path.splitext(nimi)[1].lower()
                if nimiExt == '.nrm':
                    options.normalization = np.fromfile(nimi, dtype=np.float32)
                    # The size of index-based data is checked when the normalization is converted below
                    if options.normalization.size != normNdist * normNang * normTotSinos and not options.use_raw_data and not options.useIndexBasedReconstruction:
                        raise ValueError('Size mismatch between the current data and the normalization data file')
                elif nimiExt in ('.n', '.ptd'):
                    # Biograph normalization component file, the coefficients multiply the data
                    from omegatomo.fileio.loadNormalizationBiograph import loadNormalizationBiograph
                    normOptions = options
                    if options.useIndexBasedReconstruction:
                        # The coefficients are sinograms, the loader needs the sinogram dimensions that index-based data has collapsed
                        normOptions = copy.copy(options)
                        normOptions.Ndist, normOptions.Nang, normOptions.NSinos, normOptions.TotSinos = normNdist, normNang, normNSinos, normTotSinos
                    options.normalization = loadNormalizationBiograph(nimi, normOptions)
                    # No TOF dimension, all sinograms (TotSinos); cropped to NSinos below
                    if options.normalization.size != normNdist * normNang * normTotSinos and not options.use_raw_data:
                        raise ValueError('Size mismatch between the current data and the normalization data file')
                    normalizationZeroSafe = True
                elif nimiExt == '.mat':
                    from pymatreader import read_mat
                    var = read_mat(nimi)
                    options.normalization = np.array(_normalizationFromMat(var))
                elif nimiExt in ('.npy', '.npz'):
                    options.normalization = _load_array_file(nimi)
                else:
                    raise ValueError('Unsupported datatype!')
            normalization_shape = np.asarray(options.normalization).shape
            options.normZ = int(normalization_shape[2]) if options.SPECT and len(normalization_shape) == 3 else 1
            normalization_indexed_stack = bool(options.SPECT and int(options.normZ) == int(options.nHeads))
            if normalizationZeroSafe or not options.SPECT:
                # PET coefficients are inverted to efficiencies; zero coefficients (bins without efficiency) stay zero.
                # SPECT coefficients are inverted as they are
                normalizationCoef = options.normalization.ravel('F').astype(dtype=np.float32)
                options.normalization = np.zeros_like(normalizationCoef)
                np.divide(np.float32(1.), normalizationCoef, out=options.normalization, where=normalizationCoef != 0)
                del normalizationCoef
            else:
                options.normalization = 1. / options.normalization.ravel('F').astype(dtype=np.float32)
            if not options.use_raw_data and options.NSinos != options.TotSinos and not normalization_indexed_stack:
                options.normalization = options.normalization[0 : options.Ndist * options.Nang * options.NSinos]
        if options.useIndexBasedReconstruction:
            # One value for each event instead of a sinogram. The file-loaded normalization has been inverted above, as it is
            # used in the reconstruction, so the conversion keeps the convention. The sinogram is also used in the
            # sensitivity image if the normalization stays in the reconstruction.
            # A prefilled normalization in the precorrection multiplies the data (correction factor), the other cases are multipliers
            # in the reconstruction (a file-loaded normalization has been inverted above)
            forSensitivity = options.corrections_during_reconstruction or not options.precorrect
            _convertIndexBasedNormalization(options, forSensitivity, not forSensitivity and not normalizationFromFile)
            if normalizationFromFile:
                # The events outside the sinogram have zero normalization, so the precorrection must not divide by it
                normalizationZeroSafe = True
        if options.listmode and _hasPairTable(options):
            # Pair normalization table of the sensitivity image (user input): one value for each ordered detector/ring pair, flattened
            # to the order of the sensitivity image kernel (column-major, see _checkNormSensTable)
            options.normSens = np.ravel(options.normSens, order='F').astype(np.float32)
            options.sizeNormSens = options.normSens.size
            options.sensBins = 0
            if not options.useIndexBasedReconstruction and options.normalization.size != options._listModeEventCount():
                raise ValueError('With a pair normalization table (options.normSens) options.normalization has to contain one value for each '
                                 'event (%d elements), but it has %d elements! The table is used only in the sensitivity image, a sinogram '
                                 'normalization is not converted to the events.' % (options._listModeEventCount(), options.normalization.size))
        if normalization_indexed_stack and options.normalization.size != int(options.nRowsD) * int(options.nColsD) * int(options.nHeads):
            raise ValueError('Detector-indexed normalization must contain one detector image for each detector head.')
        if not options.corrections_during_reconstruction and options.precorrect:
            # SPECT: the DEW/TEW scatter estimate is subtracted from the (not normalized) counts first, as in MATLAB's
            # loadCorrections.m ((SinM - scatter) ./ normalization), so the normalization is applied after the scatter block below
            spectScatterFirst = bool(options.SPECT and options.scatter_correction and isinstance(options.ScatterC, list)
                                     and options.SinDelayed.size <= 1 and options.subtract_scatter)
            if normalization_indexed_stack:
                if isinstance(options.SinM, list):
                    def _normalizeFrames(normalizationStack=options.normalization):
                        options.SinM = [
                            frame.astype(np.float32) / expand_detector_stack(normalizationStack, frame.shape, timestep)
                            for timestep, frame in enumerate(options.SinM)
                        ]
                    if spectScatterFirst:
                        deferredSPECTNormalization = _normalizeFrames
                    else:
                        _normalizeFrames()
                    normalization_for_data = None
                else:
                    normalization_for_data = expand_detector_stack(options.normalization, options.SinM.shape)
            else:
                normalization_for_data = options.normalization
            if normalization_for_data is not None:
                # File-loaded normalization was inverted on load, so dividing multiplies
                # by the raw coefficients. A prefilled PET normalization is multiplied
                # directly (as in MATLAB); SPECT divides (as in MATLAB).
                normalizationDivide = bool(options.SPECT or normalizationFromFile)
                if normalizationFromFile and not options.SPECT and not normalizationZeroSafe and np.any(normalization_for_data == 0):
                    # The bins without efficiency (zero) give zero: the data is divided by infinity there. The other bins are
                    # divided as without zero coefficients
                    normalization_for_data = np.where(normalization_for_data != 0, normalization_for_data,
                                                      normalization_for_data.dtype.type(np.inf))
                if normalizationZeroSafe and not options.SPECT:
                    # The coefficients of the file are applied directly (multiplied), so that bins
                    # without efficiency (zero coefficient) give zero instead of a division by zero
                    normalizationCoef = np.zeros_like(normalization_for_data)
                    np.divide(np.float32(1.), normalization_for_data, out=normalizationCoef, where=normalization_for_data != 0)
                    normalization_for_data = normalizationCoef
                    normalizationDivide = False
                if options.SPECT:
                    def _normalizeSinM(factor=normalization_for_data, divide=normalizationDivide):
                        options.SinM = _perLORFactor(options.SinM, factor, options.TOF_bins, divide)
                    if spectScatterFirst:
                        deferredSPECTNormalization = _normalizeSinM
                    else:
                        _normalizeSinM()
                else:
                    deferredNormalization = (normalization_for_data, normalizationDivide)
            options.normalization_correction = False
        else:
            options.normalization = options.normalization.ravel('F').astype(dtype=np.float32)
    # Other SPECT corrections: DEW/TEW scatter estimation from one (DEW) or
    # two (TEW) energy windows in options.ScatterC. Mirrors MATLAB's
    # loadCorrections.m "Other SPECT corrections" block. options.ScatterC is
    # here a list of 1 (DEW) or 2 (TEW) windows; each window is either a
    # plain array (static data) or a list of per-timestep arrays (dynamic
    # data), mirroring MATLAB's ScatterC{w}/ScatterC{w}{timestep} cells.
    # This whole branch is gated on options.SinDelayed.size <= 1, i.e. no
    # pre-existing (r_exist false) randoms estimate, so -- like MATLAB's
    # paired "no r_exist" branches (loadCorrections.m lines 389-395/451-457)
    # -- the combined scatter estimate is assigned to SinDelayed as-is here,
    # with no TOF_bins division (that only applies when a real randoms
    # estimate is being divided; see the TOF_bins handling further below).
    if (options.SPECT and options.scatter_correction and isinstance(options.ScatterC, list)
            and options.SinDelayed.size <= 1 and options.subtract_scatter):  # From 10.1371/journal.pone.0269542
        nWindows = len(options.ScatterC)
        if nWindows not in (1, 2):
            raise ValueError('options.ScatterC must contain either one (DEW) or two (TEW) scatter energy windows for SPECT scatter correction!')
        if nWindows == 2:
            kLower = np.diff(np.asarray(options.eWin, dtype=np.float64)) / np.diff(np.asarray(options.eWinL, dtype=np.float64))
            kUpper = np.diff(np.asarray(options.eWin, dtype=np.float64)) / np.diff(np.asarray(options.eWinU, dtype=np.float64))

        def _scatterWindow(w, timestep):
            data = options.ScatterC[w]
            if timestep is not None and isinstance(data, list):
                data = data[timestep]
            return np.squeeze(data)

        def _combinedScatterEstimate(timestep=None):
            if nWindows == 1:  # DEW
                k = 1.
                return k * _scatterWindow(0, timestep)
            else:  # TEW
                return 0.5 * (kLower * _scatterWindow(0, timestep) + kUpper * _scatterWindow(1, timestep))

        useSingle = (options.implementation == 2 or options.implementation == 3
                     or options.implementation == 5 or options.useSingles)
        # The algorithms that do not use the ordinary Poisson model (PDHG, LSQR, etc.) cannot have an additive term in the
        # projector, so the estimate is subtracted from the measurements also with corrections during reconstruction. The
        # normalization stays in the projector then (it is not applied to the measurements, unlike with precorrection)
        subtractScatterNow = (not options.corrections_during_reconstruction) or (not options.ordinaryPoisson)
        if isinstance(options.SinM, list):  # Dynamic data (SinM is a list of size options.Nt)
            if subtractScatterNow:
                options.SinM = [options.SinM[timestep] - _combinedScatterEstimate(timestep) for timestep in range(options.Nt)]
                options.scatter_correction = False
                if options.corrections_during_reconstruction:
                    options._scatterPrecorrected = True
            else:
                options.SinDelayed = np.stack(
                    [np.asfortranarray(_combinedScatterEstimate(timestep)) for timestep in range(options.Nt)], axis=-1)
                if useSingle:
                    options.SinDelayed = options.SinDelayed.astype(np.float32)
                options.scatter_correction = False
                # Matches MATLAB loadCorrections.m's final flag-normalization
                # (~line 1074): during-reconstruction randoms_correction is
                # only enabled when options.ordinaryPoisson is set.
                options.randoms_correction = options.ordinaryPoisson
        else:  # Static data (SinM is not a list)
            scatterEstimate = _combinedScatterEstimate()
            if subtractScatterNow:
                options.SinM = options.SinM - scatterEstimate
                options.scatter_correction = False
                if options.corrections_during_reconstruction:
                    options._scatterPrecorrected = True
            else:
                options.SinDelayed = np.asfortranarray(scatterEstimate)
                if useSingle:
                    options.SinDelayed = options.SinDelayed.astype(np.float32)
                options.scatter_correction = False
                # Matches MATLAB loadCorrections.m's final flag-normalization
                # (~line 1074): during-reconstruction randoms_correction is
                # only enabled when options.ordinaryPoisson is set.
                options.randoms_correction = options.ordinaryPoisson
        # ScatterC has now been fully consumed into SinM/SinDelayed above, so
        # it is reset to an empty array to avoid the generic (plain-array)
        # scatter-correction handling below re-processing it.
        options.ScatterC = np.empty(0, dtype=np.float32)
    if deferredSPECTNormalization is not None:
        deferredSPECTNormalization()
    if (options.scatter_correction and options.normalization_correction and options.normalize_scatter and options.corrections_during_reconstruction
            and not getattr(options, 'scatterNormalized', False)):
        # The elements without normalization (zero) are not divided, the scatter keeps its value there
        if (normalizationFromFile and not options.SPECT and not options.use_raw_data and not options.useIndexBasedReconstruction
                and options.NSinos != options.TotSinos and np.ndim(options.ScatterC) == 1
                and np.size(options.ScatterC) == options.Ndist * options.Nang * options.TotSinos
                and np.size(options.ScatterC) > np.size(options.normalization)):
            # A scatter of all the sinograms (TotSinos) is cut to the NSinos sinograms of the normalization loaded from a file
            options.ScatterC = options.ScatterC[: np.size(options.normalization)]
        if options.useIndexBasedReconstruction and np.size(options.ScatterC) != np.size(options.normalization):
            # The normalization is already one value for each event
            raise ValueError('Index-based reconstruction with normalize_scatter needs the scatter (options.ScatterC) as one value for each '
                             'event (%d elements), but %d elements were input!' % (np.size(options.normalization), np.size(options.ScatterC)))
        if normalization_indexed_stack:
            if isinstance(options.ScatterC, list):
                options.ScatterC = [
                    frame / _nonzeroDivisor(expand_detector_stack(options.normalization, frame.shape, timestep))
                    for timestep, frame in enumerate(options.ScatterC)
                ]
            else:
                options.ScatterC = _divideUnlessZero(options, options.ScatterC, expand_detector_stack(options.normalization, options.ScatterC.shape))
        else:
            options.ScatterC = _normalizeScatterData(options, options.ScatterC, options.normalization)
        # Another call with the returned options must not normalize the scatter again
        options.scatterNormalized = True
    _checkRandomsTOF(options)
    if options.randoms_correction and options.ordinaryPoisson and options.variance_reduction:
        from omegatomo.util.Randoms_variance_reduction import Randoms_variance_reduction
        options.SinDelayed = Randoms_variance_reduction(options.SinDelayed, options)
    if options.randoms_correction and options.ordinaryPoisson and options.randoms_smoothing:
        from omegatomo.util.smoothing import randoms_smoothing
        options.SinDelayed = randoms_smoothing(options.SinDelayed, options)
    if options.scatter_correction and options.ordinaryPoisson and options.scatter_variance_reduction:
        options.ScatterC = _scatterVarianceReduction(options, options.ScatterC)
    if options.scatter_correction and options.ordinaryPoisson and options.scatter_smoothing:
        if options.subtract_scatter and _scatterTOFSize(options, options.ScatterC) == 'TOF':
            # Checked in _scatterPerTOFBin too, but the smoothing below works on a non-TOF sinogram
            raise ValueError('TOF-resolved scatter data with corrections during reconstruction is not supported with scatter smoothing; '
                             'disable it or use a non-TOF scatter sinogram')
        from omegatomo.util.smoothing import randoms_smoothing
        options.ScatterC = randoms_smoothing(options.ScatterC, options)
    if (options.randoms_correction or options.scatter_correction) and not options.ordinaryPoisson:
        # Variance reduction first, then smoothing (as in MATLAB's loadCorrections.m)
        if options.randoms_correction and options.SinDelayed.size > 0 and options.variance_reduction:
            from omegatomo.util.Randoms_variance_reduction import Randoms_variance_reduction
            options.SinDelayed = Randoms_variance_reduction(options.SinDelayed, options)
        if options.randoms_correction and options.SinDelayed.size > 0 and options.randoms_smoothing:
            from omegatomo.util.smoothing import randoms_smoothing
            options.SinDelayed = randoms_smoothing(options.SinDelayed, options)
        if options.scatter_correction and options.ScatterC.size > 0 and options.scatter_variance_reduction:
            options.ScatterC = _scatterVarianceReduction(options, options.ScatterC)
        if options.scatter_correction and options.ScatterC.size > 0 and options.scatter_smoothing:
            from omegatomo.util.smoothing import randoms_smoothing
            options.ScatterC = randoms_smoothing(options.ScatterC, options)
        if options.precorrect:
            subtractedRandoms = False
            subtractedScatter = False
            if options.scatter_correction and options.ScatterC.size > 0 and options.SinDelayed.size > 0 and options.randoms_correction and options.subtract_scatter:
                options.SinM = _subtractScatterFrames(options, _subtractDelayedFrames(options.SinM, options.SinDelayed, options.TOF_bins), options.ScatterC)
                subtractedRandoms = True
                subtractedScatter = True
            elif options.scatter_correction and options.ScatterC.size > 0 and not options.randoms_correction and options.subtract_scatter:
                options.SinM = _subtractScatterFrames(options, options.SinM, options.ScatterC)
                subtractedScatter = True
            elif options.SinDelayed.size > 0 and options.randoms_correction:
                options.SinM = _subtractDelayedFrames(options.SinM, options.SinDelayed, options.TOF_bins)
                subtractedRandoms = True
            if options.corrections_during_reconstruction:
                # The subtracted terms are already in SinM: clear their flags so they are not also added in the forward projection.
                # The markers let imageProperties still report them as applied.
                if subtractedRandoms:
                    options._randomsPrecorrected = True
                    options.randoms_correction = False
                if subtractedScatter:
                    options._scatterPrecorrected = True
                    options.scatter_correction = False
    if deferredNormalization is not None:
        options.SinM = _perLORFactor(options.SinM, deferredNormalization[0], options.TOF_bins, deferredNormalization[1])
    if (not options.randoms_correction and options.scatter_correction and options.ordinaryPoisson
            and options.ScatterC.size > 0 and (isinstance(options.SinDelayed, (list, tuple)) or options.SinDelayed.size > 1)):
        # Randoms data without randoms correction: the randoms are not used, only the scatter (the scatter-only branch below, or
        # corrVector if the scatter is not subtracted). Otherwise a subtracted scatter would be combined with the randoms below while
        # randoms_correction stays False, and neither would be applied. Same as MATLAB's loadCorrections.m
        print('Warning: Randoms data (options.SinDelayed) was input, but options.randoms_correction is False. The randoms are not '
              'used, only the scatter (options.ScatterC). Set options.randoms_correction = True to use the randoms as well.')
        options.SinDelayed = np.empty(0, dtype=np.float32)
    if options.scatter_correction and options.ScatterC.size > 0 and not options.subtract_scatter:
        # options.corrVector is a general multiplicative correction vector (see
        # its per-frame handling in parseInputs below): if the user has already
        # supplied one (signalled by options.additionalCorrection being True,
        # together with a corrVector of more than one element, before this
        # function runs), fold the non-subtracted scatter estimate into it via
        # elementwise multiplication instead of overwriting it. Both vectors are
        # still in full, un-permuted measurement order here -- subset selection
        # for corrVector/ScatterC happens later, in parseInputs -- so no
        # reordering is needed before combining them.
        hasUserCorrVector = (options.additionalCorrection and hasattr(options, 'corrVector')
                             and np.size(options.corrVector) > 1)
        options.additionalCorrection = True
        if hasUserCorrVector:
            corrFlat = np.ravel(options.corrVector, order='F').astype(np.float32)
            scatterFlat = np.ravel(options.ScatterC, order='F').astype(np.float32)
            if corrFlat.size != scatterFlat.size:
                raise ValueError('options.corrVector (size {}) and options.ScatterC (size {}) must have '
                                  'the same number of elements to be merged into a single multiplicative '
                                  'correction vector!'.format(corrFlat.size, scatterFlat.size))
            options.corrVector = corrFlat * scatterFlat
        else:
            options.corrVector = options.ScatterC
        # The non-subtracted scatter estimate has now been folded into corrVector
        # (applied via additionalCorrection, independent of scatter_correction --
        # see libHeader.h/mfunctions.h: inputScalars.scatter = options.additionalCorrection).
        # Clear scatter_correction so parseInputs' subset-selection block below (gated on
        # options.scatter_correction) does not also try to re-select/merge the same,
        # already-consumed options.ScatterC into SinDelayed. Matches this function's own
        # pattern for absorbed scatter in the sibling branch just below (options.SinDelayed
        # = ...; options.scatter_correction = False).
        options.scatter_correction = False
        if options.randoms_correction and options.ordinaryPoisson and options.SinDelayed.size > 1 and options.TOF_bins > 1:
            # The randoms estimate is not combined with the scatter here, so it is
            # divided by TOF_bins on its own, as in the last branch below.
            options.SinDelayed = _randomsPerTOFBin(options, options.SinDelayed)
    elif options.scatter_correction and options.ScatterC.size > 0 and options.SinDelayed.size <= 1 and options.subtract_scatter and options.ordinaryPoisson:
        # No pre-existing randoms estimate (r_exist false in MATLAB terms): the
        # scatter estimate becomes SinDelayed. Matches MATLAB loadCorrections.m's
        # scatter-only branches: with TOF data a non-TOF scatter sinogram is divided
        # evenly among the TOF bins (see _scatterPerTOFBin).
        options.SinDelayed = np.asfortranarray(_scatterPerTOFBin(options, options.ScatterC))
        if options.Nt > 1 and options.SinDelayed.ndim == 5 and options.SinDelayed.shape[3] == 1:
            # One scatter sinogram for each frame, (Ndist, Nang, planes, 1, Nt): the layout of the randoms (Ndist, Nang, planes, Nt)
            options.SinDelayed = np.reshape(options.SinDelayed, options.SinDelayed.shape[:3] + options.SinDelayed.shape[4:], order='F')
        options.scatter_correction = False
        # Matches MATLAB loadCorrections.m's final flag-normalization (~line 1078): during-
        # reconstruction randoms_correction is only enabled when SinDelayed ends up with more
        # than one element (and ordinaryPoisson, already guaranteed true by this branch).
        options.randoms_correction = options.SinDelayed.size > 1
    elif options.scatter_correction and options.ScatterC.size > 0 and options.SinDelayed.size > 1 and options.subtract_scatter and options.ordinaryPoisson:
        # A real (r_exist true) randoms estimate exists and is being combined
        # with scatter. Matches MATLAB loadCorrections.m's `SinDelayed = SinDelayed
        # / TOF_bins + scatterPerTOFBin(ScatterC)` pattern (both the dynamic-cell and
        # static branches): the non-TOF randoms estimate and a non-TOF scatter
        # sinogram are both divided by TOF_bins before adding them.
        if options.TOF_bins > 1 or not np.issubdtype(options.SinDelayed.dtype, np.floating):
            # Integer randoms (e.g. uint16 delayed coincidences) are converted to float32 first, as MATLAB's
            # randomsPerTOFBin(single(SinDelayed)): the in-place addition of the scatter below cannot store the float sum in an
            # integer array. Floating point randoms without TOF are added as they are
            options.SinDelayed = _randomsPerTOFBin(options, options.SinDelayed)
        scatterTerm = np.asfortranarray(_scatterPerTOFBin(options, options.ScatterC))
        if options.Nt > 1 and scatterTerm.size * options.Nt == options.SinDelayed.size:
            # A single scatter sinogram is shared by all the frames
            scatterTerm = np.reshape(scatterTerm, options.SinDelayed.shape[:-1] + (1,), order='F')
        elif scatterTerm.size == options.SinDelayed.size and scatterTerm.shape != options.SinDelayed.shape:
            # One scatter sinogram for each frame, (..., TOF, Nt) with a single TOF bin against the randoms (..., Nt)
            scatterTerm = np.reshape(scatterTerm, options.SinDelayed.shape, order='F')
        if scatterTerm.size > options.SinDelayed.size and options.SinDelayed.size > 0 and scatterTerm.size % options.SinDelayed.size == 0:
            # TOF-resolved scatter: the randoms (already divided among the TOF bins) are repeated for all the TOF bins, the TOF bin
            # is the slowest index as with the TOF measurements. A new array, the caller's array is not modified
            options.SinDelayed = np.tile(np.ravel(options.SinDelayed, order='F'), scatterTerm.size // options.SinDelayed.size) + np.ravel(scatterTerm, order='F')
        elif options.randomsTOF and scatterTerm.size < options.SinDelayed.size and scatterTerm.size > 0 and options.SinDelayed.size % scatterTerm.size == 0:
            # TOF-resolved randoms with a non-TOF scatter sinogram (already divided among the TOF bins): the scatter is repeated for all
            # the TOF bins. A new array, the caller's array is not modified
            options.SinDelayed = np.ravel(options.SinDelayed, order='F') + np.tile(np.ravel(scatterTerm, order='F'), options.SinDelayed.size // scatterTerm.size)
        elif _sharesCallerMemory(options, options.SinDelayed):
            # SinDelayed is the caller's array: out-of-place (same dtype as the in-place add)
            options.SinDelayed = np.add(options.SinDelayed, scatterTerm, out=np.empty_like(options.SinDelayed))
        else:
            options.SinDelayed += scatterTerm
        options.scatter_correction = False
    elif (not options.scatter_correction and options.randoms_correction and options.ordinaryPoisson
            and options.SinDelayed.size > 1 and options.TOF_bins > 1):
        # No scatter correction, but a real randoms estimate exists and TOF data
        # is used. Matches MATLAB loadCorrections.m's `elseif ~scatter_correction
        # && TOF_bins > 1 && r_exist` branches (e.g. lines 397-402/500-505/566-
        # 571/645-650): the randoms estimate is divided by TOF_bins on its own.
        options.SinDelayed = _randomsPerTOFBin(options, options.SinDelayed)
    if options.arc_correction:
        from omegatomo.util.arcCorrection import arc_correction
        x, y, options = arc_correction(options, True)
    if options.sampling > 1:
        if options.corrections_during_reconstruction:
            from omegatomo.util.sampling import interpolateSinog
            if options.normalization_correction and not normalization_indexed_stack:
                options.normalization = interpolateSinog(options.normalization, options.sampling, options.Ndist, options.Nang, options.sampling_interpolation_method)
            if options.randoms_correction:
                options.SinDelayed = interpolateSinog(options.SinDelayed, options.sampling, options.Ndist, options.Nang, options.sampling_interpolation_method)
            if options.additionalCorrection:
                options.corrVector = interpolateSinog(options.corrVector, options.sampling, options.Ndist, options.Nang, options.sampling_interpolation_method)
        from omegatomo.util.sampling import increaseSampling
        x, y, options = increaseSampling(options, None, None, True)
                
        
        
def _frame_measurement_bounds(options, ff):
    """
    Returns frame `ff`'s (1-based) [start, stop) span, and its own
    nProjections, within a flat array that concatenates one block of
    measurement-domain data per [timestep][subset] -- the same layout
    init.py's per-frame device-buffer construction (d_atten/d_corr/d_norm)
    slices via options.nTotMeas[timestep*subsets : (timestep+1)*subsets+1].

    Using these boundaries (rather than assuming a uniform
    options.Ndist*options.Nang*options.TotSinos-sized block per frame) is
    required for dynamic LIST-MODE data, where each frame can have a
    different number of events (see options.listmodeIndices / indices.py's
    subsetType==1 list-mode branch); for sinogram data every frame has the
    same length and this is numerically identical to the uniform split.
    Factored out of the options.corrVector per-frame fix (see below) so the
    options.vaimennus per-frame fix can share it instead of duplicating the
    nTotMeas arithmetic.
    """
    start = int(options.nTotMeas[(ff - 1) * options.subsets])
    stop = int(options.nTotMeas[ff * options.subsets])
    frame_nProjections = (stop - start) // (options.Ndist * options.Nang)
    return start, stop, frame_nProjections


def _attenuationIsImage(options):
    """
    True if options.vaimennus is an attenuation image although the
    measurement-domain attenuation (options.CT_attenuation = False) was
    selected. Port of the fallback in parseInputData.m (the attenuation block
    of the subset division):

        if numel(options.vaimennus) ~= options.Nx(1) * options.Ny(1) * options.Nz(1) || (options.nRowsD == options.Nx(1) && options.nColsD == options.Ny(1))
            (the attenuation data is in the measurement space: divide it into the subsets)
        else
            options.CT_attenuation = true;
        end

    i.e. data that has exactly the size of the reconstructed image is an image,
    unless the measurement data happens to have the same transaxial size as the
    image (then the size cannot tell the two apart and the measurements win).
    """
    if not options.attenuation_correction or options.CT_attenuation or options.CT or options.SPECT:
        return False
    nx = int(np.asarray(options.Nx).ravel()[0])
    ny = int(np.asarray(options.Ny).ravel()[0])
    nz = int(np.asarray(options.Nz).ravel()[0])
    if np.size(options.vaimennus) != nx * ny * nz:
        return False
    return not (int(options.nRowsD) == nx and int(options.nColsD) == ny)


def parseInputs(options, mDataFound = False):
    """
    This function parses the input measurement data such that the elements
    are correctly divided between the subsets. Also does the same for
    corrections if they are applied during reconstruction.
    
    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    mDataFound : bool, optional
        If True, measurement data was found to be present already. The division
        into subsets is thus skipped if no data has been input before this 
        step. The default is False.

    Returns
    -------
    None.

    """
    normalization_indexed_stack = bool(options.SPECT and int(options.normZ) == int(options.nHeads))
    if _attenuationIsImage(options):
        # MATLAB does this inside its subset branch only (parseInputData.m), here it is done for
        # every case, otherwise the image would be treated as measurement-domain data (and a
        # subset division would index it out of bounds). Note that, as in MATLAB, the image has
        # not been resized or rotated/flipped (rotateAttImage, flipAttImageXY/Z) by loadCorrections,
        # since that is done only when CT_attenuation is set before the data is loaded.
        print('The attenuation data has the size of the reconstructed image. Using image-based attenuation correction (CT_attenuation = True).')
        options.CT_attenuation = True
        # The internal mirror used by the library interface (see addProjector())
        options.CTAttenuation = True
    # The sensitivity image of list-mode PET data is computed over all detector pairs, but the measurement-based attenuation has
    # one value for each measurement (event), i.e. it would be indexed past its end. Checked after the switch above
    if (not options.CT and not options.SPECT and (options.listmode or options.useIndexBasedReconstruction)
            and options.compute_sensitivity_image and options.attenuation_correction and not options.CT_attenuation):
        raise ValueError('List-mode reconstruction cannot compute the sensitivity image with measurement-based attenuation (CT_attenuation = False). '
                         'Use an attenuation image (CT_attenuation = True) or disable the computation of the sensitivity image (compute_sensitivity_image = False).')
    single_frame_list = (
        options.Nt <= 1 and isinstance(options.SinM, list)
    )
    if single_frame_list:
        options.SinM = options.SinM[0]
        if isinstance(options.index, list):
            options.index = options.index[0]

    if options.subsets > 1 and options.subsetType > 0:
        if mDataFound and not options.largeDim:
            if options.Nt > 1:
                # The loop below writes the reordered frames back into SinM in place: if SinM
                # is (a view of) the caller's array, reorder a private copy.
                # (A list SinM only has its own list entries replaced.)
                if _sharesCallerMemory(options, options.SinM):
                    options.SinM = options.SinM.copy(order='K')
                for ff in range(1, options.Nt + 1):
                    if not options.use_raw_data:
                        if isinstance(options.SinM, list):
                            temp = options.SinM[ff - 1]
                        else:
                            if options.listmode == 0:
                                if options.TOF:
                                    temp = options.SinM[:,:,:,:,ff - 1]
                                else:
                                    if options.SinM.ndim == 4:
                                        temp = options.SinM[:,:,:,ff - 1]
                                    else:
                                        temp = np.squeeze(options.SinM[:,:,:,:,ff - 1])
                                if options.NSinos != options.TotSinos:
                                    temp = temp[:, :, :options.NSinos, :]
                            else:
                                temp = options.SinM[:,ff - 1]
                    # else:
                    #     temp = np.single(np.full(options.SinM[ff - 1]))
            
                    if options.TOF and options.listmode == 0:
                        if options.subsetType >= 8:
                            temp = temp[:, :, options.index, :]
                        else:
                            koko = (temp.shape[0], temp.shape[1], temp.shape[2], temp.shape[3])
                            temp = np.reshape(temp, (temp.size // options.TOF_bins, options.TOF_bins),order='F')
                            temp = temp[options.index, :]
                            temp = np.reshape(temp, koko, order='F')
                    else:
                        if options.subsetType >= 8:
                            if isinstance(options.index, list):
                                temp = temp[:, :, options.index[ff - 1]]
                            else:
                                temp = temp[:, :, options.index]
                        else:
                            if temp.ndim == 3:
                                koko = (temp.shape[0], temp.shape[1], temp.shape[2])
                            else:
                                koko = temp.shape[0]
                            temp = temp.ravel(order='F')
                            if isinstance(options.index, list):
                                temp = temp[options.index[ff - 1]]
                            else:
                                temp = temp[options.index]
                            temp = np.reshape(temp, koko, order='F')
                    if isinstance(options.SinM, list):
                        options.SinM[ff - 1] = temp
                    else:
                        if options.TOF and options.listmode == 0:
                            options.SinM[:,:,:,:,ff - 1] = temp
                        else:
                            if options.SinM.ndim == 4:
                                options.SinM[:,:,:,ff - 1] = temp
                            else:
                                options.SinM[:,:,:,0,ff - 1] = temp
            else:
                if not options.use_raw_data and options.listmode == 0:
                    if options.NSinos != options.TotSinos:
                        options.SinM = options.SinM[:, :, :options.NSinos, :]
                # else:
                #     options.SinM = np.single(np.full(options.SinM[0]))
            
                if options.subsetType >= 8:
                    options.SinM = np.reshape(options.SinM, (options.nRowsD, options.nColsD, options.nProjections, options.TOF_bins), order='F')
            
                if options.TOF and options.listmode == 0:
                    if options.subsetType >= 8:
                        options.SinM = options.SinM[:, :, options.index, :]
                    else:
                        options.SinM = np.reshape(options.SinM, (options.SinM.size // options.TOF_bins, options.TOF_bins), order='F')
                        options.SinM = options.SinM[options.index, :]
                else:
                    if options.subsetType >= 8:
                        options.SinM = options.SinM[:, :,options.index]
                    elif options.subsetType > 0:
                        options.SinM = options.SinM.ravel(order='F')
                        options.SinM = options.SinM[options.index]
        if options.normalization_correction and options.corrections_during_reconstruction:
            # A static normalization is a single frame (one Ndist*Nang image per projection) that
            # is shared by every timestep (the C++ side reads it with frame-0 offsets only, and
            # MATLAB's parseInputData permutes it once with the single subset index). It must be
            # subset-permuted ONCE and passed on as one frame, exactly as for Nt == 1, instead of
            # being sliced into Nt frame-sized blocks (which leaves every block after the first
            # empty). Only the genuinely frame-concatenated form (Nt blocks) goes through the
            # per-frame loop below. The NSinos-truncated size is also accepted because a
            # file-loaded normalization is already cut to NSinos on load (see above).
            normalization_frame_sizes = {int(options.Ndist) * int(options.Nang) * int(options.TotSinos)}
            if not options.use_raw_data and options.NSinos != options.TotSinos:
                normalization_frame_sizes.add(int(options.Ndist) * int(options.Nang) * int(options.NSinos))
            normalization_is_static = (not normalization_indexed_stack
                                       and int(np.size(options.normalization)) in normalization_frame_sizes)
            if options.Nt > 1 and not normalization_indexed_stack and not normalization_is_static:
                # Mirror the per-frame handling already used for SinM/SinDelayed/ScatterC
                # above: options.normalization is a flat, frame-major-concatenated array (one
                # Ndist*Nang*TotSinos block per frame -- see init.py's [Nt][subsets] device
                # buffer construction, which slices this same flat array via
                # options.nTotMeas[timestep*subsets+subset : ...+1]) that must be truncated to
                # NSinos (if reduced) and subset-selected PER FRAME, not once for the whole
                # array. Without this loop (pre-existing bug, not previously reachable/tested
                # since nothing built genuinely per-frame normalization before), a single
                # frame's worth of (subset-reordered) data would silently replace the entire
                # array, and every other frame's device-buffer slice ends up empty or reads
                # out of bounds (observed as a native OpenCL kernel crash).
                single_frame_len = options.Ndist * options.Nang * options.TotSinos
                out_frames = []
                for ff in range(1, options.Nt + 1):
                    frame = options.normalization[(ff - 1) * single_frame_len: ff * single_frame_len]
                    frame = np.reshape(frame, (options.Ndist, options.Nang, -1), order='F')
                    if not options.use_raw_data and options.NSinos != options.TotSinos:
                        frame = frame[:, :, :options.NSinos]
                    idx = options.index[ff - 1] if isinstance(options.index, list) else options.index
                    if options.subsetType >= 8:
                        frame = frame[:, :, idx]
                    else:
                        frame = frame.ravel(order='F')[idx]
                    out_frames.append(np.asarray(frame).ravel(order='F'))
                options.normalization = np.concatenate(out_frames).astype(dtype=np.float32)
            else:
                if not normalization_indexed_stack and not options.use_raw_data and options.NSinos != options.TotSinos:
                    options.normalization = options.normalization[:options.NSinos * options.Ndist * options.Nang]
                if normalization_indexed_stack:
                    options.normalization = options.normalization.ravel(order='F').astype(dtype=np.float32)
                else:
                    # Static normalization with Nt > 1: the subset index is identical for every
                    # frame, so use frame 0's (options.index is a per-frame list when Nt > 1).
                    normalization_index = options.index[0] if (options.Nt > 1 and isinstance(options.index, list)) else options.index
                    if options.subsetType >= 8:
                        options.normalization = np.reshape(options.normalization, (options.Ndist, options.Nang, -1),order='F')
                        options.normalization = options.normalization[:, :, normalization_index]
                        options.normalization = options.normalization.ravel(order='F').astype(dtype=np.float32)
                    else:
                        options.normalization = options.normalization[normalization_index]
        
        if options.additionalCorrection and hasattr(options, 'corrVector') and options.corrVector.size > 0:
            # As in C++, a corrVector holding only one frame's worth of data is shared by every
            # timestep: subset-permute it ONCE with frame 0's index (as for a static
            # normalization); init.py then slices it with the frame-0 offsets.
            corr_vector_is_static = False
            if options.Nt > 1:
                _start0, _stop0, _ = _frame_measurement_bounds(options, 1)
                corr_vector_is_static = int(np.size(options.corrVector)) == _stop0 - _start0
            if options.Nt > 1 and not corr_vector_is_static:
                # A frame-concatenated corrVector is per-timestep (see init.py's
                # [Nt][subsets] d_corr construction, sliced from this same flat array via
                # options.nTotMeas): mirror the per-frame handling already used for
                # normalization/vaimennus/SinDelayed/ScatterC above instead of subset-selecting
                # the whole Nt-frame-concatenated array with a single frame's worth of indices
                # (pre-existing bug -- see the normalization_correction branch above for the
                # full explanation of the failure mode this avoids). Per-frame boundaries are
                # taken from options.nTotMeas (the same cumulative [Nt][subsets] boundaries
                # init.py uses to slice d_corr) rather than assumed to be a uniform
                # options.corrVector.size // options.Nt split: unlike normalization/vaimennus
                # (always a fixed Ndist*Nang*TotSinos per frame), corrVector's per-frame length
                # can genuinely differ -- e.g. list-mode data with a different number of events
                # in each dynamic frame -- which options.nTotMeas already accounts for. The
                # frame's own nProjections is likewise re-derived from its own (start, stop)
                # span rather than taken from the single global options.nProjections (which
                # -- like TotSinos for normalization/vaimennus -- is only valid as-is when
                # every frame has the same length; for list-mode data with a different event
                # count per frame it is frame 0's count only, see proj.py's addProjector()).
                out_frames = []
                for ff in range(1, options.Nt + 1):
                    start, stop, frame_nProjections = _frame_measurement_bounds(options, ff)
                    frame = options.corrVector[start:stop]
                    idx = options.index[ff - 1] if isinstance(options.index, list) else options.index
                    if options.subsetType >= 8:
                        frame = np.reshape(frame, (options.Ndist, options.Nang, frame_nProjections, -1), order='F')
                        frame = frame[:, :, idx, :]
                    else:
                        frame = np.reshape(frame, (options.Ndist * options.Nang * frame_nProjections, -1), order='F')
                        frame = frame[idx, :]
                    out_frames.append(np.asarray(frame).ravel(order='F'))
                options.corrVector = np.concatenate(out_frames).astype(dtype=np.float32)
            else:
                corr_vector_index = options.index[0] if (options.Nt > 1 and isinstance(options.index, list)) else options.index
                if options.subsetType >= 8:
                    options.corrVector = np.reshape(options.corrVector, (options.Ndist, options.Nang, options.nProjections, -1), order='F')
                    options.corrVector = options.corrVector[:, :, corr_vector_index, :]
                    options.corrVector = options.corrVector.ravel(order='F')
                else:
                    options.corrVector = np.reshape(options.corrVector, (options.Ndist * options.Nang * options.nProjections, -1), order='F')
                    options.corrVector = options.corrVector[corr_vector_index,:]
                    options.corrVector = options.corrVector.ravel(order='F').astype(dtype=np.float32)
        
        if (options.randoms_correction
                and options.corrections_during_reconstruction 
                and not options.reconstruct_trues and not options.reconstruct_scatter) and not options.largeDim:
            
            if options.SinDelayed.size > 1:
                if options.listmode > 0 and options.Nt > 1:
                    # Unlike corrVector/vaimennus (flat, nTotMeas-boundary-delimited per-
                    # event arrays), options.SinDelayed here is still assumed to be a
                    # (Ndist, Nang, TotSinos, Nt) sinogram stack (see the reshape/indexing
                    # below): it has no equivalent per-event layout, so it cannot be
                    # subset-selected for list-mode data, which has no Ndist/Nang axes and,
                    # for dynamic frames, a different event count per frame (see
                    # options.listmodeIndices). Mirrors MATLAB's reconstructions_main.m,
                    # which disables randoms_correction outright for all list-mode data;
                    # Python previously had no equivalent guard here and would raise/
                    # misindex instead of failing gracefully.
                    print('Warning: Randoms correction (SinDelayed) is not supported for dynamic list-mode data! Disabling it.')
                    options.randoms_correction = False
                elif options.randomsTOF:
                    # TOF-resolved randoms/scatter (static data): the data of each TOF bin is reordered as the TOF measurements (the TOF
                    # bin is the slowest index). ravel/astype make a new array, the caller's array is not modified
                    options.SinDelayed = np.ravel(options.SinDelayed, order='F').astype(np.float32)
                    if options.subsetType >= 8:
                        options.SinDelayed = np.reshape(options.SinDelayed, (options.nRowsD, options.nColsD, -1, options.TOF_bins), order='F')
                        options.SinDelayed = options.SinDelayed[:, :, options.index, :]
                    else:
                        options.SinDelayed = np.reshape(options.SinDelayed, (-1, options.TOF_bins), order='F')
                        options.SinDelayed = options.SinDelayed[options.index, :]
                    options.SinDelayed = options.SinDelayed.ravel(order='F')
                elif options.Nt > 1:
                    # The loop below writes in place: copy if SinDelayed is the caller's array
                    if _sharesCallerMemory(options, options.SinDelayed):
                        options.SinDelayed = options.SinDelayed.copy(order='K')
                    for ff in range(1, options.Nt + 1):
                        if not options.use_raw_data:
                            temp = options.SinDelayed[:,:,:,ff - 1]
                            if options.NSinos != options.TotSinos:
                                temp = temp[:, :, :options.NSinos]
                        # else:
                        #     temp = np.single(np.full(options.SinDelayed[ff - 1]))
            
                        if options.subsetType >= 8:
                            temp = np.reshape(temp, (options.Ndist, options.Nang, -1),order='F')
                            temp = temp[:, :, options.index]
                            temp = temp.ravel(order='F')
                        else:
                            temp = temp.ravel(order='F')
                            temp = temp[options.index]
                        options.SinDelayed[:,:,:,ff - 1] = np.reshape(temp, (options.Ndist, options.Nang, -1),order='F')
                    options.SinDelayed = options.SinDelayed.ravel(order='F').astype(dtype=np.float32)
            
                else:
                    # if isinstance(options.SinDelayed, list):
                    #     if options.subsetType >= 8:
                    #         options.SinDelayed[0] = np.reshape(options.SinDelayed[0], (options.Ndist, options.Nang, -1))
                    #         options.SinDelayed[0] = options.SinDelayed[0][:, :, options.index]
                    #         options.SinDelayed[0] = options.SinDelayed[0].ravel()
                    #     else:
                    #         options.SinDelayed[0] = options.SinDelayed[0][options.index]
                    # else:
                    if options.subsetType >= 8:
                        options.SinDelayed = np.reshape(options.SinDelayed, (options.Ndist, options.Nang, -1), order='F')
                        options.SinDelayed = options.SinDelayed[:, :, options.index]
                        options.SinDelayed = options.SinDelayed.ravel(order='F').astype(dtype=np.float32)
                    else:
                        options.SinDelayed = options.SinDelayed.ravel(order='F').astype(dtype=np.float32)
                        options.SinDelayed = options.SinDelayed[options.index]
        
        if (options.scatter_correction and options.corrections_during_reconstruction 
                and not options.reconstruct_trues and not options.reconstruct_scatter):
            if not options.largeDim:
                _scatterC_dynamic_listmode_unsupported = options.listmode > 0 and options.Nt > 1
                if _scatterC_dynamic_listmode_unsupported:
                    # See the analogous options.SinDelayed guard above: options.ScatterC
                    # here is still assumed to be a (Ndist, Nang, TotSinos, bins, Nt)
                    # sinogram stack, which has no per-event equivalent for list-mode's
                    # (possibly per-frame-variable-length) event arrays. Skip straight past
                    # the SinDelayed += ScatterC combination below too, since options.ScatterC
                    # was never subset-selected/reshaped and combining it now would corrupt
                    # options.SinDelayed with the raw, wrongly-shaped array.
                    print('Warning: Scatter correction (ScatterC) is not supported for dynamic list-mode data! Disabling it.')
                    options.scatter_correction = False
                elif options.Nt > 1: #and isinstance(options.ScatterC, list) and len(options.ScatterC) > 1:
                    # The loop below writes in place: copy if ScatterC is the caller's array
                    if _sharesCallerMemory(options, options.ScatterC):
                        options.ScatterC = options.ScatterC.copy(order='K')
                    for ff in range(1, options.Nt + 1):
                        if not options.use_raw_data:
                            temp = options.ScatterC[:,:,:,:,ff - 1]
                            if options.NSinos != options.TotSinos:
                                temp = temp[:, :, :options.NSinos,:]
                        # else:
                        #     temp = np.single(np.full(options.ScatterC[ff - 1]))
            
                        if options.subsetType >= 8:
                            temp = temp[:, :, options.index,:]
                        else:
                            temp = temp.ravel(order='F')
                            temp = temp[options.index]
                            temp = np.reshape(temp, (options.nRowsD, options.nColsD, options.nProjections, -1), order='F')
                        options.ScatterC[:,:,:,:,ff - 1] = temp
                    options.ScatterC = options.ScatterC.ravel(order='F').astype(dtype=np.float32)
            
                else:
                    # if isinstance(options.ScatterC, list):
                    #     if options.subsetType >= 8:
                    #         options.ScatterC[0] = np.reshape(options.ScatterC[0], (options.Ndist, options.Nang, -1))
                    #         options.ScatterC[0] = options.ScatterC[0][:, :, options.index]
                    #         options.ScatterC[0] = options.ScatterC[0].ravel()
                    #     else:
                    #         options.ScatterC = options.ScatterC[0][options.index]
                    # else:
                    if options.subsetType >= 8:
                        options.ScatterC = np.reshape(options.ScatterC, (options.Ndist, options.Nang, options.nProjections, -1), order='F')
                        options.ScatterC = options.ScatterC[:, :, options.index,:]
                        options.ScatterC = options.ScatterC.ravel(order='F').astype(dtype=np.float32)
                    else:
                        options.ScatterC = options.ScatterC.ravel(order='F').astype(dtype=np.float32)
                        options.ScatterC = options.ScatterC[options.index]
                if not _scatterC_dynamic_listmode_unsupported:
                    if options.randoms_correction == 1 and options.SinDelayed.size == options.ScatterC.size:
                        options.SinDelayed = options.SinDelayed + options.ScatterC
                    else:
                        options.SinDelayed = options.ScatterC
            else:
                if options.randoms_correction == 1 and options.SinDelayed.size == options.ScatterC.size:
                    options.SinDelayed = options.SinDelayed + options.ScatterC
                else:
                    options.SinDelayed = options.ScatterC
                
        
        if options.attenuation_correction and not options.CT_attenuation:
            # A static (single-frame) measurement-domain attenuation is shared by every
            # timestep, as in C++ (one d_atten[kk] buffer): it holds exactly frame 0's
            # measurements, is subset-permuted ONCE with frame 0's index (as for
            # normalization) and init.py then slices it with the frame-0 offsets.
            attenuation_is_static = False
            if options.Nt > 1:
                _start0, _stop0, _ = _frame_measurement_bounds(options, 1)
                attenuation_is_static = int(np.size(options.vaimennus)) == _stop0 - _start0
            if options.Nt > 1 and not attenuation_is_static:
                # Frame-concatenated measurement-domain attenuation (Nt blocks, a superset of
                # C++): per-timestep (see init.py's [Nt][subsets] d_atten construction, sliced
                # from this same flat array via options.nTotMeas); mirror the per-frame handling above
                # (normalization_correction, SinM/SinDelayed/ScatterC) instead of subset-
                # selecting the whole Nt-frame-concatenated array with a single frame's worth
                # of indices (pre-existing bug -- see the normalization_correction branch
                # above for the full explanation of the failure mode this avoids). Per-frame
                # boundaries come from options.nTotMeas (via the shared
                # _frame_measurement_bounds() helper, factored out of the corrVector fix
                # below) rather than a uniform options.Ndist*options.Nang*options.TotSinos
                # split: like corrVector, vaimennus's per-frame length can genuinely differ
                # for list-mode data with a different number of events per dynamic frame.
                out_frames = []
                for ff in range(1, options.Nt + 1):
                    start, stop, _ = _frame_measurement_bounds(options, ff)
                    frame = options.vaimennus[start:stop]
                    idx = options.index[ff - 1] if isinstance(options.index, list) else options.index
                    if options.subsetType >= 8:
                        frame = np.reshape(frame, (options.Ndist, options.Nang, -1), order='F')
                        frame = frame[:, :, idx]
                    else:
                        frame = frame[idx]
                    out_frames.append(np.asarray(frame).ravel(order='F'))
                options.vaimennus = np.concatenate(out_frames)
            else:
                attenuation_index = options.index[0] if (options.Nt > 1 and isinstance(options.index, list)) else options.index
                if options.subsetType >= 8:
                    options.vaimennus = np.reshape(options.vaimennus, (options.Ndist, options.Nang, -1), order='F')
                    options.vaimennus = options.vaimennus[:, :, attenuation_index]
                    options.vaimennus = options.vaimennus.ravel(order='F')
                else:
                    options.vaimennus = options.vaimennus.ravel(order='F')
                    options.vaimennus = options.vaimennus[attenuation_index]
        if options.useMaskFP and options.maskFPZ > 1 and options.maskFPZ != options.nHeads and options.subsetType >= 8:
            mask = options.maskFP.reshape((options.nRowsD, options.nColsD, -1), order='F')
            counts = options.nMeasPerFrameSubset.sum(axis=1)
            if options.Nt > 1 and mask.shape[2] == counts.sum():
                frames = np.split(mask, np.cumsum(counts)[:-1], axis=2)
                indices = options.index if isinstance(options.index, list) else [options.index] * options.Nt
                options.maskFP = np.asfortranarray(np.concatenate(
                    [frame[:, :, index] for frame, index in zip(frames, indices)], axis=2))
            else:
                index = options.index[0] if isinstance(options.index, list) else options.index
                options.maskFP = np.asfortranarray(mask[:, :, index])
            
    # The corrections that are not applied during the reconstruction are not sent to the projector for any subset configuration
    # (the precorrected data has already been subtracted, as in MATLAB's loadCorrections.m)
    if (options.normalization_correction and not options.corrections_during_reconstruction and not options.precorrect
            and not options.listmode and not options.useIndexBasedReconstruction):
        # List-mode and index-based data keep the flag: their normalization is used in the sensitivity image (see _convertIndexBasedNormalization)
        print('Warning: Normalization correction is disabled. options.corrections_during_reconstruction is False and options.precorrect is False, i.e. the normalization is neither applied during the reconstruction nor applied to the measurement data. Set options.corrections_during_reconstruction = True to apply it.')
        options.normalization_correction = False
    if options.scatter_correction and not options.corrections_during_reconstruction:
        if not options.precorrect:
            print('Warning: Scatter correction is disabled. options.corrections_during_reconstruction is False and options.precorrect is False, i.e. the scatter is neither applied during the reconstruction nor subtracted from the measurement data. Set options.corrections_during_reconstruction = True to apply it.')
        else:
            options._scatterPrecorrected = True
        options.scatter_correction = False
    if options.randoms_correction and not options.corrections_during_reconstruction:
        if not options.precorrect:
            print('Warning: Randoms correction is disabled. options.corrections_during_reconstruction is False and options.precorrect is False, i.e. the randoms are neither applied during the reconstruction nor subtracted from the measurement data. Set options.corrections_during_reconstruction = True to apply them.')
        else:
            options._randomsPrecorrected = True
        options.randoms_correction = False
    
    # The native library reads the additive term (randoms and scatter) and the multiplicative correction vector in column-major
    # (Fortran) order, as the measurements. The subset selection above ravels them in that order, but with one subset (or largeDim)
    # a C-ordered multi-dimensional array would otherwise be handed over in its C memory order. A 1-D or Fortran-ordered array is
    # not copied (ravel returns a view)
    for name in ('SinDelayed', 'corrVector'):
        value = getattr(options, name, None)
        if isinstance(value, np.ndarray) and value.ndim > 1:
            setattr(options, name, value.ravel(order='F'))
    if options.Nt <= 1 and mDataFound and not options.largeDim and options.loadTOF:
        if single_frame_list:
            options.SinM = [np.asfortranarray(options.SinM).astype(dtype=np.float32)]
            options.index = [options.index]
        else:
            options.SinM = np.asfortranarray(options.SinM)
            options.SinM = options.SinM.ravel(order='F').astype(dtype=np.float32)
    if single_frame_list and not isinstance(options.index, list):
        options.index = [options.index]


def TVPrepass(options):
    """
    Performs some possible TV-related prepass computations. These include
    loading of the anatomical weighting data and weighting values for TV type 1

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If files are not found or the size is different.

    Returns
    -------
    S : NumPy array
        Weighting coefficients for TV type 1 when using anatomical weighting.

    """
    def assembleS(alkuarvo,T,Ny,Nx,Nz):
        f = -np.diff(alkuarvo, axis=1)
        f = np.concatenate((f, np.zeros((Nx, 1, Nz),order='F',dtype=np.float32)), axis=1)
        f = f.ravel('F')
        g = -np.diff(alkuarvo, axis=0)
        g = np.concatenate((g, np.zeros((1, Ny, Nz),order='F',dtype=np.float32)), axis=0)
        g = g.ravel('F')
        h = -np.diff(alkuarvo, axis=2)
        h = np.concatenate((h, np.zeros((Nx, Ny, 1),order='F',dtype=np.float32)), axis=2)
        h = h.ravel('F')

        gradvec = np.vstack((f, g, h))

        gradnorm = np.linalg.norm(gradvec, axis=0)

        gamma = np.exp(-gradnorm ** 2 / (T ** 2))

        # Construct the matrix S. Vectorized form of the per-voxel loop:
        #   B = I - (1 - gamma) * outer(nu, nu) where gradnorm > 0, else I
        #   S[3*ll:3*ll+3, :] = B
        L = np.size(gradnorm)
        eye3 = np.eye(3)
        B = np.broadcast_to(eye3, (L, 3, 3)).copy()
        mask = gradnorm > 0
        if np.any(mask):
            nu = gradvec[:, mask] / gradnorm[mask]
            outer = np.einsum('il,jl->lij', nu, nu)
            B[mask] = eye3 - (1. - gamma[mask])[:, None, None] * outer
        S = np.zeros((Nx * Ny * Nz * 3, 3),order='F',dtype=np.float32)
        S[:, :] = B.reshape(L * 3, 3)
        return S
    if options.TV_use_anatomical:
        options.TV_referenceImage = _load_reference_image(
            options, options.TV_referenceImage,
            emptyMessage='TV with anatomical weighting selected, but no reference image provided!',
            squareCheck='shape1', squareOrder='F',
            squareErrorMsg='Reference image has to be square',
            squareResizeGuardNz1=True, squareUsesItem=True,
            elseCheckNdim3=False, elseResizeGuardNz1=True,
            finalize=False,
        )
        options.TV_referenceImage = options.TV_referenceImage.astype(dtype=np.float32)
        options.TV_referenceImage = options.TV_referenceImage - np.min(options.TV_referenceImage)
        options.TV_referenceImage = options.TV_referenceImage / np.max(options.TV_referenceImage)
        if options.TVtype == 1:
            options.TV_referenceImage = options.TV_referenceImage.reshape((options.Nx[0].item(), options.Ny[0].item(), options.Nz[0].item()),order='F')
            S = assembleS(options.TV_referenceImage, options._TVweight, options.Ny[0].item(), options.Nx[0].item(), options.Nz[0].item())
            S = S.astype(dtype=np.float32)
            s1 = S[0::3, 0]
            s2 = S[0::3, 1]
            s3 = S[0::3, 2]
            s4 = S[1::3, 0]
            s5 = S[1::3, 1]
            s6 = S[1::3, 2]
            s7 = S[2::3, 0]
            s8 = S[2::3, 1]
            s9 = S[2::3, 2]
            options.s = np.asfortranarray(np.concatenate((s1.flatten(), s2.flatten(), s3.flatten(), s4.flatten(), s5.flatten(), s6.flatten(), s7.flatten(), s8.flatten(), s9.flatten())))
        options.TV_referenceImage = np.asfortranarray(options.TV_referenceImage)
        options.TV_referenceImage = options.TV_referenceImage.ravel('F').astype(dtype=np.float32)
        
def APLSPrepass(options):
    """
    Loads the anatomical reference image for APLS.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If files are not found or the size is different.

    Returns
    -------
    None.

    """
    options.APLS_ref_image = _load_reference_image(
        options, options.APLS_ref_image,
        emptyMessage='APLS selected, but no reference image provided!',
        squareCheck='ndim1_or_shape1', squareOrder='F',
        squareErrorMsg='Reference image has to be 2D/3D if different size than reconstruction size!',
        squareResizeGuardNz1=False, squareUsesItem=False,
        elseCheckNdim3=True, elseCheckShape0=True, elseResizeGuardNz1=False,
        finalize=True, castBeforeAsfortran=True, doAsfortran=True,
    )
    Nx0 = options.Nx[0].item()
    Ny0 = options.Ny[0].item()
    Nz0 = options.Nz[0].item()
    if options.APLS_ref_image.size != Nx0 * Ny0 * Nz0:
        raise ValueError('The APLS reference image has ' + str(options.APLS_ref_image.size) + ' elements, but the reconstruction volume requires ' +
                         str(Nx0 * Ny0 * Nz0) + ' (' + str(Nx0) + 'x' + str(Ny0) + 'x' + str(Nz0) + '). Resize the reference image to the same size as the reconstruction volume!')

def computeWeights(options, GGMRF):
    """
    Computes distance-based weights for various regularization methods. A 
    special case for GGMRF is included. The weighting is based on the distance
    of the "center" voxel to the other voxels. The number of weights depends on
    the size of the neighborhood.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    GGMRF : bool
        If True, GGMRF is selected.

    Returns
    -------
    None.

    """
    distX = options.FOVa_x[0] / options.Nx[0]
    distY = options.FOVa_y[0] / options.Ny[0]
    distZ = options.axial_fov[0] / options.Nz[0]

    if np.size(options.weights) == 0:
        # Offset vectors, each running from +N down to -N (matches the
        # element order the original loop-based implementation produced).
        xr = np.arange(options.Ndx, -options.Ndx-1, -1) * distX
        yr = np.arange(options.Ndy, -options.Ndy-1, -1) * distY
        zr = np.arange(options.Ndz, -options.Ndz-1, -1) * distZ
        if GGMRF:
            # GGMRF-style ordering: z varies fastest, then y, then x slowest.
            Zg, Yg, Xg = np.meshgrid(zr, yr, xr, indexing='ij')
            if options.Ndx == 0 or options.Nx[0] == 1:
                dist = np.sqrt(Zg**2 + Yg**2)
            else:
                dist = np.sqrt(Zg**2 + Yg**2 + Xg**2)
        else:
            # Default ordering: x varies fastest, then y, then z slowest.
            Xg, Yg, Zg = np.meshgrid(xr, yr, zr, indexing='ij')
            if options.Ndz == 0 or options.Nz[0] == 1:
                dist = np.sqrt(Xg**2 + Yg**2)
            else:
                dist = np.sqrt(Xg**2 + Yg**2 + Zg**2)
        # The centre voxel has distance 0; its inf weight marks the centre and
        # is removed or replaced later (quadWeights, huberWeights, weightedWeights).
        with np.errstate(divide='ignore'):
            options.weights = 1.0 / dist.flatten(order='F')
        options.weights = options.weights.astype(dtype=np.float32)
        
def quadWeights(options, isEmpty):
    """
    Normalizes the weights. If the weights are manually input, no normalization
    is performed.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    isEmpty : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    """
    if isEmpty:
        non_inf_weights_sum = np.sum(options.weights[~np.isinf(options.weights)])
        options.weights_quad = options.weights / non_inf_weights_sum
        if not options.GGMRF:
            half_len = np.size(options.weights_quad) // 2
            options.weights_quad = np.concatenate((options.weights_quad[:half_len], options.weights_quad[half_len + 1:]))
    else:
        options.weights_quad = options.weights
    # if not options.GGMRF:
    options.weights_quad = options.weights_quad[~np.isinf(options.weights_quad)]
    options.weights_quad = options.weights_quad.astype(dtype=np.float32)
        
def _checkPriorWeights(options):
    """
    Validates the lengths of the user-input prior weights (a_L, weights_huber, fmh_weights, weighted_weights) as MATLAB's
    reconstructions_main.m does. A full-length weights_huber gets its center element set to Inf (on a copy), which
    huberWeights() removes. Raises a ValueError if a length is wrong.
    """
    nWeights = (int(options.Ndx) * 2 + 1) * (int(options.Ndy) * 2 + 1) * (int(options.Ndz) * 2 + 1)
    if options.L and options.MAP and np.size(options.a_L) > 0:
        if np.size(options.a_L) < nWeights:
            raise ValueError('Weights vector options.a_L is too short, needs to be ' + str(nWeights) + ' in length')
        elif np.size(options.a_L) > nWeights:
            raise ValueError('Weights vector options.a_L is too large, needs to be ' + str(nWeights) + ' in length')
    if options.Huber and options.MAP and np.size(options.weights_huber) > 0:
        if np.size(options.weights_huber) < nWeights:
            raise ValueError('Huber weights vector is too short, needs to be ' + str(nWeights) + ' in length')
        elif np.size(options.weights_huber) > nWeights:
            raise ValueError('Huber weights vector is too long, needs to be ' + str(nWeights) + ' in length')
        centre = int(np.ceil(nWeights / 2.)) - 1
        weightsHuber = np.ravel(options.weights_huber, order='F')
        if not np.isinf(weightsHuber[centre]):
            # A copy, the input array can be the caller's
            weightsHuber = weightsHuber.astype(np.float64)
            weightsHuber[centre] = np.inf
            options.weights_huber = weightsHuber
    if options.FMH and options.MAP and np.size(options.fmh_weights) > 0:
        nColumns = 4 if (np.ravel(options.Nz)[0] == 1 or int(options.Ndz) == 0) else 13
        nFMH = nColumns * (int(options.Ndx) * 2 + 1)
        if np.size(options.fmh_weights) < nFMH:
            raise ValueError('Weights vector options.fmh_weights is too short, needs to be [' + str(int(options.Ndx) * 2 + 1) + ', ' + str(nColumns) + '] in size')
        elif np.size(options.fmh_weights) > nFMH:
            raise ValueError('Weights vector options.fmh_weights is too ' + ('large' if nColumns == 4 else 'long') + ', needs to be [' + str(int(options.Ndx) * 2 + 1) + ', ' + str(nColumns) + '] in size')
    if options.weighted_mean and options.MAP and np.size(options.weighted_weights) > 0:
        # MATLAB also sets the center element to Inf here, which is not done in Python (it would make the sum of the weights Inf)
        if np.size(options.weighted_weights) < nWeights:
            raise ValueError('Weights vector options.weighted_weights is too short, needs to be ' + str(nWeights) + ' in length')
        elif np.size(options.weighted_weights) > nWeights:
            raise ValueError('Weights vector options.weighted_weights is too long, needs to be ' + str(nWeights) + ' in length')


def huberWeights(options):
    """
    Normalizes Huber prior weights.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    if np.size(options.weights_huber) == 0:
        non_inf_weights_sum = np.sum(options.weights[np.isfinite(options.weights)])
        options.weights_huber = options.weights / non_inf_weights_sum
        half_len = np.size(options.weights_huber) // 2
        options.weights_huber = np.concatenate((options.weights_huber[:half_len], options.weights_huber[half_len + 1:]))
    options.weights_huber = options.weights_huber[~np.isinf(options.weights_huber)]
    options.weights_huber = options.weights_huber.astype(dtype=np.float32)

def _sub2ind_f(shape, subs):
    """
    NumPy equivalent of MATLAB's sub2ind for column-major (Fortran) linear
    indices, using 1-based subscripts (to match MATLAB's convention exactly).

    Mirrors MATLAB's own behaviour when fewer subscripts than dimensions are
    given: only shape[0 : len(subs) - 1] contribute strides (any trailing
    entries of `shape` beyond that are simply unused, exactly as MATLAB's
    sub2ind/array-indexing rules collapse trailing dimensions into the last
    given subscript without that subscript's own coefficient changing).

    Parameters
    ----------
    shape : sequence of int
        Size of each array dimension (MATLAB's `sz`).
    subs : sequence of array_like
        One (broadcastable) 1-based subscript array per dimension actually
        indexed (may be shorter than `shape`).

    Returns
    -------
    NumPy array
        1-based linear (column-major) indices, same broadcast shape as the
        elements of `subs`.
    """
    subs = [np.asarray(sub, dtype=np.int64) for sub in subs]
    idx = np.zeros(np.broadcast_shapes(*[sub.shape for sub in subs]), dtype=np.int64)
    stride = 1
    for i, sub in enumerate(subs):
        idx = idx + (sub - 1) * stride
        if i < len(shape) - 1:
            stride *= int(shape[i])
    return idx + 1

def computeOffsets(options):
    """
    Computes the neighborhood offset indices ("tr_offsets") required by the
    L-filter and FMH priors. Direct port of computeOffsets.m, valid for
    implementation 2 only (the only case supported by the Python interface):
    tr_offsets always ends up 0-based (MATLAB instead keeps 1-based indices
    and explicitly subtracts 1 at the end for implementation 2; both are
    folded together here since implementation 2 is the only path).

    The neighborhood is the full box (2*Ndx+1) x (2*Ndy+1) x (2*Ndz+1)
    (Ndz = 0 gives a single slice), built with ndgrid/sub2ind as in the
    MATLAB code.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    Nx = int(options.Nx[0]); Ny = int(options.Ny[0]); Nz = int(options.Nz[0])
    Ndx = int(options.Ndx); Ndy = int(options.Ndy); Ndz = int(options.Ndz)
    N = Nx * Ny * Nz
    s = (Nx + Ndx * 2, Ny + Ndy * 2, Nz + Ndz * 2)

    # Full neighborhood box (2*Ndx+1) x (2*Ndy+1) x (2*Ndz+1), x fastest
    # (column-major), centred at (Ndx+1, Ndy+1, Ndz+1). The number of
    # offsets is exactly dimmu = (2*Ndx+1)*(2*Ndy+1)*(2*Ndz+1).
    c1 = list(np.meshgrid(np.arange(1, 2 * Ndx + 2, dtype=np.int64),
                          np.arange(1, 2 * Ndy + 2, dtype=np.int64),
                          np.arange(1, 2 * Ndz + 2, dtype=np.int64), indexing='ij'))
    c2 = [Ndx + 1, Ndy + 1, Ndz + 1]

    offsets = _sub2ind_f(s, c1) - _sub2ind_f(s, c2)
    offsets = offsets.flatten(order='F')

    n = np.arange(1, N + 1, dtype=np.int64)
    if Nz == 1:
        s2 = (Nx + Ndx * 2, Ny + Ndy * 2)
        tr_ind = _sub2ind_f(s2, [
            np.mod(n - 1, Nx) + (Ndx + 1),
            np.mod((n - 1) // Nx, Ny) + (Ndy + 1),
        ])
    else:
        tr_ind = _sub2ind_f(s, [
            np.mod(n - 1, Nx) + (Ndx + 1),
            np.mod((n - 1) // Nx, Ny) + (Ndy + 1),
            (n - 1) // (Nx * Ny) + (Ndz + 1),
        ])

    tr_offsets = tr_ind[:, None] + offsets[None, :]
    # MATLAB keeps tr_offsets 1-based and subtracts 1 afterwards for
    # implementation 2; folded into a single 0-based result here.
    # The C++ side reads this as raw (im_dim[0], dimmu) column-major memory
    # (matching MATLAB's uint32 array), so it must be Fortran-ordered here.
    options.tr_offsets = np.asfortranarray((tr_offsets - 1).astype(np.uint32))
    options.Ndx = np.uint32(Ndx)
    options.Ndy = np.uint32(Ndy)
    options.Ndz = np.uint32(Ndz)

def lfilterWeights(options, Ndx, Ndy, Ndz, dx, dy, dz, oned_weights):
    """
    Computes the (Laplace distributed) weights for the L-filter prior.
    Direct port of lfilter_weights.m. The weights are either 1D
    (oned_weights = True) or 2D/3D distance-based (oned_weights = False).

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data (only used
        here for options.implementation, matching the MATLAB signature's
        remaining behaviour after the weights are computed).
    Ndx : int
        Neighborhood size in x-direction.
    Ndy : int
        Neighborhood size in y-direction.
    Ndz : int
        Neighborhood size in z-direction.
    dx : float
        Distance between adjacent voxels in x-direction.
    dy : float
        Distance between adjacent voxels in y-direction.
    dz : float
        Distance between adjacent voxels in z-direction.
    oned_weights : bool
        If True, 1D weights are computed, otherwise 2D/3D weights.

    Returns
    -------
    NumPy array
        The L-filter weights, column vector (1D) or (Ndx*2+1, Ndy*2+1,
        Ndz*2+1)-flattened (2D/3D case), in Fortran (column-major) order.

    """
    Ndx = int(Ndx); Ndy = int(Ndy); Ndz = int(Ndz)
    N = (Ndx * 2 + 1) * (Ndy * 2 + 1) * (Ndz * 2 + 1)

    if oned_weights:
        if N == 3:
            alpha = np.array([0.15168, 0.69663])
            alpha = np.concatenate((alpha, np.flip(alpha[:-1])))
        elif N == 9:
            alpha = np.array([-0.01899, 0.02904, 0.06965, 0.23795, 0.36469])
            alpha = np.concatenate((alpha, np.flip(alpha[:-1])))
        elif N == 25:
            alpha = np.array([0.0055, 0.00335, -0.00427, -0.00101, -0.00008, 0.00065,
                               0.00314, 0.01064, 0.02907, 0.06499, 0.11835, 0.17195, 0.19541])
            alpha = np.concatenate((alpha, np.flip(alpha[:-1])))
        elif N < 67:
            from scipy import integrate
            b = 1. / math.sqrt(2.)
            CorrM = np.zeros((N, N))
            for i in range(1, math.ceil(N / 2) + 1):
                K = math.factorial(N) / (math.factorial(i - 1) * math.factorial(N - i))

                def f1(x, i=i):
                    return x ** 2 * (0.5 * np.exp(x / b)) ** (i - 1) * (1 - 0.5 * np.exp(x / b)) ** (N - i) * (1 / (2 * b) * np.exp(x / b))

                def f2(x, i=i):
                    return x ** 2 * (1 - 0.5 * np.exp(-x / b)) ** (i - 1) * (1 - (1 - 0.5 * np.exp(-x / b))) ** (N - i) * (1 / (2 * b) * np.exp(-x / b))

                val1, _ = integrate.quad(f1, -np.inf, 0)
                val2, _ = integrate.quad(f2, 0, np.inf)
                CorrM[i - 1, i - 1] = K * (val1 + val2)
                for j in range(i + 1, N - i + 2):
                    K2 = math.factorial(N) / (math.factorial(i - 1) * math.factorial(j - i - 1) * math.factorial(N - j))

                    def f1_2(y, x, i=i, j=j):
                        return x * y * (0.5 * np.exp(x / b)) ** (i - 1) * (0.5 * np.exp(y / b) - 0.5 * np.exp(x / b)) ** (j - i - 1) \
                            * (1 - 0.5 * np.exp(y / b)) ** (N - j) * (1 / (2 * b) * np.exp(x / b)) * (1 / (2 * b) * np.exp(y / b))

                    def f2_2(y, x, i=i, j=j):
                        return x * y * (1 - 0.5 * np.exp(-x / b)) ** (i - 1) * (1 - 0.5 * np.exp(-y / b) - (1 - 0.5 * np.exp(-x / b))) ** (j - i - 1) \
                            * (1 - (1 - 0.5 * np.exp(-y / b))) ** (N - j) * (1 / (2 * b) * np.exp(-x / b)) * (1 / (2 * b) * np.exp(-y / b))

                    val1, _ = integrate.dblquad(f1_2, -np.inf, 0, -np.inf, 0)
                    val2, _ = integrate.dblquad(f2_2, 0, np.inf, 0, np.inf)
                    CorrM[i - 1, j - 1] = K2 * (val1 + val2)
            CorrM = CorrM + np.triu(CorrM, 1).T
            temp = np.rot90(CorrM, 2)
            temp_flat = temp.flatten(order='F')
            if N > 1:
                idx1based = np.arange(N, N * N, N - 1)
                temp_flat[idx1based - 1] = 0.
            temp = temp_flat.reshape((N, N), order='F')
            CorrM = CorrM + temp
            e = np.ones((N, 1))
            # e'/CorrM*e == e' * (CorrM\e) for symmetric CorrM (which CorrM is
            # by construction here), so this avoids a separate right-division.
            v = np.linalg.solve(CorrM, e)
            alpha = (v / np.sum(v)).flatten()
        else:
            b = 1. / math.sqrt(2.)
            x = np.linspace(-4, 0, math.ceil(N / 2))
            alpha = 0.5 * np.exp(x / b)
            alpha = np.concatenate((alpha, np.flip(alpha[:-1])))
            alpha = alpha / np.sum(alpha)
    else:
        dx = float(dx); dy = float(dy); dz = float(dz)
        dxy = math.sqrt(dx ** 2 + dy ** 2)
        dxz = math.sqrt(dx ** 2 + dz ** 2)
        dyz = math.sqrt(dy ** 2 + dz ** 2)
        dxyz = math.sqrt(math.sqrt(dy ** 2 + dx ** 2) + dz ** 2)
        dmin = min(dx, dy, dz)
        b = 1. / math.sqrt(2.)
        x = np.linspace(-1.5, 0, min(1, Ndx) + min(1, Ndy) + 1)
        alpha1 = 0.5 * np.exp(x / b)
        if Ndz > 0:
            alpha = np.zeros((Ndx * 2 + 1) * (Ndy * 2 + 1) * (Ndz * 2 + 1))
            ll = 0
            for lz in range(-Ndz, Ndz + 1):
                for ly in range(-Ndy, Ndy + 1):
                    for lx in range(-Ndx, Ndx + 1):
                        if ly == 0 and lz == 0 and lx != 0:
                            alpha[ll] = alpha1[1] / (dx * abs(lx))
                        elif ly == 0 and lz == 0 and lx == 0:
                            alpha[ll] = alpha1[-1] / dmin
                        elif lx == 0 and lz == 0:
                            alpha[ll] = alpha1[1] / (dy * abs(ly))
                        elif lx == 0 and ly == 0:
                            alpha[ll] = alpha1[1] / (dz * abs(lz))
                        elif ly != 0 and lz == 0 and lx != 0:
                            alpha[ll] = alpha1[0] / dxy
                        elif ly != 0 and lz != 0 and lx == 0:
                            alpha[ll] = alpha1[0] / dyz
                        elif ly == 0 and lz != 0 and lx != 0:
                            alpha[ll] = alpha1[0] / dxz
                        elif ly != 0 and lz != 0 and lx != 0:
                            alpha[ll] = alpha1[0] / dxyz
                        ll += 1
        else:
            alpha = np.zeros((Ndx * 2 + 1) * (Ndy * 2 + 1))
            ll = 0
            for ly in range(-Ndy, Ndy + 1):
                for lx in range(-Ndx, Ndx + 1):
                    if ly == 0 and lx != 0:
                        alpha[ll] = alpha1[1] / (dx * abs(lx))
                    elif ly == 0 and lx == 0:
                        alpha[ll] = alpha1[-1] / dmin
                    elif lx == 0:
                        alpha[ll] = alpha1[1] / (dy * abs(ly))
                    elif ly != 0 and lx != 0:
                        alpha[ll] = alpha1[0] / dxy
                    ll += 1
        alpha = alpha / np.sum(alpha)
    return alpha

def fmhWeights(options):
    """
    Computes weights for the FMH prior. Direct port of fmhWeights.m.
    options.weights are needed as the input data. They can be formed with
    computeWeights (unused here directly, but matches the MATLAB docstring).

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    distX = options.FOVa_x[0] / float(options.Nx[0])
    distY = options.FOVa_y[0] / float(options.Ny[0])
    distZ = float(options.axial_fov[0]) / float(options.Nz[0])
    Ndx = int(options.Ndx)
    Ndz = int(options.Ndz)

    if np.size(options.fmh_weights) == 0:
        kerroin = options.fmh_center_weight ** (1. / 4.) * distX
        if options.Nz[0] == 1 or Ndz == 0:
            # Column-major (Fortran) storage: the C++ side reads this as raw
            # (rows, cols) memory via af::array.
            options.fmh_weights = np.zeros((Ndx * 2 + 1, 4), order='F')
            for jjj in range(1, 5):
                apu = np.zeros(Ndx * 2 + 1)
                hhh = 0
                if jjj == 1 or jjj == 3:
                    for iii in range(Ndx, -Ndx - 1, -1):
                        if iii == 0:
                            apu[hhh] = options.fmh_center_weight
                        else:
                            apu[hhh] = kerroin / math.sqrt((distX * iii) ** 2 + (distY * iii) ** 2)
                        hhh += 1
                elif jjj == 2:
                    for iii in range(Ndx, -Ndx - 1, -1):
                        if iii == 0:
                            apu[hhh] = options.fmh_center_weight
                        else:
                            apu[hhh] = kerroin / abs(distY * iii)
                        hhh += 1
                elif jjj == 4:
                    for iii in range(Ndx, -Ndx - 1, -1):
                        if iii == 0:
                            apu[hhh] = options.fmh_center_weight
                        else:
                            apu[hhh] = kerroin / abs(distX * iii)
                        hhh += 1
                options.fmh_weights[:, jjj - 1] = apu
        else:
            # Column-major (Fortran) storage: the C++ side reads this as raw
            # (rows, cols) memory via af::array.
            options.fmh_weights = np.zeros((max(Ndx * 2 + 1, Ndz * 2 + 1), 13), order='F')
            lll = 0
            for kkk in (1, 0):
                for jjj in range(1, 10):
                    lll += 1
                    if kkk == 1:
                        apu = np.zeros(Ndz * 2 + 1)
                        hhh = 0
                        if jjj in (1, 3, 7, 9):
                            for iii in range(Ndz, -Ndz - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / math.sqrt(math.sqrt((distZ * iii) ** 2 + (distX * iii) ** 2) ** 2 + (distY * iii) ** 2)
                                hhh += 1
                        elif jjj in (2, 8):
                            for iii in range(Ndz, -Ndz - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / math.sqrt((distZ * iii) ** 2 + (distY * iii) ** 2)
                                hhh += 1
                        elif jjj in (4, 6):
                            for iii in range(Ndz, -Ndz - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / math.sqrt((distZ * iii) ** 2 + (distX * iii) ** 2)
                                hhh += 1
                        elif jjj == 5:
                            for iii in range(Ndz, -Ndz - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / abs(distZ * iii)
                                hhh += 1
                        else:
                            continue
                        options.fmh_weights[:, lll - 1] = apu
                    else:
                        apu = np.zeros(Ndx * 2 + 1)
                        hhh = 0
                        if jjj == 1 or jjj == 3:
                            for iii in range(Ndx, -Ndx - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / math.sqrt((distX * iii) ** 2 + (distY * iii) ** 2)
                                hhh += 1
                        elif jjj == 2:
                            for iii in range(Ndx, -Ndx - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / abs(distY * iii)
                                hhh += 1
                        elif jjj == 4:
                            for iii in range(Ndx, -Ndx - 1, -1):
                                if iii == 0:
                                    apu[hhh] = options.fmh_center_weight
                                else:
                                    apu[hhh] = kerroin / abs(distX * iii)
                                hhh += 1
                        else:
                            break
                        options.fmh_weights[:, lll - 1] = apu
        options.fmh_weights = np.asfortranarray(options.fmh_weights / np.sum(options.fmh_weights, axis=0))
    if options.implementation == 2:
        options.fmh_weights = np.asfortranarray(options.fmh_weights.astype(np.float32))

def weightedWeights(options):
    """
    Special weighting for weighted mean.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    if np.size(options.weighted_weights) == 0:
        distX = options.FOVa_x / float(options.Nx[0].item())
        kerroin = np.sqrt(2.) * distX
        options.weighted_weights = kerroin * options.weights
        options.weighted_weights[np.isinf(options.weighted_weights)] = options.weighted_center_weight
        options.weighted_weights /= np.sum(options.weighted_weights)
    # Matches MATLAB weightedWeights.m:13: w_sum is (re)computed unconditionally
    # here, from whatever weighted_weights ends up being -- freshly computed
    # above, or user-supplied custom weights left untouched by the `if` above.
    options.w_sum = float(np.sum(options.weighted_weights))
    options.weighted_weights = np.reshape(options.weighted_weights, (options.Ndx * 2 + 1, options.Ndy * 2 + 1, options.Ndz * 2 + 1),order='F').astype(dtype=np.float32)

def _splitMultiVolumeReference(options, full, small):
    """
    Splits the reference image of the multi-volume (extended FOV and multi-resolution) reconstruction into the volumes. Mirrors
    MATLAB's prepass_phase.m: the central (original resolution) volume is cut from the full size image and the other volumes
    from the image that has been scaled with options.multiResolutionScale. Every volume is flattened in column-major order
    (MATLAB's (:)) and the volumes are concatenated in the order of options.Nx/Ny/Nz.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data (nMultiVolumes, Nx, Ny, Nz, NxOrig, NyOrig and NzOrig).
    full : NumPy array
        The full-size 3D reference image.
    small : NumPy array
        The 3D reference image scaled with options.multiResolutionScale.

    Returns
    -------
    NumPy array
        The 1D reference image (float32).

    """
    Nx = [int(v) for v in np.ravel(options.Nx)]
    Ny = [int(v) for v in np.ravel(options.Ny)]
    Nz = [int(v) for v in np.ravel(options.Nz)]
    NxOrig = int(np.ravel(options.NxOrig)[0])
    NyOrig = int(np.ravel(options.NyOrig)[0])
    NzOrig = int(np.ravel(options.NzOrig)[0])
    px = (full.shape[0] - NxOrig) // 2
    py = (full.shape[1] - NyOrig) // 2
    pz = (full.shape[2] - NzOrig) // 2
    apu = small
    if options.nMultiVolumes == 6:
        parts = [
            full[px : px + NxOrig, py : py + NyOrig, pz : pz + NzOrig],
            apu[Nx[3] : Nx[3] + Nx[1], Ny[5] : Ny[5] + Ny[1], : Nz[1]],
            apu[Nx[4] : Nx[4] + Nx[2], Ny[6] : Ny[6] + Ny[2], -Nz[1] : ],
            apu[ : Nx[3], :, :],
            apu[Nx[4] + Nx[2] :, :, :],
            apu[Nx[3] : Nx[3] + Nx[1], : Ny[5], : Nz[3]],
            apu[Nx[4] : Nx[4] + Nx[2], Ny[6] + Ny[2] :, : Nz[4]],
        ]
    elif options.nMultiVolumes == 4:
        parts = [
            full[px : px + NxOrig, py : py + NyOrig, :],
            apu[ : Nx[1], :, :],
            apu[Nx[1] + Nx[0] :, :, :],
            apu[Nx[1] : Nx[1] + Nx[3], : Ny[3], :],
            apu[Nx[1] : Nx[1] + Nx[4], Ny[3] + Ny[0] :, :],
        ]
    elif options.nMultiVolumes == 2:
        parts = [
            full[:, :, pz : pz + NzOrig],
            apu[:, :, : Nz[1]],
            apu[:, :, -Nz[2] :],
        ]
    else:
        raise ValueError('The number of multi-volumes has to be 2, 4 or 6 in order to split the reference image!')
    return np.concatenate([part.ravel(order='F') for part in parts]).astype(np.float32)

def NLMPrepass(options):
    """
    Computes the Gaussian weights for NLM and loads the reference image if
    selected.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If files are not found.

    Returns
    -------
    gaussK : NumPy array
        Gaussian weights.

    """
    def gaussianKernel(x, y, z, sigma_x, sigma_y, sigma_z = 0):
        gaussK = np.exp(-(np.add.outer(np.add.outer(x**2 / (2*sigma_x**2), y**2 / (2*sigma_y**2)), z**2 / (2*sigma_z**2))))
        return gaussK
    g_x = np.linspace(-options.Nlx, options.Nlx, 2 * options.Nlx + 1, dtype=np.float32)
    g_y = np.linspace(-options.Nly, options.Nly, 2 * options.Nly + 1, dtype=np.float32)
    g_z = np.linspace(-options.Nlz, options.Nlz, 2 * options.Nlz + 1, dtype=np.float32)
    gaussian = gaussianKernel(g_x, g_y, g_z, options.NLM_gauss, options.NLM_gauss, options.NLM_gauss)
    options.gaussianNLM = gaussian.flatten('F').astype(dtype=np.float32)
    if options.NLM_use_anatomical:
        options.NLM_referenceImage = _load_reference_image(
            options, options.NLM_referenceImage,
            emptyMessage='NLM with anatomical weighting selected, but no reference image provided!',
            squareCheck=None,
            elseCheckNdim3=True, elseCheckShape0=True, elseResizeGuardNz1=False,
            finalize=True, castBeforeAsfortran=False, doAsfortran=True,
        )

def prepassPhase(options):
    """
    Computes various preprocessing phases, such as computing weights, loading 
    reference images, computing relaxation parameters, and making sure that
    many of the input variables are correctly formatted.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        Incorrect input variables or files are not found.

    Returns
    -------
    None.

    """
    from .rampfilt import rampFilt
    from omegatomo.util.matlabRound import matlabRound
    options.Nf = options.nRowsD
    if not isinstance(options.tauCP, np.ndarray):
        options.tauCP = np.array(options.tauCP, dtype=np.float32, ndmin=1)
    if not isinstance(options.sigmaCP, np.ndarray):
        options.sigmaCP = np.array(options.sigmaCP, dtype=np.float32, ndmin=1)
    if not isinstance(options.sigma2CP, np.ndarray):
        options.sigma2CP = np.array(options.sigma2CP, dtype=np.float32, ndmin=1)
    if not isinstance(options.tauCPFilt, np.ndarray):
        options.tauCPFilt = np.array(options.tauCPFilt, dtype=np.float32, ndmin=1)
    if not isinstance(options.thetaCP, np.ndarray):
        options.thetaCP = np.array(options.thetaCP, dtype=np.float32, ndmin=1)
    if not isinstance(options.alpha_PKMA, np.ndarray):
        options.alpha_PKMA = np.array(options.alpha_PKMA, dtype=np.float32, ndmin=1)
    if options.precondTypeImage[2]:
        # As in MATLAB (prepass_phase.m): the reference image is the whole (full-size) volume. It is loaded without a resize,
        # resized to the full size if needed and only then split into the volumes of the multi-volume reconstruction.
        referenceImage = np.asarray(_load_reference_image(
            options, options.referenceImage,
            resize=False,
            finalize=False,
        ))
        NxFull = int(np.ravel(options.NxFull)[0])
        NyFull = int(np.ravel(options.NyFull)[0])
        NzFull = int(np.ravel(options.NzFull)[0])
        if referenceImage.size == int(matlabRound((NxFull - int(np.ravel(options.NxOrig)[0])) * options.multiResolutionScale)) *             int(matlabRound((NyFull - int(np.ravel(options.NyOrig)[0])) * options.multiResolutionScale)) *             int(matlabRound((NzFull - int(np.ravel(options.NzOrig)[0])) * options.multiResolutionScale)):
            skip = True
        else:
            skip = False
        
        if not skip and (referenceImage.size != NxFull * NyFull * NzFull or (referenceImage.ndim == 3 and referenceImage.shape != (NxFull, NyFull, NzFull))):
            if referenceImage.ndim != 3:
                raise ValueError('The size of the reference image does not match the reconstructed image!')
            from skimage.transform import resize as resizeImage
            print('Warning: The size of the reference image does not match the reconstructed image! Attempting resize.')
            referenceImage = resizeImage(referenceImage, (NxFull, NyFull, NzFull))
        referenceImage = referenceImage.astype(np.float32)
        
        if not skip and options.nMultiVolumes > 0:
            referenceImage = referenceImage.reshape(NxFull, NyFull, NzFull, order = 'F')
            if options.nMultiVolumes in (2, 4, 6):
                from scipy.ndimage import zoom
                apu = zoom(referenceImage, options.multiResolutionScale, order=1).astype(np.float32)
                referenceImage = _splitMultiVolumeReference(options, referenceImage, apu)
        # Column-major order, as in MATLAB's (:)
        options.referenceImage = np.asfortranarray(referenceImage).ravel('F').astype(dtype=np.float32)
        
    # Check if any of the regularization options are selected
    if (options.MRP or options.quad or options.Huber or options.TV or options.FMH or options.L or options.weighted_mean or options.APLS or options.BSREM
        or options.RAMLA or options.MBSREM or options.MRAMLA or options.ROSEM or options.DRAMA or options.ROSEM_MAP or options.ECOSEM or options.SART or options.ASD_POCS 
        or options.COSEM or options.ACOSEM or options.AD or np.any(options.OSL_COSEM) or options.NLM or options.OSL_RBI or options.RBI or options.PKMA or options.SAGA
        or options.RDP or options.SPS or options.GGMRF or options.hyperbolic):
    
        # Compute and/or load necessary variables for the TV regularization
        if options.TV and options.MAP:
            TVPrepass(options)
    
        # Load necessary variables for the APLS regularization
        if options.APLS and options.MAP:
            APLSPrepass(options)
    
        if options.U == 0:
            if options.CT:
                options.U = 10.
            else:
                options.U = 10000.
    
        # Lambda values (relaxation parameters)
        if (options.BSREM or options.RAMLA or options.MBSREM or options.MRAMLA or options.ROSEM_MAP or options.ROSEM or options.PKMA or options.SPS or options.SART or options.ASD_POCS or options.SAGA) and (np.size(options.lambdaN) == 0 or np.sum(options.lambdaN) == 0.):
            options.lambdaN = _compute_lambda_vals(options.Niter, options.subsets, options.stochasticSubsetSelection).astype(np.float32)
            if options.CT and not options.SART and not options.ASD_POCS:
                options.lambdaN = options.lambdaN / 10000.
        elif (options.BSREM or options.RAMLA or options.MBSREM or options.MRAMLA or options.ROSEM_MAP or options.ROSEM or options.PKMA or options.SPS or options.SART or options.ASD_POCS or options.SAGA) and np.size(options.lambdaN) == 1 and options.Niter > 1:
            # A scalar relaxation value is the starting value of the decaying relaxation schedule (prepass_phase.m)
            options.lambdaN = _expandScalarRelaxation(options.lambdaN, options)
        elif (options.BSREM or options.RAMLA or options.MBSREM or options.MRAMLA or options.ROSEM_MAP or options.ROSEM or options.PKMA or options.SPS or options.SART or options.ASD_POCS or options.SAGA):
            if np.size(options.lambdaN) < options.Niter:
                print('Warning: The number of relaxation values must be at least the number of iterations times the number of subsets! Computing custom relaxation values.')
                options.lambdaN = _compute_lambda_vals(options.Niter, options.subsets, options.stochasticSubsetSelection).astype(np.float32)
                if options.CT and not options.SART and not options.ASD_POCS:
                    options.lambdaN = options.lambdaN / 10000.
            elif np.size(options.lambdaN) > options.Niter:
                print('Warning: The number of relaxation values is more than the number of iterations. Later values are ignored!')
    
        if options.DRAMA:
            # r(i, j) = i * subsets + j + 1 (the loop's running counter starting at 1);
            # the pre-loop lam_drama[0, 0] assignment is always overwritten by the
            # i = j = 0 iteration below (r = 1 there too), so it is folded in directly.
            options.lam_drama = np.zeros((options.Niter, options.subsets),order='F',dtype=np.float32)
            r_vals = np.arange(1, options.Niter * options.subsets + 1, dtype=np.float64).reshape((options.Niter, options.subsets))
            options.lam_drama[:, :] = options.beta_drama / (options.alpha_drama * options.beta0_drama + r_vals)

        if options.PKMA and (np.size(options.alpha_PKMA) < options.Niter * options.subsets or np.sum(options.alpha_PKMA) == 0.):
            if np.size(options.alpha_PKMA) < options.Niter * options.subsets:
                print('Warning: The number of PKMA alpha (momentum) values must be at least the number of iterations times the number of subsets! Computing custom alpha values.')
                options.alpha_PKMA = np.zeros(options.Niter * options.subsets, dtype=np.float32)
                options.alpha_PKMA[:] = _pkma_relaxation_values(options.Niter, options.subsets, options.rho_PKMA, options.delta_PKMA)
        elif options.PKMA:
            if np.size(options.alpha_PKMA) > options.Niter * options.subsets:
                print('Warning: The number of PKMA alpha (momentum) values is higher than the total number of iterations times subsets. The final values will be ignored.')
    
        # A single-slice image has no axial neighbours; with Ndz > 0 the weights and
        # the ArrayFire priors assume a 3D neighbourhood
        if np.ravel(options.Nz)[0] == 1 and options.Ndz > 0:
            options.Ndz = options.Ndz.dtype.type(0) if isinstance(options.Ndz, np.generic) else 0
        # Compute the weights
        if (options.quad or options.L or options.FMH or options.weighted_mean or options.MRP or (options.TV and options.TVtype == 3 and options.TV_use_anatomical) or options.Huber or options.RDP or options.GGMRF or options.hyperbolic) and options.MAP:
            _checkPriorWeights(options)
            if options.quad or options.L or options.FMH or options.weighted_mean or (options.TV and options.TVtype == 3 and options.TV_use_anatomical) or options.Huber or options.RDP or options.GGMRF or options.hyperbolic:
                if options.GGMRF:
                    computeWeights(options, True)
                else:
                    computeWeights(options, False)
            # These values are needed in order to vectorize the calculation of
            # certain priors
            # Specifies the indices of the center pixel and its neighborhood
            if (options.L or options.FMH):
                if options.implementation != 2:
                    raise ValueError('L-filter and FMH-filter are only supported with implementation 2 in the Python interface!')
                computeOffsets(options)
            # else:
            #     if options.MRP:
            #         options.medx = options.Ndx * 2 + 1
            #         options.medy = options.Ndy * 2 + 1
            #         options.medz = options.Ndz * 2 + 1
            if options.quad or (options.TV and options.TVtype == 3) or options.GGMRF or options.hyperbolic or (options.RDP and options.RDPIncludeCorners):
                quadWeights(options, options.empty_weight)
            if options.Huber:
                huberWeights(options)
            # if options.RDP:
            #     options = RDPWeights(options)
            if options.L:
                if np.size(options.a_L) == 0:
                    options.a_L = lfilterWeights(options, options.Ndx, options.Ndy, options.Ndz,
                                                  options.dx[0], options.dy[0], options.dz[0], options.oneD_weights)
                options.a_L = np.asarray(options.a_L, dtype=np.float32)
            if options.FMH:
                fmhWeights(options)
            if (options.FMH or options.quad or options.Huber) and options.implementation == 2:
                options.weights = options.weights.astype(np.float32)
                options.inffi = np.where(np.isinf(options.weights))[0]
                if len(options.inffi) == 0:
                    options.inffi = options.weights.size // 2
            if options.weighted_mean:
                weightedWeights(options)
            if options.RDP and options.RDPIncludeCorners and options.RDP_use_anatomical:
                options.RDP_referenceImage = _load_reference_image(
                    options, options.RDP_referenceImage,
                    emptyMessage='RDP with anatomical weighting selected, but no reference image provided!',
                    resize=False,
                    finalize=True, castBeforeAsfortran=False, doAsfortran=False,
                )
            if options.verbose:
                print('Prepass phase for MRP, quadratic prior, L-filter, FMH, RDP and weighted mean completed')
        if options.NLM and options.MAP:
            NLMPrepass(options)
    if options.PDHG or options.PDHGKL or options.PDHGL1 or options.PDDY:
        if not isinstance(options.thetaCP, np.ndarray):
            options.thetaCP = np.array(options.thetaCP, dtype=np.float32, ndmin=1)
        if np.size(options.thetaCP) != options.subsets * options.Niter:
            if np.size(options.thetaCP) > 1:
                raise ValueError('The number of elements in options.thetaCP has to be either one or options.subsets * options.Niter!')
            options.thetaCP = np.tile(options.thetaCP, (options.subsets * options.Niter, 1)).astype(dtype=np.float32)
    
    if (options.PKMA or options.MBSREM or options.SPS) and (options.ProxTV or options.TGV):
        if not isinstance(options.thetaCP, np.ndarray):
            options.thetaCP = np.array(options.thetaCP, dtype=np.float32, ndmin=1)
        if np.size(options.thetaCP) != options.subsets * options.Niter and np.size(options.alpha_PKMA) != options.subsets * options.Niter:
            options.thetaCP = np.zeros((options.Niter * options.subsets, 1), order='F', dtype=np.float32)
            options.thetaCP[:, 0] = _pkma_relaxation_values(options.Niter, options.subsets, options.rho_PKMA, options.delta_PKMA)
        else:
            options.thetaCP = options.alpha_PKMA.astype(dtype=np.float32)
        
    
    if options.PDHG or options.PDHGKL or options.PDHGL1 or options.ProxTV or options.TGV or options.FISTA or options.FISTAL1 or options.PDDY:
        if np.size(options.tauCP) < options.nMultiVolumes + 1:
            options.tauCP = np.repeat(options.tauCP, options.nMultiVolumes + 1).astype(dtype=np.float32)
        if np.size(options.sigmaCP) < options.nMultiVolumes + 1:
            options.sigmaCP = np.repeat(options.sigmaCP, options.nMultiVolumes + 1).astype(dtype=np.float32)
        if np.size(options.sigma2CP) < options.nMultiVolumes + 1:
            options.sigma2CP = np.repeat(options.sigma2CP, options.nMultiVolumes + 1).astype(dtype=np.float32)
        if np.size(options.tauCPFilt) < options.nMultiVolumes + 1:
            options.tauCPFilt = np.repeat(options.tauCPFilt, options.nMultiVolumes + 1).astype(dtype=np.float32)
        # if options.implementation == 1 or options.implementation == 4 or options.implementation == 5:
        #     if options.filteringIterations > 0 and options.precondTypeMeas[1]:
        #         apu = options.tauCP.copy()
        #         options.tauCP = options.tauCPFilt.copy()
        #         options.tauCPFilt = apu.copy()
    
    if options.precondTypeImage[5]:
        options.Nf = (2 ** np.ceil(np.log2(options.Nx[0].item()))).astype(dtype=np.uint32).item()
        options.filterIm = rampFilt(options.Nf, options.filterWindow, options.cutoffFrequency, options.normalFilterSigma, True)
        options.filterIm = options.filterIm.astype(dtype=np.float32)

    if options.precondTypeImage[3]:
        alphaPrecondEmpty = np.size(options.alphaPrecond) == 0
        if alphaPrecondEmpty and np.size(options.alpha_PKMA) == options.Niter * options.subsets:
            # The PKMA momentum values are reused (prepass_phase.m)
            options.alphaPrecond = np.array(options.alpha_PKMA, dtype=np.float32, copy=True)
        if np.size(options.alphaPrecond) < options.Niter * options.subsets:
            if not alphaPrecondEmpty:
                print('Warning: The number of alpha (momentum) values must be at least the number of iterations times the number of subsets! Computing custom alpha values.')
            # rhoPrecond and delta1Precond have no default value, zero (or missing) means the PKMA values
            rhoPrecond = getattr(options, 'rhoPrecond', 0)
            if rhoPrecond is None or np.size(rhoPrecond) == 0 or np.ravel(rhoPrecond)[0] == 0:
                rhoPrecond = options.rho_PKMA
            delta1Precond = getattr(options, 'delta1Precond', 0)
            if delta1Precond is None or np.size(delta1Precond) == 0 or np.ravel(delta1Precond)[0] == 0:
                delta1Precond = options.delta_PKMA
            options.alphaPrecond = np.zeros(options.Niter * options.subsets, dtype=np.float32)
            options.alphaPrecond[:] = _pkma_relaxation_values(options.Niter, options.subsets, np.ravel(rhoPrecond)[0], np.ravel(delta1Precond)[0])
    
    if options.precondTypeMeas[1]:
        if options.subsets > 1 and options.subsetType == 5:
            options.Nf = 2 ** np.ceil(np.log2(options.nColsD))
        else:
            options.Nf = 2 ** np.ceil(np.log2(options.nRowsD))
        options.Nf = options.Nf.astype(dtype=np.uint32).item()
        if options.FDK and options.CT:
            # The FDK ramp filter is applied along the detector rows (nRowsD samples) with an FFT of length Nf. Nf has to be at least
            # 2 * nRowsD - 1 to zero-pad the rows, otherwise the filter is a circular convolution (for nRowsD = 2^n there is no padding at all)
            # and the wrapped-around tails/the lost DC bias the low frequencies (several percent error of the reconstructed values)
            options.Nf = int(2 ** np.ceil(np.log2(2 * options.nRowsD - 1)))
        options.filter0 = rampFilt(options.Nf, options.filterWindow, options.cutoffFrequency, options.normalFilterSigma)
        options.filter0[0] = 1e-6
        if options.FDK and options.CT:
            # DC bin of the discrete Ram-Lak kernel (Kak & Slaney), in the 2|f| normalization of rampFilt(). Setting it to ~0 (1e-6) removes
            # the mean of the zero-padded projection rows, which biases the reconstruction low by an amount that depends on Nf
            oddN = np.arange(1, options.Nf // 2, 2, dtype=np.float64)
            options.filter0[0] = 2. * (0.25 - 2. / np.pi ** 2 * np.sum(1. / oddN ** 2))
        options.filter0 = options.filter0.astype(dtype=np.float32)
        if isinstance(options.sigmaCP, np.ndarray):
            options.Ffilter = np.fft.ifft(options.filter0) * options.sigmaCP[0].item()
        else:
            options.Ffilter = np.fft.ifft(options.filter0) * options.sigmaCP
        if (options.PDHG or options.PDHGL1 or options.PDHGKL or options.PDDY) and options.TGV:
            options.Ffilter = options.Ffilter * options.beta
        options.Ffilter[0] = options.Ffilter[0] + 1
        options.Ffilter = np.real(np.fft.fft(options.Ffilter)).astype(dtype=np.float32)
        if options.subsets > 1 and options.subsetType == 5:
            options.filter2 = np.fft.ifft(rampFilt(options.nColsD, options.filterWindow, options.cutoffFrequency, options.normalFilterSigma))
        else:
            options.filter2 = np.fft.ifft(rampFilt(options.nRowsD, options.filterWindow, options.cutoffFrequency, options.normalFilterSigma))
        options.filter2 = np.real(options.filter2).astype(dtype=np.float32)
    if options.FDK and options.CT and options.useFDKWeights:
        options.sourceToCRot = options.sourceToDetector
    if isinstance(options.referenceImage, str):
        options.referenceImage = np.empty(0, dtype=np.float32)
    if isinstance(options.APLS_ref_image, str):
        options.APLS_ref_image = np.empty(0, dtype=np.float32)
    if isinstance(options.NLM_referenceImage, str):
        options.NLM_referenceImage = np.empty(0, dtype=np.float32)
    if isinstance(options.RDP_referenceImage, str):
        options.RDP_referenceImage = np.empty(0, dtype=np.float32)
    if isinstance(options.TV_referenceImage, str):
        options.TV_referenceImage = np.empty(0, dtype=np.float32)
    if (options.PKMA or options.MBSREM or options.SPS or options.RAMLA or options.BSREM or options.ROSEM or options.ROSEM_MAP or options.MRAMLA or options.SAGA) and (options.precondTypeMeas[1] or options.precondTypeImage[5]):
        if np.size(options.lambdaFiltered) == 0:
            options.lambdaFiltered = options.lambdaN
        elif np.size(options.lambdaFiltered) == 1 and options.Niter > 1:
            # A scalar value is expanded like a scalar lambdaN
            options.lambdaFiltered = _expandScalarRelaxation(options.lambdaFiltered, options)
        elif np.size(options.lambdaFiltered) < options.Niter:
            raise ValueError('The number of filtered relaxation values (options.lambdaFiltered) needs to be at least equal to the number of iterations!')
        options.lambdaFiltered = np.ascontiguousarray(options.lambdaFiltered, dtype=np.float32)
