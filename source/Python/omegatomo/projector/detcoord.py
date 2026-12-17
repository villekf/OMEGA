# -*- coding: utf-8 -*-
"""
Copyright (C) 2024-2025 Ville-Veikko Wettenhovi, Niilo Saarlemo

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
from __future__ import annotations
from typing import Tuple
import warnings
import numpy as np
from omegatomo.projector import proj
from omegatomo.projector.coordinates import expandLayerParameters

def CTDetSource(options):
    """
    Computes CT source/detector coordinates if not already input. Projection
    angles, sourceToDetector and sourceToCRot variables have to be input to 
    options. Can also take into account offsets of the detector and/or source.
    Default assumes that the source is directly in front of the center of the
    detector.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    None.

    """
    bedOffset = np.asarray(options.bedOffset).ravel()
    nBed = bedOffset.size
    if nBed > 1 and options.nProjections % nBed != 0:
        raise ValueError('The number of projections (' + str(options.nProjections) + ') has to be divisible by the number of bed positions (' + str(nBed) + ')!')
    angles = np.asarray(options.angles)
    if angles.size == options.nProjections:
        angles = angles.reshape(1, 1, -1)
    else:
        if angles.shape[0] == options.nProjections:
            angles = angles[:, 0].reshape(1, 1, -1)
        elif nBed > 1 and angles.shape[0] * nBed == options.nProjections:
            # The angles of one bed position are repeated for every bed position
            angles = np.tile(angles.reshape(1, 1, -1, order='F'), (1, 1, nBed))
        else:
            angles = angles[0, :].reshape(1, 1, -1)

    R = np.concatenate((np.concatenate((np.cos(angles), -np.sin(angles)), axis=1), np.concatenate((np.sin(angles), np.cos(angles)), axis=1)))
    
    if isinstance(options.sourceToCRot, np.ndarray):
        sourceCoordX = -options.sourceToCRot
    else:
        sourceCoordX = np.array(-options.sourceToCRot, dtype=np.float32)
    if isinstance(options.sourceOffsetRow, np.ndarray):
        sourceCoordY = options.sourceOffsetRow
    else:
        sourceCoordY = np.array(options.sourceOffsetRow, dtype=np.float32)
    if isinstance(options.sourceOffsetCol, np.ndarray):
        sourceCoordZ = options.sourceOffsetCol
    else:
        sourceCoordZ = np.array(options.sourceOffsetCol, dtype=np.float32)
    
    if sourceCoordX.size == 1:
        sourceCoordX = np.tile(sourceCoordX, options.nProjections)
    elif sourceCoordX.size != options.nProjections:
        sourceCoordX = np.tile(sourceCoordX, options.nProjections // sourceCoordX.size)
    if sourceCoordZ.size == 1:
        sourceCoordZ = np.tile(sourceCoordZ, options.nProjections)
    elif sourceCoordZ.size != options.nProjections:
        sourceCoordZ = np.tile(sourceCoordZ, options.nProjections // sourceCoordZ.size)
    if sourceCoordY.size == 1:
        sourceCoordY = np.tile(sourceCoordY, options.nProjections)
    elif sourceCoordY.size != options.nProjections:
        sourceCoordY = np.tile(sourceCoordY, options.nProjections // sourceCoordY.size)
    
    testi = np.concatenate((sourceCoordX, sourceCoordY)).T.reshape(2, 1, -1)
    sXY = np.squeeze(np.sum(R * np.transpose(testi, (1, 0, 2)), axis=1)).T
    
    if isinstance(options.sourceToCRot, np.ndarray):
        detCoordX = options.sourceToDetector - options.sourceToCRot
    else:
        detCoordX = np.array(options.sourceToDetector - options.sourceToCRot, dtype=np.float32, ndmin=1)
    detCoordY = 0.
    detCoordZ = 0.
    
    if isinstance(options.detOffsetCol, np.ndarray):
        if options.detOffsetCol.size > 0:
            detCoordZ = options.detOffsetCol
    else:
        detCoordZ = np.array(options.detOffsetCol, dtype=np.float32)
    if isinstance(options.detOffsetRow, np.ndarray):
        if options.detOffsetRow.size > 0:
            detCoordY = options.detOffsetRow
    else:
        detCoordY = np.array(options.detOffsetRow, dtype=np.float32)
    # Projection index on the last axis (as R and the tiling below expect), so that per-projection offsets work
    detCoordX = np.reshape(detCoordX, (1, 1, -1))
    detCoordY = np.reshape(detCoordY, (1, 1, -1))
    if detCoordX.size != sourceCoordX.size:
        detCoordX = np.tile(detCoordX, sourceCoordX.size // detCoordX.size)
    if detCoordY.size != sourceCoordY.size:
        detCoordY = np.tile(detCoordY, sourceCoordY.size // detCoordY.size)
    if detCoordZ.size != sourceCoordZ.size:
        detCoordZ = np.tile(detCoordZ, sourceCoordZ.size // detCoordZ.size)
    
    XY = np.squeeze(np.sum(R * np.concatenate((detCoordX, detCoordY), axis=1), axis=1)).T
    options.x = np.column_stack((sXY[:, 0], XY[:, 0]))
    options.y = np.column_stack((sXY[:, 1], XY[:, 1]))
    
    if sourceCoordZ.size == 1:
        options.z = np.column_stack((np.tile(sourceCoordZ, detCoordZ.size), np.reshape(detCoordZ, (-1, 1))))
    elif detCoordZ.size == 1:
        options.z = np.column_stack((np.reshape(sourceCoordZ, (-1, 1)), np.tile(detCoordZ, sourceCoordZ.size)))
    else:
        options.z = np.column_stack((sourceCoordZ, np.reshape(detCoordZ, (-1, 1))))
    if nBed > 1:
        # Step-and-shoot: the bed offset of each bed position is added to the z-coordinates of the projections of that bed
        options.z = options.z + np.repeat(bedOffset - bedOffset[-1] / 2, options.nProjections // nBed).reshape(-1, 1)
    if angles.size == options.nProjections:
        options.angles = angles.reshape(-1, 1)

def setCTCoordinates(options):
    """
    Sets all the necessary coordinates for CT. The functionality depends highly
    on the input parameters. If source/detector coordinates are manually input,
    they are only transformed to the correct format. Otherwise the coordinates
    themselves are computed.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Raises
    ------
    ValueError
        If invalid subset type.

    Returns
    -------
    None.

    """
    if options.subsets > 1 and options.subsetType < 8 and options.subsetType > 0:
        raise ValueError('Subset types < 8 with CT data are not yet supported in Python! Use custom detector coordinates instead or subset types >= 8.')
    if options.x.size == 0 or hasattr(options, 'coord'):
        CTDetSource(options)
        options.coord = True
        if np.size(options.z) / 2 > np.size(options.angles):
            if options.angles.shape[0] == 1:
                options.angles = np.reshape(options.angles, (-1, 1))
            options.angles = np.tile(options.angles, (options.z.shape[0] // options.angles.shape[0], 1))
    elif abs(options.offangle) > 0:
        R = np.array([[np.cos(options.offangle), -np.sin(options.offangle)],
                      [np.sin(options.offangle), np.cos(options.offangle)]])
        det = np.column_stack((options.x[:, 0], options.y[:, 0])).T
        sXY = np.dot(R, det).T
        det = np.column_stack((options.x[:, 1], options.y[:, 1])).T
        dXY = np.dot(R, det).T
        options.x = np.column_stack((sXY[:, 0], dXY[:, 0]))
        options.y = np.column_stack((sXY[:, 1], dXY[:, 1]))
    if options.x.size != options.nColsD * options.nRowsD * options.nProjections and options.uV.size <= 1 and not options.useHelical:
        options.uV = CTDetectorCoordinates(options.angles,options.pitchRoll)
        if np.ndim(options.uV) == 3 and options.uV.shape[2] > 1:
            options.uV = np.reshape(options.uV, (-1, 2))
    if options.flip_image:
        options.y = -options.y
        if options.uV.size > 0:
            options.uV[:,1] = -options.uV[:,1]
            if options.pitchRoll.size > 0 or (options.uV.ndim == 2 and options.uV.shape[1] == 6):
                options.uV[:,4] = -options.uV[:,4]
    if options.uV.size > 0:
        options.x = np.column_stack((options.x[:,0], options.y[:,0], options.z[:,0], options.x[:,1], options.y[:,1], options.z[:,1]))
        options.z = options.uV
    if options.pitchRoll.size > 0 or (options.uV.ndim == 2 and options.uV.shape[1] == 6):
        options.pitch = True
        # Scale by vector: the detector-row direction u (columns 0-2) by the
        # row pitch dPitchX and the detector-column direction v (columns 3-5)
        # by the column pitch dPitchY (setCTCoordinates.m).
        options.z[:, 0:3] *= options.dPitchX
        options.z[:, 3:6] *= options.dPitchY
    elif options.uV.size > 0:
        options.z[:,0] = options.z[:,0] * options.dPitchX
        options.z[:,1] = options.z[:,1] * options.dPitchX
    if options.useHelical:
        options.x = np.column_stack((options.x[:,0], options.y[:,0], options.z[:,0], options.x[:,1], options.y[:,1], options.z[:,1]))
        options.z = np.float32(options.angles)

def CTDetectorCoordinates(angles, pitchRoll = np.empty(0, dtype=np.float32)):
    """
    Computes the direction vectors for each projection based on the input data.

    Parameters
    ----------
    angles : NumPy array
        Projection angles.
    pitchRoll : NumPy array, optional
        The pitch/roll/yaw angles. The default is np.empty(0, dtype=np.float32).

    Returns
    -------
    uV : NumPy array
        The direction vectors of the panel pixels for each projection.

    """
    angles = np.asarray(angles).reshape(-1)
    if pitchRoll.size == 0:
        uV = np.column_stack((-np.sin(angles), np.cos(angles)))
    else:
        pitchRoll = np.asarray(pitchRoll).reshape(-1, 2)
        if pitchRoll.shape[0] not in (1, angles.size):
            raise ValueError('pitchRoll must contain one pitch/roll pair or one pair per projection')
        pitchRoll = np.broadcast_to(pitchRoll, (angles.size, 2))
        uV = np.column_stack(((-np.sin(angles) * np.cos(pitchRoll[:,0]) - np.cos(angles) * np.sin(pitchRoll[:,0]) * np.sin(pitchRoll[:,1])),
                             (np.cos(angles) * np.cos(pitchRoll[:,0]) - np.sin(angles) * np.sin(pitchRoll[:,0]) * np.sin(pitchRoll[:,1])),
                             (np.sin(pitchRoll[:,0]) * np.cos(pitchRoll[:,1])),
                             (np.sin(angles) * np.sin(pitchRoll[:,0]) - np.cos(angles) * np.cos(pitchRoll[:,0]) * np.sin(pitchRoll[:,1])),
                             (-(np.cos(angles) * np.sin(pitchRoll[:,0]) + np.sin(angles) * np.cos(pitchRoll[:,0]) * np.sin(pitchRoll[:,1]))),
                             (np.cos(pitchRoll[:,1]) * np.cos(pitchRoll[:,0]))))
    return uV


def offsetSqrtWeights(T, nRowsD, dPitchX):
    """
    Computes the square root of the offset (redundancy) weights at the detector pixel centers. These match the weights
    that the projector type 4 and 5 backprojection kernels apply when OFFSETSQRT is defined.

    Parameters
    ----------
    T : NumPy array
        The distance (mm) of the central ray from the row-0 edge of the detector for each projection (OffsetLimit).
    nRowsD : int
        The number of detector rows (the pixels along the offset direction).
    dPitchX : float
        The detector pixel size (mm) in the offset direction.

    Returns
    -------
    w : NumPy array
        The weights as a (number of projections, nRowsD) float32 array. In C order the detector row is the fastest changing index,
        as in the measurement data.

    """
    T = np.asarray(T, dtype=np.float64).ravel()
    koko = nRowsD * dPitchX
    px = np.tile((np.arange(nRowsD) + 0.5) / nRowsD, (T.size, 1))
    # The same flipping as in the kernels when the central ray is on the far half of the detector
    flip = T > koko / 2.
    px[flip] = np.abs(px[flip] - 1.)
    TT = np.where(flip, koko - T, T)[:, None]
    p = px * koko - TT
    w = np.where(p > TT, 1., np.where(p < -TT, 0., np.sin(np.pi * (p + TT) / (4. * TT))))
    return w.astype(np.float32)


def getCoordinates(options):   
    """
    Computes PET sinogram coordinates if not already input.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    x : NumPy array
        x-direction coordinates for detector/detector pairs.
    y : NumPy array
        y-direction coordinates for detector/detector pairs.
    z : NumPy array
        z-direction coordinates for detector/detector pairs.

    """
    expandLayerParameters(options)
    if isinstance(options.x, np.ndarray) and options.x.size > 1 and options.y.size > 1 and options.listmode == 0:
        if not(options.z.size == options.x.size) and options.z.size < options.nProjections:
            options.z = np.zeros(options.x.shape,dtype=np.float32)
        x = options.x
        y = options.y
        z = options.z
    else:
        if options.use_raw_data == 0:
            xp,yp = detectorCoordinates(options)
            if options.nLayers > 1:
                # Port of get_coordinates.m:64-82: build the sinogram (and
                # axial) coordinates separately for each of the nLayers^2
                # layer1/layer2 combinations, then concatenate.
                layerCombos = [(1, 1), (1, 2), (2, 1), (2, 2)]
                xList = []
                yList = []
                zList = []
                for kk in range(int(options.nLayers) ** 2):
                    xk, yk = sinogramCoordinates2D(options, xp, yp, layers=layerCombos[kk])
                    zk = sinogramCoordinates3D(options, layerCombos[kk])
                    xList.append(xk)
                    yList.append(yk)
                    zList.append(zk)
                x = np.concatenate(xList, axis=0)
                y = np.concatenate(yList, axis=0)
                z = np.concatenate(zList, axis=0)
                # The layer combination (block index) of each sinogram is stored as the third column of z so that it
                # follows the sinogram when the subsets are formed
                z = np.column_stack((z, np.concatenate([np.full(zk.shape[0], kk, dtype=z.dtype) for kk, zk in enumerate(zList)])))
            else:
                # Single-layer path: kept in its original order (z computed
                # after arc_correction/sampling below) so single-layer
                # results are unchanged by this fix.
                x, y = sinogramCoordinates2D(options, xp, yp)
                z = None

            if options.arc_correction:
                from omegatomo.util.arcCorrection import arc_correction
                x, y, options = arc_correction(options, False)
            if options.sampling > 1:
                from omegatomo.util.sampling import increaseSampling
                x, y, options = increaseSampling(options, x, y, False)

            # if options.arc_correction and ~options.precompute_lor
            #     [x, y, options] = arcCorrection(options, xp, yp, interpolateSinogram);
            # if options.sampling > 1 and ~options.precompute_lor
            #     [x, y, options] = increaseSampling(options, x, y, interpolateSinogram);
            if z is None:
                z = sinogramCoordinates3D(options)
                if not options.NSinos == options.TotSinos:
                    z = z[0:options.NSinos,:]
            x = np.column_stack((x[:,0], y[:,0], x[:,1], y[:,1]))
        else:
            if options.det_per_ring < options.det_w_pseudo:
                options.offangle = options.offangle / options.det_w_pseudo
                options.offangle = options.offangle * options.det_per_ring
            x, y = detectorCoordinates(options)
            if options.nLayers > 1:
                # Multi-layer: one block of det_w_pseudo detectors per layer (the loader's layerID * det_w_pseudo offset)
                x, y = _rawLayerDetectors(options, x, y)
            # if options.sampling_raw > 1 and ~options.precompute_lor
            #     [x, y, options] = increaseSampling(options, x, y, interpolateSinogram);
            # The pseudo ring slots are included in the axial coordinates and then removed (z(pseudot) = [] in MATLAB)
            pseudoPositions = _pseudoRingPositions(options)
            nPseudos = pseudoPositions.size
            z_length = float(options.rings + nPseudos) * options.cr_pz

            z = np.linspace(-(z_length / 2 - options.cr_pz / 2), z_length / 2 - options.cr_pz / 2, options.rings + nPseudos,dtype=np.float32)

            if nPseudos > 0:
                z = np.delete(z, pseudoPositions - 1)
            # Gaps between the axial blocks
            if len(options.ringGaps) > 0 and np.sum(options.ringGaps) > 0:
                # With layers that have a different number of axial crystals, the axial blocks have as many ring slots as the largest layer
                cpba = np.max(np.atleast_1d(options.cryst_per_block_axial))
                gaps = np.repeat(np.insert(np.cumsum(options.ringGaps), 0, 0), cpba)[:z.size]
                z = (z + gaps - np.sum(options.ringGaps) / 2).astype(np.float32)
            # Multi-layer: the rings of layer l are located at an offset of l * rings
            if options.nLayers > 1:
                z = _rawLayerRings(options, z)

            x = np.asfortranarray(np.vstack((x, y)))
    return x, y, z

def _pseudoRingPositions(options):
    """
    The 1-based positions of the pseudo rings among the rings + pseudo rings.
    options.pseudot is either the number of pseudo rings (as input by the
    user) or the positions of them (after projectorClass.addProjector has
    converted it, options.pseudotPositions = True). A pseudo ring is located
    after every cryst_per_block_axial rings (the largest axial block of the
    layers in multi-layer scanners).

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    positions : NumPy array
        The 1-based pseudo ring positions, empty if there are none.

    """
    pseudot = np.atleast_1d(np.asarray(options.pseudot)).ravel()
    if pseudot.size == 0 or np.sum(pseudot) <= 0:
        return np.empty(0, dtype=np.int64)
    if pseudot.size > 1 or getattr(options, 'pseudotPositions', False):
        return pseudot.astype(np.int64)
    axialBlock = int(np.max(np.atleast_1d(options.cryst_per_block_axial)))
    return (axialBlock + 1) * np.arange(1, int(pseudot[0]) + 1, dtype=np.int64)

def _rawLayerDetectors(options, xp, yp):
    """
    Raw/index-based detector coordinates of a multi-layer scanner. The
    coordinates of layer l are stored in a block of det_w_pseudo entries
    starting at l * det_w_pseudo, i.e. the same offset the list-mode loader
    adds to the transaxial detector index of a layer. A block contains the real
    detectors of the layer in the order of the loader's detector index, any
    padding (Inf) is moved to the end of the block.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    xp : NumPy array
        x-direction detector coordinates of all layers, with the Inf padding
        of the sinogram layout.
    yp : NumPy array
        y-direction detector coordinates of all layers, with the Inf padding
        of the sinogram layout.

    Returns
    -------
    x : NumPy array
        x-direction coordinates, nLayers * det_w_pseudo entries.
    y : NumPy array
        y-direction coordinates, nLayers * det_w_pseudo entries.

    """
    S = int(np.asarray(options.det_w_pseudo).ravel()[0])
    nLayers = int(options.nLayers)
    if xp.size < nLayers * S or S > int(np.asarray(options.det_per_ring).ravel()[0]):
        raise ValueError('Raw/index-based multi-layer detector coordinates are not supported with pseudo detectors!')
    x = np.full(nLayers * S, np.inf, dtype=xp.dtype)
    y = np.full(nLayers * S, np.inf, dtype=yp.dtype)
    for ll in range(nLayers):
        if ll < nLayers - 1:
            ind = slice(ll * S, (ll + 1) * S)
        else:
            ind = slice(ll * S, xp.size)
        xl = xp[ind]
        yl = yp[ind]
        valid = np.isfinite(xl)
        n = int(np.count_nonzero(valid))
        if n > S:
            raise ValueError('Too many detectors in layer ' + str(ll + 1) + '!')
        x[ll * S:ll * S + n] = xl[valid]
        y[ll * S:ll * S + n] = yl[valid]
    return x, y

def _rawLayerRings(options, z):
    """
    Raw/index-based ring coordinates of a multi-layer scanner. The coordinates
    of layer l are stored in a block of rings entries starting at l * rings,
    i.e. the same offset the list-mode loader adds to the ring number of a
    layer. With layers that have a different number of axial crystals
    (cryst_per_block_axial) the rings of each layer are obtained from
    sinogramCoordinates3D (which includes the gaps between the modules) and the
    real rings are followed by Inf padding up to rings. Otherwise all layers
    have the same axial positions.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    z : NumPy array
        The ring coordinates of one layer (equal layers).

    Returns
    -------
    z : NumPy array
        z-direction coordinates, nLayers * rings entries.

    """
    import copy
    nLayers = int(options.nLayers)
    cpba = np.atleast_1d(np.asarray(options.cryst_per_block_axial)).ravel()
    if cpba.size > 1 and cpba[0] != cpba[1]:
        S = int(np.asarray(options.rings).ravel()[0])
        # The first rings rows of the second column of the span 1 coordinates are the axial positions of the rings
        # of the second LOR end (the layer given by the second element of layers)
        opts = copy.copy(options)
        opts.span = 1
        zOut = np.full(nLayers * S, np.inf, dtype=np.float32)
        for ll in range(nLayers):
            zl = sinogramCoordinates3D(opts, (ll + 1, ll + 1))[:S, 1]
            zl = zl[np.isfinite(zl)]
            if zl.size > S:
                raise ValueError('Too many rings in layer ' + str(ll + 1) + '!')
            zOut[ll * S:ll * S + zl.size] = zl
        return zOut
    return np.tile(z, nLayers)

def getCoordinatesSPECT(options: proj.projectorClass) -> Tuple[np.ndarray, np.ndarray]: # TODO this function
    n1: int = len(options.angles)
    n2: int = len(options.radiusPerProj)
    n3: int = len(options.swivelAngles)
    assert (n1 == n2) and (n2 == n3), "The amount of angles, radii and swivel angles have to be equal."

    nProjections: int = n1

    x: np.ndarray = np.zeros((6, nProjections), dtype=np.float32)
    z: np.ndarray = np.zeros((2, nProjections), dtype=np.float32)

    # Vectorized over projections; per-element formulas kept identical to the
    # former per-ii loop (np.asarray is a no-op for existing ndarrays, so
    # this changes nothing numerically, only removes the Python-level loop).
    #
    # NumPy's classic (pre-NEP50) value-based promotion treats a Python
    # float/int combined with a bare numpy float32 SCALAR as a real
    # float64 upcast (both operands cast to float64 before the op), but
    # the same Python float/int combined with a float32 ARRAY keeps
    # float32 (value-based casting only kicks in for arrays, regardless of
    # the *other* operand's own dtype/precision). The original per-ii loop
    # indexed float32 scalars out of options.radiusPerProj/angles/
    # swivelAngles, so every term mixing one of those scalars with a plain
    # Python float/int (r2, the colD+0.5*colLxy shift, and the "+90" in the
    # z formula) was silently upcast to float64 -- with the float32
    # trig result widened losslessly to float64 first -- before being
    # stored back into the float32 x/z arrays. That is reproduced here by
    # explicitly widening the (still float32-computed) trig array to
    # float64 before multiplying, so the vectorized path matches
    # bit-for-bit instead of picking up float32-array value-based casting.
    r1: np.ndarray = np.asarray(options.radiusPerProj)
    r2: float = options.CORtoDetectorSurface

    alpha1: np.ndarray = np.asarray(options.angles)
    alpha2: np.ndarray = np.asarray(options.swivelAngles)

    x[0, :] = r1 * np.cos(np.deg2rad(alpha1)) + r2 * np.cos(np.deg2rad(alpha2)).astype(np.float64)
    x[1, :] = r1 * np.sin(np.deg2rad(alpha1)) + r2 * np.sin(np.deg2rad(alpha2)).astype(np.float64)
    x[2, :] = 0

    # Match MATLAB: the central collimator point lies at the transaxial hole's midpoint.
    colShift = options.colD + 0.5 * options.colLxy
    x[3, :] = x[0, :] + colShift * np.cos(np.deg2rad(alpha2)).astype(np.float64)
    x[4, :] = x[1, :] + colShift * np.sin(np.deg2rad(alpha2)).astype(np.float64)
    x[5, :] = 0

    alpha2_shifted = alpha2.astype(np.float64) + 90
    z[0, :] = np.cos(np.deg2rad(alpha2_shifted))
    z[1, :] = np.sin(np.deg2rad(alpha2_shifted))

    if options.flipImageX:  # Horizontal
        x[0, :] = -x[0, :]
        x[3, :] = -x[3, :]
        z[0, :] = -z[0, :]

    if options.flipImageY: # Vertical
        x[1, :] = -x[1, :]
        x[4, :] = -x[4, :]
        z[1, :] = -z[1, :]

    return np.asfortranarray(x), np.asfortranarray(z)
    
def detectorCoordinates(options):
    """
    Transaxial PET coordinates. This function mainly just calls the below one 
    with specific options. Also, the detector space rotation is done here if
    selected.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.

    Returns
    -------
    x : NumPy array
        x-direction coordinates for detector/detector pairs.
    y : NumPy array
        y-direction coordinates for detector/detector pairs.

    """
    from omegatomo.util.matlabRound import matlabRound
    expandLayerParameters(options)
    cr_p = options.cr_p
    diameter = options.diameter
    if isinstance(options.cryst_per_block, np.ndarray):
        cryst_per_block = options.cryst_per_block[0].item()
    else:
        cryst_per_block = options.cryst_per_block
    blocks_per_ring = options.blocks_per_ring
    x = 0
    y = 0

    DOI = options.DOI

    transaxial_multip = options.transaxial_multip

    diameter = diameter + DOI * 2

    # Length (within the Inf-padded, pseudo-inclusive "xp"/"yp" array) of
    # the layer-1 segment, used below to split the array back into its two
    # layers for the offangle circshift (detector_coordinates.m:134-144).
    # Only meaningful when options.nLayers > 1.
    koko = None
    usePseudo = options.det_w_pseudo > options.det_per_ring
    if usePseudo and options.nLayers < 2:

        xp,yp = computeCoordinates(options, blocks_per_ring, transaxial_multip,cryst_per_block, diameter, cr_p, True)
        x = xp
        y = yp

    elif options.nLayers > 1:
        # Port of detector_coordinates.m:77-115 (multi-layer PET). MATLAB
        # returns both a trimmed "x"/"y" (Inf-padding rows removed) and a
        # pseudo-inclusive "xp"/"yp" (Inf padding kept). Every Python caller
        # of this function uses only the "xp"/"yp" variant (matching
        # get_coordinates.m's "[~, ~, xp, yp] = detector_coordinates(...)"),
        # so only that variant -- with the Inf placeholders kept -- is built
        # and returned here.
        def _cpb(idx):
            v = options.cryst_per_block
            return v[idx].item() if isinstance(v, np.ndarray) else v[idx]
        cpb1 = _cpb(0)
        cpb2 = _cpb(1)
        # Both layers are mapped into blocks of blockSize detectors as in the loader: the block size including the pseudo
        # detectors when they are used, otherwise the block size of the layer with the most crystals per block. The detectors
        # that a layer does not have are located at the end of each block (Inf)
        nBlocksRing = int(blocks_per_ring * transaxial_multip)
        if usePseudo:
            detWPseudo = int(np.asarray(options.det_w_pseudo).ravel()[0])
            blockSize = detWPseudo // nBlocksRing
            if blockSize * nBlocksRing != detWPseudo or blockSize < max(cpb1, cpb2) + 1:
                raise ValueError('det_w_pseudo (' + str(detWPseudo) + ') has to be a multiple of the number of blocks per ring (' + str(nBlocksRing) + ') with at least one pseudo detector per block!')
        else:
            blockSize = max(cpb1, cpb2)
        x1,y1 = computeCoordinates(options, blocks_per_ring, transaxial_multip, cpb1, diameter, cr_p, usePseudo)
        x1,y1 = _padLayerBlocks(x1, y1, cpb1 + int(usePseudo), blockSize, nBlocksRing)
        # The second layer starts at the inner face of the second layer, i.e. the inner diameter of the first layer plus the
        # thickness of the first layer. The DOI (already included in diameter) is added only once.
        diameter = diameter + options.crystH[0] * 2
        x2,y2 = computeCoordinates(options, blocks_per_ring, transaxial_multip, cpb2, diameter, cr_p, usePseudo)
        x2,y2 = _padLayerBlocks(x2, y2, cpb2 + int(usePseudo), blockSize, nBlocksRing)
        koko = x1.size
        # xp = [x1;x2]; yp = [y1;y2]; (detector_coordinates.m:110-111)
        x = np.concatenate((x1, x2))
        y = np.concatenate((y1, y2))
    else:
        x,y = computeCoordinates(options, blocks_per_ring, transaxial_multip,cryst_per_block, diameter, cr_p, False)

    if options.flip_image:
        # The ring is mirrored while the block structure is kept: the real detectors are reversed, but the pseudo detector
        # and the Inf padding of each block stay at the end of the block. Each layer is flipped separately so that the layer
        # order is preserved.
        nBlocksRing = int(blocks_per_ring * transaxial_multip)
        if options.nLayers > 1 and koko is not None:
            x = np.concatenate((_flipRing(x[:koko], nBlocksRing, cpb1, usePseudo), _flipRing(x[koko:], nBlocksRing, cpb2, usePseudo)))
            y = np.concatenate((_flipRing(y[:koko], nBlocksRing, cpb1, usePseudo), _flipRing(y[koko:], nBlocksRing, cpb2, usePseudo)))
        else:
            x = _flipRing(x, nBlocksRing, cryst_per_block, usePseudo)
            y = _flipRing(y, nBlocksRing, cryst_per_block, usePseudo)
    if not options.offangle == 0:
        if options.det_w_pseudo > options.det_per_ring:
            # The pseudo-inclusive array is rolled together with its pseudo
            # gaps. Unless the roll is a whole number of pseudo-inclusive
            # blocks, the gaps no longer match the pseudo slots of the data.
            blockSizePseudo = int(round(float(options.det_w_pseudo) / blocks_per_ring))
            if blockSizePseudo > 0 and int(matlabRound(options.offangle)) % blockSizePseudo != 0:
                warnings.warn('offangle (' + str(options.offangle) + ') is not a multiple of the block size including pseudo detectors (' + str(blockSizePseudo) + '). The detector coordinates are rotated together with the pseudo-detector gaps, so the gaps no longer align with the measured data and the geometry is distorted. Use a multiple of ' + str(blockSizePseudo) + ' for exact results.')
        if options.nLayers > 1 and koko is not None:
            x1 = np.roll(x[:koko], int(matlabRound(options.offangle)))
            x2 = np.roll(x[koko:], int(matlabRound(options.offangle)))
            x = np.concatenate((x1, x2))
            y1 = np.roll(y[:koko], int(matlabRound(options.offangle)))
            y2 = np.roll(y[koko:], int(matlabRound(options.offangle)))
            y = np.concatenate((y1, y2))
        else:
            x = np.roll(x, int(matlabRound(options.offangle)))
            y = np.roll(y, int(matlabRound(options.offangle)))
    return x, y

def _flipRing(v, nBlocks, nCryst, usePseudo):
    """
    Mirrors the detector ring of one layer (flip_image) while keeping the block
    structure. v has nBlocks blocks of equal size, each block starting with
    nCryst real detectors followed by the pseudo detector (if usePseudo) and the
    Inf padding (if the block is larger). The blocks and the real detectors
    within them are reversed, while the pseudo detector (a gap coordinate) and
    the Inf padding stay at the end of each block. Without a pseudo detector
    and padding this is the plain reversal.

    Parameters
    ----------
    v : NumPy array
        Coordinates of one layer, nBlocks blocks of equal size.
    nBlocks : int
        Number of blocks per transaxial ring.
    nCryst : int
        The number of real crystals at the start of each block.
    usePseudo : bool
        True if each block has a pseudo detector after the real crystals.

    Returns
    -------
    v : NumPy array
        The mirrored coordinates.

    """
    nPseudo = int(bool(usePseudo))
    blockSize = v.size // nBlocks
    nSlots = int(nCryst) + nPseudo
    if nSlots == blockSize:
        return np.roll(np.flip(v), -nPseudo)
    blocks = v.reshape(nBlocks, blockSize).copy()
    blocks[:, :nSlots] = _flipRing(blocks[:, :nSlots].ravel(), nBlocks, nCryst, usePseudo).reshape(nBlocks, nSlots)
    return blocks.ravel()

def _padLayerBlocks(x, y, slots, blockSize, nBlocks):
    """
    Maps the detector coordinates of one layer into blocks of blockSize detectors
    (the same mapping as in the list-mode loader). The slots of each block that
    the layer does not have are set to Inf and located at the end of the block.

    Parameters
    ----------
    x : NumPy array
        x-direction coordinates of the layer, slots detectors per block.
    y : NumPy array
        y-direction coordinates of the layer, slots detectors per block.
    slots : int
        The number of detectors (including pseudo detectors) per block in the layer.
    blockSize : int
        The common number of detectors per block.
    nBlocks : int
        Number of blocks per transaxial ring.

    Returns
    -------
    x, y : NumPy arrays
        Coordinates with nBlocks * blockSize entries. The input is returned as such if the layer has no missing slots.

    """
    if slots >= blockSize:
        return x, y
    xOut = np.full((nBlocks, blockSize), np.inf, dtype=x.dtype)
    yOut = np.full((nBlocks, blockSize), np.inf, dtype=y.dtype)
    xOut[:, :slots] = x.reshape(nBlocks, slots)
    yOut[:, :slots] = y.reshape(nBlocks, slots)
    return xOut.ravel(), yOut.ravel()

def _transaxialGapsFor(options, cryst_per_block):
    """
    Returns the transaxial gaps (options.transaxialGaps) that apply to a block
    with cryst_per_block crystals, or None if there are no gaps (or the gaps
    were given for a different number of crystals per block, e.g. the other
    layer of a multi-layer scanner).
    """
    gaps = getattr(options, 'transaxialGaps', None)
    if gaps is None:
        return None
    gaps = np.asarray(gaps, dtype=np.float64).ravel()
    if gaps.size == 0 or not np.any(gaps):
        return None
    if gaps.size != int(cryst_per_block) - 1:
        if getattr(options, 'nLayers', 1) > 1:
            return None
        raise ValueError('options.transaxialGaps has to contain cryst_per_block - 1 = ' + str(int(cryst_per_block) - 1) + ' elements (one gap after each crystal of a block except the last) or be empty, but it has ' + str(gaps.size) + ' elements!')
    return gaps

def computeCoordinates(options, blocks_per_ring, transaxial_multip, cryst_per_block, diameter, cr_p, usePseudo, transaxialGaps=None, firstBlockAngle=None):
    """
    Transaxial PET coordinates.

    The detector ring is a regular polygon with N = blocks_per_ring *
    transaxial_multip flat facets (blocks). The front face of each block is at
    the perpendicular distance diameter / 2 from the center, i.e. diameter is
    the distance between two opposing (parallel) block faces. The normal of
    facet 0 is at the angle firstBlockAngle (default 0, i.e. facet 0 is
    centered on the +x axis) and the facets follow each other counter-clockwise
    (increasing angle). The crystals of a block are placed at the pitch cr_p
    along the facet, centered on the facet, with the first crystal of block 0
    having the smallest y coordinate.

    Coordinate system: the origin is at the scanner center and z is the scanner
    axis. +x is the direction of the image's first dimension (Nx, the row
    direction) and +y the direction of its second dimension (Ny, the column
    direction); angles are counter-clockwise, i.e. from +x towards +y. With
    firstBlockAngle = 0 the center of block 0 is at (x, y) = (diameter / 2, 0)
    (the DOI is added to the radius) and its crystals run towards +y. The angle
    is applied before offangle (detector renumbering) and before flip_image.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    blocks_per_ring : int
        Number of blocks per transaxial ring.
    transaxial_multip : int
        If sub-blocks are present the number of those.
    cryst_per_block : int
        The number of crystals per block.
    diameter : float
        Diameter of the bore, measured between two opposing block faces.
    cr_p : float
        Crystal pitch/size in transaxial direction.
    usePseudo : bool
        True if pseudo detectors are present, False otherwise. A pseudo
        detector is placed one cr_p after the last crystal of each block.
    transaxialGaps : array_like, optional
        Extra spacing (mm) after crystal j of each block, cryst_per_block - 1
        elements. The block stays centered on its facet. The default is None,
        in which case options.transaxialGaps is used (if present).
    firstBlockAngle : float, optional
        Angle (degrees, counter-clockwise from the +x axis, i.e. from the
        direction of the image's first dimension towards its second) of the
        normal of the first block (facet 0). The default is None, in which case
        options.firstBlockAngle is used (if present, otherwise 0).

    Returns
    -------
    x : NumPy array
        x-direction coordinates for detector/detector pairs.
    y : NumPy array
        y-direction coordinates for detector/detector pairs.

    """
    nBlocks = int(blocks_per_ring * transaxial_multip)
    nCryst = int(cryst_per_block)
    if firstBlockAngle is None:
        firstBlockAngle = getattr(options, 'firstBlockAngle', 0.)
    firstBlockAngle = float(np.asarray(firstBlockAngle).ravel()[0]) if np.size(firstBlockAngle) > 0 else 0.
    if transaxialGaps is None:
        gaps = _transaxialGapsFor(options, nCryst)
    else:
        gaps = np.asarray(transaxialGaps, dtype=np.float64).ravel()
        if gaps.size == 0:
            gaps = None
        elif gaps.size != nCryst - 1:
            raise ValueError('transaxialGaps has to contain cryst_per_block - 1 = ' + str(nCryst - 1) + ' elements, but it has ' + str(gaps.size) + ' elements!')

    # Tangential position of each crystal along the facet, centered on the facet
    t = (np.arange(nCryst, dtype=np.float64) - (nCryst - 1) / 2.) * cr_p
    if gaps is not None:
        t = t + np.concatenate((np.zeros(1), np.cumsum(gaps))) - np.sum(gaps) / 2.
    if usePseudo:
        # One pseudo detector, one cr_p after the last crystal
        t = np.append(t, t[-1] + cr_p)

    # Facet normal angles (facet 0 at firstBlockAngle)
    theta = 2. * np.pi * np.arange(nBlocks, dtype=np.float64) / nBlocks + np.radians(firstBlockAngle)
    c = np.cos(theta)[:, None]
    s = np.sin(theta)[:, None]
    R = diameter / 2.
    x = (R * c - t[None, :] * s).ravel().astype(np.float32)
    y = (R * s + t[None, :] * c).ravel().astype(np.float32)
    return x, y

def formDetectorIndices( det_w_pseudo, nLayers = 1, crystN = 0):
    """
    For raw data only. Note used at the moment.

    Parameters
    ----------
    det_w_pseudo : int
        Number of detectors per transaxial ring, including pseudos.
    nLayers : int, optional
        Number of crystal layers. The default is 1.
    crystN : int, optional
        DESCRIPTION. The default is 0.

    Returns
    -------
    L : NumPy array
        Detector indices.

    """
    L = np.zeros((det_w_pseudo*(det_w_pseudo+1)//2, 2), dtype=np.int32)
    jh = 0
    for kk in range(1, det_w_pseudo + 1):
        L[jh:(jh + det_w_pseudo - kk + 1), :] = np.column_stack((np.repeat(kk, det_w_pseudo - (kk - 1)), np.arange(kk, det_w_pseudo + 1)))
        jh += det_w_pseudo - kk + 1
    L = L[~np.all(L == 0, axis=1)]
    
    if nLayers > 1:
        temp = np.arange(crystN, det_w_pseudo + 1, crystN)
        L = L[~np.isin(L[:, 0], temp)]
        L = L[~np.isin(L[:, 1], temp)]
    return L
        
def _fillMissing2D(a):
    """
    Linearly interpolate NaN entries of a 2-D array from their non-NaN
    neighbours. Mirrors MATLAB's fillmissing2(A,'linear') (with a
    fillmissing/fillVal fallback), used by sinogram_coordinates_2D.m to fill
    mashed sinogram bins that never received a directly-computed LOR.
    Entries outside the convex hull of the known samples (which plain linear
    interpolation cannot reach) fall back to nearest-neighbour
    extrapolation, matching fillmissing2's behaviour at the array boundary.

    Parameters
    ----------
    a : NumPy array
        2-D array possibly containing NaN entries.

    Returns
    -------
    NumPy array
        Copy of ``a`` with NaN entries filled.

    """
    from scipy.interpolate import griddata
    mask = ~np.isnan(a)
    if np.all(mask) or not np.any(mask):
        return a
    rows, cols = np.indices(a.shape)
    points = np.column_stack((rows[mask], cols[mask]))
    values = a[mask]
    missing = np.column_stack((rows[~mask], cols[~mask]))
    filled = griddata(points, values, missing, method='linear')
    stillMissing = np.isnan(filled)
    if np.any(stillMissing):
        filled[stillMissing] = griddata(points, values, missing[stillMissing], method='nearest')
    out = a.copy()
    out[~mask] = filled
    return out

def sinogramCoordinates2D(options, x, y, nLayers = 1, layers = (1, 1)):
    """
    Computes the transaxial sinogram coordinates using the input detector
    coordinates.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    x : NumPy array
        x-direction coordinates for detector/detector pairs.
    y : NumPy array
        y-direction coordinates for detector/detector pairs.
    nLayers : TYPE, optional
        DESCRIPTION. The default is 1.
    layers : tuple, optional
        The crystal layer combination (layer1, layer2) selecting, for
        multi-layer PET, which half of the (pseudo-inclusive) input x/y
        arrays each end of the LOR is taken from (1 = first det_w_pseudo
        entries, 2 = the remaining entries). The default is (1, 1), i.e.
        both ends from the (only) layer, matching single-layer PET.

    Returns
    -------
    x : NumPy array
        x-direction coordinates for sinogram bins.
    y : NumPy array
        y-direction coordinates for sinogram bins.

    """
    expandLayerParameters(options)
    det_w_pseudo = options.det_w_pseudo
    Nang = options.Nang
    Ndist = options.Ndist
    mashing = 1
    # Determine the possible mashing factor
    if Nang < options.det_w_pseudo//2:
        mashing = options.det_w_pseudo // Nang // 2
        Nang = Nang * mashing
    
    
    ## 2D coordinates
    
    # Determine the sinogram indices for each of the LOR
    
    # Form the detector vector pair
    if isinstance(options.cryst_per_block, np.ndarray):
        L = formDetectorIndices(det_w_pseudo, nLayers, options.cryst_per_block[0].item())
    else:
        L = formDetectorIndices(det_w_pseudo, nLayers, options.cryst_per_block)
    
    L = L - 1
    
    xa = np.max(L,1)
    ya = np.min(L,1)
    
    # Angle
    j = ((xa + ya + det_w_pseudo //2 + 1) % det_w_pseudo) // 2
    
    b = j + det_w_pseudo // 2;
    
    # Distance
    i = np.abs(xa - ya - det_w_pseudo // 2)
    for kk in range(len(ya)):
        if (ya[kk] < j[kk]) or (b[kk] < xa[kk]):
            i[kk] = -i[kk]
    
    # The sinogram corners need to the swapped
    swap = np.logical_or((j * 2) < -i, i <= ((j - det_w_pseudo // 2) * 2))
    L3 = L[swap,0]
    L[swap,0] = L[swap,1]
    L[swap,1] = L3
    
    # Determine the accepted LORs (distances that are within the predefined
    # value)
    if Ndist % 2 == 0:
        accepted_lors = np.logical_and(i <= (Ndist//2 + min(0,options.ndist_side)), i >= (-Ndist//2 + max(0,options.ndist_side)))
    else:
        accepted_lors = np.logical_and(i <= Ndist//2, i >= -(Ndist//2))
    
    j = j // (det_w_pseudo // 2 // Nang)
    
    i = i[accepted_lors]
    j = j[accepted_lors]
    if np.min(i) < 0:
        i = i + np.abs(np.min(i))
    
    L = L[accepted_lors,:]

    # Select the layer-specific detector sub-array for each end of the LOR
    # (sinogram_coordinates_2D.m:134-155). layers == (1,1) (the default)
    # reproduces the previous single-layer behaviour exactly, since x/y then
    # equal their own "layer 1" slice.
    layer1, layer2 = layers
    if layer1 == 1:
        x1_ = x[:det_w_pseudo]
        y1_ = y[:det_w_pseudo]
    else:
        x1_ = x[det_w_pseudo:]
        y1_ = y[det_w_pseudo:]
    if layer2 == 1:
        x2_ = x[:det_w_pseudo]
        y2_ = y[:det_w_pseudo]
    else:
        x2_ = x[det_w_pseudo:]
        y2_ = y[det_w_pseudo:]

    xx1 = x1_[L[:,0]]
    yy1 = y1_[L[:,0]]
    xx2 = x2_[L[:,1]]
    yy2 = y2_[L[:,1]]

    ##

    x = np.zeros((Ndist, Nang),dtype=np.float32,order='F')
    y = np.zeros((Ndist, Nang),dtype=np.float32,order='F')
    x2 = np.zeros((Ndist, Nang),dtype=np.float32,order='F')
    y2 = np.zeros((Ndist, Nang),dtype=np.float32,order='F')
    np.add.at(x, (i, j), xx1)
    np.add.at(y, (i, j), yy1)
    np.add.at(x2, (i, j), xx2)
    np.add.at(y2, (i, j), yy2)

    # If mashing is present, combine the coordinates
    if mashing > 1:
        # MATLAB (sinogram_coordinates_2D.m:160-190) aggregates each bin
        # with the mean (not the sum) when mashing is present, and fills any
        # bin that never received a directly-computed LOR (NaN, via
        # accumarray's fill value) with a linear interpolation from its
        # neighbours, before the mashing block-reduce below.
        count = np.zeros((Ndist, Nang), dtype=np.float64)
        np.add.at(count, (i, j), 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            x = np.where(count > 0, x / count, np.nan).astype(np.float32)
            y = np.where(count > 0, y / count, np.nan).astype(np.float32)
            x2 = np.where(count > 0, x2 / count, np.nan).astype(np.float32)
            y2 = np.where(count > 0, y2 / count, np.nan).astype(np.float32)
        if np.any(np.isnan(x)):
            x = _fillMissing2D(x)
            y = _fillMissing2D(y)
            x2 = _fillMissing2D(x2)
            y2 = _fillMissing2D(y2)
        from skimage.measure import block_reduce
        # Compute the mean coordinates
        x = block_reduce(x, block_size=(1,mashing), func=np.mean)
        y = block_reduce(y, block_size=(1,mashing), func=np.mean)
        x2 = block_reduce(x2, block_size=(1,mashing), func=np.mean)
        y2 = block_reduce(y2, block_size=(1,mashing), func=np.mean)
        
        j = j // mashing
    
    x = np.column_stack((x.ravel('F'), x2.ravel('F')))
    y = np.column_stack((y.ravel('F'), y2.ravel('F')))
    return x, y
    
def _planesPerBlock(options):
    """
    Number of sinogram planes of one layer combination (span > 1). With multiple
    layers options.TotSinos may include all nLayers**2 layer combinations, the
    number of planes of one combination is then the sum of the segment table.
    """
    if options.nLayers > 1:
        return int(np.sum(options.segment_table))
    return int(options.TotSinos)

def _unequalLayerRings(options, layer, maxZ):
    """
    Axial ring positions of one layer of a multi-layer scanner whose layers have
    a different number of axial crystals (cryst_per_block_axial). The ring
    slots of every axial block are as many as in the layer with the most
    crystals, the layers with fewer crystals are centered in the block and have
    a pseudo ring (Inf) at the end of the block. This is the same ring numbering
    as the loader uses (the module number is added to the ring number of the
    layers with fewer axial crystals).

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    layer : int
        The layer (1 or 2).
    maxZ : float
        The axial length used for centering the coordinates.

    Returns
    -------
    z : Numpy array
        Axial positions of the rings (options.rings entries).

    """
    cr_pz = options.cr_pz
    rings = int(options.rings)
    cpba = np.atleast_1d(np.asarray(options.cryst_per_block_axial)).ravel().astype(np.int64)
    M = int(np.max(cpba))
    n = int(cpba[layer - 1])
    s = np.arange(rings)
    z = (s + (M - n) / 2.) * cr_pz
    if len(options.ringGaps) > 0 and np.sum(options.ringGaps) > 0:
        # Gaps between the axial blocks
        gaps = np.repeat(np.insert(np.cumsum(options.ringGaps), 0, 0), M)
        z = z + gaps[:rings]
    z[(s % M) >= n] = np.inf
    return z - (maxZ / 2 - cr_pz)

def _unequalLayerCoordinates3D(options, layer1, layer2, maxZ):
    """
    Axial sinogram coordinates of a multi-layer scanner whose layers have a
    different number of axial crystals. Every sinogram plane is the mean of the
    ring pairs (existing rings of the two layers only) that the loader places
    into the plane: the first ring (first column) is the ring of the first
    detector of the sinogram and the second ring that of the second detector.
    The planes that contain no ring pairs are Inf.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    layer1 : int
        The layer of the first detector.
    layer2 : int
        The layer of the second detector.
    maxZ : float
        The axial length used for centering the coordinates.

    Returns
    -------
    z : Numpy array
        Axial sinogram coordinates.

    """
    rings = int(options.rings)
    zA = _unequalLayerRings(options, layer1, maxZ)
    zB = _unequalLayerRings(options, layer2, maxZ)
    a, b = np.meshgrid(np.arange(rings), np.arange(rings), indexing='ij')
    a = a.ravel()
    b = b.ravel()
    if options.span > 1:
        span = int(options.span)
        half = span // 2
        seg = np.cumsum(np.asarray(options.segment_table).ravel()).astype(np.int64)
        nPlanes = _planesPerBlock(options)
        # The same plane index as in the loader (saveSinogram.h)
        erotus = b - a
        summa = a + b
        ae = np.abs(erotus)
        k = (ae + half) // span
        kk = np.clip(k - 1, 0, None)
        valid = (ae <= int(options.ring_difference)) & (2 * kk + 1 < seg.size)
        off = np.where(erotus < 0, seg[np.clip(2 * kk, 0, seg.size - 1)], seg[np.clip(2 * kk + 1, 0, seg.size - 1)])
        P = np.where(ae <= half, summa, summa - (half * (2 * k - 1) + k) + off)
    else:
        nPlanes = rings ** 2
        P = a * rings + b
        valid = np.ones(P.shape, dtype=bool)
    valid = valid & np.isfinite(zA[a]) & np.isfinite(zB[b]) & (P >= 0) & (P < nPlanes)
    P = P[valid]
    count = np.bincount(P, minlength=nPlanes)
    populated = count > 0
    z = np.full((nPlanes, 2), np.inf)
    z[populated, 0] = np.bincount(P, weights=zA[a[valid]], minlength=nPlanes)[populated] / count[populated]
    z[populated, 1] = np.bincount(P, weights=zB[b[valid]], minlength=nPlanes)[populated] / count[populated]
    return z

def sinogramCoordinates3D(options, layers = (1,1)):
    """
    Same as above, but for axial coordinates.

    Parameters
    ----------
    options : class object
        OMEGA class object used to contain all the necessary data.
    layers : tuple, optional
        The crystal layer combinations. The default is (1,1).

    Returns
    -------
    z : Numpy array
        Axial sinogram coordinates.

    """
    import math
    expandLayerParameters(options)
    layer1 = layers[0]
    layer2 = layers[1]
    cr_pz = options.cr_pz
    Nz = options.rings * 2 - 1
    
    if len(options.ringGaps) > 0 and np.sum(options.ringGaps) > 0:
        z_length = float(options.rings + 1) * cr_pz + np.sum(options.ringGaps)
    else:
        z_length = float(options.rings + 1) * cr_pz
    
    # The unequal-layer extension (maxZ = z_length + cr_pz * (linear_multip - 1)) is disabled in
    # sinogram_coordinates_3D.m; with it the axial coordinates are shifted by a constant vs. MATLAB/GATE
    maxZ = z_length

    if options.nLayers > 1 and options.cryst_per_block_axial[0] != options.cryst_per_block_axial[1]:
        # Layers with a different number of axial crystals: each layer has its own ring positions
        return _unequalLayerCoordinates3D(options, layer1, layer2, maxZ)

    # Compute the 3D coordinates
    if options.span > 1:
        # The ring step is exactly cr_pz, the gaps between the axial blocks are added below
        z = np.linspace(cr_pz, float(options.rings + 1) * cr_pz + cr_pz, options.rings + 2)
        z = z[:options.rings]
        # if len(options.ringGaps) > 0 and np.sum(options.ringGaps) > 0:
        #     z = np.linspace(cr_pz, z_length + cr_pz, options.rings + 2 + len(options.ringGaps))
        # else:
        #     z = np.linspace(cr_pz, z_length + cr_pz, options.rings + 2)
        
        if len(options.ringGaps) > 0 and np.sum(options.ringGaps) > 0:
            gaps = np.cumsum(options.ringGaps)
            cpba = int(np.atleast_1d(options.cryst_per_block_axial)[0])
            for kk in range(1, int(options.rings / cpba)):
                start_idx = cpba * kk
                end_idx = cpba * (kk + 1)
                z[start_idx:end_idx] = z[start_idx:end_idx] + gaps[kk - 1]
            # z = z[:options.rings + len(options.ringGaps)]
            # z = np.delete(z, options.ringGaps + 1)
        # else:
        #     z = z[:options.rings]
        
        z -= maxZ / 2
        ringsp = options.rings
        z_ring = np.zeros((options.rings, options.rings, 2))
        
        z = np.reshape(z, (-1, 1))
        # Create ring combinations
        z_ring[:,:,0] = np.tile(z, (1, options.rings))
        z_ring[:,:,1] = np.tile(z.T, (options.rings, 1))
        z_ring = z_ring.reshape(options.rings * options.rings, 2)
        # One segment (a pair of the negative and positive ring differences) for every entry pair of the segment table,
        # i.e. the planes follow the table of the loader also when it extends beyond the ring difference
        kkj = (math.ceil(options.span / 2) + options.span * np.arange(len(options.segment_table) // 2)).astype(int)
        
        offset2 = np.cumsum(options.segment_table)
        
        # Perpendicular rings
        totSinos = _planesPerBlock(options)
        z = np.zeros((totSinos, 2))
        z[:Nz+1:2, 0] = z_ring[::ringsp + 1, 0]
        z[:Nz+1:2, 1] = z_ring[::ringsp + 1, 1]
        mean_jh = np.zeros(totSinos)
        mean_jh[:Nz + 1:2] = 1
        
        # Then the detectors on adjacent rings
        for jh in range(0, int(np.floor(options.span / 2))):
            apu = z_ring[((jh + 1) * ringsp)::ringsp + 1, 0]
            apu2 = z_ring[(jh + 1):((ringsp - jh - 1) * ringsp):ringsp + 1, 0]
            z[jh + 1:offset2[0] - jh:2, 0] = z[jh + 1:offset2[0] - jh:2, 0] + apu + apu2
            apu = z_ring[((jh + 1) * ringsp)::ringsp + 1, 1]
            apu2 = z_ring[(jh + 1):((ringsp - jh - 1) * ringsp):ringsp + 1, 1]
            z[jh + 1:offset2[0] - jh:2, 1] = z[jh + 1:offset2[0] - jh:2, 1] + apu + apu2
            loc2 = np.isin(np.arange(0, Nz), np.arange(jh + 1,offset2[0] - jh, 2))
            loc = np.full(len(mean_jh), False)
            loc[:len(loc2)] = loc2
            mean_jh[loc] += 2
        
        # Lastly the rest of the detectors with the amount of combined LORs
        # specified with the span value
        for ih in range(1, int(len(options.segment_table) / 2) + 1):
            for jh in range(1, options.span + 1):
                # Ring differences larger than ring_difference are not stored by the loader
                if kkj[ih - 1] + jh - 1 > options.ring_difference:
                    continue
                apu = z_ring[((kkj[ih - 1] + jh - 1) * options.rings)::options.rings + 1, 0]
                z[offset2[2 * (ih - 1)] + jh - 1:offset2[(2 * ih) - 1] - jh + 1:2, 0] += apu
                apu2 = z_ring[(kkj[ih - 1] + jh - 1):max((options.rings - kkj[ih - 1] - jh + 1) * options.rings, 0):options.rings + 1, 0]
                z[offset2[(2 * ih - 1)] + jh - 1:offset2[(2 * ih)] - jh + 1:2, 0] += apu2
                apu = z_ring[((kkj[ih - 1] + jh - 1) * options.rings)::(options.rings + 1), 1]
                z[offset2[2 * (ih - 1)] + jh - 1:offset2[(2 * ih) - 1] - jh + 1:2, 1] += apu
                apu2 = z_ring[(kkj[ih - 1] + jh - 1):max((options.rings - kkj[ih - 1] - jh + 1) * options.rings, 0):options.rings + 1, 1]
                z[offset2[(2 * ih - 1)] + jh - 1:offset2[(2 * ih)] - jh + 1:2, 1] += apu2
                loc = np.isin(np.arange(1, totSinos + 1), np.arange(offset2[(2 * (ih - 1))] + jh, offset2[(2 * ih - 1)] - jh + 2, 2))
                mean_jh[loc] += 1
                loc = np.isin(np.arange(1, totSinos + 1), np.arange(offset2[(2 * ih - 1)] + jh, offset2[(2 * ih)] - jh + 2, 2))
                mean_jh[loc] += 1
        
        # Planes without any ring pairs (segments beyond the ring difference)
        noPairs = mean_jh == 0
        mean_jh[noPairs] = 1
        # Take the mean value of coordinates
        z[:, 0] /= mean_jh
        z[:, 1] /= mean_jh
        z[noPairs, :] = np.inf
        # z = np.fliplr(z)
        ind1 = z[:, 0] < z[:, 1]
        # z[ind1] = np.fliplr(z[ind1])
        # z[ind1] = np.fliplr(z[ind1])
    else:
        dif = cr_pz

        z = np.zeros((options.rings**2, 2))
        loppu = options.rings
        ind1 = np.ones((loppu, 1))
        ind2 = np.arange(0, cr_pz * loppu, cr_pz).reshape(-1, 1)

        if hasattr(options, 'ringGaps') and np.sum(options.ringGaps) > 0:
            gaps = np.repeat(np.insert(np.cumsum(options.ringGaps), 0, 0), np.atleast_1d(options.cryst_per_block_axial)[0]).reshape(-1, 1)

        for t in range(1, loppu + 1):
            idx_start = (t - 1) * loppu
            idx_end = t * loppu
            z[idx_start:idx_end, :] = np.hstack([dif * (t - 1) * ind1, ind2])
            if hasattr(options, 'ringGaps') and np.sum(options.ringGaps) > 0:
                z[idx_start:idx_end, 1] += np.squeeze(gaps[:loppu])
                z[idx_start:idx_end, 0] += gaps[t - 1, 0]
        
        z[np.isnan(z)] = np.inf
        z = z - (maxZ / 2 - cr_pz)
    return z


def _collimatorLengths(options) -> Tuple[float, float]:
    """Resolved transaxial and axial collimator hole lengths."""
    return float(options.colLxy), float(options.colLz)


def _type6_scalar(values, volume: int) -> float:
    """Read a scalar image-geometry value for one type-6 volume."""
    values = np.asarray(values).reshape(-1)
    if values.size == 0:
        raise ValueError('Missing type-6 image geometry')
    return float(values[min(volume, values.size - 1)])


def _type6_sigma_provided(value) -> bool:
    """True when ``value`` is a user-supplied sigmaZ/sigmaXY (scalar or a
    per-plane array), mirroring MATLAB's ``isfield(options, 'sigmaZ')`` /
    ``isfield(options, 'sigmaXY')`` checks in SPECTParameters.m.

    proj.py defaults sigmaZ/sigmaXY to the scalar sentinel ``-1.``; only
    that scalar sentinel means "not provided". Any array -- regardless of
    its values' sign -- counts as user-provided, just like a MATLAB field
    that exists counts as provided regardless of its contents. A bare
    ``value < 0.`` check (the previous behavior) breaks for array input
    with "the truth value of an array ... is ambiguous", which is exactly
    the crash this guards against.
    """
    arr = np.atleast_1d(np.asarray(value, dtype=np.float64))
    return not (arr.size == 1 and arr.reshape(-1)[0] < 0.)


def _type6_auto_filter(options: proj.projectorClass, volume: int, depth: int | None = None) -> np.ndarray:
    """Generate one rotation-projector CDRF on a volume's pixel grid."""
    nx = int(np.asarray(options.Nx).reshape(-1)[volume])
    ny = int(np.asarray(options.Ny).reshape(-1)[volume])
    nz = int(np.asarray(options.Nz).reshape(-1)[volume])
    dx = _type6_scalar(options.dx, volume)
    dy = _type6_scalar(options.dy, volume)
    dz = _type6_scalar(options.dz, volume)
    if min(dx, dy, dz) <= 0.:
        raise ValueError(f'Type-6 volume {volume} has a non-positive voxel pitch')

    sigma_z_input = np.asarray(options.sigmaZ, dtype=np.float32)
    sigma_xy_input = np.asarray(options.sigmaXY, dtype=np.float32)
    if sigma_z_input.size != 1 or sigma_xy_input.size != 1:
        raise ValueError(
            'Multi-resolution projector type 6 currently requires scalar '
            'sigmaZ and sigmaXY, or an explicit gFilter entry for each volume.'
        )

    depth = max(nx * 4, int(depth or 0))
    if float(sigma_z_input.reshape(-1)[0]) < 0.:
        distances = 0.5 * dx + np.arange(depth, dtype=np.float32) * dx
        col_l_xy, col_l_z = _collimatorLengths(options)
        if col_l_xy <= 0. or col_l_z <= 0.:
            raise ValueError('SPECT projector type 6 computes the collimator-detector response from the collimator hole lengths: ' +
                             'options.colLxy and options.colLz have to be positive, or sigmaZ/sigmaXY/gFilter have to be input.')
        distance_from_exit = distances + float(options.cr_p) / 2.
        rg_z = np.maximum(0., 2. * float(options.colR) * distance_from_exit / col_l_z)
        rg_xy = np.maximum(0., 2. * float(options.colR) * distance_from_exit / col_l_xy)
        fwhm_z = np.sqrt(rg_z**2 + float(options.iR)**2) / dz
        fwhm_xy = np.sqrt(rg_xy**2 + float(options.iR)**2) / dy
        sigma_z = fwhm_z / (2. * np.sqrt(2. * np.log(2.)))
        sigma_xy = np.sqrt(np.maximum(fwhm_xy**2 - 1., 1e-16)) / (2. * np.sqrt(2. * np.log(2.)))
    else:
        sigma_z = np.full(depth, float(sigma_z_input.reshape(-1)[0]), dtype=np.float32)
        sigma_xy = np.full(depth, float(sigma_xy_input.reshape(-1)[0]), dtype=np.float32)

    max_i = max(nx, ny, nz)
    coordinates = np.arange(max_i // 2 - 1, -max_i // 2, -1, dtype=np.float32)
    xx, yy = np.meshgrid(coordinates, coordinates, indexing='ij')
    kernel = np.exp(
        -(xx[:, :, None]**2 / (2. * sigma_z[None, None, :]**2)
          + yy[:, :, None]**2 / (2. * sigma_xy[None, None, :]**2))
    )
    mid_slice = kernel[:, :, kernel.shape[2] // 4]
    row, col = np.where(mid_slice > 1e-6)
    if row.size == 0 or col.size == 0:
        raise ValueError(f'Type-6 PSF for volume {volume} has empty support')
    kernel = kernel[row.min():row.max() + 1, col.min():col.max() + 1, :]
    return np.asfortranarray((kernel / np.sum(kernel, axis=(0, 1), keepdims=True)).astype(np.float32))


def _type6_multires_filter_resources(options: proj.projectorClass, volumes: int, depth_planes: np.ndarray) -> list[np.ndarray]:
    """Return one CDRF resource per volume for the Python custom operator."""
    provided = options.gFilter
    if isinstance(provided, (list, tuple)) and len(provided) > 0:
        if len(provided) != volumes:
            raise ValueError(f'gFilter must contain {volumes} filters, got {len(provided)}')
        filters = [np.asarray(value, dtype=np.float32) for value in provided]
    elif np.asarray(options.gFilter).size:
        raise ValueError(
            'A single gFilter is ambiguous for multi-resolution projector type 6. '
            'Provide one filter per volume as a gFilter list, or leave gFilter empty '
            'to generate the physical CDRFs automatically.'
        )
    else:
        filters = [
            _type6_auto_filter(options, volume, int(depth_planes[volume]))
            for volume in range(volumes)
        ]
    for volume, kernel in enumerate(filters):
        if kernel.ndim != 3 or min(kernel.shape) < 1:
            raise ValueError(f'gFilter[{volume}] must be a non-empty 3-D CDRF')
        filters[volume] = np.asfortranarray(kernel.astype(np.float32))
    return filters


def _type6_multires_geometry(options: proj.projectorClass, volumes: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Create volume/view panel shifts without flattening image volumes into views."""
    panel_tilt = np.asarray(options.swivelAngles, dtype=np.float32).reshape(-1) - \
        np.asarray(options.angles, dtype=np.float32).reshape(-1) + 180.
    radius = np.asarray(options.radiusPerProj, dtype=np.float32).reshape(-1)
    if panel_tilt.size != radius.size:
        raise ValueError('Type-6 swivelAngles, angles, and radiusPerProj must have matching view counts')
    linear = radius * np.sin(np.deg2rad(panel_tilt))
    blur_planes = np.empty((volumes, radius.size), dtype=np.int32)
    blur_planes2 = np.empty_like(blur_planes)
    blur_planes2_linear = np.broadcast_to(linear, (volumes, radius.size)).copy()
    for volume in range(volumes):
        fov_x = _type6_scalar(options.FOVa_x, volume)
        dx = _type6_scalar(options.dx, volume)
        dy = _type6_scalar(options.dy, volume)
        if min(fov_x, dx, dy) <= 0.:
            raise ValueError(f'Type-6 volume {volume} has invalid FOV or voxel pitch')
        depth_mm = fov_x / 2. - (radius * np.cos(np.deg2rad(panel_tilt)) - float(options.CORtoDetectorSurface))
        blur_planes[volume] = np.rint(depth_mm / dx).astype(np.int32)
        # The custom helper shifts image axis 1 (the y axis), hence dy rather
        # than dx is the physical conversion for this in-plane panel offset.
        blur_planes2[volume] = np.rint(linear / dy).astype(np.int32)
    return blur_planes, blur_planes2, blur_planes2_linear


def _type6_total_lengths(options: proj.projectorClass) -> np.ndarray:
    """Full type-6 ray lengths, independent of EFOV volume decomposition."""
    full_fov_x = float(getattr(options, 'type6FullFOVaX', _type6_scalar(options.FOVa_x, 0)))
    full_nx = int(getattr(options, 'type6FullNx', int(np.asarray(options.Nx).reshape(-1)[0])))
    if full_fov_x <= 0. or full_nx < 1:
        raise ValueError('Type-6 full image geometry is invalid')
    full_dx = full_fov_x / full_nx
    panel_tilt = np.asarray(options.swivelAngles, dtype=np.float32).reshape(-1) - \
        np.asarray(options.angles, dtype=np.float32).reshape(-1) + 180.
    radius = np.asarray(options.radiusPerProj, dtype=np.float32).reshape(-1)
    depth_mm = full_fov_x / 2. - (radius * np.cos(np.deg2rad(panel_tilt)) - float(options.CORtoDetectorSurface))
    retained = np.maximum(1, full_nx - np.maximum(np.rint(depth_mm / full_dx).astype(np.int64), 0))
    return np.asarray(retained * full_dx, dtype=np.float32)


def _prepare_odrt_psf(options: proj.projectorClass) -> None:
    """Validate and canonicalize an optional user-supplied ODRT SPECT PSF.

    The lookup table uses ray-local axes ``(u, v, depth)``. The ``u`` and
    ``v`` axes are centered at index coordinates ``(N - 1) / 2`` (so even
    dimensions center between their middle samples); depth index zero is at
    the original SPECT ray start, before ellipse clipping. The kernel restores
    the per-ray distance removed by clipping. Its physical sampling pitch is
    ``gFilterSpacing = (du, dv, dd)`` in millimeters. The kernel's in-plane
    basis is deterministic: ``e1 = normalize(cross(ref, ray))``, where ``ref``
    is global z except for near-z rays, which use global x; ``e2 = cross(ray,
    e1)``. An empty gFilter leaves the existing analytic ODRT response
    enabled. Both this table and the type-6 filter represent the detector
    response, but they are not drop-in arrays: type 6 applies a depth-shifted
    image-grid convolution kernel, while ODRT samples one shared ray-local
    (u, v, depth) table using explicit mm spacing. ODRT values are applied
    directly as response weights (use density values in mm^-2 when matching
    the analytic Gaussian's scale). The public ``options.gFilter`` input is
    shared in pure modes; PyTorch type 6 converts physical tables to its
    rotated image lattice. Hybrid types 26/62 retain type-6 semantics and use
    the analytic ODRT response because they need both representations.
    """
    options.gFilter, options.gFilterSpacing = _validate_spect_psf_table(
        options.gFilter, options.gFilterSpacing, 'ODRT',
    )
    options.gFilterCustom = bool(options.gFilter.size)
    shape = options.gFilter.shape if options.gFilterCustom else (0, 0, 0)
    options.gFilterNu, options.gFilterNv, options.gFilterNd = map(int, shape)


def _validate_spect_psf_table(g_filter, g_spacing, label):
    try:
        raw_filter = np.asarray(g_filter)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{label} gFilter must be a 2-D or 3-D numeric array') from exc

    if raw_filter.size == 0:
        if raw_filter.ndim > 1:
            raise ValueError(f'{label} gFilter must have non-zero dimensions')
        return np.empty(0, dtype=np.float32), np.empty(0, dtype=np.float32)

    if not np.issubdtype(raw_filter.dtype, np.number) or np.iscomplexobj(raw_filter):
        raise ValueError(f'{label} gFilter must be a real numeric array')

    try:
        with np.errstate(over='ignore', invalid='ignore'):
            filter_array = np.asarray(raw_filter, dtype=np.float32)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{label} gFilter must be a 2-D or 3-D numeric array') from exc
    # MATLAB cannot retain a trailing singleton third dimension (ndims reports
    # 2 for an N-by-M-by-1 array), so treat a 2-D input as a one-slice depth
    # table in both front ends.
    if filter_array.ndim == 2:
        filter_array = filter_array[:, :, np.newaxis]
    if filter_array.ndim != 3 or min(filter_array.shape) < 1:
        raise ValueError(f'{label} gFilter must be a non-empty 2-D or 3-D array with axes (u, v, depth)')
    if not np.all(np.isfinite(filter_array)):
        raise ValueError(f'{label} gFilter values must be finite float32 values')
    if np.any(filter_array < 0.) or not np.any(filter_array > 0.):
        raise ValueError(f'{label} gFilter must contain non-negative weights and at least one positive value')

    try:
        spacing = np.asarray(g_spacing, dtype=np.float64).reshape(-1)
    except (TypeError, ValueError) as exc:
        raise ValueError('gFilterSpacing must contain three positive finite values (du, dv, dd)') from exc
    if spacing.size != 3 or not np.all(np.isfinite(spacing)) or np.any(spacing <= 0.):
        raise ValueError('gFilterSpacing must contain three positive finite values (du, dv, dd)')
    with np.errstate(over='ignore', invalid='ignore'):
        spacing = spacing.astype(np.float32)
    if not np.all(np.isfinite(spacing)) or np.any(spacing <= 0.):
        raise ValueError('gFilterSpacing values must be representable as positive float32 values')

    return np.asfortranarray(filter_array), np.ascontiguousarray(spacing, dtype=np.float32)


def _type6_cdrf_resources(options: proj.projectorClass, manualCDRF: bool, multires: bool):
    """Sub-voxel type-6 geometry and analytic CDRF coefficients for the C library path.

    Uses the main volume (index 0). ``blurPlanesF`` includes the collimator length and
    detector distance so that the depth is the distance from the collimator surface.
    Expects raveled angles, swivelAngles and radiusPerProj.
    """
    explicitOff = options.CDRFOnTheFly is not None and not options.CDRFOnTheFly
    panel_tilt = np.deg2rad(np.asarray(options.swivelAngles, dtype=np.float64).reshape(-1) -
                            np.asarray(options.angles, dtype=np.float64).reshape(-1) + 180.)
    radius = np.asarray(options.radiusPerProj, dtype=np.float64).reshape(-1)
    fov_x = _type6_scalar(options.FOVa_x, 0)
    dx = _type6_scalar(options.dx, 0)
    if fov_x <= 0. or dx <= 0.:
        raise ValueError('Type-6 main volume has invalid FOV or voxel pitch')
    options.blurPlanesF = np.ascontiguousarray(
        ((fov_x / 2. - (radius * np.cos(panel_tilt) - float(options.CORtoDetectorSurface)) +
          float(options.colLxy) + float(options.colD)) / dx).astype(np.float32)[None, :])
    options.blurPlanes2F = np.ascontiguousarray(
        (radius * np.sin(panel_tilt) / dx).astype(np.float32)[None, :])
    col_l_xy, col_l_z = _collimatorLengths(options)
    # The coefficients need positive septa lengths. Without them they are only placeholders, which is allowed only with a manual
    # gFilter/sigma, i.e. when the on-the-fly response is not used (checked below)
    validLengths = col_l_xy > 0. and col_l_z > 0.
    offset_z = float(options.colLz) + float(options.colD) + float(options.cr_p) / 2.
    offset_xy = float(options.colLxy) + float(options.colD) + float(options.cr_p) / 2.
    Az = 2. * float(options.colR) / col_l_z if validLengths else 0.
    Axy = 2. * float(options.colR) / col_l_xy if validLengths else 0.
    options.CDRFCoeffs6 = np.ascontiguousarray(
        np.array([Az, Az * offset_z, Axy, Axy * offset_xy, float(options.iR)], dtype=np.float32))
    if getattr(options, '_type6_custom_psf', False):
        if not validLengths:
            raise ValueError('A custom type-6 table requires positive collimator lengths for its depth origin.')
        return
    if options.CDRFOnTheFly is None:
        # The on-the-fly response is faster than the precomputed filter bank (with the fused GPU pipeline
        # several times so) and more accurate, so it is the default whenever the collimator parameters
        # are used, i.e. no manual gFilter/sigma is input, not only with varying distances or multires
        options.CDRFOnTheFly = bool(not manualCDRF)
    else:
        options.CDRFOnTheFly = bool(options.CDRFOnTheFly)
    if options.CDRFOnTheFly and not validLengths:
        raise ValueError('SPECT projector type 6 computes the collimator-detector response from the collimator hole lengths: ' +
                         'options.colLxy and options.colLz have to be positive, or sigmaZ/sigmaXY/gFilter have to be input.')
    if proj.cdrfModelIndex(options.CDRFModel) != 0 and not options.CDRFOnTheFly:
        raise ValueError("options.CDRFModel = '%s' requires the on-the-fly collimator-detector response (CDRFOnTheFly = True, no manual gFilter/sigma)"
                         % options.CDRFModel)
    if multires and not options.CDRFOnTheFly:
        # A manual gFilter/sigma alone is not an error here: it is still valid for the custom
        # operators. The C library path rejects it in transferData.
        if manualCDRF and not explicitOff:
            return
        raise ValueError('Multi-resolution projector type 6 requires CDRFOnTheFly = True in the native library')


def SPECTParameters(options: proj.projectorClass):
    from omegatomo.util.matlabRound import matlabRound
    if (options.projector_type == 6 and (options.oOffsetX != 0 or options.oOffsetY != 0 or options.oOffsetZ != 0)
            and not (options.useMultiResolutionVolumes and options.useEFOV)):
        # The rotation axis and the axial center of the detector are at the origin, and the library path assumes
        # that a single volume is centered on them. Multi-resolution volumes carry explicit per-volume origins.
        raise NotImplementedError('Off-centre projector type 6 requires multi-resolution volumes with eFOV in Python')
    if options.projector_type in [1, 11, 12, 16, 2, 21, 22, 26, 61, 62]: # Ray tracing projectors
        # The source point and axial ray shifts use their corresponding directional collimator lengths.
        if (options.colD + 0.5 * options.colLxy <= 0 or
                options.colD + 0.5 * options.colLz <= 0):
            raise ValueError('SPECT projector types 1 and 2 require a positive collimator length and/or collimator-to-detector distance: ' +
                             'colD + 0.5 * colLxy and/or colD + 0.5 * colLz would result in zero-length rays. ' +
                             'Set options.colLxy, options.colLz, and options.colD to positive collimator geometry values.')
        nRays = int(options.n_rays_transaxial * options.n_rays_axial)
        ray_shift_shape = (2 * nRays, options.nRowsD, options.nColsD, options.nHeads)
        if options.rayShiftsDetector.size == 0: # Collimator modeling
            options.rayShiftsDetector = np.zeros(ray_shift_shape, dtype=np.float32)
            
            if options.colFxy == 0 and options.colFz == 0:
                dx = np.linspace(-(options.nRowsD / 2 - 0.5) * options.dPitchX, (options.nRowsD / 2 - 0.5) * options.dPitchX, options.nRowsD)
                dy = np.linspace(-(options.nColsD / 2 - 0.5) * options.dPitchY, (options.nColsD / 2 - 0.5) * options.dPitchY, options.nColsD)

                # Broadcasts over (ray, row, col, head): the value depends only
                # on ii (row) for the even ray-shift entries and only on jj
                # (col) for the odd ones, so a single assignment per parity
                # reproduces the former triple loop exactly.
                options.rayShiftsDetector[0::2, :, :, :] = -dx[None, :, None, None]
                options.rayShiftsDetector[1::2, :, :, :] = -dy[None, None, :, None]

        if options.rayShiftsDetector.size:
            options.rayShiftsDetector = np.asarray(options.rayShiftsDetector, dtype=np.float32).reshape(ray_shift_shape, order='F')
        generate_source_shifts = options.rayShiftsSource.size == 0
        if generate_source_shifts:
            options.rayShiftsSource = np.zeros(ray_shift_shape, dtype=np.float32)
        else:
            options.rayShiftsSource = np.asarray(options.rayShiftsSource, dtype=np.float32).reshape(ray_shift_shape, order='F')
            
        if generate_source_shifts and nRays > 1: # Multiray shifts
            tmp_x, tmp_y = np.meshgrid(
                np.linspace(-0.5, 0.5, options.n_rays_transaxial),
                np.linspace(-0.5, 0.5, options.n_rays_axial)
            )
            if options.colFxy == 0 and options.colFz == 0: # Pinhole collimator
                tmp_x *= options.dPitchX
                tmp_y *= options.dPitchY
            elif np.isinf(options.colFxy) and np.isinf(options.colFz):  # Parallel-hole collimator
                tmp_x *= 2 * options.colR
                tmp_y *= 2 * options.colR

            tmp_shift = np.column_stack((tmp_x.ravel(), tmp_y.ravel())).T.reshape(-1, 1, order='F')

            # tmp_shift[idx] is constant over (row, col, head) for every
            # ray-shift index idx = 0..2*nRays-1, so one broadcast
            # assignment reproduces the former per-ray loop exactly.
            options.rayShiftsSource[:, :, :, :] = tmp_shift.reshape(2 * nRays, 1, 1, 1)

        if options.projector_type in [1, 11, 12, 16, 21, 61]:
            # Keep the central detector-normal vector unchanged. Scale each
            # source-detector shift difference so that the two angular
            # response components use their corresponding septa lengths
            # (SPECTParameters.m:67-82).
            # getCoordinatesSPECT places the central source point at the XY midpoint.
            referenceLength = options.colD + 0.5 * options.colLxy
            col_l_xy, col_l_z = _collimatorLengths(options)
            lengthXY = options.colD + 0.5 * col_l_xy
            lengthZ = options.colD + 0.5 * col_l_z
            # The even entries of the ray shifts move the ray along the detector
            # panel (transaxial, XY) and the odd ones along the rotation axis
            # (axial, Z) (getDetectorCoordinatesSPECT in
            # general_opencl_functions.h), hence the even entries use the
            # transaxial septa length and the odd ones the axial one.
            if referenceLength != lengthXY:
                detectorShiftXY = options.rayShiftsDetector[0::2, :, :, :]
                options.rayShiftsSource[0::2, :, :, :] = detectorShiftXY + \
                    (options.rayShiftsSource[0::2, :, :, :] - detectorShiftXY) * (referenceLength / lengthXY)
            if referenceLength != lengthZ:
                detectorShiftZ = options.rayShiftsDetector[1::2, :, :, :]
                options.rayShiftsSource[1::2, :, :, :] = detectorShiftZ + \
                    (options.rayShiftsSource[1::2, :, :, :] - detectorShiftZ) * (referenceLength / lengthZ)

        options.rayShiftsDetector = options.rayShiftsDetector.ravel('F')
        options.rayShiftsSource = options.rayShiftsSource.ravel('F')

    if options.projector_type in [2, 12, 21, 26, 22, 62]: # Orthogonal distance ray tracer
        # ODRT currently models an isotropic scalar response; use the transaxial length until the kernel supports both axes.
        if options.coneOfResponseStdCoeffA < 0:
            options.coneOfResponseStdCoeffA = 2*options.colR/options.colLxy
        if options.coneOfResponseStdCoeffB < 0:
            options.coneOfResponseStdCoeffB = 2*options.colR/options.colLxy*(options.colLxy+options.colD+options.cr_p/2)
        if options.coneOfResponseStdCoeffC < 0:
            options.coneOfResponseStdCoeffC = options.iR

    # Pure ODRT directions use the same public gFilter input field as type 6,
    # with ODRT's ray-local layout and gFilterSpacing metadata. Hybrid types
    # 26/62 need both a type-6 image-grid convolution kernel and a ray-local
    # ODRT table; retain the legacy gFilter interpretation there and leave
    # ODRT analytic until both representations can be supplied or converted.
    from .type6_psf import has_type6_psf_table, validate_type6_psf_options
    options._type6_custom_psf = has_type6_psf_table(options)
    if options._type6_custom_psf:
        validate_type6_psf_options(options)
        table, spacing = _validate_spect_psf_table(options.gFilter, options.gFilterSpacing, 'Type-6')
        if not table.size:
            raise ValueError('A custom type-6 PSF requires gFilter and gFilterSpacing.')
        options.gFilter = table.copy(order='F')
        options.gFilterSpacing = spacing.copy()
        options.gFilter.flags.writeable = False
        options.gFilterSpacing.flags.writeable = False
        options.gFilterCustom = False
        options.gFilterNu = options.gFilterNv = options.gFilterNd = 0
    elif options.projector_type in (2, 12, 21, 22):
        _prepare_odrt_psf(options)
    elif options.projector_type in (6, 16, 26, 61, 62, 66):
        # Clear only ODRT metadata; these projectors retain their established
        # type-6 gFilter value and layout.
        options.gFilterSpacing = np.empty(0, dtype=np.float32)
        options.gFilterCustom = False
        options.gFilterNu = options.gFilterNv = options.gFilterNd = 0
    elif np.asarray(options.gFilter).size:
        raise ValueError(
            'A custom SPECT ODRT gFilter is supported only for projector types 2, 12, 21, and 22; '
            'type-6 projector families retain their existing gFilter semantics.'
        )

    if options.projector_type in (6, 16, 26, 61, 62, 66): # Rotation-based projector side
        volume_count = max(
            np.asarray(options.Nx).size,
            np.asarray(options.Ny).size,
            np.asarray(options.Nz).size,
            np.asarray(options.dx).size,
            np.asarray(options.dy).size,
            np.asarray(options.dz).size,
        )
        if volume_count > 1:
            # Multi-resolution image geometry is established before this
            # function runs.  Keep it indexed by (volume, view): flattening
            # it here used to mix the volume and view axes, and failed before
            # custom type-6 operators could be constructed.
            if options.angles.size == 0:
                options.angles = (
                    np.repeat(options.startAngle, (options.nProjections // options.nHeads)) +
                    np.tile(
                        np.arange(0, options.angleIncrement * (options.nProjections / options.nHeads), options.angleIncrement),
                        (options.nHeads, 1),
                    )
                )
            options.angles = np.asarray(options.angles, dtype=np.float32).ravel('F')
            options.swivelAngles = np.asarray(options.swivelAngles, dtype=np.float32).ravel('F')
            options.radiusPerProj = np.asarray(options.radiusPerProj, dtype=np.float32).ravel('F')
            if not (options.angles.size == options.swivelAngles.size == options.radiusPerProj.size):
                raise ValueError('Multi-resolution type-6 geometry needs one angle, swivel angle, and radius per view')

            (
                options.blurPlanes,
                options.blurPlanes2,
                options.blurPlanes2Linear,
            ) = _type6_multires_geometry(options, volume_count)
            # Shifted CDRFs must include every depth plane selected by this
            # volume's panel geometry, not only its local Nx planes.
            nx = np.asarray(options.Nx, dtype=np.int64).reshape(-1)[:volume_count]
            filter_depth = nx + np.max(np.abs(options.blurPlanes), axis=1)
            manualCDRF = (
                (len(options.gFilter) > 0 if isinstance(options.gFilter, (list, tuple)) else np.asarray(options.gFilter).size > 0)
                or _type6_sigma_provided(options.sigmaZ) or _type6_sigma_provided(options.sigmaXY)
            )
            if not options._type6_custom_psf:
                options.gFilter = _type6_multires_filter_resources(options, volume_count, filter_depth)
            options.type6TotalLength = _type6_total_lengths(options)
            _type6_cdrf_resources(options, manualCDRF, True)
            if not options.useTotLength:
                raise ValueError(
                    'Multi-resolution projector type 6 requires useTotLength=True so one '
                    'measurement is allocated across all volumes with one common ray length.'
                )

            # Type-6 PSF/geometry is always indexed by volume after setup.
            # Native callers extract entry zero at their compatibility boundary.
            options.uu = 1
            options.ub = 1
            return

        # Accept the same one-entry gFilter list used by the custom
        # multi-resolution path, while retaining the established local
        # single-volume calculation below.
        if isinstance(options.gFilter, (list, tuple)):
            if len(options.gFilter) > 1:
                raise ValueError('Single-volume projector type 6 accepts exactly one gFilter entry')
            options.gFilter = np.empty(0, dtype=np.float32) if len(options.gFilter) == 0 else np.asarray(options.gFilter[0])
        # A user-supplied gFilter or sigma cannot be replaced by the on-the-fly analytic CDRF
        manualCDRF = options.gFilter.size > 0 or _type6_sigma_provided(options.sigmaZ) or _type6_sigma_provided(options.sigmaXY)
        DistanceToFirstRow = 0.5 * options.dx
        # ``addProjector`` normalizes image dimensions to one-element arrays.
        # NumPy 2 no longer accepts such an array as the length for arange.
        nx = int(np.asarray(options.Nx).reshape(-1)[0])

        Distances = DistanceToFirstRow[..., np.newaxis] + np.arange(nx * 4, dtype=np.float32) * options.dx

        if options.gFilter.size == 0:
            if not _type6_sigma_provided(options.sigmaZ):
                col_l_xy, col_l_z = _collimatorLengths(options)
                if col_l_xy <= 0. or col_l_z <= 0.:
                    raise ValueError('SPECT projector type 6 computes the collimator-detector response from the collimator hole lengths: ' +
                                     'options.colLxy and options.colLz have to be positive, or sigmaZ/sigmaXY/gFilter have to be input.')
                distance_from_exit = Distances + options.cr_p / 2.
                # Anger, "Scintillation Camera with Multichannel Collimators", J Nucl Med 5:515-531 (1964).
                # Axial and transaxial responses use their respective collimator septa lengths.
                rg_z = 2. * options.colR * distance_from_exit / col_l_z
                rg_xy = 2. * options.colR * distance_from_exit / col_l_xy
                rg_z[rg_z < 0] = 0.
                rg_xy[rg_xy < 0] = 0.
                FWHMrot = 1.

                fwhm_z = np.sqrt(rg_z**2 + options.iR**2)
                fwhm_xy = np.sqrt(rg_xy**2 + options.iR**2)
                fwhm_z_pixel = fwhm_z / options.dz[0]
                fwhm_xy_pixel = fwhm_xy / options.dy[0]
                expr = fwhm_xy_pixel**2 - FWHMrot**2
                expr[expr <= 0] = 10**-16

                # Rotation interpolation already contributes one pixel of in-plane blur; retain the existing compensation there.
                options.sigmaZ = fwhm_z_pixel / (2. * np.sqrt(2. * np.log(2.)))
                options.sigmaXY = np.sqrt(expr) / (2. * np.sqrt(2. * np.log(2.)))

            maxI = max(options.Nx[0].item(), max(options.Ny[0].item(), options.Nz[0].item()))
            y = np.arange(maxI // 2 - 1, -maxI // 2, -1, dtype=np.float32).reshape((1, -1), order='F')
            x = np.arange(maxI // 2 - 1, -maxI // 2, -1, dtype=np.float32).reshape((1, -1), order='F')
            xx = np.tile(x.T, (1, x.shape[1]))
            yy = np.tile(y, (xx.shape[1], 1))

            if not _type6_sigma_provided(options.sigmaXY):
                s1 = np.tile(options.sigmaZ**2, (xx.shape[0], yy.shape[1], 1))
                options.gFilter = (1 / (2 * np.pi * s1)) * np.exp(-(xx[:, :, None]**2 + yy[:, :, None]**2) / (2 * s1))
            else:
                s1 = np.tile(options.sigmaZ, (xx.shape[0], yy.shape[1], 1))
                s2 = np.tile(options.sigmaXY, (xx.shape[0], yy.shape[1], 1))
                options.gFilter = np.exp(-(xx[:, :, None]**2 / (2 * s1**2) + yy[:, :, None]**2 / (2 * s2**2)))


            # MATLAB: options.gFilter(:,:,max(1,floor(end/4))), 1-based. The
            # equivalent 0-based Python index is that MATLAB index minus 1.
            mid_idx = max(0, options.gFilter.shape[2] // 4 - 1)
            mid_slice = options.gFilter[:, :, mid_idx]
            rowE, colE = np.where(mid_slice > 1e-6)
            rowS = rowE.min()
            colS = colE.min()
            rowE = rowE.max()
            colE = colE.max()

            options.gFilter = options.gFilter[rowS:rowE+1, colS:colE+1, :]
            options.gFilter /= np.sum(options.gFilter, axis=(0, 1), keepdims=True)


        panelTilt = options.swivelAngles - options.angles + 180
        # MATLAB's int32() numeric-to-integer conversion rounds to nearest
        # with ties away from zero (like MATLAB's round()), not truncation;
        # SPECTParameters.m:151 relies on that via int32(options.blurPlanes).
        options.blurPlanes = matlabRound((options.FOVa_x / 2 - (options.radiusPerProj * np.cos(np.deg2rad(panelTilt)) - options.CORtoDetectorSurface)) / options.dx)
        # Retain the detector-panel displacement in millimetres for the MPS custom operator.  It converts this distance to fractional pixels using the translated axis' pitch for the current image volume. Keep blurPlanes2 as the integer native-projector representation.
        options.blurPlanes2Linear = options.radiusPerProj * np.sin(np.deg2rad(panelTilt))
        # MATLAB rounds this shift via int32() (ties away from zero), not
        # truncation -- see the same reasoning as options.blurPlanes above.
        options.blurPlanes2 = matlabRound(options.blurPlanes2Linear / options.dx)

        if options.angles.size == 0:
            options.angles = (np.repeat(options.startAngle, (options.nProjections // options.nHeads)) + np.tile(np.arange(0,options.angleIncrement * (options.nProjections / options.nHeads),options.angleIncrement), (options.nHeads, 1)))
        options.uu = 1
        options.ub = 1

        if not options._type6_custom_psf:
            options.gFilter = [np.asfortranarray(options.gFilter.astype(dtype=np.float32))]
        options.angles = options.angles.ravel('F').astype(dtype=np.float32)
        options.swivelAngles = options.swivelAngles.ravel('F').astype(dtype=np.float32)
        options.radiusPerProj = options.radiusPerProj.ravel('F').astype(dtype=np.float32)
        options.blurPlanes = options.blurPlanes.ravel('F').astype(dtype=np.int32)[None, :]
        options.blurPlanes2Linear = options.blurPlanes2Linear.ravel('F').astype(dtype=np.float32)[None, :]
        options.blurPlanes2 = options.blurPlanes2.ravel('F').astype(dtype=np.int32)[None, :]
        # The precomputed gFilter is still built above: the custom Python type-6 operators need it
        # even when the native library computes the CDRF on-the-fly.
        _type6_cdrf_resources(options, manualCDRF, False)
        options.type6TotalLength = _type6_total_lengths(options)


def _sinogramPairLookupTransaxial(det_per_ring, Ndist, Nang, ndist_side):
    """Transaxial part of sinogramPairLookup (the sinogram bin of every detector pair), see saveSinogram.h."""
    d = int(det_per_ring)
    half = d // 2
    Ndist = int(Ndist)
    Nang = int(Nang)
    if half // Nang < 1:
        raise ValueError('The number of sinogram angles (%d) can be at most the number of detectors per ring divided by two (%d)!' % (Nang, half))
    pos = np.arange(d, dtype=np.int64)
    ringPos1 = pos[:, None]
    ringPos2 = pos[None, :]
    xa = np.maximum(ringPos1, ringPos2)
    ya = np.minimum(ringPos1, ringPos2)
    j = ((xa + ya + half + 1) % d) // 2
    i = np.abs(xa - ya - half)
    i = np.where((ya < j) | (j + half < xa), -i, i)
    # The "swap corners" of the sinogram
    swap = ((j * 2) < -i) | (i <= (j - half) * 2)
    # The default value for an even Ndist is the same as in saveSinogram
    side = 1 if (Ndist % 2 == 0 and ndist_side == 0) else int(ndist_side)
    if Ndist % 2 == 0:
        accepted = (i <= Ndist // 2 + min(0, side)) & (i >= -(Ndist // 2) + max(0, side))
        i = i + Ndist // 2 - max(0, side)
    else:
        accepted = (i <= Ndist // 2) & (i >= -(Ndist // 2))
        i = i + Ndist // 2
    j = j // (half // Nang)
    # The sinogram bin, with the bit 31 set when the rings of the event have to be exchanged
    flip = swap ^ (ringPos2 > ringPos1)
    xyLookup = (i + j * Ndist).astype(np.uint32)
    xyLookup[flip] |= np.uint32(0x80000000)
    xyLookup[~accepted] = np.uint32(0xFFFFFFFF)
    return xyLookup.ravel(order='F')


def _sinogramPairLookupAxial(rings, ring_difference, span, segment_table, NSinos):
    """Axial part of sinogramPairLookup (the sinogram plane of every ring pair), see saveSinogram.h."""
    rings = int(rings)
    span = int(span)
    ring = np.arange(rings, dtype=np.int64)
    ring1 = ring[:, None]
    ring2 = ring[None, :]
    if span <= 1:
        plane = ring2 * rings + ring1
    else:
        seg = np.cumsum(np.asarray(segment_table, dtype=np.int64).ravel())
        erotus = ring1 - ring2
        summa = ring1 + ring2
        absErotus = np.abs(erotus)
        segment = (absErotus + span // 2) // span
        outsideSegment0 = (absErotus > span // 2) & (absErotus <= int(ring_difference))
        if np.any(outsideSegment0) and seg.size < segment[outsideSegment0].max() * 2:
            raise ValueError('The segment table has too few elements for the ring difference (%d)!' % int(ring_difference))
        segmentIndex = np.minimum(np.maximum(segment - 1, 0) * 2 + (erotus >= 0), seg.size - 1)
        plane = np.where(absErotus <= span // 2, summa, summa - ((span // 2) * (segment * 2 - 1) + segment) + seg[segmentIndex])
    valid = (np.abs(ring1 - ring2) <= int(ring_difference)) & (plane >= 0) & (plane < int(NSinos))
    zLookup = plane.astype(np.uint32)
    zLookup[~valid] = np.uint32(0xFFFFFFFF)
    return zLookup.ravel(order='F')


def sinogramPairLookup(det_per_ring, rings, Ndist, Nang, ring_difference, span, segment_table, NSinos, ndist_side=1):
    """
    Lookup tables from the detector pairs and the ring pairs to the sinogram bins and planes. Reproduces the sinogram
    indexing of saveSinogram (source/cpp/saveSinogram.h) for the raw detector order, i.e. the table entries give the sinogram
    element that the loaders would store an event with the given detector and ring indices to.

    Parameters
    ----------
    det_per_ring : int
        Number of detectors per ring.
    rings : int
        Number of rings.
    Ndist : int
        Number of radial bins of the sinogram.
    Nang : int
        Number of angles of the sinogram.
    ring_difference : int
        Maximum ring difference.
    span : int
        Span (axial mashing).
    segment_table : array_like
        Number of planes in each segment (options.segment_table, not cumulative). Not used with span <= 1.
    NSinos : int
        Number of sinogram planes.
    ndist_side : int, optional
        Which side the extra radial bin of an even Ndist is on (1 or -1). The default is 1.

    Returns
    -------
    xyLookup : ndarray, uint32
        det_per_ring**2 elements, the element of the detector pair (a, b) is xyLookup[a + b * det_per_ring]. The bits 0 - 30
        contain the radial bin plus the angle times Ndist, the bit 31 is set if the rings of the event have to be exchanged
        before using zLookup. 0xFFFFFFFF if the pair is outside the sinogram.
    zLookup : ndarray, uint32
        rings**2 elements, the element of the ring pair (r1, r2) (exchanged if xyLookup says so) is zLookup[r1 + r2 * rings].
        The sinogram plane or 0xFFFFFFFF if the pair is outside the sinogram (ring difference).

    The sinogram element of an event is xyLookup (bits 0 - 30) + zLookup * Ndist * Nang.
    """
    xyLookup = _sinogramPairLookupTransaxial(det_per_ring, Ndist, Nang, ndist_side)
    zLookup = _sinogramPairLookupAxial(rings, ring_difference, span, segment_table, NSinos)
    return xyLookup, zLookup
