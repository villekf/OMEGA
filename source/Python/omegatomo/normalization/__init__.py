# -*- coding: utf-8 -*-
"""
PET normalization coefficient computation from a cylinder/plane-source sinogram. Python port of the sinogram path of
normalization_coefficients.m (raw detector-pair data is not supported).
"""
from __future__ import annotations

from ._setup import _buildGeometry, _prepareSinogram, _saveNormalization
from ._cylfit import _fitCylinder, _applyCylinderFit
from ._attscatter import _cylinderChords, _scatterCorrection, _attenuationMatrix, _transaxialModel
from ._axial import _axialCorrection, _transaxialGeometric
from ._interference import _interferenceSection
from ._efficiency import _efficiencyCorrection

__all__ = ["normalizationCoefficients"]


def normalizationCoefficients(options, save=True):
    """
    Computes the normalization coefficients from the sinogram options.SinM (Ndist, Nang, sum(segment_table)). Call
    addProjector(options) first so that the derived values (segment_table, det_w_pseudo, ...) are set.

    Parameters
    ----------
    options : projectorClass
        OMEGA options object. Uses normalization_options (axial, detector efficiency, block profile, transaxial),
        normalization_phantom_radius, normalization_fit_cylinder, normalization_attenuation and
        normalization_scatter_correction.
    save : bool, optional
        If True (default), the normalization is saved as <machine_name>_normalization_<Ndist>x<Nang>_span<span>.mat,
        which is the file prepass.py reads when normalization_correction is selected.

    Returns
    -------
    tuple
        (normalization, SinDouble, axialGeomCoeffs, axialBlockProfile, blockProfileMatrix, crystalEfficiencyMatrix,
        trGeomMatrix). The entries of the corrections that were not computed are None.
    """
    print('Computing normalization coefficients')
    if options.use_raw_data:
        raise ValueError('The normalization computation supports only sinogram data (options.use_raw_data = False)!')
    if options.span == 1:
        raise ValueError('Normalization correction doesn\'t yet work with span of 1')

    geom = _buildGeometry(options)
    SinDouble, normalization = _prepareSinogram(options, geom)
    opt = geom.normalizationOptions

    # Fit the cylinder radius, center and edge blur from the data (finite phantom radius; the given radius is the start)
    if geom.fitCylinder:
        fit = _fitCylinder(SinDouble, geom)
        if fit is not None:
            geom = _applyCylinderFit(geom, fit)

    axialGeomCoeffs = None
    axialBlockProfile = None
    blockProfileMatrix = None
    crystalEfficiencyMatrix = None
    trGeomMatrix = None
    radCoeffMatrix = None

    # Attenuation correction & scatter correction
    trueRadius = _cylinderChords(geom)
    if geom.scatterCorrection:
        SinDouble = _scatterCorrection(SinDouble, geom)
    else:
        print('Normalization coefficients are calculated without scatter correction')
    if geom.useAttenuation:
        radCoeffMatrix = _attenuationMatrix(geom)

    # Axial block profiles and geometric factors
    if opt[0] == 1:
        SinDouble, normalization, axialGeomCoeffs, axialBlockProfile = _axialCorrection(SinDouble, normalization, geom, radCoeffMatrix)

    # Crystal interference correction
    lor = None
    if opt[3] == 1 or opt[1] == 1 or opt[1] == 2 or opt[2] == 1:
        SinDouble, normalization, blockProfileMatrix, lor = _interferenceSection(SinDouble, normalization, geom, radCoeffMatrix)

    # Detector efficiency factors
    if opt[1] != 0:
        SinDouble, normalization, crystalEfficiencyMatrix, blockMatrix = _efficiencyCorrection(SinDouble, normalization, geom, radCoeffMatrix, lor)
        if blockMatrix is not None:
            blockProfileMatrix = blockMatrix

    # Transaxial geometric factors
    if opt[3] == 1:
        # Cylinder projection model (None for an infinite phantom radius), the attenuation is part of the model
        transModel = _transaxialModel(geom)
        SinDouble, normalization, trGeomMatrix = _transaxialGeometric(SinDouble, normalization, geom, transModel)

    # MATLAB: nothing is done for mashing > 1 at this point (the corresponding code is commented out)

    if save:
        _saveNormalization(options, normalization, opt)

    print('Normalization complete')
    return (normalization, SinDouble, axialGeomCoeffs, axialBlockProfile, blockProfileMatrix, crystalEfficiencyMatrix, trGeomMatrix)
