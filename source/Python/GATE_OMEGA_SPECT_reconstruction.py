#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This example file can be used for seamless GATE --> OMEGA SPECT reconstruction
The GATE simulation is performed first. GATE simulates a two-head Siemens
Symbia Intevo SPECT acquisition using GATE's built-in Intevo model
(opengate.contrib.spect.siemens_intevo) with a LEHR collimator. The imaged
object is a Tc-99m filled water cylinder phantom with three hot spheres.
GATE's DigitizerProjectionActor writes the projection images (one image stack
per head, slices = gantry angle x energy window) directly, i.e. no list-mode
processing is needed.
OMEGA then reconstructs the peak-window projections with triple energy window
(TEW) scatter correction, attenuation correction (analytic water attenuation
map) and collimator-detector response (CDRF) modeling.
Requires GATE (opengate) 10.1.1 or newer.
"""
import opengate as gate
import opengate.contrib.spect.siemens_intevo as intevo
from opengate.sources.utility import set_source_energy_spectrum


if __name__ == "__main__":

    """
    This block contains only GATE 10 related code.

    GATE CODE BEGINS
    """

    sim = gate.Simulation()

    sim.g4_verbose = False
    sim.visu = False
    sim.check_volumes_overlap = False
    sim.random_seed = 123456789
    import os
    # Output folder ('' = current folder). Kept as a string: opengate >= 10.1.2 turns sim.output_dir into a path object,
    # so the file paths below are built from outputDir.
    outputDir = ''
    sim.output_dir = outputDir
    sim.progress_bar = True
    sim.number_of_threads = 16

    # units
    m = gate.g4_units.m
    mm = gate.g4_units.mm
    cm = gate.g4_units.cm
    Bq = gate.g4_units.Bq
    MBq = Bq * 1e6
    sec = gate.g4_units.second
    keV = gate.g4_units.keV

    #  change world size
    world = sim.world
    world.size = [3 * m, 3 * m, 3 * m]
    world.material = "G4_AIR"

    # Acquisition parameters
    # Number of detector heads (the heads are spread evenly around the gantry)
    n_heads = 2
    # Number of gantry angles (projections) PER HEAD
    # The heads together cover 360 degrees, i.e. the total number of
    # projections is n_heads * n_angles
    n_angles = 60
    # Total acquisition time (all angles)
    # NOTE: With these settings the simulation takes roughly 45 minutes with
    # 32 threads and gives only about 1600 counts per projection in the
    # photopeak window. Increase the activity or the duration for less noisy
    # images (the simulation time increases accordingly). Each gantry angle
    # (run) also adds a few seconds of geometry update overhead.
    duration = 120 * sec
    # Orbit radius, i.e. the distance from the center of rotation to the front
    # face of the head shielding (GATE Intevo convention). Note that the
    # collimator face is slightly further away (computed below for OMEGA)
    radius = 250 * mm
    # Collimator: "lehr" (Tc-99m), "melp" (In-111, Lu-177) or "he" (I-131)
    collimator = "lehr"
    # Projection image size and pixel spacing (Intevo default 128x128, 4.7952 mm)
    proj_size, proj_spacing = intevo.get_default_size_and_spacing()

    # Energy windows (Tc-99m, triple energy window (TEW))
    # 15 % photopeak window around 140.1 keV with 7 % scatter windows on both
    # sides of the photopeak window.
    # NOTE: The order matters below, the projection slices are interleaved in
    # this order, i.e. [angle 0: window 0, window 1, window 2, angle 1: ...]
    # Tc does not actually need TEW, but due to OMEGA operating only with TEW
    # an upper window is included as well.
    channels = [
        {"name": "scatter_low", "min": 119.79 * keV, "max": 129.59 * keV},
        {"name": "peak140", "min": 129.59 * keV, "max": 150.61 * keV},
        {"name": "scatter_high", "min": 150.61 * keV, "max": 160.41 * keV},
    ]
    n_channels = len(channels)

    # Add the SPECT heads (Siemens Symbia Intevo) with their digitizers
    heads = []
    projs = []
    for i in range(n_heads):
        head, colli, crystal = intevo.add_spect_head(sim, f"spect{i}", collimator_type=collimator, debug=False)
        # add_digitizer builds the Intevo digitizer chain: adder, energy
        # blurring (9.9 % at 140.5 keV), intrinsic spatial blurring (3.6 mm),
        # energy windows and the projection actor
        digit = intevo.add_digitizer(sim, crystal.name, f"digit{i}", size=proj_size, spacing=proj_spacing,
                                     channels=channels, filename=f"projection_{i}.mhd")
        projs.append(digit.find_module("projection"))
        heads.append(head)
    # add_spect_head overwrites this setting
    sim.check_volumes_overlap = False

    # physics
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option3"
    sim.physics_manager.global_production_cuts.all = 1 * mm

    # Phantom: water cylinder (the axis of the cylinder is the z-axis)
    phantom = sim.add_volume("Tubs", "phantom")
    phantom.rmin = 0
    phantom.rmax = 100 * mm
    phantom.dz = 100 * mm   # half-length
    phantom.material = "G4_WATER"

    # Sources: Tc-99m background and three hot spheres
    # opengate 10.1.2 changed source.activity to the TOTAL activity (all threads);
    # in opengate 10.1.1 and older it is the activity PER THREAD. activityScale
    # divides the activities below accordingly.
    # (The total activity is 27 MBq.)
    import re
    from importlib.metadata import version
    gateVersion = tuple(int(v) for v in re.findall(r'\d+', version('opengate'))[:3])
    activityScale = 1 if gateVersion >= (10, 1, 2) else sim.number_of_threads

    # The background concentration is approximately 3.2 kBq/mL
    # (20 MBq / (pi * 10^2 * 20 cm3 = 6283 mL)). The sphere concentrations
    # below are on top of the background:
    # sphere1: 4 MBq / 33.5 mL = approx. 119 kBq/mL (approx. 37x the background)
    # sphere2: 2 MBq / 14.1 mL = approx. 141 kBq/mL (approx. 44x the background)
    # sphere3: 1 MBq / 4.19 mL = approx. 239 kBq/mL (approx. 75x the background)
    background = sim.add_source('GenericSource', 'background')
    background.particle = "gamma"
    set_source_energy_spectrum(background, "Tc99m")
    background.position.type = "cylinder"
    background.position.radius = 100 * mm
    background.position.dz = 100 * mm
    background.direction.type = 'iso'
    background.activity = 20 * MBq / activityScale

    # The sphere positions are asymmetric on purpose, so that the orientation
    # of the reconstruction can be checked against the GATE coordinates
    sphere1 = sim.add_source('GenericSource', 'sphere1')
    sphere1.particle = "gamma"
    set_source_energy_spectrum(sphere1, "Tc99m")
    sphere1.position.type = "sphere"
    sphere1.position.radius = 20 * mm
    sphere1.position.translation = [50 * mm, 0 * mm, 30 * mm]
    sphere1.direction.type = 'iso'
    sphere1.activity = 4 * MBq / activityScale

    sphere2 = sim.add_source('GenericSource', 'sphere2')
    sphere2.particle = "gamma"
    set_source_energy_spectrum(sphere2, "Tc99m")
    sphere2.position.type = "sphere"
    sphere2.position.radius = 15 * mm
    sphere2.position.translation = [-30 * mm, 45 * mm, -20 * mm]
    sphere2.direction.type = 'iso'
    sphere2.activity = 2 * MBq / activityScale

    sphere3 = sim.add_source('GenericSource', 'sphere3')
    sphere3.particle = "gamma"
    set_source_energy_spectrum(sphere3, "Tc99m")
    sphere3.position.type = "sphere"
    sphere3.position.radius = 10 * mm
    sphere3.position.translation = [0 * mm, -55 * mm, 0 * mm]
    sphere3.direction.type = 'iso'
    sphere3.activity = 1 * MBq / activityScale

    # add stat actor
    s = sim.add_actor("SimulationStatisticsActor", "Stats")
    s.track_types_flag = True

    # Gantry rotation (step-and-shoot, one run per angle)
    # Each run is one gantry position. The projection actor stacks the runs
    # as image slices.
    # GATE angle 0 places the head on the +y axis, and the angle increases
    # counterclockwise around +z.
    step_time = duration / n_angles
    sim.run_timing_intervals = [[k * step_time, (k + 1) * step_time] for k in range(n_angles)]
    step_angle = 360.0 / n_heads / n_angles
    start_angles = [i * 360.0 / n_heads for i in range(n_heads)]
    for i in range(n_heads):
        intevo.rotate_gantry(heads[i], radius, start_angles[i], step_angle, n_angles)

    sim.run()
    stats = sim.get_actor("Stats")
    print(stats)

    """
    GATE CODE ENDS
    """

    """
    This block contains mainly OMEGA related code

    OMEGA CODE BEGINS
    """
    import numpy as np
    import itk

    # Load necessary submodules
    from omegatomo.projector import proj
    from omegatomo.reconstruction import reconstructions_mainSPECT
    from omegatomo.util.checkCUDA import checkCUDA

    # Create the projectorClass class object
    options = proj.projectorClass()

    ###########################################################################
    ############################### LOAD DATA #################################
    ###########################################################################

    # Each head has its own projection image (MetaImage). The slices are
    # ordered as [angle 0: window 0, window 1, window 2, angle 1: window 0, ...]
    peak = 1          # index of the photopeak window in channels
    scatter_low = 0   # index of the lower scatter window in channels
    scatter_high = 2  # index of the upper scatter window in channels
    SinM = []
    ScatterLow = []
    ScatterHigh = []
    for i in range(n_heads):
        img = itk.imread(str(projs[i].get_output_path("counts")))
        # NumPy array is [slice, row (axial), column (transaxial)], where the
        # first row corresponds to the largest z-coordinate (+z)
        arr = itk.array_from_image(img).astype(np.float32)
        SinM.append(arr[peak::n_channels])
        ScatterLow.append(arr[scatter_low::n_channels])
        ScatterHigh.append(arr[scatter_high::n_channels])

    # Concatenate the heads (head 0 angles first, then head 1, ...) and convert
    # to OMEGA's (nRowsD, nColsD, nProjections) ordering, i.e.
    # (transaxial, axial, angle). The axial direction is flipped, since GATE's
    # projection rows go from +z to -z while OMEGA's columns go from -z to +z.
    # The same function is used for the scatter windows below so that they
    # stay consistent with the photopeak projections.
    def toOMEGA(p):
        return np.asfortranarray(np.transpose(np.concatenate(p, axis=0), (2, 1, 0))[:, ::-1, :])

    options.SinM = toOMEGA(SinM)
    options.nRowsD = options.SinM.shape[0]
    options.nColsD = options.SinM.shape[1]
    options.nProjections = options.SinM.shape[2]

    # Gantry angle of every projection (degrees), same order as the projections
    gate_angles = np.concatenate([start_angles[i] + step_angle * np.arange(n_angles) for i in range(n_heads)])
    # GATE angle 0 = head on the +y axis, whereas in OMEGA angle 0 = detector on
    # the +x axis, hence the 90 degree shift
    options.angles = (gate_angles + 90.).astype(np.float32)

    # Distance from the center of rotation to the collimator face (mm) for every
    # projection. GATE's orbit radius is measured to the front face of the head
    # shielding, the collimator face is further away
    p = intevo.get_geometrical_parameters()[collimator]
    colli_face = radius + p.half_box_size - p.psd + p.collimator_position
    options.radiusPerProj = np.full(options.nProjections, colli_face / mm, dtype=np.float32)

    ###########################################################################
    ########################### SCANNER PROPERTIES ############################
    ###########################################################################

    # The first head is used to obtain the detector and collimator parameters
    # (all the heads are identical). The positions are in the head-local
    # coordinates.
    crystal = sim.volume_manager.get_volume("spect0_crystal")

    ### Crystal thickness (mm)
    # Thickness of the NaI crystal
    options.cr_p = crystal.size[0]

    ### Pixel size (mm)
    options.dPitchX = proj_spacing[0]
    options.dPitchY = proj_spacing[1]

    ### Scanner name
    # Used for naming purposes (measurement data)
    options.machine_name = 'Siemens_Intevo_GATE_example'

    ###########################################################################
    ########################### IMAGE PROPERTIES ##############################
    ###########################################################################

    ### Reconstructed image pixel count
    # NOTE: Non-square image sizes (X- and Y-direction) may not work
    options.Nx = 64 # X-direction
    options.Ny = 64 # Y-direction
    options.Nz = 64 # Z-direction (number of axial slices)

    ### FOV size [mm]
    # NOTE: Non-cubical voxels may not work
    # 64 x 4.8 mm = 307 mm covers the 200 mm phantom (the projections
    # themselves cover the whole 533 x 387 mm detector)
    options.FOVa_x = options.dPitchX * options.Nx # [mm], x-axis of FOV (transaxial)
    options.FOVa_y = options.FOVa_x # [mm], y-axis of FOV (transaxial)
    options.axial_fov = options.dPitchY * options.Nz # [mm], z-axis of FOV (axial)

    ### Flip the image?
    options.flipImageX = False
    options.flipImageY = False
    options.flipImageZ = False

    ### How much is the image rotated in degrees?
    # NOTE: The rotation is done in the detector space (before reconstruction).
    # Positive values perform the rotation in counterclockwise direction
    # NOTE: The angles defined above already align the image with the GATE
    # frame (image row direction = GATE x, column direction = GATE y, slice =
    # GATE z), so no additional rotation is needed.
    options.offangle = 0

    ###########################################################################
    ############################## CORRECTIONS ################################
    ###########################################################################

    ######################### Attenuation correction ##########################
    options.attenuation_correction = True
    # Attenuation map in units of 1/mm on the reconstruction grid. Here it is
    # computed analytically for the water cylinder (mu = 0.0154 1/mm at 140 keV).
    # For a voxelized phantom, use e.g. GATE's AttenuationImageActor or a CT image
    mu_water = 0.0154
    dx = options.FOVa_x / options.Nx
    dz = options.axial_fov / options.Nz
    x = (np.arange(options.Nx) - (options.Nx - 1) / 2.) * dx
    y = (np.arange(options.Ny) - (options.Ny - 1) / 2.) * dx
    z = (np.arange(options.Nz) - (options.Nz - 1) / 2.) * dz
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    options.vaimennus = np.asfortranarray(((X**2 + Y**2 <= (phantom.rmax / mm)**2) & (np.abs(Z) <= phantom.dz / mm)) * mu_water, dtype=np.float32)

    ######################### Normalization correction ########################
    options.normalization_correction = False

    ############################ Scatter correction ###########################
    # Triple energy window (TEW) scatter correction. The scatter estimate is
    # 0.5 * (C_low * w_peak / w_low + C_high * w_peak / w_high), where C is
    # the number of counts in the scatter window and w the window width.
    # options.ScatterC[0] contains the lower scatter window and
    # options.ScatterC[1] contains the upper scatter window (sizes equal
    # options.SinM). If only one window is input, dual energy window (DEW) is
    # used.
    # See for example: 10.1371/journal.pone.0269542
    options.scatter_correction = True
    options.ScatterC = [toOMEGA(ScatterLow), toOMEGA(ScatterHigh)]
    options.eWin = np.array([channels[peak]["min"], channels[peak]["max"]]) / keV # Main energy window: [lowerLimit upperLimit]
    options.eWinL = np.array([channels[scatter_low]["min"], channels[scatter_low]["max"]]) / keV # Lower energy window: [lowerLimit upperLimit]
    options.eWinU = np.array([channels[scatter_high]["min"], channels[scatter_high]["max"]]) / keV # Upper energy window: [lowerLimit upperLimit]
    # The scatter estimate is included in the forward model (as an additive
    # term) instead of being subtracted from the data, which keeps the data
    # Poisson distributed.
    options.corrections_during_reconstruction = True

    ########################### Resolution recovery ##########################
    ### Collimator-detector response function (CDRF)
    # The collimator parameters below are obtained from the GATE geometry.
    # NOTE: GATE's collimator holes are hexagonal (the radius below is the
    # hexagon radius, 0.555 mm for LEHR, i.e. flat-to-flat 1.11 mm), OMEGA
    # approximates the hexagonal hole with a round one.
    # NOTE: For projector type 1 the CDRF is determined by the ray shifts
    # (options.rayShiftsDetector and options.rayShiftsSource), which are
    # calculated automatically from the below collimator parameters and the
    # number of rays. See the Prospecta example for other CDRF input options.
    holes = sim.volume_manager.get_volume("spect0_collimator_hole1")
    colli_vol = sim.volume_manager.get_volume("spect0_collimator")
    # Collimator hole length (mm)
    options.colL = holes.height
    # Collimator hole radius (mm)
    options.colR = holes.radius
    # Distance from the collimator back face to the crystal front face (mm)
    options.colD = (crystal.translation[0] - crystal.size[0] / 2.) - (colli_vol.translation[0] + colli_vol.size[0] / 2.)
    # Intrinsic resolution (FWHM, mm) = spatial blurring of the Intevo digitizer
    # (blur_fwhm is given separately for each axis, all are equal)
    options.iR = float(sim.actor_manager.get_actor("digit0_sblur").blur_fwhm[0])
    # Focal distance (XY)
    options.colFxy = np.inf
    # Focal distance (Z)
    options.colFz = np.inf
    # Number of rays per detector pixel (axial and transaxial directions)
    options.n_rays_axial = 4
    options.n_rays_transaxial = 8

    ###########################################################################
    ############################# MISC PROPERTIES #############################
    ###########################################################################

    ### Name of current datafile/examination
    # This is used to name the saved measurement data and also load it in
    # future sessions.
    options.name = 'gate_intevo_spect_example'

    ### Show status messages
    # These are e.g. time elapsed on various functions and what steps have been
    # completed. It is recommended to keep this 1.  Maximum value of 3 is
    # supported.
    options.verbose = 1

    ### Device used
    # Uncomment the below lines and run them to determine the available device
    # numbers:
    # from omegatomo.util.devinfo import deviceInfo
    # deviceInfo(True)
    options.deviceNum = 0

    ### Use CUDA/HIP
    # Selecting this to True will use CUDA/HIP kernels/code instead of OpenCL. This
    # only works if the CUDA/HIP code was successfully built. This is recommended
    # if you have CUDA/HIP-capable device.
    options.useCUDA = checkCUDA(options.deviceNum)

    ### Use CPU
    # Selecting this to True will use CPU-based code instead of OpenCL or CUDA.
    # Not recommended, even OpenCL with CPU should be used before this.
    options.useCPU = False

    ############################### PROJECTOR #################################
    ### Type of projector to use for the geometric matrix
    # 1 = (Improved) Siddon ray-based projector
    # 2 = Orthogonal distance ray tracing
    # 6 = Rotation-based projector
    # See the documentation on some details on the projectors:
    # https://omega-doc.readthedocs.io/en/latest/selectingprojector.html
    options.projector_type = 1

    ######################### RECONSTRUCTION SETTINGS #########################
    ### Number of iterations (all reconstruction methods)
    options.Niter = 4

    ### Number of subsets
    options.subsets = 8

    ### Subset type (n = subsets)
    # 8 = Use every nth projection image (recommended for projector_type = 6)
    # 9 = Randomly select the projection images
    # 10 = Use golden angle sampling to select the subsets (not recommended for PET)
    # 11 = Use prime factor sampling to select the projection images
    options.subsetType = 8

    ### Initial value for the reconstruction
    options.x0 = np.ones((options.Nx, options.Ny, options.Nz), dtype=np.float32)

    ############################## ML-METHODS ################################
    ### Ordered Subsets Expectation Maximization (OSEM) OR Maximum-Likelihood
    ### Expectation Maximization (MLEM) (if subsets = 1)
    options.OSEM = True


    ############################### MAP-METHODS ###############################
    # Any algorithm selected here will utilize any of the priors selected below
    # this. Note that only one algorithm and prior combination is allowed! You
    # can also use most of these algorithms without priors (such as PKMA or
    # PDHG).
    ### Modified BSREM (MBSREM)
    options.MBSREM = False

    ### Preconditioned Krasnoselskii-Mann algorithm (PKMA)
    options.PKMA = False

    ### Primal-dual hybrid gradient (PDHG) with Kullback-Leibler minimization
    options.PDHGKL = False


    ################################# PRIORS ##################################
    ### Median Root Prior (MRP)
    options.MRP = False

    ### Non-local Means (NLM) prior
    options.NLM = False

    ### Relative difference prior
    options.RDP = False


    ############################ ENFORCE POSITIVITY ###########################
    ### Applies to PDHG, PDHGL1, PDDY, FISTA, FISTAL1, MBSREM, MRAMLA, PKMA
    # Enforces positivity in the estimate after each iteration
    options.enforcePositivity = True


    ############################# PKMA PROPERTIES #############################
    ### Step size (alpha) parameter for PKMA
    # If a scalar (or an empty) value is used, then the alpha parameter is
    # computed automatically as alpha_PKMA(oo) = 1 + (options.rho_PKMA *((i -
    # 1) * options.subsets + ll)) / ((i - 1) * options.subsets + ll +
    # options.delta_PKMA), where i is the iteration number and l the subset
    # number. The input number thus has no effect. options.rho_PKMA and
    # options.delta_PKMA are defined below.
    # If, on the other hand, a vector is input then the input alpha values are
    # used as is without any modifications (the length has to be at least the
    # number of iterations * number of subsets).
    options.alpha_PKMA = 0

    ### rho_PKMA
    # This value is ignored if a vector input is used with alpha_PKMA
    options.rho_PKMA = 0.95

    ### delta_PKMA
    # This value is ignored if a vector input is used with alpha_PKMA
    options.delta_PKMA = 1

    ############################# PRECONDITIONERS #############################
    ### Applies to PDHG, PDHGL1, PDHGKL, PKMA, MBSREM, MRAMLA, PDDY, FISTA and
    ### FISTAL1
    # Measurement-based preconditioners
    # precondTypeMeas(0) = Diagonal normalization preconditioner (1 / (A1))
    # precondTypeMeas(1) = Filtering-based preconditioner
    options.precondTypeMeas[0] = False
    if options.PDHG or options.PDHGKL:
        options.precondTypeMeas[1] = True

    # Image-based preconditioners
    # Setting options.precondTypeImage[1] = True when using PKMA, MRAMLA or
    # MBSREM is recommended
    # precondTypeImage(0) = Diagonal normalization preconditioner (division with
    # the sensitivity image 1 / (A^T1), A is the system matrix)
    # precondTypeImage(1) = EM preconditioner (f / (A^T1), where f is the current
    # estimate)
    # precondTypeImage(2) = IEM preconditioner (max(n, fhat, f)/ (A^T1), where
    # fhat is an estimate of the final image and n is a small positive number)
    # precondTypeImage(3) = Momentum-like preconditioner (basically a step size
    # inclusion)
    # precondTypeImage(4) = Gradient-based preconditioner (Uses the normalized
    # divergence (sum of the gradient) of the current estimate)
    # precondTypeImage(5) = Filtering-based preconditioner
    # precondTypeImage(6) = Curvature-based preconditioner
    options.precondTypeImage[0] = False
    if options.PKMA or options.MBSREM:
        options.precondTypeImage[1] = True
    options.precondTypeImage[2] = False
    options.precondTypeImage[3] = False
    options.precondTypeImage[4] = False
    options.precondTypeImage[5] = False
    options.precondTypeImage[6] = False


    ######################### REGULARIZATION PARAMETER ########################
    ### The regularization parameter for ALL regularization methods (priors)
    options.beta = 1


    ######################### NEIGHBORHOOD PROPERTIES #########################
    ### How many neighboring pixels are considered
    # With MRP, NLM
    # E.g. if Ndx = 1, Ndy = 1, Ndz = 0, then you have 3x3 square area where
    # the pixels are taken into account (I.e. (Ndx*2+1)x(Ndy*2+1)x(Ndz*2+1)
    # area).
    # NOTE: Currently Ndx and Ndy must be identical.
    # For NLM this is often called the "search window".
    options.Ndx = 2
    options.Ndy = 2
    options.Ndz = 1


    ############################## RDP PROPERTIES #############################
    ### Edge weighting factor
    # Higher values sharpen the image, smaller values make it smoother
    # Note that this affects NLRD as well
    options.RDP_gamma = 1

    # If True, includes also the "diagonal" corners in the neighborhood in RDP
    # By default, only the sides which the current voxel shares a side are
    # included
    # See https://omega-doc.readthedocs.io/en/latest/algorithms.html#rdp for
    # details
    # Default is False
    options.RDPIncludeCorners = False

    ###########################################################################
    ###########################################################################
    ###########################################################################
    ###########################################################################

    # pz, the reconstructed image
    # fp, the forward projections (if selected, i.e. options.storeFP = True)
    pz, fp = reconstructions_mainSPECT(options)

    """
    OMEGA CODE ENDS
    """

    # import matplotlib as plt

    # plt.pyplot.imshow(pz[:,:,options.Nz // 2])

    from omegatomo.util.volume3Dviewer import volume3Dviewer
    volume3Dviewer(pz)

    from scipy.io import savemat

    mdic = {"pz": pz}

    savemat(os.path.join(outputDir, "SPECTIntevoRecon.mat"), mdic)
