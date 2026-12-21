#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This example file can be used for seamless GATE --> OMEGA reconstruction
The GATE simulation is performed first where the output data is stored as
ROOT files. GATE's online coincidence sorter (CoincidenceSorterActor) is used
to create the coincidences during the simulation, i.e. no separate sorting step
is needed (an offline sorter alternative is included as a comment). Delayed 
coincidences are also supported. A sinogram is then created by OMEGA from the 
simulated coincidences and then reconstructed.
A water cylinder phantom with two rod sources is simulated. The same options as
in the GATE 9 examples (gate_PET.py) can be used to obtain the true, scattered
and random coincidences (see the settings affecting both GATE and OMEGA below).
The attenuation image of the phantom is obtained from GATE (AttenuationImageActor)
and used in the attenuation correction.
This example uses the Philips Vereos PET scanner, but any cylindrical PET
scanner can be used here.
Requires GATE (opengate) 10.1.1 or newer.
Note that, in general, OMEGA uses the transaxial crystal numbers and axial ring
numbers to create the output sinogram. Transaxial crystal numbers mean the crystal 
indices on a single crystal ring in the transaxial axis. Ring numbers are the axial 
crystal indices along the bore. Ring, in this context, is only one crystal, not a 
block. See _crystalIndices below.
"""
import opengate as gate
import opengate.contrib.pet.philipsvereos as pet_vereos
from opengate.userhooks import check_production_cuts

# The crystal indices of the singles of a chunk of coincidences (pandas DataFrame with the columns
# PreStepUniqueVolumeID1 and PreStepUniqueVolumeID2) from the volume IDs (module, stack, die, crystal copy numbers).
# Returns the transaxial ring positions (ring_pos1, ring_pos2) and the ring numbers (ring_number1, ring_number2) of the
# two singles. Used for both the prompt (Coincidences) and the delayed (Delayed) coincidences.
def _crystalIndices(chunk, nBlocks, nStacksTr, nStacksAx, nDieTr, nDieAx, nCrystalTr, nCrystalAx):
    import numpy as np

    # Get the module, stack, die and crystal numbers
    pattern = r'-([0-9]{1,2})_([0-9]{1,2})_([0-9]{1,2})_([0-9]{1,2})_([0-9]{1,2})_([0-9]{1,2})$'

    joku1 = chunk["PreStepUniqueVolumeID1"].astype(str)

    # Extract using regex
    extracted = joku1.str.extract(pattern)

    # Convert extracted columns to NumPy arrays with dtype uint16
    XX1 = extracted[2].astype(np.uint16).to_numpy()
    YY1 = extracted[3].astype(np.uint16).to_numpy()
    ZZ1 = extracted[4].astype(np.uint16).to_numpy()
    TT1 = extracted[5].astype(np.uint16).to_numpy()

    del joku1

    joku2 = chunk["PreStepUniqueVolumeID2"].astype(str)

    extracted = joku2.str.extract(pattern)

    XX2 = extracted[2].astype(np.uint16).to_numpy()
    YY2 = extracted[3].astype(np.uint16).to_numpy()
    ZZ2 = extracted[4].astype(np.uint16).to_numpy()
    TT2 = extracted[5].astype(np.uint16).to_numpy()

    del extracted
    del joku2

    # Ring number of the first photon
    ring_number1 = np.uint16(np.mod(YY1, nStacksAx) * nCrystalAx * nDieAx +
                          ((np.mod(ZZ1, nDieAx)) * nCrystalAx + (np.mod(TT1, nCrystalAx))))

    # ring number of the second photon
    ring_number2 = np.uint16(np.mod(YY2, nStacksAx) * nCrystalAx * nDieAx +
                          ((np.mod(ZZ2, nDieAx)) * nCrystalAx + (np.mod(TT2, nCrystalAx))))

    # Transaxial ring position of the first photon
    ring_pos1 = np.uint16(np.mod(XX1, nBlocks) * nCrystalTr * nStacksTr * nDieTr +
                      np.floor(TT1 / nCrystalAx) + np.floor(YY1 / nStacksAx) * nCrystalTr * nDieTr
                      + np.floor(ZZ1 / nDieAx) * nCrystalTr)

    # Transaxial ring position of the second photon
    ring_pos2 = np.uint16(np.mod(XX2, nBlocks) * nCrystalTr * nStacksTr * nDieTr +
                      np.floor(TT2 / nCrystalAx) + np.floor(YY2 / nStacksAx) * nCrystalTr * nDieTr
                      + np.floor(ZZ2 / nDieAx) * nCrystalTr)

    return ring_pos1, ring_pos2, ring_number1, ring_number2


# GATE's AttenuationImageActor cannot be used in a multi-threaded simulation and
# it fails if the simulation contains materials that are not found in the
# phantom (e.g. the scanner materials). The attenuation image is thus computed
# in a separate, single-threaded GATE simulation that contains only the world
# and the phantom. The simulation is run in a separate Python process
# (only one GATE simulation is allowed per Python process), this is the script
# that process runs. Arguments: phantom image file, output directory, name of
# the attenuation image file and the energy (keV).
# The result is an image in the unit 1/cm with the same grid as the phantom image.
_ATTENUATION_IMAGE_SCRIPT = """
import sys
import opengate as gate
phantomFile, outputDir, muMapFile, energy = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
sim = gate.Simulation()
sim.g4_verbose = False
sim.progress_bar = False
sim.number_of_threads = 1
sim.output_dir = outputDir
sim.world.size = [3 * gate.g4_units.m, 3 * gate.g4_units.m, 3 * gate.g4_units.m]
sim.world.material = "G4_AIR"
phantom = sim.add_volume("Image", "phantom")
phantom.image = phantomFile
phantom.material = "G4_AIR"
phantom.voxel_materials = [[0, 1, "G4_AIR"], [1, 2, "G4_WATER"]]
phantom.translation = [0, 0, 0]
muMap = sim.add_actor("AttenuationImageActor", "muMap")
muMap.image_volume = phantom
muMap.output_filename = muMapFile
muMap.energy = energy * gate.g4_units.keV
# "EPDL" or "NIST"
muMap.database = "EPDL"
muMap.attenuation_image.write_to_disk = True
sim.run_timing_intervals = [[0, 0.001 * gate.g4_units.second]]
sim.run()
"""


if __name__ == "__main__":

    import os
    import sys
    import subprocess
    import numpy as np
    import uproot

    # Load necessary submodules
    from omegatomo.projector import proj
    from omegatomo.reconstruction import reconstructions_main
    from omegatomo.util.checkCUDA import checkCUDA
    from omegatomo.util.sinogram import saveSinogram

    # Create the projectorClass class object
    # The options are created here since some of them affect both the GATE
    # simulation and the OMEGA data formation
    options = proj.projectorClass()

    ###########################################################################
    ######## SETTINGS AFFECTING BOTH THE GATE SIMULATION AND OMEGA DATA #######
    ###########################################################################

    ### Include a water phantom
    # If True, a water cylinder (radius 130 mm, axial length 180 mm, limited to
    # the axial FOV below) is added to the simulation, with the sources inside
    # it. The phantom causes scattering and attenuation of the photons. The
    # attenuation image of the phantom is obtained from GATE and used in the
    # OMEGA attenuation correction.
    # If False, the sources are in air, there is no phantom and no attenuation
    # correction is used.
    use_phantom = True

    ### Reconstructed image size and FOV
    # The phantom is voxelized on the same grid as the reconstructed image
    # so that the attenuation image from GATE can be used as it is in the
    # reconstruction, i.e. these are needed already in the simulation.
    ### Transaxial FOV size (mm), this is the length of the x (vertical/row) side
    # of the FOV (same is used for the column direction)
    options.FOVa_x = 576

    ### Axial FOV (mm)
    options.axial_fov = 164

    ### Reconstructed image pixel count (X/row-direction)
    options.Nx = 128

    ### Y/column-direction
    options.Ny = 128

    ### Z-direction (number of slices) (axial)
    options.Nz = 79

    ### Trues, scatter and randoms
    # These are the same options as in the GATE 9 examples (e.g. gate_PET.py).
    # NOTE: They affect both the GATE simulation (the counters needed for the
    # classification of the coincidences are only stored when one of the below
    # options is selected) and the OMEGA data formation. They have to be set
    # before the simulation is run.
    # The coincidences are classified as follows (as in the OMEGA GATE 9 data
    # import):
    # Random coincidence: the two singles originate from different decays
    # (EventID1 != EventID2).
    # Scattered coincidence: not a random and at least one of the singles has
    # scattered (Compton or Rayleigh, in the phantom or in the detector) in one
    # of the selected scatter components (see below).
    # True coincidence: not a random and neither single has scattered in the
    # selected components.
    # Only the coincidences are classified. The delayed coincidences (randoms
    # estimate) are simulated with a second coincidence sorter with a delayed
    # window, see the randoms correction options below.

    ### Obtain trues (true coincidences)
    # If this is set to True then, in addition to the normal coincidences
    # (prompts), trues are also obtained and saved.
    options.obtain_trues = False

    ### Reconstruct the true coincidences
    # If this is set to True, then the True coincidences will be used for
    # reconstruction (this also selects obtain_trues).
    # NOTE: If both this and reconstruct_scatter are set, then the trues are
    # reconstructed, but not the scatter.
    options.reconstruct_trues = False

    ### Obtain scattered coincidences
    # If this is set to True, then scattered coincidences are saved separately.
    # These events are not used for scatter correction though, but a separate
    # scatter sinogram will be created. The scatter elements included can be
    # selected below.
    options.store_scatter = False

    ### What scatter components are included in the scatter part
    # (1 means that component is included, 0 means it is not included in the
    # scatter data)
    # First: Compton scattering in the phantom, second: Compton scattering in
    # the detector, third: Rayleigh scattering in the phantom, fourth: Rayleigh
    # scattering in the detector.
    # If store_scatter is set to True, at least one value has to be 1. E.g. [1,
    # 0, 1, 0] will save Compton and Rayleigh scattering in the phantom.
    # NOTE: Only the selected components are recorded in the GATE simulation,
    # and the trues exclude all the recorded components. I.e. the selected
    # scatter types are removed from the trues (as in the GATE 9 import, where
    # all components in the file are excluded from the trues), while the
    # scatter types that are not selected remain in the trues.
    # NOTE 2: The detector scatter (second and fourth) can be selected, but in
    # GATE 10.1.1 the scatter counters are updated one step late. Compton
    # scattering in the crystals is thus undercounted (e.g. a scattering
    # followed immediately by the absorption is not counted) while the
    # scattering in the phantom is not affected. Selecting the detector
    # scatter also removes the (counted) events from the trues, but a part of
    # the Compton scattering in the detector still ends up in the trues.
    # The default is Compton and Rayleigh scattering in the phantom.
    options.scatter_components = np.array([True, False, True, False])

    ### Reconstruct the scattered coincidences
    # If this is set to True, then the scattered coincidences will be used for
    # reconstruction (this also selects store_scatter).
    # NOTE: If both this and reconstruct_trues are set, then the trues are
    # reconstructed, but not the scatter.
    options.reconstruct_scatter = False

    ### Obtain (true) random coincidences
    # If this is set to True then coincidence events that are genuine random
    # events are stored separately.
    # These events are not used for randoms correction, but a separate randoms
    # sinogram will be created.
    options.store_randoms = False

    ### Randoms correction
    # If this is set to True, the delayed coincidences are simulated with a
    # second coincidence sorter whose window is shifted by delayedOffset (see
    # below). The delayed coincidences (tree "Delayed" in the same ROOT file)
    # are an estimate of the random coincidences, the estimate is stored in
    # options.SinDelayed and the randoms correction is performed during the
    # reconstruction. This has to be set before the simulation is run.
    # NOTE: Randoms correction is not used if trues or scatter are
    # reconstructed (reconstruct_trues, reconstruct_scatter).
    options.randoms_correction = True

    ### Offset of the delayed coincidence window (ns)
    # A single is paired with an earlier single if their time difference is
    # between delayedOffset and delayedOffset + the coincidence window. It has
    # to be longer than the coincidence window, but much shorter than the
    # activity change (decay) time and long enough that the delayed window
    # does not contain true coincidences (the time difference of the two
    # annihilation photons is below a nanosecond).
    delayedOffset = 500

    # Reconstructing trues or scatter requires that they are also obtained
    if options.reconstruct_trues:
        options.obtain_trues = True
    if options.reconstruct_scatter:
        options.store_scatter = True
    if options.reconstruct_trues and options.reconstruct_scatter:
        print('Both reconstruct trues and scatter selected, reconstructing only trues.')
        options.reconstruct_scatter = False
    if options.randoms_correction and (options.reconstruct_trues or options.reconstruct_scatter):
        print('Trues or scatter are reconstructed, randoms correction is not used.')
        options.randoms_correction = False
    # The scatter counters are needed if trues or scatter are classified
    # (the randoms need only the event IDs)
    classifyScatter = options.obtain_trues or options.store_scatter
    classifyCoincidences = classifyScatter or options.store_randoms

    ###########################################################################

    """
    This block contains only GATE 10 related code.

    GATE CODE BEGINS
    """

    sim = gate.Simulation()
    
    sim.g4_verbose = False
    sim.visu = False
    sim.check_volumes_overlap = False
    sim.random_seed = 123456789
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

    # add a PET VEREOS
    # create_mat=True defines the required materials (LYSO, ABS, etc.), no
    # external material database is needed
    pet = pet_vereos.add_pet(sim, "pet", create_housing=False, create_mat=True)
            
    crystal = sim.volume_manager.volumes[f"{pet.name}_crystal"]
    
    # Get the number of blocks, stacks, die and crystals
    nBlocks = int(sim.volume_manager.volumes[f"{pet.name}_module"].translation.shape[0])
    nStacksTr = int(sim.volume_manager.volumes[f"{pet.name}_module"].size[1] // sim.volume_manager.volumes[f"{pet.name}_stack"].size[1])
    nStacksAx = int(sim.volume_manager.volumes[f"{pet.name}_module"].size[2] // sim.volume_manager.volumes[f"{pet.name}_stack"].size[2])
    nDieTr = int(sim.volume_manager.volumes[f"{pet.name}_stack"].size[1] // sim.volume_manager.volumes[f"{pet.name}_die"].size[1])
    nDieAx = int(sim.volume_manager.volumes[f"{pet.name}_stack"].size[2] // sim.volume_manager.volumes[f"{pet.name}_die"].size[2])
    nCrystalTr = int(sim.volume_manager.volumes[f"{pet.name}_die"].size[1] // sim.volume_manager.volumes[f"{pet.name}_crystal"].size[1])
    nCrystalAx = int(sim.volume_manager.volumes[f"{pet.name}_die"].size[2] // sim.volume_manager.volumes[f"{pet.name}_crystal"].size[2])

    # Angle of the first module (block) in the GATE coordinate system. The first module of the Philips Vereos model
    # is at 190 degrees. It is used below as options.firstBlockAngle, i.e. OMEGA places the detector ring (a regular
    # polygon) with the first block at this angle and the reconstructed image is in the GATE coordinate system
    moduleTranslation = np.asarray(sim.volume_manager.volumes[f"{pet.name}_module"].translation, dtype=np.float64)
    firstModuleAngle = np.degrees(np.arctan2(moduleTranslation[0, 1], moduleTranslation[0, 0])) % 360.
    
    # physics
    sim.physics_manager.physics_list_name = "G4EmStandardPhysics_option4"
    sim.physics_manager.set_production_cut("world", "all", 1 * m)

    # cuts
    reg2 = sim.physics_manager.add_region("reg2")
    reg2.production_cuts.all = 0.1 * mm
    reg2.associate_volume(f"{pet.name}_crystal")

    if use_phantom:
        # Water cylinder phantom (radius 130 mm, half length 90 mm) centered at the
        # origin. The phantom is a voxelized image volume (the AttenuationImageActor
        # works only with image volumes) with the same grid as the OMEGA
        # reconstruction (Nx x Ny x Nz voxels, FOV options.FOVa_x x options.FOVa_x x
        # options.axial_fov), centered on the scanner. The label image has the
        # value 0 for air and 1 for water. NOTE: Since the phantom is
        # voxelized, the edge of the cylinder is stair-stepped at the voxel size
        # of the reconstruction and the phantom cannot extend beyond the axial FOV
        # (164 mm), i.e. the phantom is in practice 164 mm long. The sources are
        # inside the phantom.
        import itk
        phantomFile = os.path.join(outputDir, 'PETVereosPhantom.mhd')
        dxP = options.FOVa_x / options.Nx
        dzP = options.axial_fov / options.Nz
        xP = (np.arange(options.Nx) - (options.Nx - 1) / 2.) * dxP
        zP = (np.arange(options.Nz) - (options.Nz - 1) / 2.) * dzP
        XP, YP, ZP = np.meshgrid(xP, xP, zP, indexing='ij')
        labelImage = ((XP**2 + YP**2 <= 130.**2) & (np.abs(ZP) <= 90.)).astype(np.uint8)
        # ITK uses the order z, y, x. The first index (x) of the OMEGA image is the GATE x axis
        itkImage = itk.image_from_array(np.ascontiguousarray(labelImage.transpose(2, 1, 0)))
        itkImage.SetSpacing([dxP, dxP, dzP])
        itkImage.SetOrigin([xP[0], xP[0], zP[0]])
        # The phantom is written before GATE creates the output folder
        if outputDir:
            os.makedirs(outputDir, exist_ok=True)
        itk.imwrite(itkImage, phantomFile)
        del labelImage, XP, YP, ZP

        phantom = sim.add_volume("Image", "phantom")
        phantom.image = phantomFile
        phantom.material = "G4_AIR"
        # Label 0 = air, label 1 = water
        phantom.voxel_materials = [[0, 1, "G4_AIR"], [1, 2, "G4_WATER"]]
        phantom.translation = [0 * cm, 0 * cm, 0 * cm]

        # Attenuation image of the phantom (1/cm) at 511 keV
        # Computed in a separate simulation, see _ATTENUATION_IMAGE_SCRIPT
        muMapFile = 'PETVereosMuMap.mhd'
        subprocess.run([sys.executable, '-c', _ATTENUATION_IMAGE_SCRIPT, phantomFile, outputDir, muMapFile, '511'], check=True)

    # opengate 10.1.2 changed source.activity to the TOTAL activity (all threads).
    # In opengate 10.1.1 and older it is the activity PER THREAD. activityScale
    # divides the activities below accordingly.
    import re
    from importlib.metadata import version
    gateVersion = tuple(int(v) for v in re.findall(r'\d+', version('opengate'))[:3])
    activityScale = 1 if gateVersion >= (10, 1, 2) else sim.number_of_threads

    # Two rod sources (inside the phantom, if used)
    source = sim.add_source('GenericSource', 'mysource')
    source.particle = "back_to_back"
    source.energy.type = "mono"
    source.energy.mono = 511 * keV
    source.activity = 5 * MBq / activityScale
    source.position.type = "cylinder"
    source.position.radius = 15 * mm
    source.position.dz = 164 * mm / 2.0
    source.position.translation = [-3 * cm, -7 * cm, 0 * cm]
    source.direction.type = 'iso'

    source2 = sim.add_source('GenericSource', 'mysource2')
    source2.particle = "back_to_back"
    source2.energy.type = "mono"
    source2.energy.mono = 511 * keV
    source2.activity = 10 * MBq / activityScale
    source2.position.type = "cylinder"
    source2.position.radius = 50 * mm
    source2.position.dz = 120 * mm / 2.0
    source2.position.translation = [7 * cm, 0 * cm, 0 * cm]
    source2.direction.type = 'iso'

    # add stat actor
    s = sim.add_actor("SimulationStatisticsActor", "Stats")
    s.track_types_flag = True

    # set user hook function
    sim.user_hook_after_init = check_production_cuts
    
    # Attributes stored for the singles (and thus also for the coincidences)
    attributes = ["EventID", "PostPosition", "TotalEnergyDeposit", "PreStepUniqueVolumeID", "GlobalTime"]

    # Counters needed for the classification of the coincidences into trues and
    # scatter. Only the counters of the selected scatter components
    # (options.scatter_components) are added. The number of Compton (compt) and
    # Rayleigh (Rayl) scattering steps of the track (including its parent
    # tracks, i.e. also the photon before e.g. an electron was created) are
    # counted separately in the phantom and in the crystals. The names are the
    # same as in the GATE 9 ROOT files with the first letter in upper case. The
    # names appear in the Coincidences tree as ComptonPhantom1,
    # ComptonPhantom2, ComptonCrystal1, etc.
    # NOTE: In GATE 10.1.1/2 these counters are updated one step late. The
    # Compton scatter inside the crystals is thus undercounted (a scattering
    # followed immediately by the absorption is not counted). The scattering in
    # the phantom is not affected. The randoms need only the EventID.
    # Rayleigh scattering requires G4EmStandardPhysics_option4 (used here).
    if classifyScatter:
        selectedComponents = np.zeros(4, dtype=bool)
        scTemp = np.atleast_1d(np.asarray(options.scatter_components)).ravel()
        selectedComponents[:min(4, scTemp.size)] = scTemp[:4] > 0
        scatterCounters = [("ComptonPhantom", "compt", "phantom"), ("ComptonCrystal", "compt", crystal.name),
                           ("RayleighPhantom", "Rayl", "phantom"), ("RayleighCrystal", "Rayl", crystal.name)]
        for k, (counterName, processName, volumeName) in enumerate(scatterCounters):
            # Only the selected components. No phantom, no phantom scattering
            if not selectedComponents[k] or (volumeName == "phantom" and not use_phantom):
                continue
            counter = sim.activate_auxiliary_attribute("ProcessDefinedStepInVolumeAttribute", counterName)
            counter.process_name = processName
            counter.volume_name = volumeName
            counter.propagate_from_parent_track = True
            attributes.append(counterName)

    # Necessary hits collection
    hc = sim.add_actor("DigitizerHitsCollectionActor", "Hits")
    hc.attached_to = crystal.name
    hc.authorize_repeated_volumes = True
    hc.attributes = attributes
    hc.root_output.write_to_disk = False

    # singles collection
    sc = sim.add_actor("DigitizerAdderActor", "Singles")
    sc.attached_to = hc.attached_to
    sc.authorize_repeated_volumes = True
    sc.input_digi_collection = hc.name
    # Hits are summed separately for each crystal
    sc.group_volume = crystal.name
    # sc.policy = "EnergyWinnerPosition"
    sc.policy = "EnergyWeightedCentroidPosition"
    sc.root_output.write_to_disk = False

    # Energy windowing
    ew = sim.add_actor("DigitizerEnergyWindowsActor", "EnergyWindows")
    ew.attached_to = hc.attached_to
    ew.input_digi_collection = sc.name
    ew.authorize_repeated_volumes = True
    ew.channels = [{"name": ew.name, "min": 450 * keV, "max": 613 * keV}]
    # PostPosition is needed by the coincidence sorter
    ew.attributes = attributes
    # opengate places relative output file names inside sim.output_dir
    ew.output_filename = 'PETVereosOMEGA.root'
    ew.root_output.write_to_disk = True
    
    # Coincidence sorter (online)
    # The coincidences are written to the same ROOT file as the singles
    # (tree "Coincidences")
    ns = gate.g4_units.nanosecond
    cc = sim.add_actor("CoincidenceSorterActor", "Coincidences")
    cc.input_digi_collection = ew.name
    # Coincidence window
    cc.window = 2 * ns
    # What to do when more than two singles are within the same window
    # "RemoveMultiples", "TakeAllGoods", "TakeWinnerOfGoods", "TakeIfOnlyOneGood",
    # "TakeWinnerIfIsGood" or "TakeWinnerIfAllAreGoods"
    cc.multiples_policy = "TakeWinnerOfGoods"
    # Minimum transaxial distance between the two singles
    cc.min_transaxial_distance = 128 * mm
    cc.transaxial_plane = "XY"
    # Maximum axial distance between the two singles
    cc.max_axial_distance = 164 * mm
    cc.output_filename = ew.output_filename

    # Delayed coincidences (randoms correction): a second sorter with the same
    # settings as above, but the coincidence window is shifted by the offset
    # (singles with a time difference between offset and offset + window are
    # paired). The coincidences are written to the same file as tree "Delayed".
    # NOTE: This requires multi_window = True (the default).
    if options.randoms_correction:
        dc = sim.add_actor("CoincidenceSorterActor", "Delayed")
        dc.input_digi_collection = cc.input_digi_collection
        dc.window = cc.window
        dc.offset = delayedOffset * ns
        dc.multiples_policy = cc.multiples_policy
        dc.min_transaxial_distance = cc.min_transaxial_distance
        dc.transaxial_plane = cc.transaxial_plane
        dc.max_axial_distance = cc.max_axial_distance
        dc.output_filename = cc.output_filename
    
    sim.run_timing_intervals = [[0 * sec, 30 * sec]]
    
    sim.run()
    stats = sim.get_actor("Stats")
    print(stats)
    
    # Alternative: Create the coincidences with GATE's offline sorter instead of
    # the online CoincidenceSorterActor above (remove the CoincidenceSorterActor
    # from the simulation if you use this)
    # NOTE: The offline sorter has no delayed window (no offset argument in
    # opengate.actors.coincidences.coincidences_sorter), i.e. the randoms
    # correction needs the online sorter above.
    # import os
    # from opengate.actors.coincidences import coincidences_sorter
    # coincidenceFile = os.path.join(outputDir, "coincidences.root")
    # # Remove old coincidences file if it exists
    # if os.path.exists(coincidenceFile):
    #     os.remove(coincidenceFile)
    # root_file = uproot.open(os.path.join(outputDir, "PETVereosOMEGA.root"))
    # singles_tree = root_file["EnergyWindows"]
    # coincidences_sorter(
    #     singles_tree,
    #     2 * ns,                  # time window
    #     "TakeWinnerOfGoods",     # policy
    #     128 * mm,                # min transaxial distance
    #     "xy",                    # transaxial plane
    #     164 * mm,                # max axial distance
    #     chunk_size=5000000,
    #     return_type='dict',
    #     output_file_path=coincidenceFile,
    #     output_file_format='root'
    # )
    # The tree is then root_file["Coincidences"] in coincidences.root
    
    """
    GATE CODE ENDS
    """
    
    """
    This block contains mainly OMEGA related code
    
    OMEGA CODE BEGINS
    """
    # Open the coincidence-file (same file as the singles)
    root_file = uproot.open(os.path.join(outputDir, "PETVereosOMEGA.root"))
    coincidences = root_file["Coincidences"]
    # The tree contains the following attributes for both singles of each
    # coincidence (suffix 1 and 2): EventID, GlobalTime, PostPosition_X/Y/Z,
    # TotalEnergyDeposit and PreStepUniqueVolumeID.
    # EventID1 != EventID2 identifies random coincidences and the difference
    # GlobalTime1 - GlobalTime2 can be used for time-of-flight (TOF).
    # If the scatter counters were stored (obtain_trues or store_scatter), the
    # tree also contains ComptonPhantom1/2, ComptonCrystal1/2, RayleighPhantom1/2
    # and RayleighCrystal1/2.
    
    
    # Needed to compute the diameter of the scanner
    dist = sim.volume_manager.volumes[f"{pet.name}_module"].translation
    # Scanner parameters neede for reconstruction
    # OMEGA's built-in coordinate creator assumes a block-like cylindrical system:
    # modules in axial direction
    options.blocks_per_ring = nBlocks
    # Number of crystals in axial direction
    options.cryst_per_block_axial = nCrystalAx * nDieAx
    # Number of stacks in axial direction
    options.linear_multip = nStacksAx
    # number of crystals in transaxial direction
    options.cryst_per_block = nCrystalTr * nStacksTr * nDieTr
    # Number of detectors per ring
    detPerRing = int(options.blocks_per_ring * options.cryst_per_block)
    # Span factor/axial compression
    options.span = 1
    # Number of radial positions (views) in sinogram
    options.Ndist = 520
    # Number of angles (tangential positions) in sinogram
    options.Nang = detPerRing // 2
    # Number of crystal rings
    options.rings = options.cryst_per_block_axial * options.linear_multip
    # Maximum ring difference
    options.ring_difference = options.rings - 1
    
    # Initialize the sinograms
    # Sino = Prompts (all coincidences)
    # SinoT = Trues sinogram (obtain_trues)
    # SinoC = Scattered events sinogram (store_scatter)
    # SinoR = Random events sinogram (store_randoms) (these are the true randoms)
    Sino = np.zeros(0, dtype=np.uint16)
    SinoT = np.zeros(0, dtype=np.uint16)
    SinoC = np.zeros(0, dtype=np.uint16)
    SinoR = np.zeros(0, dtype=np.uint16)
    # SinoD = Delayed coincidences sinogram (randoms_correction), the randoms estimate
    SinoD = np.zeros(0, dtype=np.uint16)
    # Number of coincidences in each class
    nPrompts = 0
    nTrues = 0
    nScatter = 0
    nRandoms = 0
    nDelayed = 0

    # Scatter components: Compton phantom, Compton detector, Rayleigh phantom
    # and Rayleigh detector
    scatterNames = ["ComptonPhantom", "ComptonCrystal", "RayleighPhantom", "RayleighCrystal"]
    scatterComponents = np.zeros(4, dtype=np.uint8)
    scTemp = np.atleast_1d(np.asarray(options.scatter_components)).ravel()
    scatterComponents[:min(4, scTemp.size)] = scTemp[:4].astype(np.uint8)
    # The scatter counters that are in the file
    treeKeys = coincidences.keys()
    scatterFound = [name + "1" in treeKeys and name + "2" in treeKeys for name in scatterNames]
    if classifyCoincidences and not ("EventID1" in treeKeys and "EventID2" in treeKeys):
        print('No event IDs found from the ROOT file, unable to obtain trues/scatter/randoms')
        options.obtain_trues = False
        options.store_scatter = False
        options.store_randoms = False
        options.reconstruct_trues = False
        options.reconstruct_scatter = False
        classifyCoincidences = False
    if options.store_scatter and not any(np.logical_and(scatterFound, scatterComponents > 0)):
        print('Store scatter selected, but none of the selected scatter components were found from the ROOT file')

    # Load the coincidences and create the sinograms in chunks
    for chunk in coincidences.iterate(step_size=70000000, library="pd"):
    
        num_entries = chunk.shape[0]
        
        # Crystal indices of the two singles
        ring_pos1, ring_pos2, ring_number1, ring_number2 = _crystalIndices(chunk, nBlocks, nStacksTr, nStacksAx, nDieTr, nDieAx,
                                                                           nCrystalTr, nCrystalAx)
        koko = ring_pos1.size

        # Create the sinogram
        # The data is appended to the previous sinogram, if non-empty
        Sino = saveSinogram(ring_pos1, ring_pos2, ring_number1, ring_number2, options.Nang, options.Ndist, options.ring_difference,
                           span = options.span, rings = options.rings, Sino = Sino)
        nPrompts += koko

        if classifyCoincidences:
            # Random coincidences, the singles are from different decays
            randomEvent = chunk["EventID1"].to_numpy() != chunk["EventID2"].to_numpy()
            # Number of scatterings of each component for both singles (zero for
            # the components that are not in the file)
            counts = []
            for k in range(4):
                if scatterFound[k]:
                    counts.append((chunk[scatterNames[k] + "1"].to_numpy(), chunk[scatterNames[k] + "2"].to_numpy()))
                else:
                    counts.append((np.zeros(koko, dtype=np.int32), np.zeros(koko, dtype=np.int32)))
            # Trues: not random and no scattering in any component
            trueEvent = ~randomEvent
            for k in range(4):
                trueEvent &= (counts[k][0] == 0) & (counts[k][1] == 0)
            # Scatter: not random and scattered. The first component (in the
            # order above) that has scattered defines the scattering type of
            # the event and the event is included only if this component is selected.
            scatterEvent = np.zeros(koko, dtype=bool)
            notClassified = ~randomEvent
            for k in range(4):
                scattered = notClassified & ((counts[k][0] > 0) | (counts[k][1] > 0))
                if scatterComponents[k] > 0:
                    scatterEvent |= scattered & ((counts[k][0] >= scatterComponents[k]) | (counts[k][1] >= scatterComponents[k]))
                notClassified &= ~scattered

            if options.obtain_trues:
                SinoT = saveSinogram(ring_pos1[trueEvent], ring_pos2[trueEvent], ring_number1[trueEvent], ring_number2[trueEvent], options.Nang, options.Ndist,
                                     options.ring_difference, span = options.span, rings = options.rings, Sino = SinoT)
                nTrues += int(np.count_nonzero(trueEvent))
            if options.store_scatter:
                SinoC = saveSinogram(ring_pos1[scatterEvent], ring_pos2[scatterEvent], ring_number1[scatterEvent], ring_number2[scatterEvent], options.Nang, options.Ndist,
                                     options.ring_difference, span = options.span, rings = options.rings, Sino = SinoC)
                nScatter += int(np.count_nonzero(scatterEvent))
            if options.store_randoms:
                SinoR = saveSinogram(ring_pos1[randomEvent], ring_pos2[randomEvent], ring_number1[randomEvent], ring_number2[randomEvent], options.Nang, options.Ndist,
                                     options.ring_difference, span = options.span, rings = options.rings, Sino = SinoR)
                nRandoms += int(np.count_nonzero(randomEvent))

    # Delayed coincidences (tree "Delayed", the same file), the randoms estimate
    if options.randoms_correction:
        if "Delayed" not in {key.split(";")[0] for key in root_file.keys()}:
            print('No Delayed tree found from the ROOT file, randoms correction is not used.')
            options.randoms_correction = False
        else:
            for chunk in root_file["Delayed"].iterate(["PreStepUniqueVolumeID1", "PreStepUniqueVolumeID2"], step_size=70000000, library="pd"):
                ring_pos1, ring_pos2, ring_number1, ring_number2 = _crystalIndices(chunk, nBlocks, nStacksTr, nStacksAx, nDieTr, nDieAx,
                                                                                   nCrystalTr, nCrystalAx)
                SinoD = saveSinogram(ring_pos1, ring_pos2, ring_number1, ring_number2, options.Nang, options.Ndist, options.ring_difference,
                                     span = options.span, rings = options.rings, Sino = SinoD)
                nDelayed += ring_pos1.size
            if nDelayed == 0:
                print('The Delayed tree is empty, randoms correction is not used.')
                options.randoms_correction = False

    # Summary of the coincidences
    # The sinogram sums can be lower than the number of coincidences if some
    # LORs are outside the sinogram (e.g. ring difference)
    print('Prompts: ' + str(nPrompts) + ' coincidences, sinogram sum ' + str(int(np.sum(Sino, dtype=np.int64))))
    if options.obtain_trues:
        print('Trues: ' + str(nTrues) + ' coincidences (' + format(100. * nTrues / max(nPrompts, 1), '.2f') + ' %), sinogram sum ' + str(int(np.sum(SinoT, dtype=np.int64))))
    if options.store_scatter:
        print('Scatter: ' + str(nScatter) + ' coincidences (' + format(100. * nScatter / max(nPrompts, 1), '.2f') + ' %), sinogram sum ' + str(int(np.sum(SinoC, dtype=np.int64))))
    if options.store_randoms:
        print('Randoms: ' + str(nRandoms) + ' coincidences (' + format(100. * nRandoms / max(nPrompts, 1), '.2f') + ' %), sinogram sum ' + str(int(np.sum(SinoR, dtype=np.int64))))

    if options.randoms_correction:
        print('Delayed: ' + str(nDelayed) + ' coincidences (' + format(100. * nDelayed / max(nPrompts, 1), '.2f') + ' % of the prompts), sinogram sum ' + str(int(np.sum(SinoD, dtype=np.int64))))
        if options.store_randoms and nRandoms > 0:
            print('Delayed / true randoms: ' + format(nDelayed / nRandoms, '.3f') + ' (coincidences), ' + format(float(np.sum(SinoD, dtype=np.int64)) / max(float(np.sum(SinoR, dtype=np.int64)), 1.), '.3f') + ' (sinogram sums)')
        # The randoms estimate used in the randoms correction
        options.SinDelayed = SinoD

    # The measurement data
    # If both reconstruct_trues and reconstruct_scatter were selected, only the trues are reconstructed
    if options.reconstruct_trues:
        options.SinM = SinoT
    elif options.reconstruct_scatter:
        options.SinM = SinoC
    else:
        options.SinM = Sino

    ### Crystal pitch/size in x- and y-directions (transaxial) (mm)
    options.cr_p = sim.volume_manager.volumes[f"{pet.name}_crystal"].size[1]
    
    ### Crystal pitch/size in z-direction (axial) (mm)
    options.cr_pz = sim.volume_manager.volumes[f"{pet.name}_crystal"].size[2]
    
    ### Ring diameter (distance between perpendicular detectors) (mm)
    # The distance between the inner faces of two opposite modules, i.e. twice the distance from the center of the
    # scanner to the inner face of a module (module centers are at the same radius)
    options.diameter = (np.hypot(dist[0,0], dist[0,1]) - sim.volume_manager.volumes[f"{pet.name}_module"].size[0] / 2.) * 2
    
    ### Gaps between the sub-units (stacks) inside a block in the transaxial direction (mm)
    # The transaxial positions of the crystals in a module are the sum of the stack, die and crystal positions. The gap
    # is the extra spacing (on top of the crystal pitch) between two adjacent crystals, 'cryst_per_block - 1' values
    # (a gap after each crystal of the block except the last). Leave this empty if there are no gaps.
    crystalPos = np.sort((np.unique(np.round(np.asarray(sim.volume_manager.volumes[f"{pet.name}_stack"].translation)[:, 1], 4))[:, None, None]
                          + np.unique(np.round(np.asarray(sim.volume_manager.volumes[f"{pet.name}_die"].translation)[:, 1], 4))[None, :, None]
                          + np.unique(np.round(np.asarray(sim.volume_manager.volumes[f"{pet.name}_crystal"].translation)[:, 1], 4))[None, None, :]).ravel())
    options.transaxialGaps = np.round(np.diff(crystalPos) - options.cr_p, 4).astype(np.float32)
    
    ### The size of the gap(s) between stacks (mm)
    gap = np.abs(sim.volume_manager.volumes[f"{pet.name}_stack"].translation[0][2]-sim.volume_manager.volumes[f"{pet.name}_stack"].translation[1][2])
    options.ringGaps = np.tile(gap - options.cryst_per_block_axial * options.cr_pz, options.linear_multip - 1)
    
    ### Transaxial FOV size, axial FOV and the image size (Nx, Ny, Nz) were set
    # in the beginning of the file (the phantom is voxelized on the same grid)

    ### Scanner name
    # Used for naming purposes (measurement data)
    options.machine_name = 'Philips_Vereos_PET_example'

    ### Flip the image (in column direction)?
    options.flip_image = False
    
    ### Angle of the first block (degrees)
    # The detector ring is a regular polygon. This is the angle (counter-clockwise
    # from the +x axis) of the normal of the first block, i.e. where the first
    # detector block is in the image coordinate system. +x = direction of the
    # image's first dimension (Nx, row direction); angles are counter-clockwise
    # towards +y (second dimension, Ny). In this example x/y are GATE's x/y (the
    # detector coordinates are taken from the GATE geometry). Here it is the angle
    # of the first module of the GATE model (190 degrees), which places the
    # detectors exactly at their GATE positions and aligns the image with the GATE
    # frame (image row direction = GATE x, column direction = GATE y). 0 (default)
    # = the first block is centered on the +x axis. See computeCoordinates in
    # detcoord.py for the full definition.
    options.firstBlockAngle = firstModuleAngle
    
    ### How much is the image rotated?
    # NOTE: The rotation is done in the detector space (before reconstruction),
    # by shifting the detector numbering by this many detectors. Positive values
    # perform the rotation in clockwise direction. This is not needed here, since
    # the position of the first block was set above with firstBlockAngle.
    options.offangle = 0
    
    ### Show status messages
    # These are e.g. time elapsed on various functions and what steps have been
    # completed. It is recommended to keep this at 1 or 2. With value of 2, 
    # you get more detailed timing information. Maximum is 3, minimum 0.
    options.verbose = 2
    
    ### Device used 
    # Uncomment the below lines and run them to determine the available device
    # numbers:
    # from omegatomo.util.devinfo import deviceInfo
    # deviceInfo(True)
    options.deviceNum = 0
    
    ### Use CUDA
    # Selecting this to True will use CUDA kernels/code instead of OpenCL. This
    # only works if the CUDA code was successfully built. This is recommended
    # if you have CUDA-capable device.
    options.useCUDA = checkCUDA(options.deviceNum)
    
    ### Use CPU
    # Selecting this to True will use CPU-based code instead of OpenCL or CUDA.
    # Not recommended, even OpenCL with CPU should be used before this.
    options.useCPU = False
     
    ######################### ATTENUATION CORRECTION ##########################
    # The below part is for the water phantom, but you can also instead use your
    # own phantom/source and use the corresponding AttenuationImageActor. The 
    # functionality is identical, regardless of the phantom used. A few things to
    # note, as described also below, OMEGA uses mm so attenuation in cm has to be
    # separately selected and OMEGA is column-major while the muMap is row-major,
    # which means that the image needs to be properly reordered.
    if use_phantom:
        # Attenuation image of the water phantom from GATE (AttenuationImageActor,
        # see above). The image is in the unit 1/cm and has the same grid as the
        # reconstructed image, i.e. no resampling is needed. The image array is
        # in the order z, y, x and it is converted to x (row), y (column), z.
        # The image is in the GATE coordinate system, as is the reconstructed image
        # with the firstBlockAngle above, so no rotation or flipping is needed.
        import itk
        muMap = itk.array_from_image(itk.imread(os.path.join(outputDir, muMapFile)))
        options.attenuation_correction = True
        # Image-based attenuation correction
        options.CT_attenuation = True
        # The values are in 1/cm (OMEGA uses 1/mm internally)
        options.attIncm = True
        options.vaimennus = np.asfortranarray(muMap.transpose(2, 1, 0), dtype=np.float32)
        options.rotateAttImage = 0
        options.flipAttImageXY = False
        options.flipAttImageZ = False

    ############################### PROJECTOR #################################
    ### Type of projector to use for the geometric matrix
    # 1 = Improved/accelerated Siddon's algorithm
    # 2 = Orthogonal distance based ray tracer
    # 3 = Volume of intersection based ray tracer
    # 4 = Interpolation-based projector
    # NOTE: You can mix and match most of the projectors. I.e. 41 will use
    # interpolation-based projector for forward projection while improved
    # Siddon is used for backprojection.
    # NOTE 2: The below additional options apply also in hybrid cases as long
    # as the other projector is the corresponding projector.
    # See the documentation for more information:
    # https://omega-doc.readthedocs.io/latest/selectingprojector.html
    options.projector_type = 1
    
    ### Use point spread function (PSF) blurring
    # Applies PSF blurring through convolution to the image space. This is the
    # same as multiplying the geometric matrix with an image blurring matrix.
    options.use_psf = True
    
    # FWHM of the Gaussian used in PSF blurring in all three dimensions
    options.FWHM = np.array([options.cr_p, options.cr_p, options.cr_pz])
     
    ######################### RECONSTRUCTION SETTINGS #########################
    ### Number of iterations (all reconstruction methods)
    options.Niter = 4
    
    ### Number of subsets
    options.subsets = 8
    
    ### Subset type (n = subsets)
    # 1 = Every nth (column) measurement is taken
    # 2 = Every nth (row) measurement is taken (e.g. if subsets = 3, then
    # first subset has measurements 1, 4, 7, etc., second 2, 5, 8, etc.) 
    # 3 = Measurements are selected randomly
    # 4 = (Sinogram only) Take every nth column in the sinogram
    # 5 = (Sinogram only) Take every nth row in the sinogram
    # 8 = Use every nth sinogram
    # 9 = Randomly select the full sinograms
    # 11 = Use prime factor sampling to select the full sinograms
    # Most of the time subsetType 1 or 4 is sufficient.
    options.subsetType = 1
    
    ### Initial value for the reconstruction
    options.x0 = np.ones((options.Nx, options.Ny, options.Nz), dtype=np.float32)
     
    ############################### ML-METHODS ################################
    ### Ordered Subsets Expectation Maximization (OSEM) OR Maximum-Likelihood
    ### Expectation Maximization (MLEM) (if subsets = 1)
    options.OSEM = False
    
    ### Accelerated COSEM (ACOSEM)
    options.ACOSEM = False
     
     
    ############################### MAP-METHODS ###############################
    # Any algorithm selected here will utilize any of the priors selected below
    # this. Note that only one algorithm and prior combination is allowed! You
    # can also use most of these algorithms without priors (such as PKMA or
    # PDHG).
    ### Modified BSREM (MBSREM)
    options.MBSREM = False
    
    ### Preconditioned Krasnoselskii-Mann algorithm (PKMA)
    options.PKMA = True
    
    ### Primal-dual hybrid gradient (PDHG)
    options.PDHG = False
    
    ### Primal-dual hybrid gradient (PDHG) with Kullback-Leibler minimization
    options.PDHGKL = False
     
     
    ################################# PRIORS ##################################
    ### Median Root Prior (MRP)
    options.MRP = False
    
    ### Non-local Means (NLM) prior
    options.NLM = True
    
    ### Relative difference prior
    options.RDP = False
    
    
    ############################ ENFORCE POSITIVITY ###########################
    ### Applies to PDHG, PDHGL1, PDDY, FISTA, FISTAL1, MBSREM, MRAMLA, PKMA
    # Enforces positivity in the estimate after each iteration
    options.enforcePositivity = True
     
     
    ############################ ACOSEM PROPERTIES ############################
    ### Acceleration parameter for ACOSEM (1 equals COSEM)
    options.h = 2
    
    
    ########################## RELAXATION PARAMETER ###########################
    ### Relaxation parameter for MRAMLA, RAMLA, ROSEM, BSREM, MBSREM and PKMA
    # Use scalar if you want it to decrease as
    # lambdaN / ((current_iteration - 1)/20 + 1). Use vector (length = Niter) if
    # you want your own relaxation parameters. Use empty array or zero if you
    # want to OMEGA to compute the relaxation parameter using the above formula
    # with lamdaN = 1. Note that current_iteration is one-based, i.e. it starts
    # at 1.
    options.lambdaN = np.zeros(0, dtype=np.float32)
     
    
    ######################## MRAMLA & MBSREM PROPERTIES #######################
    ### Upper bound for MRAMLA/MBSREM (use 0 for default (computed) value)
    options.U = 0
     
    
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
    
    ############################# PDHG PROPERTIES #############################
    # Primal value
    # If left zero, or empty, it will be automatically computed
    options.tauCP = 0
    # Primal value for filtered iterations, applicable only if
    # options.precondTypeMeas[2] = True. As with above, automatically computed
    # if left zero or empty.
    options.tauCPFilt = 0
    # Dual value. Recommended to set at 1.
    options.sigmaCP = 1
    # Next estimate update variable
    options.thetaCP = 1
    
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
    
    # Reference image for precondTypeImage[2]. Can be either a mat-file or a
    # variable
    options.referenceImage = ''
    
    # Momentum parameter for precondTypeImage[3]
    # Set the desired momentum parameters to the following variable (note that
    # the length should be options.Niter * options.subsets): 
    # options.alphaPrecond = np.empty(0, dtype=np.float32)
    # Otherwise set the following parameters:
    options.rhoPrecond = options.rho_PKMA
    options.delta1Precond = options.delta_PKMA
    
    # Parameters for precondTypeImage[4]
    # See the article for details
    options.gradV1 = 1.5
    options.gradV2 = 2
    # Note that these include subiterations (options.Niter * options.subsets)
    options.gradInitIter = 8
    options.gradLastIter = 24
    
    # Number of filtering iterations
    # Applies to both precondTypeMeas[1] and precondTypeImage[5]
    options.filteringIterations = 16
    
    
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
     
     
    ############################## NLM PROPERTIES #############################
    ### Filter parameter
    # Higher values smooth the image, smaller values make it sharper
    options.NLMsigma = 900
    
    ### Patch size
    options.Nlx = 1
    options.Nly = 1
    options.Nlz = 1
    
    ### Standard deviation of the Gaussian filter
    options.NLM_gauss = 2
    
    # Search window radius is controlled by Ndx, Ndy and Ndz parameters
    # Use anatomical reference image for the patches
    options.NLM_use_anatomical = False
    
    ### Specify filename for the reference image here (same rules apply as with
    # attenuation correction above)
    options.NLM_reference_image = 'reference_image.mat'
    
    # Note that only one of the below options for NLM can be selected!
    ### Use Non-local total variation (NLTV)
    # If selected, will overwrite regular NLM regularization as well as the
    # below MRP version.
    options.NLTV = False
    
    ### Use MRP algorithm (without normalization)
    # I.e. gradient = im - NLM_filtered(im)
    options.NLM_MRP = False
    
    ### Use non-local relative difference prior (NLRD)
    options.NLRD = False
    
    ### Use non-local GGMRF (NLGGMRF)
    # NLGGMRF is a variant of NLM, i.e. options.NLM must be True
    options.NLGGMRF = True
    
    ### Use non-local Geman-McClure (NLGM)
    options.NLGM = False
    
    ### Scaling value for NLGM
    # Differences much larger than this are ignored by the prior. Note that this
    # also scales the overall strength of the prior, as the slope at small
    # differences is 2 / options.GM_delta**2
    options.GM_delta = 1.
    
    
    ############################## RDP PROPERTIES #############################
    ### Edge weighting factor
    # Higher values sharpen the image, smaller values make it smoother
    # Note that this affects NLRD as well
    options.RDP_gamma = 1

    # If True, includes also the "diagonal" corners in the neighborhood in RDP
    # By default, only the sides which the current voxel shares a side are
    # included
    # See https://omega-doc.readthedocs.io/latest/algorithms.html#rdp for
    # details
    # Default is False
    options.RDPIncludeCorners = False

    ############################# GGMRF PROPERTIES ############################
    ### GGMRF parameters
    # These affect the NLGGMRF as well
    # See the original article for details
    # https://omega-doc.readthedocs.io/latest/algorithms.html#ggmrf
    options.GGMRF_p = 1.5
    options.GGMRF_q = 1
    options.GGMRF_c = 5

    ###########################################################################
    ###########################################################################
    ###########################################################################
    ###########################################################################
    
    ###########################################################################
    ########################## DEPTH OF INTERACTION ###########################
    ###########################################################################
    # Set a depth of interaction (mm)
    # NOTE: By default this is set to 0, i.e. it is assumed that all the
    # interactions occur at the surface of the detector crystals. What this
    # value changes is the depth of where the interactions are assumed to
    # occur, i.e. it only changes the detector coordinates such that the
    # transaxial coordinates are "deeper" in the crystal.
    # Here the measurement data are formed from the crystal indices, i.e. the
    # position of an interaction is the center of the crystal, which is at half
    # of the crystal depth (without this the reconstructed object shrinks
    # radially by about 2 %)
    options.DOI = float(sim.volume_manager.volumes[f"{pet.name}_crystal"].size[0]) / 2.
    ###########################################################################
    
        
    
    # pz, the reconstructed image
    # fp, the forward projections (if selected, i.e. options.storeFP = True)
    pz, fp = reconstructions_main(options)
    
    """
    OMEGA CODE ENDS
    """
    
    # import matplotlib as plt
    
    # plt.pyplot.imshow(pz[:,:,39])

    from omegatomo.util.volume3Dviewer import volume3Dviewer
    volume3Dviewer(pz)
        
    from scipy.io import savemat

    mdic = {"pz": pz}

    savemat(os.path.join(outputDir, "PETVereosRecon.mat"), mdic)
        