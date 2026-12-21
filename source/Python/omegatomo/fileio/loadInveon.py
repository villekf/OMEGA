# -*- coding: utf-8 -*-


def _buildCoordinates(x, y, z, pos1, num1, pos2, num2):
    # Equivalent to np.array([x[pos1], y[pos1], z[num1], x[pos2], y[pos2], z[num2]], order='F'),
    # but the (6, n) result is preallocated and filled row by row so that only one
    # temporary row is alive at a time (the np.array form holds all six temporaries
    # and then a second full copy).
    import numpy as np
    coordinate = np.empty((6, pos1.shape[0]), dtype=np.result_type(x, y, z), order='F')
    coordinate[0, :] = x[pos1]
    coordinate[1, :] = y[pos1]
    coordinate[2, :] = z[num1]
    coordinate[3, :] = x[pos2]
    coordinate[4, :] = y[pos2]
    coordinate[5, :] = z[num2]
    return coordinate


def loadInveonData(options, store_coordinates = False):
    import os
    import ctypes
    import numpy as np
    
    if len(options.fpath) == 0:
        import tkinter as tk
        from tkinter.filedialog import askopenfilename
        root = tk.Tk()
        root.withdraw()
        nimi = askopenfilename(title='Select Inveon list-mode datafile',filetypes=([('lst Files','*.lst')]))
        if len(nimi) == 0:
            raise ValueError("No file selected")
    else:
        if os.path.exists(options.fpath):
            nimi = options.fpath
        else:
            import tkinter as tk
            from tkinter.filedialog import askopenfilename
            root = tk.Tk()
            root.withdraw()
            nimi = askopenfilename(title='Select Inveon list-mode datafile',filetypes=([('lst Files','*.lst')]))
            if len(nimi) == 0:
                raise ValueError("No file selected")
            
    totSinos = options.TotSinos;
    if options.span == 1:
        totSinos = options.rings**2
    sinoSize = options.Ndist * options.Nang * totSinos
    Nentries = os.path.getsize(nimi) // 6
    alku = options.start
    loppu = options.end
    if np.isinf(loppu):
        loppu = 1e9
    if isinstance(options.partitions, np.ndarray):
        if options.partitions.size > 1:
            Nt = options.partitions.size
        else:
            vali = (loppu - alku) / options.partitions[0].item()
            options.partitions = np.repeat(vali, options.partitions)
            Nt = options.partitions.size
    else:
        Nt = options.partitions
        vali = (loppu - alku) / options.partitions
        options.partitions = np.repeat(vali, options.partitions)
    if Nt > 1 and options.randoms_correction and (store_coordinates or options.useIndexBasedReconstruction):
        raise ValueError('Randoms correction not supported with dynamic data!')
    Sino = np.zeros((options.Ndist, options.Nang, totSinos, Nt), dtype=np.uint16, order='F')
    if options.randoms_correction:
        SinoD = np.zeros((options.Ndist, options.Nang, totSinos, Nt), dtype=np.uint16, order='F')
    else:
        SinoD = np.zeros(1, dtype=np.uint16, order='F')
    seg = np.uint32(np.cumsum(options.segment_table))
    
    fPath = os.path.dirname( __file__ )
    if os.path.exists(os.path.join(fPath, '..', 'util', 'usingPyPi.py')):
        libdir = os.path.join(os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..')), "libs")
    else:
        libdir = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', '..'))
    if os.name == 'posix':
        libname = str(os.path.join(libdir,"inveon.so"))
    elif os.name == 'nt':
        libname = str(os.path.join(libdir,"inveon.dll"))
    else:
        libname = str(os.path.join(libdir,"inveon.so"))
    from omegatomo.util.dllpath import addDLLDirectories
    addDLLDirectories()
    c_lib = ctypes.CDLL(libname)
    
    inStr = nimi.encode('utf-8')
    if store_coordinates or options.useIndexBasedReconstruction:
        storeL = True
    else:
        storeL = False
    if storeL and Nt > 1:
        tPoints = np.zeros(Nentries, dtype=np.uint16)
    else:
        tPoints = np.zeros(1, dtype=np.uint16)
    options.partitions = np.array(options.partitions, dtype=np.float64)
    tPointP = tPoints.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    segP = seg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32))
    SinoP = Sino.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    SinoDP = SinoD.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    partitionsP = options.partitions.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    if storeL:
        LL1 = np.zeros(Nentries, dtype=np.uint16)
        LL2 = np.zeros(Nentries, dtype=np.uint16)
        if options.randoms_correction:
            DD1 = np.zeros(Nentries, dtype=np.uint16)
            DD2 = np.zeros(Nentries, dtype=np.uint16)
        else:
            DD1 = np.zeros(1, dtype=np.uint16)
            DD2 = np.zeros(1, dtype=np.uint16)
    else:
        LL1 = np.zeros(1, dtype=np.uint16)
        LL2 = np.zeros(1, dtype=np.uint16)
        DD1 = np.zeros(1, dtype=np.uint16)
        DD2 = np.zeros(1, dtype=np.uint16)
    LP1 = LL1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    DP1 = DD1.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    LP2 = LL2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    DP2 = DD2.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
    nPrompts = ctypes.c_uint64(0)
    nDelays = ctypes.c_uint64(0)
    c_lib.inveonMain.restype = ctypes.c_int
    c_lib.inveonMain.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double, ctypes.c_uint64, ctypes.c_uint32, ctypes.c_bool, ctypes.c_uint64,
                                 ctypes.c_bool, ctypes.c_uint32, ctypes.c_uint32, ctypes.c_uint32, ctypes.c_uint32, ctypes.POINTER(ctypes.c_uint32), ctypes.c_uint64,
                                 ctypes.c_int32, ctypes.c_bool, ctypes.c_char_p, ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint16),
                                 ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_uint16),
                                 ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64)]
    val = c_lib.inveonMain(partitionsP, ctypes.c_double(alku), ctypes.c_double(loppu), ctypes.c_uint64(Nentries), ctypes.c_uint32(options.detectors), ctypes.c_bool(options.randoms_correction), ctypes.c_uint64(sinoSize), 
                   ctypes.c_bool(False), ctypes.c_uint32(options.Ndist), ctypes.c_uint32(options.Nang), ctypes.c_uint32(options.ring_difference), ctypes.c_uint32(options.span),
                   segP, ctypes.c_uint64(Nt), ctypes.c_int32(options.ndist_side), ctypes.c_bool(storeL), ctypes.c_char_p(inStr), LP1, LP2, tPointP, DP1, DP2, SinoP, SinoDP, ctypes.byref(nPrompts), ctypes.byref(nDelays))
    if val == 0:
        inStr = nimi.encode('latin-1')
        val = c_lib.inveonMain(partitionsP, ctypes.c_double(alku), ctypes.c_double(loppu), ctypes.c_uint64(Nentries), ctypes.c_uint32(options.detectors), ctypes.c_bool(options.randoms_correction), ctypes.c_uint64(sinoSize), 
                       ctypes.c_bool(False), ctypes.c_uint32(options.Ndist), ctypes.c_uint32(options.Nang), ctypes.c_uint32(options.ring_difference), ctypes.c_uint32(options.span),
                       segP, ctypes.c_uint64(Nt), ctypes.c_int32(options.ndist_side), ctypes.c_bool(storeL), ctypes.c_char_p(inStr), LP1, LP2, tPointP, DP1, DP2, SinoP, SinoDP, ctypes.byref(nPrompts), ctypes.byref(nDelays))
    if storeL:
        # Only the stored events are kept (the arrays are allocated for the maximum possible number of events)
        nP = int(nPrompts.value)
        nD = int(nDelays.value)
        LL1 = LL1[:nP]
        LL2 = LL2[:nP]
        if Nt > 1:
            tPoints = tPoints[:nP]
        if options.randoms_correction:
            DD1 = DD1[:nD]
            DD2 = DD2[:nD]
    coordinate = None
    Rcoordinate = None
    DtrIndices = None
    DaxIndices = None
    if store_coordinates:
        from omegatomo.projector.detcoord import detectorCoordinates
        if Nt > 1:
            coordinate = [None] * Nt

        LL1 = LL1[LL1 != 0]
        LL2 = LL2[LL2 != 0]
        
        ring_number1 = (LL1 - 1) // options.det_per_ring
        ring_number2 = (LL2 - 1) // options.det_per_ring
        ring_pos1 = (LL1 - 1) % options.det_per_ring
        ring_pos2 = (LL2 - 1) % options.det_per_ring
        
        x, y = detectorCoordinates(options)
        z_length = options.rings * options.cr_pz
        z = np.linspace(0, z_length, options.rings + 1, dtype=np.float32)
        z = z[1:] - z[1] / 2
        z = z - options.axial_fov / 2 + (options.axial_fov - options.cr_pz * options.rings) / 2
        x = x.astype(np.float32)
        y = y.astype(np.float32)

        if Nt > 1:
            tPoints = tPoints[tPoints != 0]
            for uu in range(Nt):
                ind1 = np.where(tPoints == uu + 1)[0][0]
                ind2 = np.where(tPoints == uu + 1)[0][-1]
                tempPos1 = ring_pos1[ind1:ind2 + 1]
                tempPos2 = ring_pos2[ind1:ind2 + 1]
                tempNum1 = ring_number1[ind1:ind2 + 1]
                tempNum2 = ring_number2[ind1:ind2 + 1]
                coordinate[uu] = _buildCoordinates(x, y, z, tempPos1, tempNum1, tempPos2, tempNum2)
        else:
            coordinate = _buildCoordinates(x, y, z, ring_pos1, ring_number1, ring_pos2, ring_number2)
        del LL1, LL2

        if options.randoms_correction:
            DD1 = DD1[DD1 != 0]
            DD2 = DD2[DD2 != 0]
            
            ring_number1 = np.uint16(np.floor_divide(DD1 - 1, options.det_per_ring))
            ring_number2 = np.uint16(np.floor_divide(DD2 - 1, options.det_per_ring))
            ring_pos1 = np.uint16(np.mod(DD1 - 1, options.det_per_ring))
            ring_pos2 = np.uint16(np.mod(DD2 - 1, options.det_per_ring))
            
            Rcoordinate = _buildCoordinates(x, y, z, ring_pos1, ring_number1, ring_pos2, ring_number2)
            del DD1, DD2
    elif options.useIndexBasedReconstruction:
        if Nt > 1:
            coordinate = [None] * Nt
            Rcoordinate = [None] * Nt
        LL1 = LL1[LL1 != 0]
        LL2 = LL2[LL2 != 0]
        ring_number1 = np.uint16(np.floor_divide(LL1 - 1, options.det_per_ring))
        ring_number2 = np.uint16(np.floor_divide(LL2 - 1, options.det_per_ring))
        ring_pos1 = np.uint16(np.mod(LL1 - 1, options.det_per_ring))
        ring_pos2 = np.uint16(np.mod(LL2 - 1, options.det_per_ring))
        ring_pos1 = np.reshape(ring_pos1, (-1, 1))
        ring_pos2 = np.reshape(ring_pos2, (-1, 1))
        ring_number1 = np.reshape(ring_number1, (-1, 1))
        ring_number2 = np.reshape(ring_number2, (-1, 1))
        if Nt > 1:
            for uu in range(Nt):
                ind1 = np.where(tPoints == uu + 1)[0][0]
                ind2 = np.where(tPoints == uu + 1)[0][-1]
                coordinate[uu] = np.asfortranarray(np.concatenate((ring_pos1[ind1:ind2 + 1].T, ring_pos2[ind1:ind2 + 1].T), axis = 0))
                Rcoordinate[uu] = np.asfortranarray(np.concatenate((ring_number1[ind1:ind2 + 1].T, ring_number2[ind1:ind2 + 1].T), axis = 0))
        else:
            coordinate = np.asfortranarray(np.concatenate((ring_pos1.T, ring_pos2.T), axis = 0))
            Rcoordinate = np.asfortranarray(np.concatenate((ring_number1.T, ring_number2.T), axis = 0))
            if options.randoms_correction:
                DD1 = DD1[DD1 != 0]
                DD2 = DD2[DD2 != 0]
                ring_number1 = np.uint16(np.floor_divide(DD1 - 1, options.det_per_ring))
                ring_number2 = np.uint16(np.floor_divide(DD2 - 1, options.det_per_ring))
                ring_pos1 = np.uint16(np.mod(DD1 - 1, options.det_per_ring))
                ring_pos2 = np.uint16(np.mod(DD2 - 1, options.det_per_ring))
                ring_pos1 = np.reshape(ring_pos1, (-1, 1))
                ring_pos2 = np.reshape(ring_pos2, (-1, 1))
                ring_number1 = np.reshape(ring_number1, (-1, 1))
                ring_number2 = np.reshape(ring_number2, (-1, 1))
                DtrIndices = np.asfortranarray(np.concatenate((ring_pos1.T, ring_pos2.T), axis = 0))
                DaxIndices = np.asfortranarray(np.concatenate((ring_number1.T, ring_number2.T), axis = 0))
        
                
    return Sino, SinoD, coordinate, Rcoordinate, DtrIndices, DaxIndices