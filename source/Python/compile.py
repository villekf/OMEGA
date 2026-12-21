# -*- coding: utf-8 -*-
import subprocess
import os
import sys
import argparse

def CommandLine(args=None):
    parser = argparse.ArgumentParser(description = "Additional library paths")
    parser.add_argument("-A", "--AF", help = "Example: -A /path/to/ArrayFire", required = False, default = "")
    parser.add_argument("-O", "--OpenCL", help = "Example: -O /path/to/OpenCL", required = False, default = "")
    parser.add_argument("-R", "--Root", help = "Example: -R /path/to/ROOT", required = False, default = "")
    parser.add_argument("--no-hip", dest = "noHip", action = "store_true", help = "Do not build the HIP version even if ROCm is found (builds CUDA instead)")
    arg = parser.parse_args(args)
    noHip = arg.noHip
    openclpath = arg.OpenCL
    rpath = arg.Root
    afpath = arg.AF
    try:
        fPath = os.path.dirname( __file__ )
    except NameError:
        import inspect
        fPath = os.path.abspath(os.path.dirname(inspect.getfile(inspect.currentframe())))
    if os.path.exists(fPath + '//usingPyPi.py'):
        outputPath = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', 'libs'))
    else:
        outputPath = fPath

    # OMEGA version, compiled into the libraries (omegaVersion()) so that the Python loader can detect libraries built for another version
    versionFile = os.path.join(fPath, '..', '__init__.py') if os.path.exists(os.path.join(fPath, 'usingPyPi.py')) else os.path.join(fPath, 'omegatomo', '__init__.py')
    verNum = [0, 0, 0]
    try:
        import re
        with open(versionFile, 'r', encoding='utf-8') as vf:
            verMatch = re.search(r"__version__\s*=\s*['\"]([^'\"]+)['\"]", vf.read())
        if verMatch is None:
            raise ValueError('__version__ not found')
        verParts = re.findall(r'\d+', verMatch.group(1))
        for ii in range(min(3, len(verParts))):
            verNum[ii] = int(verParts[ii])
    except (OSError, ValueError):
        print('Warning: could not read the OMEGA version from ' + versionFile + '. The libraries are built without version information and will not be accepted by the Python loader.')
        verNum = [0, 0, 0]
    verDefsWin = ' /DOMEGA_VERSION_MAJOR=%d /DOMEGA_VERSION_MINOR=%d /DOMEGA_VERSION_PATCH=%d' % tuple(verNum)
    verDefsList = ['-DOMEGA_VERSION_MAJOR=%d' % verNum[0], '-DOMEGA_VERSION_MINOR=%d' % verNum[1], '-DOMEGA_VERSION_PATCH=%d' % verNum[2]]

    if os.name == 'nt':
        def find_visual_studio():
            # Find vcvarsall.bat of the newest Visual Studio installation that has the C++ tools
            vcvarsSubPath = os.path.join('VC', 'Auxiliary', 'Build', 'vcvarsall.bat')
            # 1. Already inside a Visual Studio developer prompt
            if 'VSINSTALLDIR' in os.environ:
                path = os.path.join(os.environ['VSINSTALLDIR'], vcvarsSubPath)
                if os.path.exists(path):
                    return path
            # 2. vswhere.exe finds VS 2017 and newer of any edition (incl. Build Tools) in any install location
            programFilesX86 = os.environ.get('ProgramFiles(x86)', r'C:\Program Files (x86)')
            vswhere = os.path.join(programFilesX86, 'Microsoft Visual Studio', 'Installer', 'vswhere.exe')
            if os.path.exists(vswhere):
                try:
                    result = subprocess.run([vswhere, '-latest', '-products', '*', '-requires',
                        'Microsoft.VisualStudio.Component.VC.Tools.x86.x64', '-property', 'installationPath'],
                        capture_output=True, text=True, timeout=30)
                    for installPath in result.stdout.splitlines():
                        path = os.path.join(installPath.strip(), vcvarsSubPath)
                        if os.path.exists(path):
                            return path
                except (OSError, subprocess.SubprocessError):
                    pass
            # 3. Default install locations, newest version first (VS 2026 installs to the folder "18")
            programFiles = os.environ.get('ProgramFiles', r'C:\Program Files')
            for version in ['18', '2022', '2019', '2017']:
                for root in [programFiles, programFilesX86]:
                    for edition in ['Enterprise', 'Professional', 'Community', 'BuildTools', 'Preview']:
                        path = os.path.join(root, 'Microsoft Visual Studio', version, edition, vcvarsSubPath)
                        if os.path.exists(path):
                            return path
            return None
        def compileWindows(compiler_cmd, succeeded, failed):
            import tempfile
            vcvarsall_path = find_visual_studio()
            if vcvarsall_path == None:
                    print("Visual Studio not found. Use x64 Native Tools Command Prompt to compile the files.")
                    return failed
            # Create a batch script that sets up VS environment and runs the compiler
            with tempfile.NamedTemporaryFile(mode='w', suffix='.bat', delete=False) as f:
                    f.write(f'@echo off\n')
                    f.write(f'call "{vcvarsall_path}" x64\n')
                    f.write('if %errorlevel% neq 0 (\n')
                    f.write('    echo Failed to setup Visual Studio environment\n')
                    f.write('    exit /b %errorlevel%\n')
                    f.write(')\n')
                    cmd_parts = []
                    for arg in compiler_cmd:
                        cmd_parts.append(arg)

                    # Join all parts with spaces
                    full_command = ''.join(cmd_parts)
                    f.write(full_command + '\n')
                    temp_batch = f.name
            try:
                    # Run the batch script
                    result = subprocess.run(
                        [temp_batch],
                        shell=True,
                        capture_output=True,
                        text=True,
                        timeout=60
                    )

                    if result.returncode == 0:
                        return succeeded
                    else:
                        return failed

            except subprocess.TimeoutExpired:
                    return "Compilation timed out", ""
            except Exception as e:
                    return f"Error during compilation: {str(e)}", ""
            finally:
                    # Clean up temporary batch file
                    try:
                        os.unlink(temp_batch)
                    except:
                        pass

        homedir = os.path.expanduser('~')
        if len(openclpath) > 0:
            opencllib = os.path.join(openclpath, 'lib', 'x64')
            for libsub in (['lib', 'x64'], ['lib', 'x86_64'], ['lib']):
                if os.path.exists(os.path.join(openclpath, *libsub)):
                    opencllib = os.path.join(openclpath, *libsub)
                    break
            openclpath = os.path.join(openclpath, 'include')
        elif 'CUDA_PATH' in os.environ:
            openclpath = os.path.join(os.environ['CUDA_PATH'], 'include')
            opencllib = os.path.join(os.environ['CUDA_PATH'] , 'lib', 'x64')
        elif 'OCL_ROOT' in os.environ:
            openclpath = os.path.join(os.environ['OCL_ROOT'], 'include')
            opencllib = os.path.join(os.environ['OCL_ROOT'], 'lib', 'x86_64')
            if not os.path.exists(opencllib):
                opencllib = os.path.join(os.environ['OCL_ROOT'], 'lib')
        elif 'INTELOCLSDKROOT' in os.environ:
            openclpath = os.path.join(os.environ['INTELOCLSDKROOT'], 'include')
            opencllib = os.path.join(os.environ['INTELOCLSDKROOT'], 'lib', 'x64')
        elif os.path.exists('C:\\Program Files (x86)\\OCL_SDK_Light'):
            openclpath = 'C:\\Program Files (x86)\\OCL_SDK_Light\\include'
            opencllib = 'C:\\Program Files (x86)\\OCL_SDK_Light\\lib\\x86_64'
        elif os.path.exists(homedir + '\\Documents\\OCL_SDK_Light'):
            openclpath = os.path.join(homedir, 'Documents', 'OCL_SDK_Light', 'include')
            opencllib = os.path.join(homedir, 'Documents', 'OCL_SDK_Light', 'lib', 'x86_64')
        elif os.path.exists(homedir + '\\Downloads\\OCL_SDK_Light'):
            openclpath = os.path.join(homedir, 'Downloads', 'OCL_SDK_Light', 'include')
            opencllib = os.path.join(homedir, 'Downloads', 'OCL_SDK_Light', 'lib', 'x86_64')
        else:
            print('OpenCL not found! Install OpenCL library and headers, for example https://github.com/GPUOpen-LibrariesAndSDKs/OCL-SDK/releases and make sure that OCL_ROOT is set.')
        compiler = "cl.exe"
        try:
            test = subprocess.run(compiler, check=True)
            clfound = True
        except FileNotFoundError:
            clfound = False
        if len(afpath) > 0:
            aflib = os.path.join(afpath, 'lib')
            afpath = os.path.join(afpath, 'include')
        elif 'AF_PATH' in os.environ:
            afpath = os.path.join(os.environ['AF_PATH'], "include")
            aflib = os.path.join(os.environ['AF_PATH'], "lib")
        elif os.path.exists(homedir + '\\Documents\\ArrayFire\\v3'):
            afpath = homedir + '\\Documents\\ArrayFire\\v3\\include'
            aflib = homedir + '\\Documents\\ArrayFire\\v3\\lib\\x86_64'
        elif os.path.exists(homedir + '\\Downloads\\ArrayFire\\v3'):
            afpath = homedir + '\\Downloads\\ArrayFire\\v3\\include'
            aflib = homedir + '\\Downloads\\ArrayFire\\v3\\lib\\x86_64'
        elif os.path.exists(homedir + '\\Documents\\ArrayFire'):
            afpath = homedir + '\\Documents\\ArrayFire\\include'
            aflib = homedir + '\\Documents\\ArrayFire\\lib\\x86_64'
        elif os.path.exists(homedir + '\\Downloads\\ArrayFire'):
            afpath = homedir + '\\Downloads\\ArrayFire\\include'
            aflib = homedir + '\\Downloads\\ArrayFire\\lib\\x86_64'
        if len(afpath) == 0:
            raise ValueError('ArrayFire not found! Please install ArrayFire and make sure that AF_PATH is set, or give the path with compile.py -A /path/to/ArrayFire')
        sdir = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', 'cpp'))
        if len(openclpath) > 0:
            options = '/O2 /DOPENCL /DAF /DAF_RELEASE /DAF_OPENCL /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + openclpath + '"'
            libs = '"OpenCL.lib" "afopencl.lib"'
            link = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + opencllib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\OpenCL_matrixfree_lib.dll"'
            files = '"' + sdir + '\\omega_maincpp.cpp"'
            compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
            options2 = '/O2 /DOPENCL /DAF /DMTYPE /DAF_RELEASE /DAF_OPENCL /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + openclpath + '"'
            link2 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + opencllib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\OpenCL_matrixfree_uint16_lib.dll"'
            compile_command2 = compiler + ' ' + options2 + ' ' + files + ' ' + link2
            options3 = '/O2 /DOPENCL /DAF /DMTYPE2 /DAF_RELEASE /DAF_OPENCL /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + openclpath + '"'
            link3 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + opencllib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\OpenCL_matrixfree_uint8_lib.dll"'
            compile_command3 = compiler + ' ' + options3 + ' ' + files + ' ' + link3
            if clfound:
                    try:
                        # compile_command = [compiler, options, files, link]
                        result = subprocess.run(compile_command, check=True)
                        if result.stderr is None:
                            result = subprocess.run(compile_command2, check=True)
                            if result.stderr is None:
                                    result = subprocess.run(compile_command3, check=True)
                            print('OpenCL support compiled successfully!')
                    except Exception:
                        print("OpenCL build failed")
            else:
                    result = compileWindows(compile_command, 'OpenCL support compiled successfully!', "OpenCL build failed")
                    result = compileWindows(compile_command2, 'OpenCL support compiled successfully!', "OpenCL build failed")
                    result = compileWindows(compile_command3, 'OpenCL support compiled successfully!', "OpenCL build failed")
                    print(result)
        # HIP is tried first, CUDA is used only if the HIP build fails or ROCm is not found.
        # HIP builds HIP_matrixfree_lib* and CUDA builds CUDA_matrixfree_lib* (see install_mex.m); the runtime uses the HIP build if it exists.
        hipRoot = ''
        hippath = ''
        hiplib = ''
        hipBuilt = False
        if 'HIP_PATH' in os.environ:
            hipRoot = os.environ['HIP_PATH']
        elif 'ROCM_PATH' in os.environ:
            hipRoot = os.environ['ROCM_PATH']
        else:
            for kk in range(8, 4, -1):
                    for ll in range(9, -1, -1):
                        if os.path.exists('C:\\Program Files\\AMD\\ROCm\\' + str(kk) + '.' + str(ll)):
                            hipRoot = 'C:\\Program Files\\AMD\\ROCm\\' + str(kk) + '.' + str(ll)
                            break
                    if len(hipRoot) > 0:
                        break
        if len(hipRoot) > 0 and os.path.exists(os.path.join(hipRoot, 'include', 'hip')):
            hippath = os.path.join(hipRoot, 'include')
            hiplib = os.path.join(hipRoot, 'lib')
        if noHip:
            print('HIP skipped (--no-hip).')
        elif len(hippath) > 0:
            options = '/std:c++17 /O2 /DHIP /DAF /DAF_RELEASE /DAF_CUDA /D__HIP_PLATFORM_AMD__ /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + hippath + '"'
            libs = '"amdhip64.lib" "hiprtc.lib" "afcuda.lib"'
            link = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + hiplib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\HIP_matrixfree_lib.dll"'
            files = '"' + sdir + '\\omega_maincpp.cpp"'
            compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
            options2 = '/std:c++17 /O2 /DHIP /DAF /DMTYPE /DAF_RELEASE /DAF_CUDA /D__HIP_PLATFORM_AMD__ /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + hippath + '"'
            link2 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + hiplib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\HIP_matrixfree_uint16_lib.dll"'
            compile_command2 = compiler + ' ' + options2 + ' ' + files + ' ' + link2
            options3 = '/std:c++17 /O2 /DHIP /DAF /DMTYPE2 /DAF_RELEASE /DAF_CUDA /D__HIP_PLATFORM_AMD__ /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + hippath + '"'
            link3 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + hiplib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\HIP_matrixfree_uint8_lib.dll"'
            compile_command3 = compiler + ' ' + options3 + ' ' + files + ' ' + link3
            if clfound:
                    try:
                        result = subprocess.run(compile_command, check=True)
                        result = subprocess.run(compile_command2, check=True)
                        result = subprocess.run(compile_command3, check=True)
                        hipBuilt = True
                        print('HIP support compiled successfully!')
                    except Exception:
                        print("HIP build failed")
            else:
                    result = compileWindows(compile_command, 'HIP support compiled successfully!', "HIP build failed")
                    result2 = compileWindows(compile_command2, 'HIP support compiled successfully!', "HIP build failed")
                    result3 = compileWindows(compile_command3, 'HIP support compiled successfully!', "HIP build failed")
                    hipBuilt = result == 'HIP support compiled successfully!' and result2 == 'HIP support compiled successfully!' and result3 == 'HIP support compiled successfully!'
                    print(result3)
        else:
            print('ROCm/HIP not found.')
        cudapath = ''
        if 'CUDA_PATH' in os.environ and not hipBuilt:
            cudapath = os.environ['CUDA_PATH'] + '\\include'
            cudalib = os.environ['CUDA_PATH'] + '\\lib\\x64'
        if len(cudapath) > 0:
            options = '/O2 /DCUDA /DAF /DAF_RELEASE /DAF_CUDA /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + cudapath + '"'
            libs = '"cuda.lib" "nvrtc.lib" "afcuda.lib"'
            link = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + cudalib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\CUDA_matrixfree_lib.dll"'
            files = '"' + sdir + '\\omega_maincpp.cpp"'
            compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
            options2 = '/O2 /DCUDA /DAF /DMTYPE /DAF_RELEASE /DAF_CUDA /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + cudapath + '"'
            link2 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + cudalib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\CUDA_matrixfree_uint16_lib.dll"'
            compile_command2 = compiler + ' ' + options2 + ' ' + files + ' ' + link2
            options3 = '/O2 /DCUDA /DAF /DMTYPE2 /DAF_RELEASE /DAF_CUDA /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"' + ' /I"' + cudapath + '"'
            link3 = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /LIBPATH:"' + cudalib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\CUDA_matrixfree_uint8_lib.dll"'
            compile_command3 = compiler + ' ' + options3 + ' ' + files + ' ' + link3
            if clfound:
                    try:
                        # compile_command = [compiler, options, files, link]
                        result = subprocess.run(compile_command, check=True)
                        if result.stderr is None:
                            result = subprocess.run(compile_command2, check=True)
                            if result.stderr is None:
                                    result = subprocess.run(compile_command3, check=True)
                            print('CUDA support compiled successfully!')
                    except Exception:
                        print("CUDA build failed")
            else:
                    result = compileWindows(compile_command, 'CUDA support compiled successfully!', "CUDA build failed")
                    result = compileWindows(compile_command2, 'CUDA support compiled successfully!', "CUDA build failed")
                    result = compileWindows(compile_command3, 'CUDA support compiled successfully!', "CUDA build failed")
                    print(result)
        elif not hipBuilt:
            print('CUDA not found. No CUDA code compiled!')

        if len(rpath) > 0:
            rlib = os.path.join(rpath, 'lib')
            rpath = os.path.join(rpath, 'include')
        elif os.path.exists('C:/root'):
            rlib = os.path.join('C:/root', 'lib')
            rpath = os.path.join('C:/root', 'include')
        elif os.path.exists('C:/Program Files/root'):
            rlib = os.path.join('C:/Program Files/root', 'lib')
            rpath = os.path.join('C:/Program Files/root', 'include')
        else:
            for yy in range(6,13):
                    if os.path.exists(rpath):
                        break
                    for xx in range(0,60,2):
                        if os.path.exists(rpath):
                            break
                        for zz in range(0,60):
                            if xx < 10:
                                    xc = '0' + str(xx)
                            else:
                                    xc = str(xx)
                            if zz < 10:
                                    zc = '0' + str(zz)
                            else:
                                    zc = str(zz)
                            rpath = 'C:/root_v' + str(yy) + '.' + xc + '.' + zc
                            if os.path.exists(rpath):
                                    break
                            rpath = 'C:/Program Files/root_v' + str(yy) + '.' + xc + '.' + zc
                            if os.path.exists(rpath):
                                    break
            rlib = os.path.join(rpath, 'lib')
            rpath = os.path.join(rpath, 'include')



        options = '/O2 /openmp /DCPU /DAF /DAF_RELEASE /DAF_CPU /D__x86_64 /LD /EHsc' + verDefsWin + ' /I"' + sdir + '" /I"' + afpath + '"'
        libs = '"afcpu.lib"'
        link = '/link ' + libs + ' /LIBPATH:"' + aflib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\CPU_matrixfree_lib.dll"'
        files = '"' + sdir + '\\omega_maincpp.cpp"'
        compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
        if clfound:
            try:
                    result = subprocess.run(compile_command, check=True)
                    if result.stderr is None:
                        print('CPU support compiled successfully!')
            except Exception:
                    print("CPU build failed")
        else:
            result = compileWindows(compile_command, 'CPU support compiled successfully!', "CPU build failed")
            print(result)

        options = '/O2 /D__x86_64 /LD /EHsc /I"' + sdir + '"'
        link = '/link ' + '/MACHINE:X64 /OUT:"' + outputPath + '\\createSinogram.dll"'
        files = '"' + sdir + '\\createSinogram.cpp"'
        compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
        if clfound:
            try:
                    subprocess.run(compile_command, check=True)
            except Exception:
                    print("Build failed")
        else:
            result = compileWindows(compile_command, '', "Build failed")
            print(result)

        options = '/O2 /D__x86_64 /LD /EHsc /I"' + sdir + '"'
        link = '/link ' + '/MACHINE:X64 /OUT:"' + outputPath + '\\inveon.dll"'
        files = '"' + sdir + '\\inveonMain.cpp"'
        compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
        if clfound:
            try:
                    subprocess.run(compile_command, check=True)
                    print('Inveon list-mode support compiled successfully!')
            except Exception:
                    print("Build failed")
        else:
            result = compileWindows(compile_command, 'Inveon list-mode support compiled successfully!', "Build failed")
            print(result)

        options = '/std:c++17 /O2 /D__x86_64 /LD /EHsc /I"' + sdir + '" /I"' + rpath + '"'
        libs = '"libCore.lib" "libRIO.lib" "libTree.lib"'
        link = '/link ' + libs + ' /LIBPATH:"' + rlib + '" /MACHINE:X64 /OUT:"' + outputPath + '\\libRoot.dll"'
        files = '"' + sdir + '\\loadRootData.cpp"'
        compile_command = compiler + ' ' + options + ' ' + files + ' ' + link
        if clfound:
            try:
                    result = subprocess.run(compile_command, check=True)
                    print('ROOT support compiled successfully!')
            except Exception:
                    print("ROOT support build failed")
        else:
            result = compileWindows(compile_command, 'ROOT support compiled successfully!', "ROOT support build failed")
            print(result)

    elif sys.platform == 'darwin':
        compiler = 'g++'
        aflib = ''
        if len(afpath) > 0:
            aflib = os.path.join(afpath, 'lib')
            afpath = os.path.join(afpath, 'include')
        elif 'AF_PATH' in os.environ:
            afpath = os.environ['AF_PATH'] + "/include"
            aflib = os.environ['AF_PATH'] + "/lib"
        elif os.path.exists('/opt/arrayfire/'):
            afpath = '/opt/arrayfire/include'
            aflib = '/opt/arrayfire/lib'

        sdir = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', 'cpp'))
        files = '' + sdir + '/omega_maincpp.cpp'

        if len(aflib) == 0 or not os.path.exists(os.path.join(aflib, 'libafmetal.dylib')):
            print('ArrayFire with the Metal backend (libafmetal.dylib) was not found in ' + aflib + '. Build ArrayFire from the experimental/metal branch and give its location with -A /path/to/arrayfire or AF_PATH.')
            return

        metalpath = ''
        if 'METALCPP_INCLUDE_PATH' in os.environ:
            metalpath = os.environ['METALCPP_INCLUDE_PATH']
            if os.path.isfile(metalpath) and os.path.basename(metalpath) == 'Metal.hpp':
                metalpath = os.path.dirname(metalpath)
        if not os.path.exists(os.path.join(metalpath, 'Metal.hpp')):
            if os.path.exists(os.path.join(sdir, 'Metal.hpp')):
                metalpath = sdir
            elif os.path.exists(os.path.join(os.path.expanduser('~/Documents/metal-cpp/include'), 'Metal.hpp')):
                metalpath = os.path.expanduser('~/Documents/metal-cpp/include')
            else:
                print('The metal-cpp single-header Metal.hpp was not found. Set METALCPP_INCLUDE_PATH to the folder containing Metal.hpp.')
                return

        try:
            result = subprocess.run([
                compiler,
                '-O2',
                '-std=c++17',
                '-O2',
                '-dynamiclib',
                '-fPIC',
                '-DMETAL',
                '-DAF',
                *verDefsList,
                '-I' + sdir,
                '-I' + afpath,

                '-I' + metalpath,
                files,
                '-L' + aflib,
                '-Wl,-rpath,' + aflib,
                '-lafmetal',
                '-framework', 'Foundation',
                '-framework', 'QuartzCore',
                '-framework', 'Metal',
                '-o', outputPath + '/OpenCL_matrixfree_lib.so',
            ], check=True)
            print('Metal backend for float datatype built')
        except Exception:
            print('Could not build Metal backend for float datatype')

        try:
            result = subprocess.run([
                compiler,
                '-O2',
                '-shared',
                '-std=c++17',
                '-O2',
                '-dynamiclib',
                '-fPIC',
                '-DMETAL',
                '-DAF',
                *verDefsList,
                '-DMTYPE',
                '-I' + sdir,
                '-I' + afpath,
                '-I' + metalpath,
                files,
                '-L' + aflib,
                '-Wl,-rpath,' + aflib,
                '-lafmetal',
                '-framework', 'Foundation',
                '-framework', 'QuartzCore',
                '-framework', 'Metal',
                '-o', outputPath + '/OpenCL_matrixfree_uint16_lib.so',
            ], check=True)
            print('Metal backend for uint16 datatype built')
        except Exception:
            print('Could not build Metal backend for uint16 datatype')

        try:
            result = subprocess.run([
                compiler,
                '-O2',
                '-std=c++17',
                '-O2',
                '-dynamiclib',
                '-fPIC',
                '-DMETAL',
                '-DAF',
                *verDefsList,
                '-DMTYPE2',
                '-I' + sdir,
                '-I' + afpath,
                '-I' + metalpath,
                files,
                '-L' + aflib,
                '-Wl,-rpath,' + aflib,
                '-lafmetal',
                '-framework', 'Foundation',
                '-framework', 'QuartzCore',
                '-framework', 'Metal',
                '-o', outputPath + '/OpenCL_matrixfree_uint8_lib.so',
            ], check=True)
            print('Metal backend for uint8 datatype built')
        except Exception:
            print('Could not build Metal backend for uint8 datatype')


    else:
        compiler = 'g++'
        opencllib = ''
        if len(openclpath) > 0:
            opencllib = os.path.join(openclpath, 'lib')
            for libsub in (['lib'], ['lib64'], ['lib', 'x86_64']):
                if os.path.exists(os.path.join(openclpath, *libsub)):
                    opencllib = os.path.join(openclpath, *libsub)
                    break
            openclpath = os.path.join(openclpath, 'include')
        elif os.path.exists('/opt/intel/opencl/'):
            openclpath = '/opt/intel/opencl/include'
            opencllib = '/opt/intel/opencl/lib/x64'
        elif os.path.exists('/usr/local/cuda/targets/x86_64-linux'):
            openclpath = '/usr/local/cuda/targets/x86_64-linux/include'
            opencllib = '/usr/local/cuda/lib64'
        elif os.path.exists('/usr/lib/x86_64-linux-gnu/'):
            openclpath = '/usr/include'
            opencllib = '/usr/lib/x86_64-linux-gnu/'
        else:
            openclpath = '/usr/include'
            opencllib = '/usr/lib64'
        # if len(openclpath) == 0:
        #     raise ValueError('OpenCL not found! Please install OpenCL headers and library')
        aflib = ''
        if len(afpath) > 0:
            aflib = os.path.join(afpath, 'lib64')
            afpath = os.path.join(afpath, 'include')
        elif 'AF_PATH' in os.environ:
            afpath = os.environ['AF_PATH'] + "/include"
            aflib = os.environ['AF_PATH'] + "/lib64"
        elif os.path.exists('/opt/ArrayFire/'):
            afpath = '/opt/ArrayFire/include'
            aflib = '/opt/ArrayFire/lib64'
        elif os.path.exists('/opt/arrayfire/'):
            afpath = '/opt/arrayfire/include'
            aflib = '/opt/arrayfire/lib64'
        # if len(afpath) == 0:
        #     raise ValueError('ArrayFire not found! Please install ArrayFire and input install directory with -A /path/to/arrayfire')

        sdir = os.path.abspath(os.path.join(os.path.dirname( __file__ ), '..', 'cpp'))
        # options = ['-shared', '-fPIC', '-DOPENCL', '-DAF', '-DAF_OPENCL', '-I' + sdir, '-I' + afpath, '-I' + openclpath]
        # options = '-shared -fPIC -DOPENCL -DAF -DAF_RELEASE -DAF_OPENCL -I' + sdir + ' -I' + afpath + ' -I' + openclpath
        lib1 = '-L' + opencllib
        lib2 = '-L' + aflib
        lib3 = '-lOpenCL'
        lib4 = '-lafopencl'
        link1 = '-Wl,--export-dynamic'
        link = '-o' + outputPath + '/OpenCL_matrixfree_lib.so'
        files = '' + sdir + '/omega_maincpp.cpp'
        # compile_command = options + ' ' + link + ' ' + files + ' ' + libs
        # compile_command = [compiler, options, files, link]
        # print(compile_command)
        try:
            result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DOPENCL', '-DAF', *verDefsList, '-DAF_OPENCL', '-I' + sdir, '-I' + afpath, '-I' + openclpath,
                                                link1, link, files, lib1, lib2, lib3, lib4], check=True)
            if result.stderr is None:
                    link = '-o' + outputPath + '/OpenCL_matrixfree_uint16_lib.so'
                    result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DOPENCL', '-DAF', *verDefsList, '-DAF_OPENCL', '-DMTYPE', '-I' + sdir, '-I' + afpath, '-I' + openclpath,
                                                    link1, link, files, lib1, lib2, lib3, lib4], check=True)
                    if result.stderr is None:
                        link = '-o' + outputPath + '/OpenCL_matrixfree_uint8_lib.so'
                        result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DOPENCL', '-DAF', *verDefsList, '-DAF_OPENCL', '-DMTYPE2', '-I' + sdir, '-I' + afpath, '-I' + openclpath,
                                                        link1, link, files, lib1, lib2, lib3, lib4], check=True)
                    print('OpenCL support compiled successfully!')
        except Exception:
            print("OpenCL build failed")
        # HIP is tried first, CUDA is used only if the HIP build fails or ROCm is not found.
        # HIP builds HIP_matrixfree_lib* and CUDA builds CUDA_matrixfree_lib* (see install_mex.m); the runtime uses the HIP build if it exists.
        # NOTE: ROCm uses lib, not lib64.
        hipRoot = ''
        hippath = ''
        hiplib = ''
        hipBuilt = False
        if 'ROCM_PATH' in os.environ:
            hipRoot = os.environ['ROCM_PATH']
        elif 'HIP_PATH' in os.environ:
            hipRoot = os.environ['HIP_PATH']
        elif os.path.exists('/opt/rocm'):
            hipRoot = '/opt/rocm'
        if len(hipRoot) > 0 and os.path.exists(os.path.join(hipRoot, 'include', 'hip')):
            hippath = os.path.join(hipRoot, 'include')
            hiplib = os.path.join(hipRoot, 'lib')
        if noHip:
            print('HIP skipped (--no-hip).')
        elif len(hippath) > 0:
            lib1 = '-L' + hiplib
            lib3 = '-lamdhip64'
            lib4 = '-lafcuda'
            lib5 = '-lhiprtc'
            link = '-o' + outputPath + '/HIP_matrixfree_lib.so'
            files = '' + sdir + '/omega_maincpp.cpp'
            try:
                    result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-std=c++17', '-DHIP', '-DAF', *verDefsList, '-D__HIP_PLATFORM_AMD__', '-I' + sdir, '-I' + afpath, '-I' + hippath,
                                                    link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                    link = '-o' + outputPath + '/HIP_matrixfree_uint16_lib.so'
                    result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-std=c++17', '-DHIP', '-DAF', *verDefsList, '-D__HIP_PLATFORM_AMD__', '-DMTYPE', '-I' + sdir, '-I' + afpath, '-I' + hippath,
                                                    link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                    link = '-o' + outputPath + '/HIP_matrixfree_uint8_lib.so'
                    result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-std=c++17', '-DHIP', '-DAF', *verDefsList, '-D__HIP_PLATFORM_AMD__', '-DMTYPE2', '-I' + sdir, '-I' + afpath, '-I' + hippath,
                                                    link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                    hipBuilt = True
                    print('HIP support compiled successfully!')
            except Exception:
                    print("HIP build failed")
        else:
            print('ROCm/HIP not found.')
        cudapath = ''
        cudalib = ''
        if os.path.exists('/usr/local/cuda/targets/x86_64-linux'):
            cudapath = '/usr/local/cuda/targets/x86_64-linux/include'
            cudalib = '/usr/local/cuda/lib64'
        elif os.path.exists('/usr/lib/x86_64-linux-gnu/'):
            cudapath = '/usr/include'
            cudalib = '/usr/lib/x86_64-linux'
        # if len(cudapath) == 0:
        #     raise ValueError('CUDA not found. CUDA version not compiled.')
        if not hipBuilt:
            lib1 = '-L' + cudalib
            lib3 = '-lcuda'
            lib4 = '-lafcuda'
            lib5 = '-lnvrtc'
            link = '-o' + outputPath + '/CUDA_matrixfree_lib.so'
            files = '' + sdir + '/omega_maincpp.cpp'
            try:
                    result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DCUDA', '-DAF', *verDefsList, '-DAF_CUDA', '-I' + sdir, '-I' + afpath, '-I' + cudapath,
                                                    link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                    if result.stderr is None:
                        link = '-o' + outputPath + '/CUDA_matrixfree_uint16_lib.so'
                        result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DCUDA', '-DAF', *verDefsList, '-DAF_CUDA', '-DMTYPE', '-I' + sdir, '-I' + afpath, '-I' + cudapath,
                                                        link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                        if result.stderr is None:
                            link = '-o' + outputPath + '/CUDA_matrixfree_uint8_lib.so'
                            result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-DCUDA', '-DAF', *verDefsList, '-DAF_CUDA', '-DMTYPE2', '-I' + sdir, '-I' + afpath, '-I' + cudapath,
                                                                link1, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
                        print('CUDA support compiled successfully!')
            except Exception:
                    print("CUDA build failed")

        lib4 = '-lafcpu'
        # lib3 = '-liomp5'
        link = '-o' + outputPath + '/CPU_matrixfree_lib.so'
        files = '' + sdir + '/omega_maincpp.cpp'
        try:
            result = subprocess.run([compiler, '-shared', '-O2','-fopenmp', '-fPIC', '-DCPU', '-DAF', *verDefsList, '-DAF_CPU', '-I' + sdir, '-I' + afpath,
                                                link1, link, files, lib2, lib4], check=True)
            if result.stderr is None:
                    print('CPU support compiled successfully!')
        except Exception:
            print("CPU build failed")

        link = '-o' + outputPath + '/createSinogram.so'
        files = '' + sdir + '/createSinogram.cpp'
        try:
            result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-I' + sdir, link, files], check=True)
        except Exception:
            print("Build failed")

        link = '-o' + outputPath + '/inveon.so'
        files = '' + sdir + '/inveonMain.cpp'
        try:
            result = subprocess.run([compiler, '-shared', '-fPIC', '-O2', '-std=c++17', '-pthread', '-I' + sdir, link, files], check=True)
            print('Inveon list-mode support compiled successfully!')
        except Exception:
            print("Build failed")

        if len(rpath) > 0:
            rlib = os.path.join(rpath, 'lib')
            rpath = os.path.join(rpath, 'include')
        else:
            rpath = result = os.popen('root-config --incdir').read()
            rpath = rpath[:-1]
            rlib = result = os.popen('root-config --libdir').read()
            rlib = rlib[:-1]

        lib1 = '-L' + rlib
        lib2 = '-lCore'
        lib3 = '-lRIO'
        lib4 = '-lTree'
        lib5 = '-ldl'
        link = '-o' + outputPath + '/libRoot.so'
        files = '' + sdir + '/loadRootData.cpp'
        try:
            result = subprocess.run([compiler, '-shared', '-O2', '-fPIC', '-pthread', '-std=c++17', '-m64', '-I' + rpath, link, files, lib1, lib2, lib3, lib4, lib5], check=True)
            print('ROOT support compiled successfully!')
        except Exception:
            print("ROOT support build failed")

def compileOMEGA(args=None):
    """Build the OMEGA libraries. args: optional command line arguments, either a list such as
    ['-A', '/path/to/arrayfire', '-R', '/path/to/ROOT'] or a single string such as '-A /path/to/arrayfire'.
    Without args no paths are given (the command line of the Python process is not read, so this
    works in IPython, Jupyter and Spyder too)."""
    if args is None:
        args = []
    elif isinstance(args, str):
        import shlex
        args = [a.strip('"\'') for a in shlex.split(args, posix=False)]
    CommandLine(list(args))


if __name__ == '__main__':
    CommandLine(sys.argv[1:])
