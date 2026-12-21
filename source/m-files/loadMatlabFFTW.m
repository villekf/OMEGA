function loadMatlabFFTW()
%LOADMATLABFFTW Load the FFTW libraries that are bundled with MATLAB.
%   ArrayFire's CPU backend imports the fftw and fftwf functions and binds them to the first library that provides them
%   at the time the CPU MEX file is loaded. If MATLAB's own FFTW has not been loaded by then, ArrayFire binds to its own
%   MKL library, and a later MATLAB fft or ifft call (for example in the filtering preconditioners) makes the FFT in
%   ArrayFire crash. Calling this function before the CPU MEX file is loaded makes both use the same library.
%   The work is done only once per MATLAB session.

persistent loaded
if isempty(loaded)
    fft(zeros(4, 1, 'single'));
    fft(zeros(4, 1));
    loaded = true;
end
end
