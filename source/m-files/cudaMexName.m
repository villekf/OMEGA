function name = cudaMexName(baseName)
%CUDAMEXNAME Name of the CUDA or HIP MEX file for baseName (e.g. 'matrixfree', 'matrixfree_uint16', 'SSS_matrixfree').
%   The HIP build (HIP_<baseName>) is used if it exists and can be loaded, otherwise the CUDA build (CUDA_<baseName>).
%   HIP is preferred because install_mex builds HIP before CUDA. If the HIP MEX file exists but cannot be loaded (for example
%   the HIP runtime is missing on this computer), a warning (OMEGA:hipMexLoadFailed) is shown and the CUDA name is returned.
%   The HIP MEX file is tested by calling it without input arguments, which the OMEGA MEX gateways reject before using the GPU.
%   If neither exists, the CUDA name is returned.
%
% INPUT:
%   baseName = MEX file name without the backend prefix, e.g. 'matrixfree'
%
% OUTPUT:
%   name = HIP_<baseName> or CUDA_<baseName>
%
% See also INSTALL_MEX, COMPUTEIMPLEMENTATION23, COMPUTERAWSSS

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C) 2026 Ville-Veikko Wettenhovi
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program. If not, see <https://www.gnu.org/licenses/>.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

name = ['CUDA_' baseName];
hipName = ['HIP_' baseName];
if exist(hipName, 'file') == 3
    % The MEX gateways check the number of input arguments first and error out, so this call only loads the MEX file
    try
        feval(hipName);
        name = hipName;
    catch ME
        if any(strcmp(ME.identifier, {'MATLAB:mex:ErrInvalidMEXFile', 'MATLAB:invalidMEXFile'}))
            warning('OMEGA:hipMexLoadFailed', '%s', ['The HIP MEX file ' hipName ' could not be loaded (' strtrim(ME.message) ...
                '). Using the CUDA build ' name ' instead.']);
        else
            % Any other error is the argument count error of the gateway, i.e. the MEX file was loaded
            name = hipName;
        end
    end
end
end
