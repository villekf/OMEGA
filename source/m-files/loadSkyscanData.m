function options = loadSkyscanData(options)
%LOADSKYSCANDATA Load SkyScan micro-CT projection images and geometry
%   options = loadSkyscanData(options) reads the scan geometry from the
%   SkyScan log file options.fpath and the projection images (the TIFF
%   files in the same folder whose names start with the name of the log
%   file) into options.SinM. If options.fpath is missing or the file does
%   not exist, a file selection dialog is opened.
%
%   Required input: options.binning, the binning of the projection images
%   (1 = no binning).
%   Optional input: options.only_reconstructions, if true and options.SinM
%   already exists, the projection images are not loaded.
%
%   Output fields: nRowsD, nColsD, dPitchX, dPitchY, sourceToDetector,
%   sourceToCRot, nProjections and SinM. The detector pixel size is the
%   camera pixel size of the log file multiplied by options.binning and by
%   the camera binning of the scan ("Camera binning" in the log file).
if ~isfield(options, 'fpath') || isempty(options.fpath)
    [file, fpath] = uigetfile('*.log','Select Skyscan log file');
    if isequal(file, 0)
        error('No file was selected')
    end
    nimi = [fpath file];
    [fpath,file,ext] = fileparts(nimi);
else
    if exist(options.fpath, 'file') == 0
        warning(['Input file ' options.fpath ' not found!'])
        [file, fpath] = uigetfile('*.log','Select Skyscan log file');
        if isequal(file, 0)
            error('No file was selected')
        end
        nimi = [fpath file];
        [fpath,file,ext] = fileparts(nimi);
    else
        [fpath,file,ext] = fileparts(options.fpath);
        nimi = [fpath filesep file ext];
    end
    % nimi = options.fpath;
    % fpath = nimi(1:end-7);
end
fid = fopen(nimi);
hdr = textscan(fid,'%s','Delimiter','=');
hdr = hdr{1};
fclose(fid);
if isfield(options, 'only_reconstructions') 
    only_reconstructions = options.only_reconstructions;
else
    only_reconstructions = false;
end
ind = find(strcmp(hdr,'Number of Columns')) + 1;
options.nRowsD = str2double(hdr{ind(1)}) / options.binning;
ind = find(strcmp(hdr,'Number of Rows')) + 1;
options.nColsD = str2double(hdr{ind(1)}) / options.binning;
ind = find(strcmp(hdr,'Camera Pixel Size (um)')) + 1;
options.dPitchX = str2double(hdr{ind(1)}) * options.binning / 1000;
ind = find(strcmp(hdr,'Camera Pixel Size (um)')) + 1;
options.dPitchY = str2double(hdr{ind(1)}) * options.binning / 1000;
% The camera pixel size in the log file is that of the unbinned camera,
% while the projection images are stored with the camera binning used in
% the scan (e.g. 2x2)
ind = find(strcmp(hdr,'Camera binning')) + 1;
if ~isempty(ind)
    cBin = str2double(strsplit(lower(hdr{ind(1)}), 'x'));
    if numel(cBin) == 2 && all(isfinite(cBin)) && all(cBin > 0)
        options.dPitchX = options.dPitchX * cBin(1);
        options.dPitchY = options.dPitchY * cBin(2);
    end
end
ind = find(strcmp(hdr,'Camera to Source (mm)')) + 1;
options.sourceToDetector = str2double(hdr{ind(1)});
ind = find(strcmp(hdr,'Object to Source (mm)')) + 1;
options.sourceToCRot = str2double(hdr{ind(1)});
ind = find(strcmp(hdr,'Number of Files')) + 1;
options.nProjections = str2double(hdr{ind(1)}) - 1;
if ~only_reconstructions || ~isfield(options,'SinM')
    fpath = [fpath filesep file '0000.tif'];
    options.SinM = loadProjectionImages(options.nProjections,options.binning, fpath);
    options.SinM = permute(options.SinM, [2 1 3]);
end
end