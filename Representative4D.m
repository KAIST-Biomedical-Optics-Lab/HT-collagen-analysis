%% Representative 4D HT dataset visualization from shared HDF5
% This script loads a shared HDF5 dataset containing a registered 4D
% holotomography refractive-index stack and generates:
%   1. A representative z-MIP image with a two-range RI colormap
%   2. A temporally encoded RGB composite from a selected z-MIP ROI
%
% Expected HDF5 structure:
%   /RI        : 4D RI stack, dimension order y, x, z, t
%   /time_min  : time points in minutes
%   /x_um      : x-coordinate vector in micrometres
%   /y_um      : y-coordinate vector in micrometres
%   /z_um      : z-coordinate vector in micrometres
%
% The /RI dataset is expected to contain uint16-scaled RI values:
%   RI = stored_value / 10000

clear; clc; close all;

%% User settings

dataDir = "";
h5file  = fullfile(dataDir, "Representative4D_typeI_Y27632.h5");

datasetName = "/RI";

% RI display ranges in stored uint16-scaled units.
% Collagen-associated RI range: black to white.
% Cell-associated RI range: white to blue.
collagenRange = [13365 13420];
cellRange     = [13420 13700];

% Selected time point for the representative z-MIP image.
tIndex = 1;

% ROI for the time-color composite.
roiRows = 904:1153;
roiCols = 913:1162;

% Time-color composite settings.
timeCompositeClimPrct = [1 99];
timeCompositeSigmaFrac = 0.24;

% Inset rectangle shown on the full field-of-view z-MIP image.
% rectangle uses [x y width height].
insetRect = [913 904 249 249];

%% Load HDF5 metadata

dataInfo = h5info(h5file, datasetName);
dataSize = dataInfo.Dataspace.Size;

Ny = dataSize(1);
Nx = dataSize(2);
Nz = dataSize(3);
Nt = dataSize(4);

% Read voxel resolution.
dx = h5readatt(h5file, datasetName, "ResolutionX_um");
dy = h5readatt(h5file, datasetName, "ResolutionY_um");
dz = h5readatt(h5file, datasetName, "ResolutionZ_um");

% Read dimension order and RI scaling information.
dimensionOrder = h5readatt(h5file, datasetName, "dimension_order");

if hasAttribute(h5file, datasetName, "RI_conversion")
    riConversion = h5readatt(h5file, datasetName, "RI_conversion");
else
    riConversion = "RI = stored_value / 10000";
end

% Read time points.
time_min = h5read(h5file, "/time_min");

fprintf("Loaded file:\n%s\n\n", h5file);
fprintf("Dataset: %s\n", datasetName);
fprintf("Dimension order: %s\n", string(dimensionOrder));
fprintf("RI conversion: %s\n", string(riConversion));
fprintf("Dataset size [y x z t] = [%d %d %d %d]\n", Ny, Nx, Nz, Nt);
fprintf("Voxel size [dy dx dz] = [%.4f %.4f %.4f] um\n", dy, dx, dz);
fprintf("Time points: %d frames, %.f to %.f min\n\n", ...
    numel(time_min), time_min(1), time_min(end));

%% Build z-MIP time stack directly from HDF5

% Read one 3D time point at a time and compute the z-MIP.
%
% HDF5 /RI dimension order:
%   y, x, z, t
%
% Output:
%   riMIP = y, x, t

riMIP = zeros(Ny, Nx, Nt, "uint16");

for t = 1:Nt
    vol_t = h5read(h5file, datasetName, ...
        [1 1 1 t], ...
        [Ny Nx Nz 1]);

    vol_t = squeeze(vol_t);           % y, x, z
    riMIP(:,:,t) = max(vol_t, [], 3); % y, x

    fprintf("Processed time point %d / %d\n", t, Nt);
end

%% Representative z-MIP image with two-range RI colormap

I = riMIP(:,:,tIndex);

[idxImg, fullMap] = makeTwoRangeRIIndexImage( ...
    I, collagenRange, cellRange, ...
    "CellColor", [0.00 0.00 1.00], ...
    "NGray", 256, ...
    "NCell", 256);

figure;
imagesc(idxImg);
axis image off;
colormap(fullMap);
clim([1 size(fullMap,1)]);
title(sprintf("Type I collagen + Y-27632, z-MIP, t = %.0f min", ...
    time_min(tIndex)));

hold on;
rectangle("Position", insetRect, "EdgeColor", "w", "LineWidth", 1.5);
hold off;

%% Time-color composite from selected z-MIP ROI

% Use the z-MIP time stack directly, matching the original figure workflow.
roiTimeMIP = riMIP(roiRows, roiCols, :);   % y, x, t

% Restrict the contrast range to collagen-associated RI values.
roiTimeMIP = clipAndNormalize(roiTimeMIP, collagenRange);

rgbTimeComposite = createSmoothTimeRGB( ...
    roiTimeMIP, ...
    timeCompositeClimPrct, ...
    timeCompositeSigmaFrac);

figure;
imshow(rgbTimeComposite);
title("Temporally encoded RGB composite from z-MIP time stack");

%% Optional: one 3D time point

vol_t = h5read(h5file, datasetName, ...
    [1 1 1 tIndex], ...
    [Ny Nx Nz 1]);

vol_t = squeeze(vol_t);

figure;
orthosliceViewer(vol_t, ...
    "ScaleFactors", [dy dx dz], ...
    "DisplayRange", collagenRange);

title(sprintf("3D RI stack, t = %.f min", time_min(tIndex)));

%% Local functions

function tf = hasAttribute(h5file, datasetName, attributeName)
% Return true if the selected HDF5 dataset has the requested attribute.

    info = h5info(h5file, datasetName);
    attrNames = string({info.Attributes.Name});
    tf = any(attrNames == string(attributeName));
end


function Vn = clipAndNormalize(V, displayRange)
% Clip data to the selected range and normalize it to [0, 1].

    V = double(V);
    Vclip = min(max(V, displayRange(1)), displayRange(2));
    Vn = (Vclip - displayRange(1)) ./ (displayRange(2) - displayRange(1));
end


function [idxImg, fullMap] = makeTwoRangeRIIndexImage(I, collagenRange, cellRange, options)
% Convert a 2D RI image into an indexed image with two RI ranges:
%   collagenRange : black to white
%   cellRange     : white to selected cell color

    arguments
        I
        collagenRange (1,2) double
        cellRange (1,2) double
        options.CellColor (1,3) double = [0.00 0.00 1.00]
        options.NGray (1,1) double = 256
        options.NCell (1,1) double = 256
    end

    I = double(I);

    c1 = collagenRange(1);
    c2 = collagenRange(2);
    s1 = cellRange(1);
    s2 = cellRange(2);

    grayMap = [ ...
        linspace(0,1,options.NGray)', ...
        linspace(0,1,options.NGray)', ...
        linspace(0,1,options.NGray)' ];

    cellMap = makeWhiteToColorColormap(options.CellColor, options.NCell);

    fullMap = [grayMap; cellMap];

    idxImg = ones(size(I));

    % Collagen-associated RI range.
    maskCol = I >= c1 & I <= c2;
    tCol = (I(maskCol) - c1) / (c2 - c1);
    tCol = min(max(tCol, 0), 1);
    idxImg(maskCol) = 1 + round(tCol * (options.NGray - 1));

    % Cell-associated RI range.
    maskCell = I >= s1 & I <= s2;
    tCell = (I(maskCell) - s1) / (s2 - s1);
    tCell = min(max(tCell, 0), 1);
    idxImg(maskCell) = options.NGray + 1 + round(tCell * (options.NCell - 1));

    % Values below collagenRange are clipped to black.
    idxImg(I < c1) = 1;

    % Values between collagenRange and cellRange are clipped to white.
    idxImg(I > c2 & I < s1) = options.NGray;

    % Values above cellRange are clipped to the maximum cell color.
    idxImg(I > s2) = options.NGray + options.NCell;
end


function cmap = makeWhiteToColorColormap(baseColor, N)
% Generate a white-to-color colormap.

    baseColor = reshape(baseColor, 1, 3);
    t = linspace(0, 1, N)';

    cmap = zeros(N, 3);
    for k = 1:3
        cmap(:,k) = (1 - t) + t * baseColor(k);
    end
end


function RGB = createSmoothTimeRGB(V, climPrct, sigmaFrac)
% Generate a temporally encoded RGB image from a normalized 2D time stack.
%
% Input:
%   V         : y, x, t stack
%   climPrct : percentile contrast limits, e.g. [1 99]
%   sigmaFrac: Gaussian temporal width relative to the number of frames
%
% Output:
%   RGB       : RGB image in which early, middle, and late frames are
%               encoded into red, green, and blue channels, respectively.

    if nargin < 2 || isempty(climPrct)
        climPrct = [1 99];
    end

    if nargin < 3 || isempty(sigmaFrac)
        sigmaFrac = 0.12;
    end

    V = double(V);
    [Ny, Nx, T] = size(V);

    lo = prctile(V(:), climPrct(1));
    hi = prctile(V(:), climPrct(2));

    if hi <= lo
        hi = lo + eps;
    end

    t = 1:T;
    sigma = sigmaFrac * T;

    cR = 1;
    cG = round((T + 1) / 2);
    cB = T;

    wR = exp(-0.5 * ((t - cR) / sigma).^2);
    wG = exp(-0.5 * ((t - cG) / sigma).^2);
    wB = exp(-0.5 * ((t - cB) / sigma).^2);

    wR = wR / sum(wR);
    wG = wG / sum(wG);
    wB = wB / sum(wB);

    IR = sum(V .* reshape(wR, 1, 1, []), 3);
    IG = sum(V .* reshape(wG, 1, 1, []), 3);
    IB = sum(V .* reshape(wB, 1, 1, []), 3);

    IR = mat2gray(IR, [lo hi]);
    IG = mat2gray(IG, [lo hi]);
    IB = mat2gray(IB, [lo hi]);

    RGB = cat(3, IR, IG, IB);
    RGB = min(max(RGB, 0), 1);
end