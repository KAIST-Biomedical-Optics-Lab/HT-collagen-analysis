%% Representative 3D HT dataset visualization from shared HDF5
% This script loads a shared HDF5 dataset containing a representative
% 3D holotomography refractive-index stack and generates:
%   1. RI MIP
%   2. Depth-colored MIP
%   3. Oblique-slice volume rendering
%
% Expected HDF5 structure:
%   /RI      : 3D RI stack, dimension order y, x, z
%   /x_um    : x-coordinate vector in micrometres
%   /y_um    : y-coordinate vector in micrometres
%   /z_um    : z-coordinate vector in micrometres
%
% The /RI dataset is expected to contain uint16-scaled RI values:
%   RI = stored_value / 10000

clear; clc; close all;

%% User settings

dataDir = "";
h5file  = fullfile(dataDir, "Representative3D_collagen.h5");

datasetName = "/RI";

% Display range in physical RI units
riDisplayRange = [1.3365 1.3500];

% ROI used for 3D rendering.
% imcrop3 uses [xmin ymin zmin width height depth].
roiBox = [559 294 1 802 802 35];

% z-range inside the cropped ROI for MIP/depth-color rendering
mipZRange = 5:11;

% Volume-rendering parameters
scaleBar_um = 20;
viewAz = 135;
viewEl = 40;

%% Load HDF5 data and metadata

info = h5info(h5file, datasetName);

ri = h5read(h5file, datasetName);
ri = squeeze(ri);

% Read voxel resolution
dx = h5readatt(h5file, datasetName, "ResolutionX_um");
dy = h5readatt(h5file, datasetName, "ResolutionY_um");
dz = h5readatt(h5file, datasetName, "ResolutionZ_um");

% Read dimension order and RI scaling information.
dimensionOrder = h5readatt(h5file, datasetName, "dimension_order");
riConversion   = h5readatt(h5file, datasetName, "RI_conversion");

fprintf("Loaded file:\n%s\n\n", h5file);
fprintf("Dataset: %s\n", datasetName);
fprintf("Dimension order: %s\n", string(dimensionOrder));
fprintf("RI conversion: %s\n", string(riConversion));
fprintf("Stored data class: %s\n", class(ri));
fprintf("Stored data size [y x z] = [%d %d %d]\n", size(ri,1), size(ri,2), size(ri,3));
fprintf("Voxel size [dy dx dz] = [%.4f %.4f %.4f] um\n\n", dy, dx, dz);

% Convert stored uint16-scaled values to physical RI values.
riVol = double(ri) / 10000;

%% Normalize RI volume for visualization

riNorm = normalizeVolume(riVol, riDisplayRange);

%% Crop ROI for visualization

roiNorm = imcrop3(riNorm, roiBox);

figure;
orthosliceViewer(roiNorm, ...
    "ScaleFactors", [dy dx dz], ...
    "DisplayRange", [0 1]);

title("Cropped RI volume");

%% RI MIP and depth-colored MIP

mipInput = roiNorm(:,:,mipZRange);

% Resample z-axis to approximately isotropic sampling for rendering.
targetNz = round(size(mipInput,3) * dz / dx);
mipInputIso = imresize3(mipInput, ...
    [size(mipInput,1), size(mipInput,2), targetNz], ...
    "lanczos3");

[mipRI, rgbDepthMIP] = createDepthColoredMIP(mipInputIso);

figure;
imagesc(mipRI, [0 1]);
axis image off;
colormap gray;
title("RI MIP");

figure;
imshow(rgbDepthMIP);
title("Depth-colored RI MIP");

%% Oblique-slice volume rendering

renderObliqueVolume(roiNorm, dx, dy, dz, ...
    "ScaleBar_um", scaleBar_um, ...
    "ViewAz", viewAz, ...
    "ViewEl", viewEl);


%% Local functions

function Vn = normalizeVolume(V, displayRange)
% Normalize a volume to [0, 1] after clipping to the specified display range.

    Vclip = min(max(double(V), displayRange(1)), displayRange(2));
    Vn = (Vclip - displayRange(1)) ./ (displayRange(2) - displayRange(1));
end


function [mipRI, rgbDepthMIP] = createDepthColoredMIP(V)
% Generate a grayscale RI MIP and a depth-colored MIP.
%
% Input:
%   V : normalized 3D volume, dimension order y, x, z
%
% Output:
%   mipRI       : maximum-intensity projection
%   rgbDepthMIP : RGB image where hue encodes depth and brightness encodes RI

    [~, ~, depth] = size(V);

    [mipRI, idxZ] = max(V, [], 3);

    cmap = turbo(depth);
    rgbDepthOnly = ind2rgb(idxZ, cmap);

    rgbDepthMIP = rgbDepthOnly .* repmat(mipRI, 1, 1, 3);
    rgbDepthMIP = min(max(rgbDepthMIP, 0), 1);
end


function renderObliqueVolume(V, dx, dy, dz, options)
% Render a 3D volume as textured outer faces with an oblique cut plane.
%
% Input:
%   V  : normalized 3D volume, dimension order y, x, z
%   dx : x voxel size in um
%   dy : y voxel size in um
%   dz : z voxel size in um

    arguments
        V double
        dx double
        dy double
        dz double
        options.ScaleBar_um double = 20
        options.ViewAz double = 135
        options.ViewEl double = 40
    end

    [Ny, Nx, Nz] = size(V);

    edgeColor = [0 1 1];
    edgeColorRemoved = [0.6 0.6 0.6];
    edgeWidth = 2;

    prcLo = 0.5;
    prcHi = 99.5;

    xVec = (0:Nx-1) * dx;
    yVec = (0:Ny-1) * dy;
    zVec = (0:Nz-1) * dz;

    x0 = xVec(1); x1 = xVec(end);
    y0 = yVec(1); y1 = yVec(end);
    z0 = zVec(1); z1 = zVec(end);

    imgTop   = V(:,:,end);
    imgRight = squeeze(V(:,end,:));
    imgBack  = squeeze(V(end,:,:));

    RGBtop   = toRGB(imgTop, prcLo, prcHi);
    RGBright = toRGB(imgRight, prcLo, prcHi);
    RGBback  = toRGB(imgBack, prcLo, prcHi);

    figure;
    ax = axes;
    hold(ax, "on");

    % Top face: XY at z = z1
    Xtop = [x0 x1; x0 x1];
    Ytop = [y0 y0; y1 y1];
    Ztop = z1 * ones(2);

    hTop = surface(ax, Xtop, Ytop, Ztop, ...
        "CData", RGBtop, ...
        "FaceColor", "texturemap", ...
        "EdgeColor", "none");

    % Right face: YZ at x = x1
    Xr = x1 * ones(2);
    Yr = [y0 y1; y0 y1];
    Zr = [z0 z0; z1 z1];

    hRight = surface(ax, Xr, Yr, Zr, ...
        "CData", permute(RGBright, [2 1 3]), ...
        "FaceColor", "texturemap", ...
        "EdgeColor", "none");

    % Back face: XZ at y = y1
    Xb = [x0 x1; x0 x1];
    Yb = y1 * ones(2);
    Zb = [z0 z0; z1 z1];

    hBack = surface(ax, Xb, Yb, Zb, ...
        "CData", permute(RGBback, [2 1 3]), ...
        "FaceColor", "texturemap", ...
        "EdgeColor", "none");

    % Box vertices and edges
    P = [x0 y0 z0;  x1 y0 z0;  x1 y1 z0;  x0 y1 z0; ...
         x0 y0 z1;  x1 y0 z1;  x1 y1 z1;  x0 y1 z1];

    E = [1 2; 2 3; 3 4; 4 1; ...
         5 6; 6 7; 7 8; 8 5; ...
         1 5; 2 6; 3 7; 4 8];

    % Oblique cutting plane
    plane_p0 = [x1*0.7, (y0+y1)*0.7, z0 + 0.55*(z1-z0)];
    plane_n  = [0.6, 0.6, 0.9];
    plane_n  = plane_n / norm(plane_n);
    removedSide = +1;

    % Apply transparency to the removed side of the outer faces
    applyCutPlaneAlpha(hTop, "top", plane_p0, plane_n, removedSide, ...
        x0, x1, y0, y1, z0, z1, Nx, Ny, Nz);

    applyCutPlaneAlpha(hRight, "right", plane_p0, plane_n, removedSide, ...
        x0, x1, y0, y1, z0, z1, Nx, Ny, Nz);

    applyCutPlaneAlpha(hBack, "back", plane_p0, plane_n, removedSide, ...
        x0, x1, y0, y1, z0, z1, Nx, Ny, Nz);

    % Draw box edges with kept and removed segments distinguished
    drawCutBoxEdges(ax, P, E, plane_p0, plane_n, removedSide, ...
        edgeColor, edgeColorRemoved, edgeWidth);

    % Draw the oblique cut face
    drawCutFace(ax, V, xVec, yVec, zVec, P, E, plane_p0, plane_n, ...
        prcLo, prcHi, edgeColor, edgeWidth);

    % Scale bar
    drawScaleBar(ax, x0, x1, y0, y1, z0, z1, options.ScaleBar_um);

    axis(ax, "equal");
    axis(ax, "off");
    view(ax, [options.ViewAz options.ViewEl]);
    camproj(ax, "orthographic");
    set(ax, "Clipping", "off");

    title(ax, "Oblique-slice volume rendering");
end


function RGB = toRGB(I, prcLo, prcHi)
% Convert a 2D intensity image to grayscale RGB using percentile normalization.

    lo = prctile(I(:), prcLo);
    hi = prctile(I(:), prcHi);

    In = (I - lo) ./ (hi - lo + eps);
    In = min(max(In, 0), 1);

    RGB = repmat(In, 1, 1, 3);
end


function applyCutPlaneAlpha(hFace, faceName, plane_p0, plane_n, removedSide, ...
    x0, x1, y0, y1, z0, z1, Nx, Ny, Nz)
% Apply alpha transparency to one outer face according to an oblique cut plane.

    switch faceName
        case "top"
            xg = linspace(x0, x1, Nx);
            yg = linspace(y0, y1, Ny);
            [Xg, Yg] = meshgrid(xg, yg);
            Zg = z1 * ones(Ny, Nx);

        case "right"
            yg = linspace(y0, y1, Ny);
            zg = linspace(z0, z1, Nz);
            [Yg, Zg] = meshgrid(yg, zg);
            Xg = x1 * ones(Nz, Ny);

        case "back"
            xg = linspace(x0, x1, Nx);
            zg = linspace(z0, z1, Nz);
            [Xg, Zg] = meshgrid(xg, zg);
            Yg = y1 * ones(Nz, Nx);

        otherwise
            error("Unknown face name.");
    end

    signedDistance = ...
        (Xg - plane_p0(1)) * plane_n(1) + ...
        (Yg - plane_p0(2)) * plane_n(2) + ...
        (Zg - plane_p0(3)) * plane_n(3);

    alphaData = ones(size(signedDistance));
    alphaData(removedSide * signedDistance > 0) = 0;

    set(hFace, ...
        "FaceAlpha", "texturemap", ...
        "AlphaData", alphaData, ...
        "AlphaDataMapping", "none");
end


function drawCutBoxEdges(ax, P, E, plane_p0, plane_n, removedSide, ...
    edgeColor, edgeColorRemoved, edgeWidth)
% Draw box edges, coloring the removed side gray and the kept side cyan.

    signedDistance = @(pt) dot(plane_n, pt - plane_p0);
    isRemoved = @(s) removedSide * s > 0;

    for i = 1:size(E,1)
        a = P(E(i,1),:);
        b = P(E(i,2),:);

        sa = signedDistance(a);
        sb = signedDistance(b);

        ra = isRemoved(sa);
        rb = isRemoved(sb);

        if ra && rb
            drawEdge(ax, a, b, edgeColorRemoved, edgeWidth);

        elseif ~ra && ~rb
            drawEdge(ax, a, b, edgeColor, edgeWidth);

        else
            t = sa / (sa - sb);
            p = a + t * (b - a);

            if ra
                drawEdge(ax, a, p, edgeColorRemoved, edgeWidth);
                drawEdge(ax, p, b, edgeColor, edgeWidth);
            else
                drawEdge(ax, a, p, edgeColor, edgeWidth);
                drawEdge(ax, p, b, edgeColorRemoved, edgeWidth);
            end
        end
    end
end


function drawEdge(ax, a, b, color, width)
% Draw a 3D line segment.

    plot3(ax, ...
        [a(1) b(1)], ...
        [a(2) b(2)], ...
        [a(3) b(3)], ...
        "-", ...
        "Color", color, ...
        "LineWidth", width);
end


function drawCutFace(ax, V, xVec, yVec, zVec, P, E, plane_p0, plane_n, ...
    prcLo, prcHi, edgeColor, edgeWidth)
% Compute and render the oblique plane intersecting the volume box.

    signedDistance = @(pt) dot(plane_n, pt - plane_p0);

    pts = [];

    for i = 1:size(E,1)
        a = P(E(i,1),:);
        b = P(E(i,2),:);

        da = signedDistance(a);
        db = signedDistance(b);

        if abs(da) < 1e-12 && abs(db) < 1e-12
            continue;
        elseif abs(da) < 1e-12
            pts = [pts; a]; %#ok<AGROW>
        elseif abs(db) < 1e-12
            pts = [pts; b]; %#ok<AGROW>
        elseif da * db < 0
            t = da / (da - db);
            p = a + t * (b - a);
            pts = [pts; p]; %#ok<AGROW>
        end
    end

    if isempty(pts)
        warning("Cut plane does not intersect the volume box.");
        return;
    end

    tol = 1e-6;
    pts = unique(round(pts / tol) * tol, "rows");

    if size(pts,1) < 3
        warning("Not enough intersection points to define a cut face.");
        return;
    end

    ref = [0 0 1];
    if abs(dot(ref, plane_n)) > 0.95
        ref = [0 1 0];
    end

    u = cross(plane_n, ref);
    u = u / norm(u);

    v = cross(plane_n, u);

    UV = (pts - plane_p0) * [u(:), v(:)];
    U = UV(:,1);
    W = UV(:,2);

    k = convhull(U, W);

    Up = U(k);
    Wp = W(k);

    nu = 500;
    nw = 500;

    Ug = linspace(min(Up), max(Up), nu);
    Wg = linspace(min(Wp), max(Wp), nw);

    [UU, WW] = meshgrid(Ug, Wg);

    mask = inpolygon(UU, WW, Up, Wp);

    Xg = plane_p0(1) + UU*u(1) + WW*v(1);
    Yg = plane_p0(2) + UU*u(2) + WW*v(2);
    Zg = plane_p0(3) + UU*u(3) + WW*v(3);

    % griddedInterpolant uses coordinate order {y, x, z}
    F = griddedInterpolant({yVec, xVec, zVec}, V, "linear", "none");

    Ig = F(Yg, Xg, Zg);
    Ig(~mask) = NaN;

    lo = prctile(Ig(mask), prcLo);
    hi = prctile(Ig(mask), prcHi);

    In = (Ig - lo) ./ (hi - lo + eps);
    In = min(max(In, 0), 1);

    RGBcut = repmat(In, 1, 1, 3);

    hCut = surface(ax, Xg, Yg, Zg, ...
        "CData", RGBcut, ...
        "FaceColor", "texturemap", ...
        "EdgeColor", "none");

    set(hCut, ...
        "AlphaData", double(mask), ...
        "FaceAlpha", "texturemap");

    polyXYZ = plane_p0 + Up*u + Wp*v;

    plot3(ax, polyXYZ(:,1), polyXYZ(:,2), polyXYZ(:,3), ...
        "-", ...
        "Color", edgeColor, ...
        "LineWidth", edgeWidth);
end


function drawScaleBar(ax, x0, x1, y0, y1, z0, z1, scaleBar_um)
% Draw a scale bar inside the volume box.

    marginX = 0.06;
    marginY = 0.06;
    marginZ = 0.04;

    xA = x0 + marginX * (x1 - x0);
    yA = y0 + marginY * (y1 - y0);
    zA = z0 + marginZ * (z1 - z0);

    xB = xA + scaleBar_um;
    yB = yA;
    zB = zA;

    sbColor = [1 1 1];
    sbWidth = 4;

    plot3(ax, [xA xB], [yA yB], [zA zB], ...
        "-", ...
        "Color", sbColor, ...
        "LineWidth", sbWidth);

    text(ax, (xA+xB)/2, yA, zA, sprintf("%g \\mum", scaleBar_um), ...
        "Color", sbColor, ...
        "FontSize", 12, ...
        "FontWeight", "bold", ...
        "HorizontalAlignment", "center", ...
        "VerticalAlignment", "top");
end