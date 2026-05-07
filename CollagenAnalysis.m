%% Representative 2D collagen RI dataset and ctFIRE metric visualization
% This script loads shared 2D HDF5 RI images and associated ctFIRE outputs.
%
% For each collagen type, it generates:
%   1. Representative 2D RI image
%   2. ctFIRE mask overlay
%   3. Dry-mass distribution plot
%   4. ANG, LEN, STR, and WID metric distribution plots
%
% Expected folder structure:
%   dataDir/
%   ├─ typeI_0.8/
%   │  ├─ Representative2D_typeI.h5
%   │  ├─ ctFIREout_typeI_0.8.mat
%   │  ├─ Hist*_ctFIRE_typeI_0.8.csv
%   │  └─ OL_ctFIRE_typeI_0.8.tif
%   │
%   └─ typeIII_0.8/
%      ├─ Representative2D_typeIII.h5
%      ├─ ctFIREout_typeIII_0.8.mat
%      ├─ Hist*_ctFIRE_typeIII_0.8.csv
%      └─ OL_ctFIRE_typeIII_0.8.tif
%
% HDF5 structure:
%   /RI      : 2D RI image, dimension order y, x
%   /x_um    : x-coordinate vector in micrometres
%   /y_um    : y-coordinate vector in micrometres
%
% The /RI dataset is expected to contain uint16-scaled RI values:
%   RI = stored_value / 10000

clear; clc; close all;

%% User settings

% Set this to the parent folder containing the typeI_0.8 and typeIII_0.8 folders.
dataDir = "";

datasetName = "/RI";
concValue = 0.8;

% Display range in stored uint16-scaled RI units.
displayRange = [13368 13400];

% Dry-mass conversion parameters.
% n_m is also stored in uint16-scaled RI units.
n_m = 13370;
alpha_dn = 0.18;
scaleRI = 1e4;
minSegLen = 5;

% ctFIRE metrics.
metrics = ["ANG", "LEN", "STR", "WID"];

% Dataset descriptors.
D(1).label = "Type I";
D(1).prefix = "typeI";
D(1).folder = fullfile(dataDir, "typeI_0.8");
D(1).h5file = fullfile(D(1).folder, "Representative2D_typeI.h5");
D(1).matFile = fullfile(D(1).folder, "ctFIREout_typeI_0.8.mat");
D(1).olMaskFile = fullfile(D(1).folder, "OL_ctFIRE_typeI_0.8.tif");
D(1).color = [0.00 0.4470 0.7410];

D(2).label = "Type III";
D(2).prefix = "typeIII";
D(2).folder = fullfile(dataDir, "typeIII_0.8");
D(2).h5file = fullfile(D(2).folder, "Representative2D_typeIII.h5");
D(2).matFile = fullfile(D(2).folder, "ctFIREout_typeIII_0.8.mat");
D(2).olMaskFile = fullfile(D(2).folder, "OL_ctFIRE_typeIII_0.8.tif");
D(2).color = [0.8500 0.5200 0.0000];

%% Load HDF5 RI images and metadata

for i = 1:numel(D)
    D(i).h5 = loadRepresentative2DH5(D(i).h5file, datasetName);
    D(i).ri = D(i).h5.ri;
    D(i).Res = [D(i).h5.dx, D(i).h5.dy, D(i).h5.dz];

    fprintf("\nLoaded %s HDF5 dataset\n", D(i).label);
    printDatasetInfo(D(i).h5);
end

%% Plot representative 2D RI images

for i = 1:numel(D)
    figure;
    imagesc(D(i).ri, displayRange);
    axis image off;
    colormap gray;
    title(sprintf("%s collagen, %.1f mg/mL", D(i).label, concValue));
end

%% Load ctFIRE metrics from CSV files

for i = 1:numel(D)
    D(i).metricData = loadCTFIREMetricsSingleConc( ...
        D(i).folder, D(i).prefix, concValue, metrics);
end

%% Compute dry mass from ctFIRE MAT files and RI images

for i = 1:numel(D)
    D(i).dryData = computeDryMassFromCTFIRE( ...
        D(i).matFile, D(i).ri, D(i).Res, ...
        minSegLen, n_m, alpha_dn, scaleRI);

    % Add metadata for plotting.
    D(i).dryData.conc = concValue;
    D(i).dryData.typeLabel = D(i).prefix;
end

%% Plot ctFIRE mask overlays

for i = 1:numel(D)
    figure;
    plotCTFIREMaskOverlay(D(i).ri, D(i).dryData.maskAll, D(i).color, displayRange);
    title(sprintf("%s collagen ctFIRE mask overlay", D(i).label));
end

%% Plot ANG, LEN, STR, WID, and DRY in one 1x5 figure for each type

for i = 1:numel(D)
    figure_all_metrics_violin( ...
        D(i).metricData, ...
        D(i).dryData, ...
        D(i).label, ...
        D(i).h5.dx, ...
        true);
end

%% Local functions

function S = loadRepresentative2DH5(h5file, datasetName)
% Load a representative 2D RI image and its metadata from HDF5.


    ri = h5read(h5file, datasetName);
    ri = squeeze(ri);

    S = struct();
    S.file = h5file;
    S.datasetName = datasetName;
    S.ri = ri;
    S.dataClass = class(ri);
    S.dataSize = size(ri);

    S.dimensionOrder = readH5AttributeOrDefault( ...
        h5file, datasetName, "dimension_order", "y, x");

    S.riConversion = readH5AttributeOrDefault( ...
        h5file, datasetName, "RI_conversion", "RI = stored_value / 10000.");

    S.collagenType = readH5AttributeOrDefault( ...
        h5file, datasetName, "collagen_type", "unknown");

    S.concentration = readH5AttributeOrDefault( ...
        h5file, datasetName, "concentration_mg_per_mL", NaN);

    S.dx = h5readatt(h5file, datasetName, "ResolutionX_um");
    S.dy = h5readatt(h5file, datasetName, "ResolutionY_um");
    S.dz = h5readatt(h5file, datasetName, "ResolutionZ_um");
end

function printDatasetInfo(S)
% Print basic dataset information.

    fprintf("File: %s\n", S.file);
    fprintf("Dataset: %s\n", S.datasetName);
    fprintf("Collagen type: %s\n", string(S.collagenType));
    fprintf("Concentration: %.3g mg/mL\n", S.concentration);
    fprintf("Dimension order: %s\n", string(S.dimensionOrder));
    fprintf("RI conversion: %s\n", string(S.riConversion));
    fprintf("Stored data class: %s\n", S.dataClass);
    fprintf("Stored data size [y x] = [%d %d]\n", ...
        S.dataSize(1), S.dataSize(2));
    fprintf("Voxel size [dy dx dz] = [%.4f %.4f %.4f] um\n", ...
        S.dy, S.dx, S.dz);
end

function value = readH5AttributeOrDefault(h5file, datasetName, attributeName, defaultValue)
% Read an HDF5 attribute if present; otherwise return a default value.

    if hasAttribute(h5file, datasetName, attributeName)
        value = h5readatt(h5file, datasetName, attributeName);
    else
        value = defaultValue;
    end
end

function tf = hasAttribute(h5file, datasetName, attributeName)
% Return true if the selected HDF5 dataset has the requested attribute.

    info = h5info(h5file, datasetName);
    attrNames = string({info.Attributes.Name});
    tf = any(attrNames == string(attributeName));
end

function S = loadCTFIREMetricsSingleConc(baseDir, typeLabel, concValue, metrics)
% Load ctFIRE metric CSV files for one collagen type and one concentration.
%
% Output format matches the original plotting functions:
%   S.ANG{1}, S.LEN{1}, S.STR{1}, S.WID{1}

    S = struct();
    S.conc = concValue;
    S.metrics = metrics;
    S.typeLabel = typeLabel;

    concStr = num2str(concValue, "%.1f");

    for m = 1:numel(metrics)
        metricName = metrics(m);

        fname = "Hist" + metricName + "_ctFIRE_" + typeLabel + "_" + concStr + ".csv";
        fpath = fullfile(baseDir, fname);

        a = readmatrix(fpath);
        a = a(~isnan(a) & isfinite(a));

        S.(metricName) = {a(:)};
    end
end

function S = computeDryMassFromCTFIRE(matFile, ri2D, Res, ...
    minSegLen, n_m, alpha_dn, scaleRI)
% Compute dry mass per ctFIRE fragment using width-expanded fragment masks.
%
% Required MAT structure:
%   data.Fa
%   data.Xa
%   data.Ra
%   data.M.L

    ri_now = double(ri2D);

    dx_um = Res(1);
    dy_um = Res(2);
    dz_um = Res(3);
    vox_um3 = dx_um * dy_um * dz_um;

    % pg per one scaled RI unit per voxel.
    to_pg_factor = vox_um3 / (alpha_dn * scaleRI);

    Sload = load(matFile);

    data = Sload.data;

    FN = find(data.M.L > 0);

    [T, maskAll, maskEach] = ctFIREFragmentMeanRIWithWidth( ...
        ri_now, data, FN, minSegLen, ...
        "FlipY", false, ...
        "Step", 1, ...
        "MinPix", 1);


    ri_mean = T.meanRI;
    ri_mean(ri_mean < n_m) = n_m;

    dn_mean = ri_mean - n_m;
    mass_pg = dn_mean .* T.nPix * to_pg_factor;
    mass_pg = mass_pg(~isnan(mass_pg) & isfinite(mass_pg));

    S = struct();
    S.method = "ctFIRE width-expanded fragment masks";
    S.T = T;
    S.maskAll = maskAll;
    S.maskEach = maskEach;
    S.DRY = {mass_pg(:)};

    ri_masked = ri_now;
    ri_masked(~S.maskAll) = NaN;

    S.riMasked = ri_masked;
    S.riFiber = ri_now(S.maskAll);
    S.riBg = ri_now(~S.maskAll);

    S.riFiber = S.riFiber(isfinite(S.riFiber) & ~isnan(S.riFiber));
    S.riBg = S.riBg(isfinite(S.riBg) & ~isnan(S.riBg));
end

function [T, maskAll, maskEach] = ctFIREFragmentMeanRIWithWidth( ...
    ri2D, data, FN, minSegLen, options)
% Compute mean RI for each ctFIRE fragment using width-expanded masks.

    arguments
        ri2D
        data
        FN
        minSegLen double
        options.FlipY logical = false
        options.RScale double = 1.0
        options.MinR double = 0.5
        options.MaxR double = inf
        options.Step double = 1
        options.MinPix double = 1
    end

    ri = double(ri2D);
    [H, W] = size(ri);

    maskAll = false(H, W);
    maskEach = {};

    rows = struct( ...
        "fiberID", {}, ...
        "fragmentID", {}, ...
        "nPix", {}, ...
        "meanRI", {}, ...
        "arcLength", {});

    fragGlobalID = 0;
    diskCache = containers.Map("KeyType", "int32", "ValueType", "any");

    for f = 1:numel(FN)
        fiberID = FN(f);

        idx = data.Fa(1, fiberID).v(:);
        xy = double(data.Xa(idx, 1:2));

        x = xy(:,1);
        y = xy(:,2);

        if options.FlipY
            y = H + 1 - y;
        end

        r = double(data.Ra(idx)) * options.RScale;
        r = max(r, options.MinR);
        r = min(r, options.MaxR);

        ds = sqrt(diff(x).^2 + diff(y).^2);
        s = [0; cumsum(ds)];

        if isempty(s) || s(end) < minSegLen
            continue;
        end

        edges = 0:minSegLen:s(end);
        if edges(end) < s(end)
            edges = [edges, s(end)];
        end

        for si = 1:(numel(edges) - 1)
            in = find(s >= edges(si) & s <= edges(si+1));

            if numel(in) < 2
                continue;
            end

            in = in(1:options.Step:end);

            xSeg = x(in);
            ySeg = y(in);
            rSeg = r(in);

            mask = false(H, W);

            for k = 1:numel(xSeg)
                cx = round(xSeg(k));
                cy = round(ySeg(k));

                if cx < 1 || cx > W || cy < 1 || cy > H
                    continue;
                end

                rInt = int32(round(rSeg(k)));
                rInt = max(rInt, int32(1));

                if ~isKey(diskCache, rInt)
                    diskCache(rInt) = diskOffsets(double(rInt));
                end

                off = diskCache(rInt);

                yy = cy + double(off(:,1));
                xx = cx + double(off(:,2));

                valid = yy >= 1 & yy <= H & xx >= 1 & xx <= W;
                yy = yy(valid);
                xx = xx(valid);

                ind = sub2ind([H, W], yy, xx);
                mask(ind) = true;
            end

            nPix = nnz(mask);

            if nPix < options.MinPix
                continue;
            end

            vals = ri(mask);
            vals = vals(isfinite(vals) & ~isnan(vals));

            if isempty(vals)
                continue;
            end

            fragGlobalID = fragGlobalID + 1;

            rows(fragGlobalID).fiberID = fiberID;
            rows(fragGlobalID).fragmentID = fragGlobalID;
            rows(fragGlobalID).nPix = nPix;
            rows(fragGlobalID).meanRI = mean(vals, "omitnan");
            rows(fragGlobalID).arcLength = edges(si+1) - edges(si);

            maskAll = maskAll | mask;
            maskEach{fragGlobalID} = mask; 
        end
    end

    T = struct2table(rows);
end

function off = diskOffsets(r)
% Return integer pixel offsets for a disk with radius r.

    [dx, dy] = meshgrid(-r:r, -r:r);
    m = dx.^2 + dy.^2 <= r.^2;
    off = int32([dy(m), dx(m)]);
end

function plotCTFIREMaskOverlay(riImage, mask, maskColor, displayRange)
% Display RI image with a semi-transparent ctFIRE mask overlay.

    imagesc(riImage, displayRange);
    axis image off;
    colormap gray;
    hold on;

    rgbMask = zeros([size(mask), 3]);
    for ch = 1:3
        rgbMask(:,:,ch) = maskColor(ch);
    end

    h = imshow(rgbMask);
    set(h, "AlphaData", 0.35 * double(mask));

    hold off;
end

function figure_all_metrics_violin(metricS, dryS, panelTitle, Res, showText)
% Plot ANG, LEN, STR, WID, and DRY in a single 1x5 figure.

    if nargin < 5
        showText = true;
    end

    metricList = ["ANG", "LEN", "STR", "WID", "DRY"];

    fig = figure('Color','w', 'Units','centimeters', ...
                 'Position',[2 2 34 6.8]);

    tl = tiledlayout(fig, 1, 5, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    for m = 1:numel(metricList)
        ax = nexttile(tl, m);
        hold(ax, 'on');

        metricName = metricList(m);

        if metricName == "DRY"
            plot_metric_violin_on_axes(ax, dryS, metricName, Res, showText);
        else
            plot_metric_violin_on_axes(ax, metricS, metricName, Res, showText);
        end

        title(ax, metricName);
    end

    sgtitle(tl, panelTitle);
end

function plot_metric_violin_on_axes(ax, S, metricName, Res, showText)
% Plot one metric on the specified axes using a suppressed violin style.

    if nargin < 5
        showText = true;
    end

    concArray = S.conc;
    C = S.(metricName);

    nGroup = numel(C);
    [fillCmap, dotCmap] = concentration_colormap(S.typeLabel, nGroup);

    [lb, ub, ylab] = metric_bounds_and_label(metricName, Res);

    % Suppress violin emphasis for single-group plots.
    violinHalfWidth = 0.10;
    violinFaceAlpha = 0.2;

    hold(ax, 'on');

    for k = 1:nGroup
        y = C{k};
        x0 = k;

        % Unwrap accidentally nested cell arrays.
        while iscell(y)
            y = y{1};
        end

        % Convert LEN and WID from pixels to micrometres.
        if ismember(upper(string(metricName)), ["LEN","WID"])
            y = y * Res;
        end

        % Keep valid data only.
        y = y(~isnan(y) & isfinite(y));
        if isempty(y)
            continue;
        end

        % Clamp data to plotting range.
        y(y < lb) = lb;
        if isfinite(ub)
            y(y > ub) = ub;
        end

        % Use interior values for KDE.
        if isfinite(ub)
            y_kde = y(y > lb & y < ub);
        else
            y_kde = y(y > lb);
        end

        if numel(y_kde) >= 2 && max(y_kde) > min(y_kde)

            if ismember(upper(string(metricName)), ["ANG","STR"])
                yy = linspace(lb, ub, 300);

                [~, ~, bw0] = ksdensity(y_kde, yy, ...
                    'Support', [lb ub], ...
                    'BoundaryCorrection', 'reflection');

                bw = 1.3 * bw0;

                [f, yy] = ksdensity(y_kde, yy, ...
                    'Support', [lb ub], ...
                    'BoundaryCorrection', 'reflection', ...
                    'Bandwidth', bw);
            else
                ymax = max(y_kde);
                yy = linspace(lb, ymax * 1.05, 300);

                [~, ~, bw0] = ksdensity(y_kde, yy, ...
                    'Support', 'positive', ...
                    'BoundaryCorrection', 'reflection');

                bw = 1.3 * bw0;

                [f, yy] = ksdensity(y_kde, yy, ...
                    'Support', 'positive', ...
                    'BoundaryCorrection', 'reflection', ...
                    'Bandwidth', bw);
            end

            if max(f) > 0
                f = f ./ max(f) * violinHalfWidth;
            else
                f = zeros(size(f));
            end

            xv = [x0 - f, fliplr(x0 + f)];
            yv = [yy, fliplr(yy)];

            patch(ax, xv, yv, fillCmap(k,:), ...
                'FaceAlpha', violinFaceAlpha, ...
                'EdgeColor', 'none');
        end

        % Raw points.
        jitter = (rand(size(y)) - 0.5) * 0.06;
        scatter(ax, x0 + jitter, y, 7, ...
            'MarkerFaceColor', dotCmap(k,:), ...
            'MarkerEdgeColor', 'none', ...
            'MarkerFaceAlpha', 0.25);

        % Median ± IQR.
        med = median(y);
        q1  = prctile(y, 25);
        q3  = prctile(y, 75);

        errorbar(ax, x0, med, med - q1, q3 - med, ...
            'LineStyle','none', ...
            'LineWidth',1.0, ...
            'CapSize',8, ...
            'Color','k');

        plot(ax, x0, med, 'o', ...
            'MarkerSize',4.5, ...
            'MarkerFaceColor','k', ...
            'MarkerEdgeColor','k');
    end

    xlim(ax, [0.5, nGroup + 0.5]);
    xticks(ax, 1:nGroup);
    xticklabels(ax, compose('%.1f', concArray));

    if showText
        xlabel(ax, 'Concentration (mg/mL)');
        ylabel(ax, ylab);
    else
        xlabel(ax, '');
        ylabel(ax, '');
        xticklabels(ax, []);
        yticklabels(ax, []);
        set(ax, 'XColor', 'none', 'YColor', 'none');
    end

    box(ax, 'off');
    set(ax, 'LineWidth', 1, 'FontSize', 8, 'TickDir', 'out');

    if isfinite(ub)
        ylim(ax, [lb ub]);
    else
        yl = ylim(ax);
        ylim(ax, [lb yl(2)]);
    end
end

function [lb, ub, ylab] = metric_bounds_and_label(metricName, Res)
% Return the original metric-specific bounds and labels.

    switch upper(string(metricName))
        case "ANG"
            lb = 0;
            ub = 180;
            ylab = 'Angle (deg)';

        case "LEN"
            lb = 0;
            ub = 40;
            ylab = 'Length (\mum)';

        case "STR"
            lb = 0;
            ub = 1;
            ylab = 'Straightness';

        case "WID"
            lb = 0;
            ub = 1.5;
            ylab = 'Width (\mum)';

        case "DRY"
            lb = 0;
            ub = 0.014;
            ylab = 'Fragment dry mass (pg)';

        otherwise
            lb = -inf;
            ub = inf;
            ylab = char(metricName);
    end
end

function [fillCmap, dotCmap] = concentration_colormap(typeLabel, nGroup)
% The shared dataset contains only one concentration, 0.8 mg/mL.

    typeLabel = lower(string(typeLabel));

    switch typeLabel
        case "typei"
            fillColor = [0 112 192] / 255;
            dotColor  = [0 82 145] / 255;

        case "typeiii"
            fillColor = [254 145 0] / 255;
            dotColor  = [210 110 0] / 255;
    end

    fillCmap = repmat(fillColor, nGroup, 1);
    dotCmap  = repmat(dotColor,  nGroup, 1);
end