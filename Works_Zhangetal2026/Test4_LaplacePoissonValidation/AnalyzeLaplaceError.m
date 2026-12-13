function stats = AnalyzeLaplaceError(dataDir, outputDir, resultPrefix, inputDir, options)
arguments
    dataDir (1,1) string = string(fileparts(mfilename("fullpath")))
    outputDir (1,1) string = dataDir
    resultPrefix (1,1) string = "ResultsPan_"
    inputDir (1,1) string = dataDir
    options.ComparePan (1,1) string = ""
end

if options.ComparePan ~= ""
    referenceDir = options.ComparePan;
    if referenceDir == "default"
        referenceDir = fullfile(fileparts(mfilename('fullpath')), ...
            '..','..','..','Tesseroid','Works_Zhangetal2026','NumericalValidations3');
    end
    stats = AnalyzeLaplaceError(dataDir, "", resultPrefix, inputDir);
    pan = AnalyzeLaplaceError(referenceDir, "", "ResultsPan_", inputDir);
    stats = stats(:, ["height_km", "identity", "unit", "points", "max", "p99"]);
    stats.Properties.VariableNames(end-1:end) = ["tli_max", "tli_p99"];
    stats.pan_max = pan.max;
    stats.pan_p99 = pan.p99;
    disp(stats);
    return
end

heights = [1, -31, -15];
traceNames = ["trace2", "trace3x", "trace3y", "trace3z"];
units = ["s^-2", repmat("km^-1 s^-2", 1, 3)];
components = [8 10 13; 14 18 21; 15 19 22; 16 20 23];
stats = table('Size', [12 13], ...
    'VariableTypes', ["int32", "string", "string", "int32", "int32", repmat("double", 1, 8)], ...
    'VariableNames', ["height_km", "identity", "unit", "points", "inside_points", ...
    "rms", "median", "p99", "max", "exact_zero", "above_1e_minus_8", "max_lon_deg", "max_lat_deg"]);
if outputDir ~= ""
    figureDir = fullfile(outputDir, "Figure5");
    if ~isfolder(figureDir)
        mkdir(figureDir);
    end
end

for k = 1:numel(heights)
    height = heights(k);
    suffix = sprintf('%dkm', height);
    [model, coordinates] = readInput(fullfile(inputDir, "TFG_" + suffix + ".ForPar"));
    file = fullfile(dataDir, resultPrefix + suffix + ".dat");
    fid = fopen(file, 'rb', 'ieee-le');
    assert(fid >= 0, 'Cannot open %s.', file);
    closeResult = onCleanup(@() fclose(fid));
    n = fread(fid, 1, 'int32');
    assert(n == size(coordinates, 1), 'Point count differs from input in %s.', file);
    values = fread(fid, [n 23], '*double');
    assert(isequal(size(values), [n 23]) && isempty(fread(fid, 1, 'uint8')), ...
        'Unexpected payload size in %s.', file);
    clear closeResult
    assert(isequal(values(:,1:3), coordinates) && all(isfinite(values), 'all'), ...
        'Coordinates differ from input or fields are nonfinite in %s.', file);

    longitude = values(:,1);
    latitude = values(:,2);
    radius = values(:,3);
    inside = latitude > model(1) & latitude < model(2) & ...
        longitude > model(3) & longitude < model(4) & radius > model(5) & radius < model(6);
    traces = values(:,components(:,1)) + values(:,components(:,2)) + values(:,components(:,3));
    residuals = abs(traces - [-4*pi*model(7)*inside, zeros(n,3)]);
    for j = 1:4
        residual = residuals(:,j);
        [peak, idx] = max(residual);
        stats(4*(k-1)+j,:) = {int32(height), traceNames(j), units(j), int32(n), int32(nnz(inside)), ...
            sqrt(mean(residual.^2)), median(residual), quantile(residual, 0.99), peak, ...
            nnz(residual == 0), nnz(residual > 1e-8), longitude(idx), latitude(idx)};
    end
    if outputDir ~= ""
        plotCase(height, model, values, traces, residuals, components, fullfile(figureDir, "Test4_" + suffix));
    end
end

if outputDir ~= ""
    writetable(stats, fullfile(outputDir, 'trace_statistics.csv'));
end
disp(stats(:, ["height_km","identity","unit","rms","p99","max","above_1e_minus_8"]));
end

function [model, coordinates] = readInput(file)
fid = fopen(file, 'rb', 'ieee-le');
assert(fid >= 0, 'Cannot open %s.', file);
closeInput = onCleanup(@() fclose(fid));
fread(fid, 2, 'double');
modelCount = fread(fid, 1, 'int32');
assert(modelCount == 1, 'Expected one tesseroid in %s.', file);
model = fread(fid, 7, 'double');
n = fread(fid, 1, 'int32');
assert(isscalar(n) && n > 0, 'Invalid point count in %s.', file);
coordinates = fread(fid, [n 3], '*double');
assert(isequal(size(coordinates), [n 3]) && isempty(fread(fid, 1, 'uint8')), ...
    'Unexpected parameter payload size in %s.', file);
end

function plotCase(height, model, values, traces, residuals, components, baseName)
lon = unique(values(:,1));
lat = unique(values(:,2));
shape = [numel(lat), numel(lon)];
assert(prod(shape) == size(values,1) && ...
    all(reshape(values(:,1), shape) == lon', 'all') && ...
    all(reshape(values(:,2), shape) == lat, 'all'), 'Expected a latitude-fast rectangular grid.');

labels = ["V_{xx}", "V_{yy}", "V_{zz}", "\nabla^2 V"; ...
    "V_{xxx}", "V_{yyx}", "V_{zzx}", "\partial_x \nabla^2 V"; ...
    "V_{xxy}", "V_{yyy}", "V_{zzy}", "\partial_y \nabla^2 V"; ...
    "V_{xxz}", "V_{yyz}", "V_{zzz}", "\partial_z \nabla^2 V"];
rowLimits = [3, 0.05, 0.1, 0.5];
if height == -15
    rowLimits = [14, 0.3, 0.3, 0.003];
end
rowUnits = ["s^{-2}", repmat("km^{-1} s^{-2}", 1, 3)];
floorLog = -19;
residualLimits = [floorLog -14];
ramp = interp1([-1 0 1], [0.11 0.34 0.64; 0.97 0.97 0.96; 0.72 0.20 0.14], linspace(-1,1,257));
residualMap = interp1([0 0.35 0.70 1], [0.97 0.97 0.98; 0.72 0.81 0.91; 0.38 0.54 0.75; 0.15 0.19 0.43], linspace(0,1,256));
mapLeft = [0.060 0.221 0.382 0.543 0.765];
rowBottom = [0.731 0.513 0.295 0.077];
mapWidth = 0.132;
mapHeight = 0.174;
figureHandle = figure('Visible','off','Color','white','Units','pixels','Position',[100 100 1600 1210]);
closeFigure = onCleanup(@() close(figureHandle));
if height > 0
    header = sprintf('+%d km above the reference radius', height);
else
    header = sprintf('%d km relative to the reference radius', height);
end
annotation(figureHandle, 'textbox', [0.055 0.936 0.9 0.035], 'String', header, ...
    'EdgeColor','none','FontName','Arial','FontSize',19,'FontWeight','bold','Margin',0);
annotation(figureHandle, 'textbox', [0.055 0.018 0.9 0.021], ...
    'String', 'Dashed lines mark the tesseroid footprint. The residual scale floor includes exact zeros.', ...
    'EdgeColor','none','FontName','Arial','FontSize',10,'Color',[0.25 0.28 0.31],'Margin',0);

for row = 1:4
    for col = 1:5
        position = [mapLeft(col) rowBottom(row) mapWidth mapHeight];
        ax = axes(figureHandle, 'Position',position);
        if col <= 4
            if col <= 3
                data = values(:,components(row,col));
            else
                data = traces(:,row);
            end
            limits = [-1 1] * rowLimits(row);
            colors = ramp;
            panelTitle = labels(row,col);
        else
            data = log10(max(residuals(:,row), 10^floorLog));
            limits = residualLimits;
            colors = residualMap;
            panelTitle = "log_{10} |residual|";
        end
        imagesc(ax, lon, lat, reshape(data, shape), limits);
        colormap(ax, colors);
        axis(ax,'image')
        set(ax, 'YDir','normal','Box','on','LineWidth',0.8,'TickDir','out', ...
            'FontName','Arial','FontSize',11,'XTick',[100 120 140],'YTick',[20 40 60]);
        if col >= 4
            rectangle(ax, 'Position',[model(3) model(1) diff(model(3:4)) diff(model(1:2))], ...
                'LineStyle','--','LineWidth',0.7,'EdgeColor',[0.28 0.31 0.35]);
        end
        if col == 1
            ylabel(ax, 'Latitude (°)')
        else
            ax.YTickLabel = [];
        end
        if row == 4
            xlabel(ax, 'Longitude (°)')
        else
            ax.XTickLabel = [];
        end
        letter = char('a' + (row-1)*5 + col-1);
        text(ax, 0, 1.07, "(" + string(letter) + ")  " + panelTitle, ...
            'Units','normalized','Interpreter','tex','FontName','Arial','FontSize',13, ...
            'FontWeight','bold','HorizontalAlignment','left');

        if col == 4 || col == 5
            cb = colorbar(ax);
            cb.FontName = 'Arial';
            cb.FontSize = 10;
            cb.LineWidth = 0.8;
            if col == 4
                cb.Position = [0.687 rowBottom(row) 0.010 mapHeight];
                cb.Ticks = [-1 0 1] * rowLimits(row);
                cb.Label.String = rowUnits(row);
            else
                cb.Position = [0.911 rowBottom(row) 0.010 mapHeight];
                cb.Ticks = [-19 -18 -17 -16 -15 -14];
                cb.TickLabels = ["≤−19","−18","−17","−16","−15","−14"];
            end
            ax.Position = position;
        end
    end
end

exportgraphics(figureHandle, baseName + ".png", 'Resolution',300,'BackgroundColor','white');
end
