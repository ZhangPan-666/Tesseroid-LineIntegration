function PlotRunTimeTest3Magnetic(action, outFile)
if nargin
    assert(nargin==2 && strcmp(action,'prepare'), ...
        'Use PlotRunTimeTest3Magnetic or PlotRunTimeTest3Magnetic(''prepare'',outFile).');
    writeMagnetic(outFile);
    return
end

DataDirectory = fileparts(mfilename('fullpath'));
ClusterDirectory = fullfile(DataDirectory,'Results_RT3');
if isfile(fullfile(ClusterDirectory,'RunTimeRecord.m'))
    DataDirectory = ClusterDirectory;
end
PanelLabels = {'(a)','(b)','(c)','(d)','(e)', ...
    '(f)','(g)','(h)','(i)','(j)'};
UnitLabels = {'mT\cdot m','nT','nT','nT', ...
    'pT/m','pT/m','pT/m','pT/m','pT/m','pT/m'};
% Radii in km, volume magnetization in A/m, outward third axis.
ConversionFactors = [-0.1, repmat(100, 1, 9)];

[Data.Longitude,Data.Latitude,PlotData] = readMSIMResults(fullfile(DataDirectory,'ResultM.dat'));
LongitudeAxis = unique(Data.Longitude,'stable');
LatitudeAxis = unique(Data.Latitude,'stable');
assert(numel(LongitudeAxis)*numel(LatitudeAxis)==size(PlotData,1), ...
    'The observation coordinates do not form a regular grid.');
PlotData = PlotData.*ConversionFactors;

GeoContourDirectory = getenv('TLI_GEOCONTOUR_DIR');
addpath(GeoContourDirectory);

Coordinate.LonStart = min(LongitudeAxis);
Coordinate.LonEnd = max(LongitudeAxis);
Coordinate.LatStart = min(LatitudeAxis);
Coordinate.LatEnd = max(LatitudeAxis);
Coordinate.dLon = median(diff(LongitudeAxis));
Coordinate.dLat = median(diff(LatitudeAxis));

Position = [-100;-25;0;25;100];
RGB = [0 60 115;135 190 200;255 255 220;240 180 195;230 0 20];
Contour.ContourColorMap = interp1(Position,RGB,linspace(-100,100,256),'linear')/255;

BoundaryDirectory = fullfile(GeoContourDirectory, ...
    'Coast and National Boundary');
Coast.CoastColor = [0,0,0];
Coast.CoastLineWidth = 1.1;
Coast.CoastLineStyle = '-';
Coast.CoastMain = shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L1.shp'));
Coast.LakesLine = shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L2.shp'));
Coast.CoastAntarctica = shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L6.shp'));
Coast.NationalLine = shaperead(fullfile(BoundaryDirectory, ...
    'WDBII_border_f_L1.shp'));
tenDashData = load(fullfile(GeoContourDirectory, ...
    'Ten Dash Lines of China','TenDashLines.mat'), 'TenDashLines');
Coast.TenDashLines = tenDashData.TenDashLines;

LonLatLine.LonLineInterval = 5;
LonLatLine.LatLineInterval = 5;
LonLatLine.LonLineColor = [0,0,0];
LonLatLine.LatLineColor = [0,0,0];
LonLatLine.LonLineWidth = 0.7;
LonLatLine.LatLineWidth = 0.7;
LonLatLine.LonLineStyle = ':';
LonLatLine.LatLineStyle = ':';
LonLatLine.TextShow = false;
LonLatLine.TextFont = 'Times New Roman';
LonLatLine.TextWeight = 'normal';
LonLatLine.TextFontSize = 22;

F = figure('Color', 'white', 'Visible', 'off');
F.Units = 'pixels';
F.Position = [50,50,2300,1050];

axisWidth = 0.145;
axisHeight = 0.39;
axisLeft = [0.022,0.214,0.406,0.598,0.790];
axisBottom = [0.515,0.170];
plotBoxHeight = axisWidth * F.Position(3) / F.Position(4);
colourBarHeight = 0.84 * plotBoxHeight;
ColourBars = gobjects(1, size(PlotData,2));

for componentIndex = 1:size(PlotData,2)
    row = ceil(componentIndex/5);
    column = mod(componentIndex-1, 5) + 1;
    axisPosition = [axisLeft(column),axisBottom(row),axisWidth,axisHeight];
    AxisP = axes(F, 'Position', axisPosition);
    AxisP.PositionConstraint = 'innerposition';

    Data.PlotData = PlotData(:,componentIndex);
    if componentIndex==1
        Contour.ContourRange = [-1,8];
    else
        Contour.ContourRange = componentColourRange(Data.PlotData);
    end
    LonLatLine.TextShow = componentIndex == 1;
    SAGP_Contour(AxisP, Data, Coordinate, Contour, Coast, LonLatLine);

    AxisP.XColor = 'none';
    AxisP.YColor = 'none';
    AxisP.FontName = 'Times New Roman';
    AxisP.FontSize = 22;
    pbaspect(AxisP, [1,1,1]);

    text(AxisP, 0.16, 0.92, PanelLabels{componentIndex}, ...
        'Units', 'normalized', 'Interpreter', 'tex', ...
        'FontName', 'Times New Roman', 'FontSize', 24, ...
        'FontWeight', 'normal', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top', 'Color', 'black', ...
        'BackgroundColor', 'white', 'Margin', 2);

    ColourBar = colorbar(AxisP);
    plotBoxBottom = axisBottom(row) + (axisHeight-plotBoxHeight)/2;
    colourBarBottom = plotBoxBottom + (plotBoxHeight-colourBarHeight)/2;
    ColourBar.Position = [axisLeft(column)+0.151, ...
        colourBarBottom,0.008,colourBarHeight];
    AxisP.Position = axisPosition;
    ColourBar.FontName = 'Times New Roman';
    ColourBar.FontSize = 15;
    ColourBar.Label.String = UnitLabels{componentIndex};
    ColourBar.Label.Interpreter = 'tex';
    ColourBar.Label.FontName = 'Times New Roman';
    ColourBar.Label.FontSize = 19;
    if componentIndex == 1
        ColourBar.Ticks = [-1,0,2,4,6,8];
    end
    ColourBars(componentIndex) = ColourBar;
end

% Later axes must not obscure colour-bar ticks or labels from earlier panels.
uistack(ColourBars, 'top');

drawnow;
exportgraphics(F,fullfile(DataDirectory,'fig9.png'), ...
    'Resolution', 600, 'BackgroundColor', 'white');
close(F);

end

function [lon,lat,values] = readMSIMResults(filename)
fid = fopen(filename,'r','ieee-le');
assert(fid~=-1,'Failed to open result file: %s',filename);
cleanup = onCleanup(@() fclose(fid));
n = fread(fid,1,'int32');
assert(~isempty(n) && n>0,'Invalid coordinate count in %s.',filename);
lon = fread(fid,n,'double');
lat = fread(fid,n,'double');
fseek(fid,8*n,'cof');
[values,count] = fread(fid,[n 10],'double');
assert(count==10*n && isempty(fread(fid,1,'uint8')) && ...
    all(isfinite(values),'all'),'Invalid magnetic output in %s.',filename);
end

function colourRange = componentColourRange(values)
minimumValue = min(values);
maximumValue = max(values);

if minimumValue < 0 && maximumValue > 0
    limit = max(abs([minimumValue, maximumValue]));
    colourRange = [-limit, limit];
else
    span = maximumValue - minimumValue;
    if span == 0
        span = max(abs(minimumValue), 1);
    end
    colourRange = [minimumValue-0.02*span, maximumValue+0.02*span];
end
end

function writeMagnetic(outFile)
model = readmatrix(fullfile(getenv('TLI_REFERENCE_ROOT'),'Applications','Magnetic','7-VIMModel.dat'));
assert(isequal(size(model),[1440*720 9]),'Unexpected VIM grid size.');
fid = fopen(outFile,'w','ieee-le');
assert(fid>=0,'Cannot open %s.',outFile);
cleanup = onCleanup(@() fclose(fid));
fwrite(fid,[1e-16 1e-16 -179.875 179.875 -89.875 89.875 0.25 0.25],'double');
fwrite(fid,[1440 720],'int32');
fwrite(fid,model(:,[6 5 7 8 9]),'double');
[lon,lat] = meshgrid(130:0.05:150,10:0.05:40);
fwrite(fid,numel(lon),'int32');
fwrite(fid,[lon(:),lat(:),6386.2*ones(numel(lon),1)],'double');
end
