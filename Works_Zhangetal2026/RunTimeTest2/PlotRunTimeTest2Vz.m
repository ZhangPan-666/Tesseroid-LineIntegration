function PlotRunTimeTest2Vz(action, spacing, outFile)
GridSpacing = [10,5,2,1,0.5,0.25,0.1,0.05];
if nargin
    assert(nargin==3 && strcmp(action,'prepare') && isscalar(spacing) && ismember(spacing,GridSpacing), ...
        'Use PlotRunTimeTest2Vz or PlotRunTimeTest2Vz(''prepare'',spacing,outFile).');
    writeGravity(spacing,outFile);
    return
end

PanelLabel={'(a)','(b)','(c)','(d)','(e)','(f)','(g)','(h)'};

DataDirectory=fullfile(fileparts(mfilename('fullpath')),'Results_RT2');
RunTime = [];
run(fullfile(DataDirectory,'RunTimeRecord.m'));
assert(isequal(size(RunTime),[numel(GridSpacing),3]) && isequal(RunTime(:,1),GridSpacing(:)), ...
    'RunTimeRecord.m must define RunTime as [grid, time20, timeVz].');
assert(all(isfinite(RunTime(:,2))) && all(isfinite(RunTime(:,3))), ...
    'RunTimeRecord.m must contain finite measured TLI-MMSI wall-clock times.');

for GridIndex = 1:numel(GridSpacing)
    path = fullfile(DataDirectory,sprintf('ResultsVz_%gDegree.dat',GridSpacing(GridIndex)));
    [lon,lat,vz] = ReadVzResult(path);
    if GridIndex==1
        assert(numel(unique(lon))*numel(unique(lat))==numel(vz), ...
            'The observation coordinates do not form a regular grid.');
        Data.Longitude = lon;
        Data.Latitude = lat;
        PlotData = zeros(numel(vz),numel(GridSpacing));
    else
        assert(isequal(lon,Data.Longitude) && isequal(lat,Data.Latitude), ...
            'Different observation grid in %s.',path);
    end
    PlotData(:,GridIndex) = vz;
end

MinimumValue = min(PlotData,[],'all','omitnan');
MaximumValue = max(PlotData,[],'all','omitnan');
ColourSpan=MaximumValue-MinimumValue;
if ~(isfinite(ColourSpan) && ColourSpan>0)
    ColourSpan=max(abs(MinimumValue),1);
end
ColourRange=[MinimumValue-0.02*ColourSpan, ...
    MaximumValue+0.02*ColourSpan];

GeoContourDirectory=getenv('TLI_GEOCONTOUR_DIR');
addpath(GeoContourDirectory);

Coordinate.LonStart=min(Data.Longitude,[],'all');
Coordinate.LonEnd=max(Data.Longitude,[],'all');
Coordinate.LatStart=min(Data.Latitude,[],'all');
Coordinate.LatEnd=max(Data.Latitude,[],'all');
Coordinate.dLon=0.05;
Coordinate.dLat=0.05;

Position = [-100;-25;0;25;100];
RGB = [0 60 115;135 190 200;255 255 220;240 180 195;230 0 20];
Contour.ContourColorMap = interp1(Position,RGB,linspace(-100,100,256),'linear')/255;
Contour.ContourRange=ColourRange;

BoundaryDirectory=fullfile(GeoContourDirectory, ...
    'Coast and National Boundary');
Coast.CoastColor=[0,0,0];
Coast.CoastLineWidth=1.2;
Coast.CoastLineStyle='-';
Coast.CoastMain=shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L1.shp'));
Coast.LakesLine=shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L2.shp'));
Coast.CoastAntarctica=shaperead(fullfile(BoundaryDirectory, ...
    'GSHHS_l_L6.shp'));
Coast.NationalLine=shaperead(fullfile(BoundaryDirectory, ...
    'WDBII_border_f_L1.shp'));
TenDashData=load(fullfile(GeoContourDirectory, ...
    'Ten Dash Lines of China','TenDashLines.mat'),'TenDashLines');
Coast.TenDashLines=TenDashData.TenDashLines;

LonLatLine.LonLineInterval=5;
LonLatLine.LatLineInterval=5;
LonLatLine.LonLineColor=[0,0,0];
LonLatLine.LatLineColor=[0,0,0];
LonLatLine.LonLineWidth=0.8;
LonLatLine.LatLineWidth=0.8;
LonLatLine.LonLineStyle=':';
LonLatLine.LatLineStyle=':';
LonLatLine.TextShow=false;
LonLatLine.TextFont='Times New Roman';
LonLatLine.TextWeight='normal';
LonLatLine.TextFontSize=18;

F=figure('Color','white');
F.Units='pixels';
F.Position=[50,30,1650,1080];

RuntimeAxis=axes(F,'Position',[0.075,0.735,0.765,0.215]);
RuntimeAxis.FontName='Times New Roman';
RuntimeAxis.FontSize=18;
RuntimeAxis.LineWidth=1.0;
RuntimeAxis.XScale='log';
RuntimeAxis.XDir='reverse';
RuntimeAxis.XLim=[0.04,12];
RuntimeAxis.XTick=sort(GridSpacing);
RuntimeAxis.XTickLabel=compose('%g',sort(GridSpacing));
RuntimeAxis.XGrid='on';
RuntimeAxis.YGrid='on';
RuntimeAxis.GridAlpha=0.22;
RuntimeAxis.MinorGridAlpha=0.12;
hold(RuntimeAxis,'on');

yyaxis(RuntimeAxis,'left');
Runtime20Line=semilogx(RuntimeAxis,RunTime(:,1),RunTime(:,2),'-o', ...
    'Color',[0.10,0.36,0.68],'LineWidth',2.2,'MarkerSize',7, ...
    'MarkerFaceColor',[0.10,0.36,0.68]);
ylabel(RuntimeAxis,'Runtime for 20 quantities [s]', ...
    'FontName','Times New Roman','FontSize',20,'Color','black');
RuntimeAxis.YColor=[0.10,0.36,0.68];

yyaxis(RuntimeAxis,'right');
RuntimeVzLine=semilogx(RuntimeAxis,RunTime(:,1),RunTime(:,3),'-s', ...
    'Color',[0.78,0.20,0.16],'LineWidth',2.2,'MarkerSize',7, ...
    'MarkerFaceColor',[0.78,0.20,0.16]);
ylabel(RuntimeAxis,'Runtime for {\it V}_z [s]', ...
    'Interpreter','tex','FontName','Times New Roman', ...
    'FontSize',20,'Color','black');
RuntimeAxis.YColor=[0.78,0.20,0.16];

xlabel(RuntimeAxis,'Source-grid spacing [degree]', ...
    'FontName','Times New Roman','FontSize',20,'Color','black');
legend(RuntimeAxis,[Runtime20Line,RuntimeVzLine], ...
    {'20 quantities','{\it V}_z'},'Interpreter','tex', ...
    'FontName','Times New Roman','FontSize',17, ...
    'Location','northwest','Orientation','horizontal', ...
    'Box','off');

AxisWidth=0.185;
AxisHeight=0.285;
AxisLeft=[0.025,0.225,0.425,0.625];
AxisBottom=[0.390,0.055];
AxisHandles=gobjects(1,numel(GridSpacing));
AxisPositions=zeros(numel(GridSpacing),4);

for GridIndex=1:numel(GridSpacing)
    GridRow=ceil(GridIndex/4);
    GridColumn=mod(GridIndex-1,4)+1;
    AxisPositions(GridIndex,:)=[AxisLeft(GridColumn), ...
        AxisBottom(GridRow),AxisWidth,AxisHeight];
    AxisP=axes(F,'Position',AxisPositions(GridIndex,:));
    AxisP.PositionConstraint='innerposition';
    AxisHandles(GridIndex)=AxisP;

    Data.PlotData=PlotData(:,GridIndex);
    LonLatLine.TextShow=(GridIndex==1);
    SAGP_Contour(AxisP,Data,Coordinate,Contour,Coast,LonLatLine);

    AxisP.XColor='none';
    AxisP.YColor='none';
    AxisP.FontName='Times New Roman';
    AxisP.FontSize=18;
    pbaspect(AxisP,[1,1,1]);

    text(AxisP,0.16,0.92,PanelLabel{GridIndex}, ...
        'Units','normalized','Interpreter','tex', ...
        'FontName','Times New Roman','FontSize',19, ...
        'FontWeight','normal','HorizontalAlignment','left', ...
        'VerticalAlignment','top','Color','black', ...
        'BackgroundColor','white','Margin',2);

end

ColourBar=colorbar(AxisHandles(end));
ColourBar.Position=[0.850,0.055,0.014,0.620];
for GridIndex=1:numel(AxisHandles)
    AxisHandles(GridIndex).Position=AxisPositions(GridIndex,:);
end
ColourBar.FontName='Times New Roman';
ColourBar.FontSize=18;
ColourBar.Label.String='Scaled {\it V}_z [km\cdot s^{-2}]';
ColourBar.Label.Interpreter='tex';
ColourBar.Label.FontName='Times New Roman';
ColourBar.Label.FontSize=22;

drawnow;
exportgraphics(F,fullfile(DataDirectory,'RunTimeTest2_Vz.png'), ...
    'Resolution',200,'BackgroundColor','white');
plotRefinement(DataDirectory,GridSpacing);

end

function [Longitude,Latitude,Vz]=ReadVzResult(FileName)
fid=fopen(FileName,'r','ieee-le');
assert(fid~=-1,'Failed to open result file: %s',FileName);
Cleaner=onCleanup(@() fclose(fid));

NumCoordinates=fread(fid,1,'int32');
assert(~isempty(NumCoordinates) && NumCoordinates>0, ...
    'Invalid coordinate count in %s.',FileName);

Longitude=fread(fid,NumCoordinates,'double');
Latitude=fread(fid,NumCoordinates,'double');
assert(numel(Longitude)==NumCoordinates && ...
    numel(Latitude)==NumCoordinates, ...
    'Coordinate arrays are incomplete in %s.',FileName);

% Vz follows Longitude, Latitude, Radius, V, Vx and Vy.
VzOffset=4+6*NumCoordinates*8;
Status=fseek(fid,VzOffset,'bof');
assert(Status==0,'Failed to seek to Vz in %s.',FileName);
Vz=fread(fid,NumCoordinates,'double');
assert(numel(Vz)==NumCoordinates && all(isfinite(Vz)), ...
    'Incomplete or invalid Vz values in %s.',FileName);
end

function writeGravity(spacing,outFile)
folder = fullfile(getenv('TLI_REFERENCE_ROOT'),'Works_Zhangetal2026','RunTimeTest2');
model = load(fullfile(folder,sprintf('ETOPO_%gDegree.dat',spacing)));
dims = round([360 180]/spacing);
assert(isequal(size(model),[prod(dims) 3]),'Unexpected ETOPO grid size.');
a = 6378137;
b = a-(1/298.257223563)*a;
e2 = (sqrt(a^2-b^2)/a)^2;
sinLat = sind(model(:,2));
cosLat = cosd(model(:,2));
N = a./sqrt(1-e2.*sinLat.^2);
fid = fopen(outFile,'w','ieee-le');
assert(fid>=0,'Cannot open %s.',outFile);
cleanup = onCleanup(@() fclose(fid));
west = -180+spacing/2;
south = -90+spacing/2;
fwrite(fid,[1e-16 1e-16 west -west south -south spacing spacing],'double');
fwrite(fid,dims,'int32');
for height = {model(:,3)*1000,-20000}
    xy = (N+height{1}).*cosLat;
    z = (N*(1-e2)+height{1}).*sinLat;
    [~,~,radius] = cart2sph(xy.*cosd(model(:,1)),xy.*sind(model(:,1)),z);
    fwrite(fid,radius/1000,'double');
end
fwrite(fid,ones(prod(dims),1),'double');
[lon,lat] = meshgrid(130:0.05:150,10:0.05:40);
fwrite(fid,numel(lon),'int32');
fwrite(fid,[lon(:),lat(:),6386.2*ones(numel(lon),1)],'double');
end

function plotRefinement(data,grid)
reference=readField(fullfile(data,sprintf('Results20G_%gDegree.dat',grid(end))));
referenceNorm=vecnorm(reference,2,1);
assert(all(referenceNorm>0))
relative=zeros(20,numel(grid)-1);
for j=1:numel(grid)-1
    field=readField(fullfile(data,sprintf('Results20G_%gDegree.dat',grid(j))));
    relative(:,j)=100*(vecnorm(field-reference,2,1)./referenceNorm).';
end
labels={'V','V_x','V_y','V_z','V_{xx}','V_{xy}','V_{yy}','V_{zx}','V_{zy}','V_{zz}',...
    'V_{xxx}','V_{xxy}','V_{xxz}','V_{xyz}','V_{yyx}','V_{yyy}',...
    'V_{yyz}','V_{zzx}','V_{zzy}','V_{zzz}'};
fig=figure('Color','white','Position',[50 50 850 690],'Visible','off');
ax=axes(fig);
imagesc(ax,relative);
set(ax,'ColorScale','log','TickDir','out','FontName','Times New Roman','FontSize',13,...
    'XTick',1:numel(grid)-1,'XTickLabel',compose('%g',grid(1:end-1)),...
    'YTick',1:20,'YTickLabel',labels,'TickLabelInterpreter','tex','Box','on');
clim(ax,[0.03,200])
colormap(ax,parula(256));
for y=[1.5 4.5 10.5]
    yline(ax,y,'w','LineWidth',1.25);
end
cb=colorbar(ax);
cb.Ticks=[0.03 0.1 0.3 1 3 10 30 100];
cb.TickLabels=compose('%g',cb.Ticks);
cb.Label.String='Relative L_2 difference (%)';
xlabel(ax,'Source-grid spacing (degrees)')
title(ax,sprintf('Difference from the %g° result',grid(end)),'FontWeight','normal')
exportgraphics(fig,fullfile(data,'RunTimeTest2_Refinement.png'),...
    'Resolution',230,'BackgroundColor','white');
close(fig);
end

function field=readField(file)
    fid=fopen(file,'r','ieee-le');
    assert(fid>=0,'Cannot open %s',file)
    cleanup=onCleanup(@()fclose(fid));
    n=fread(fid,1,'int32');
    assert(n==241001);
    assert(fseek(fid,4+3*n*8,'bof')==0);
    field=fread(fid,[n,20],'double');
    assert(isequal(size(field),[n,20]) && all(isfinite(field),'all'))
end
