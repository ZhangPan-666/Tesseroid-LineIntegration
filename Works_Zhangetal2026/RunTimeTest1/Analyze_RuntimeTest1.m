function Analyze_RuntimeTest1(mode)
if nargin == 0, mode = 'all'; end
mode = validatestring(mode, {'all','audit','plot'});

here = fileparts(mfilename('fullpath'));
inputName = 'RuntimeTest_LaplacePoisson_HeightPlus1km.csv';
inputFile = fullfile(here,inputName);
resultsDir = fullfile(here, 'results');
figureDir = fullfile(here, 'Figures');
clusterFile = fullfile(here,'Results_RT1',inputName);
if isfile(clusterFile)
    inputFile = clusterFile;
    resultsDir = fileparts(clusterFile);
    figureDir = fullfile(resultsDir, 'Figures');
end

componentNames = ["V","Vx","Vy","Vz", ...
    "Vxx","Vxy","Vyy","Vzx","Vzy","Vzz", ...
    "Vxxx","Vxxy","Vxxz","Vxyz","Vyyx", ...
    "Vyyy","Vyyz","Vzzx","Vzzy","Vzzz"];
runtimeNames = componentNames + "_mean_s";

data = readtable(inputFile, 'VariableNamingRule', 'preserve');
required = ["longitude_deg","latitude_deg","observation_height_m","inside_angular_bounds", ...
    "distance_to_nearest_angular_boundary_deg", ...
    runtimeNames,"all_components_mean_s"];
missing = setdiff(required, string(data.Properties.VariableNames));
assert(isempty(missing), 'Missing CSV variables: %s', strjoin(missing, ', '));

runtime = data{:, cellstr(runtimeNames)};
storedTotal = data.all_components_mean_s;
inside = logical(data.inside_angular_bounds);

assert(all(isfinite(runtime), 'all') && all(runtime > 0, 'all'), ...
    'All component times must be positive and finite.');
assert(all(isfinite(storedTotal)) && all(storedTotal > 0), ...
    'All stored cumulative times must be positive and finite.');
assert(any(inside) && any(~inside), ...
    'Both inside- and outside-projection samples are required.');

[lon,~,lonIndex] = unique(data.longitude_deg);
[lat,~,latIndex] = unique(data.latitude_deg);
assert(numel(lon)*numel(lat) == height(data), ...
    'The CSV does not contain a complete rectangular grid.');

if ~strcmp(mode, 'plot')
    if ~isfolder(resultsDir), mkdir(resultsDir); end
    logFile = fullfile(resultsDir, 'runtime_audit.log');
    if isfile(logFile), delete(logFile); end
    diary(logFile);
    logEnd = onCleanup(@() diary('off'));
    audit(data, runtime, storedTotal, inside, componentNames, resultsDir, inputFile, lon, lat);
    clear logEnd
end
if strcmp(mode, 'audit'), return; end

times = 1000*runtime;
total = 1000*storedTotal;
assert(all(data.observation_height_m==1000),'Expected 1 km altitude observations.');
assert(max(abs(sum(times,2)-total))<1e-8, 'Invalid component total.');
assert(isequal(inside,data.longitude_deg>110 & data.longitude_deg<130 & ...
    data.latitude_deg>30 & data.latitude_deg<50), 'Observation flags do not match the tesseroid footprint.');
gridIndex = sub2ind([numel(lat) numel(lon)],latIndex,lonIndex);
assert(numel(unique(gridIndex))==size(data,1),'Duplicate grid locations.');

names = cellstr(regexprep(componentNames,'^V(.{2,})$','V_{$1}'));
names(2:4) = {'V_x','V_y','V_z'};
order = [0 ones(1,3) 2*ones(1,6) 3*ones(1,10)];
ink = [36 55 70]/255;
colours = [43 93 128;50 140 135;180 135 76;182 93 80]/255;
palette = [1 25 89;18 71 97;44 102 93;98 121 65;165 139 44; ...
    230 152 88;253 177 171;250 204 250]/255;
q = quantile(times,[.10 .50 .90],1);
minimum = min(times,[],1);
maximum = max(times,[],1);
orderEdges = zeros(9,4);
for degree = 0:3
    values = times(:,order==degree);
    orderEdges(:,degree+1) = quantile(values(:),linspace(.02,.98,9)).';
end
assert(all(diff(orderEdges)>0,'all'),'Non-distinct colour thresholds.');

projection = defaultm('lambertstd');
projection.origin = [40 120 0];
projection.mapparallels = [30 50];
projection.geoid = [6371.2 0];
projection = defaultm(projection);
[edgeX,edgeY] = projected_rectangle(projection,lon([1 end]),lat([1 end]));
[sourceX,sourceY] = projected_rectangle(projection,[110 130],[30 50]);
bounds = [min(edgeX) max(edgeX) min(edgeY) max(edgeY)];
[x,y] = meshgrid(linspace(bounds(1),bounds(2),481),linspace(bounds(3),bounds(4),601));
[sampleLat,sampleLon] = projinv(projection,x,y);
mask = sampleLon>=lon(1) & sampleLon<=lon(end) & sampleLat>=lat(1) & sampleLat<=lat(end);
indexGrid = zeros(numel(lat),numel(lon));
indexGrid(gridIndex) = (1:size(data,1)).';
sampleIndex = interp2(lon,lat,indexGrid,sampleLon,sampleLat,'nearest',1);
sampleIndex(~mask) = 1;

map = struct('projection',projection,'bounds',bounds,'lon',lon,'lat',lat, ...
    'edgeX',edgeX,'edgeY',edgeY,'sourceX',sourceX,'sourceY',sourceY, ...
    'mask',mask,'sampleIndex',sampleIndex,'palette',palette,'ink',ink);

if ~isfolder(figureDir), mkdir(figureDir); end
main = figure('Visible','off','Color','white','Units','inches','Position',[1 1 9.1 6.8]);
annotation(main,'textbox',[.065 .953 .90 .037],'String','Single-tesseroid evaluation', ...
    'Interpreter','latex','FontSize',14,'Color',ink,'EdgeColor','none','Margin',0);
countLabel = regexprep(sprintf('%d',size(data,1)),'(\d)(?=(\d{3})+$)','$1{,}');
annotation(main,'textbox',[.065 .922 .90 .028], ...
    'String',sprintf('$%s$ locations $\\;\\cdot\\;$ 1 km altitude $\\;\\cdot\\;$ 20 gravity components',countLabel), ...
    'Interpreter','latex','FontSize',9.5,'Color',ink,'EdgeColor','none','Margin',0);

selected = [1 4 10 20];
for k = 1:4
    row = ceil(k/2);
    col = mod(k-1,2);
    j = selected(k);
    position = [.070+.260*col .570-.380*(row-1) .180 .300];
    ax = axes(main,'Position',position);
    edges = orderEdges(:,order(j)+1);
    draw_map(ax,times(:,j),map,edges,col==0,row==2,1.65);
    title(ax,sprintf('$\\mathbf{%c}\\quad %s$','a'+k-1,names{j}), ...
        'Interpreter','latex','FontSize',13,'HorizontalAlignment','left', ...
        'Units','normalized','Position',[0 1.09 0],'Color',ink);
    text(ax,1,1.035,sprintf('median %.2f ms',q(2,j)), ...
        'Units','normalized','Interpreter','latex','FontSize',8.6, ...
        'HorizontalAlignment','right','Color',ink);
    time_bar(main,[position(1)+.191 position(2)+.025 .012 .235],edges,palette,ink,true,'ms');
end
annotation(main,'textbox',[.070 .077 .48 .060], ...
    'String',{'8 discrete quantile classes (2--98\%)','Separate time scale for each derivative order'}, ...
    'Interpreter','latex','FontSize',8.7,'Color',ink,'EdgeColor','none','Margin',0);

positions = [.650 .775 .135 .105;.850 .775 .135 .105; ...
    .650 .465 .135 .220;.850 .465 .135 .220];
for degree = 0:3
    indices = find(order==degree);
    colour = colours(degree+1,:);
    ax = axes(main,'Position',positions(degree+1,:));
    hold(ax,'on');
    for row = 1:numel(indices)
        j = indices(row);
        ends = [minimum(j) maximum(j)];
        plot(ax,ends,[row row],'-','Color',.55*colour+.45,'LineWidth',1.3);
        plot(ax,ends,[row row],'|','Color',colour,'MarkerSize',5,'LineWidth',.85);
        plot(ax,q([1 3],j),[row row],'-','Color',colour,'LineWidth',3.2);
        plot(ax,q(2,j),row,'o','MarkerFaceColor',colour, ...
            'MarkerEdgeColor','white','LineWidth',.6,'MarkerSize',4.8);
    end
    limits = log10([min(minimum(indices)) max(maximum(indices))]);
    ticks = 10.^(ceil(limits(1)):floor(limits(2)));
    set(ax,'XScale','log','XLim',10.^(limits+.05*diff(limits)*[-1 1]), ...
        'XTick',ticks,'XTickLabel',compose('%g',ticks), ...
        'YLim',[.3 numel(indices)+.7],'YDir','reverse','YTick',1:numel(indices), ...
        'YTickLabel',strcat('$',names(indices),'$'));
    style_axes(ax,ink,9.5);
    ax.YGrid = 'off'; ax.YMinorGrid = 'off'; ax.YMinorTick = 'off';
    title(ax,sprintf('$\\mathbf{%c}\\quad\\mathrm{Order\\ %d}$','e'+degree,degree), ...
        'Interpreter','latex','FontSize',11.5,'HorizontalAlignment','left', ...
        'Units','normalized','Position',[-.18 1+.023/positions(degree+1,4) 0]);
    if degree>=2, xlabel(ax,'Time (ms)','Interpreter','latex','FontSize',9.4); end
end
annotation(main,'textbox',[.615 .355 .37 .047], ...
    'String',{'Thin lines show min--max and thick lines show 10--90\%', 'Dots mark medians'}, ...
    'Interpreter','latex','FontSize',8.3,'Color',ink,'EdgeColor','none','Margin',0);

ax = axes(main,'Position',[.650 .145 .335 .155]);
hold(ax,'on');
probabilities = linspace(0,1,2001);
plot(ax,quantile(total(inside),probabilities),100*probabilities,'Color',colours(2,:),'LineWidth',1.6);
plot(ax,quantile(total(~inside),probabilities),100*probabilities,'Color',colours(1,:),'LineWidth',1.6);
limits = log10([min(total) max(total)]);
ticks = sort(reshape([1;3]*10.^(floor(limits(1)):ceil(limits(2))),1,[]));
ticks = ticks(ticks>=min(total) & ticks<=max(total));
set(ax,'XScale','log','XLim',10.^(limits+.04*diff(limits)*[-1 1]), ...
    'YLim',[0 100],'XTick',ticks,'XTickLabel',compose('%g',ticks),'YTick',[0 50 100]);
style_axes(ax,ink,9.3);
title(ax,'$\mathbf{i}\quad\mathrm{Total\ of\ 20\ separate\ calls}$','Interpreter','latex', ...
    'FontSize',11.5,'HorizontalAlignment','left','Units','normalized','Position',[-.09 1.18 0]);
xlabel(ax,'Time per location (ms)','Interpreter','latex','FontSize',10);
ylabel(ax,'Cumulative fraction (\%)','Interpreter','latex','FontSize',9.6);
key = legend(ax,{'Inside source footprint','Outside source footprint'}, ...
    'Interpreter','latex','FontSize',8.8,'Box','off');
key.ItemTokenSize = [14 8]; key.Units = 'normalized'; key.Position = [.695 .030 .265 .065];
exportgraphics(main,fullfile(figureDir,'Figure6_RunTimeTest1.png'), ...
    'Resolution',600,'BackgroundColor','white','Units','inches','Padding',.10);
close(main);

atlas = figure('Visible','off','Color','white','Units','inches','Position',[1 1 7.4 10.6]);
for k = 1:20
    row = ceil(k/4);
    col = mod(k-1,4);
    ax = axes(atlas,'Position',[.100+.222*col .825-.181*(row-1) .176 .137]);
    draw_map(ax,times(:,k),map,orderEdges(:,order(k)+1),col==0,row==5,1.15);
    title(ax,sprintf('$\\mathbf{%c}\\quad %s$','a'+k-1,names{k}), ...
        'Interpreter','latex','FontSize',10.8,'HorizontalAlignment','left', ...
        'Units','normalized','Position',[0 1.10 0],'Color',ink);
    offset = -.055;
    if row==5, offset = -.23; end
    text(ax,.5,offset,sprintf('%.2f--%.2f ms',minimum(k),maximum(k)), ...
        'Units','normalized','Interpreter','latex','FontSize',7.5, ...
        'HorizontalAlignment','center','Color',ink);
end
for degree = 0:3
    time_bar(atlas,[.10+.222*degree .034 .176 .009],orderEdges(:,degree+1), ...
        palette,ink,false,sprintf('Order %d (ms)',degree));
end
exportgraphics(atlas,fullfile(figureDir,'FigureS_RunTimeTest1_All20.png'), ...
    'Resolution',600,'BackgroundColor','white','Units','inches','Padding',.10);
close(atlas);
end

function audit(data, runtime, storedTotal, inside, componentNames, resultsDir, inputFile, lon, lat)
computedTotal = sum(runtime, 2);
outside = ~inside;
fprintf('============================================================\n');
fprintf('Test No. 12: single-tesseroid runtime statistical audit\n');
fprintf('============================================================\n');
fprintf('Input: %s\n', inputFile);

fprintf('Grid: %d longitude x %d latitude = %d points\n', ...
    numel(lon), numel(lat), height(data));
fprintf('Inside projection: %d points; outside projection: %d points\n', ...
    nnz(inside), nnz(outside));
fprintf('Warm-up/timed repetitions: 2/10 (from benchmark source)\n');
fprintf('Maximum |stored total - component sum|: %.15e s\n\n', ...
    max(abs(storedTotal-computedTotal)));

statNames = {'Count','Minimum','Maximum','Mean','P50','P90','P99'};
componentTable = table('Size',[numel(componentNames), 8], ...
    'VariableTypes', [{'string'}, repmat({'double'},1,7)], ...
    'VariableNames', [{'Component'}, statNames]);

fprintf('Component statistics over all 160,801 points\n');
fprintf('------------------------------------------------------------\n');
fprintf('%-6s %8s %12s %12s %12s %12s %12s %12s\n', ...
    'Name','N','Minimum','Maximum','Mean','P50','P90','P99');
for k = 1:numel(componentNames)
    s = stats(runtime(:,k));
    componentTable(k,:) = [{componentNames(k)}, num2cell(s)];
    fprintf('%-6s %8d %12.5e %12.5e %12.5e %12.5e %12.5e %12.5e\n', ...
        componentNames(k), s);
end

rankNames = ["potential","first-order sum","second-order sum", ...
    "third-order sum","all 20 components"];
rankValues = {runtime(:,1), sum(runtime(:,2:4),2), ...
    sum(runtime(:,5:10),2), sum(runtime(:,11:20),2), computedTotal};
regionNames = ["all points","inside projection","outside projection"];
regionMasks = {true(height(data),1), inside, outside};

rankTable = table('Size',[numel(rankNames)*numel(regionNames), 10], ...
    'VariableTypes', [{'string','string'}, repmat({'double'},1,8)], ...
    'VariableNames', {'Quantity','Region','Count','Minimum','Maximum','Mean', ...
    'P50','P90','P99','InsideOutsideMeanRatio'});

fprintf('\nDerivative-rank and cumulative statistics\n');
fprintf('------------------------------------------------------------\n');
row = 0;
for k = 1:numel(rankNames)
    insideMean = mean(rankValues{k}(inside));
    outsideMean = mean(rankValues{k}(outside));
    ratio = insideMean/outsideMean;
    for r = 1:numel(regionNames)
        row = row + 1;
        s = stats(rankValues{k}(regionMasks{r}));
        rankTable(row,:) = [{rankNames(k), regionNames(r)}, num2cell([s ratio])];
        fprintf('Test No. 12, %s, %s: N=%d, min=%.15e s, max=%.15e s, ', ...
            rankNames(k), regionNames(r), s(1), s(2), s(3));
        fprintf('mean=%.15e s, P50=%.15e s, P90=%.15e s, P99=%.15e s.\n', ...
            s(4), s(5), s(6), s(7));
    end
    fprintf('Test No. 12, %s: inside/outside mean ratio = %.8f.\n', ...
        rankNames(k), ratio);
end

storedStats = stats(storedTotal);
computedStats = stats(computedTotal);
[storedMax, storedMaxIndex] = max(storedTotal);
[componentMax, linearIndex] = max(runtime, [], 'all', 'linear');
[pointIndex, componentIndex] = ind2sub(size(runtime), linearIndex);

fprintf('\nAudit findings used by Section 4.1\n');
fprintf('------------------------------------------------------------\n');
fprintf('Stored cumulative time: min %.15e, max %.15e, mean %.15e, ', ...
    storedStats(2), storedStats(3), storedStats(4));
fprintf('P50 %.15e, P90 %.15e, P99 %.15e s.\n', ...
    storedStats(5), storedStats(6), storedStats(7));
fprintf('Recomputed cumulative time: min %.15e, max %.15e, mean %.15e, ', ...
    computedStats(2), computedStats(3), computedStats(4));
fprintf('P50 %.15e, P90 %.15e, P99 %.15e s.\n', ...
    computedStats(5), computedStats(6), computedStats(7));
fprintf('Largest stored cumulative time occurs at row %d: %.15e s.\n', ...
    storedMaxIndex, storedMax);
fprintf(['Maximum row geometry: longitude %.2f deg, latitude %.2f deg, ', ...
    'inside=%d, boundary distance %.3f deg.\n'], ...
    data.longitude_deg(storedMaxIndex), data.latitude_deg(storedMaxIndex), ...
    data.inside_angular_bounds(storedMaxIndex), ...
    data.distance_to_nearest_angular_boundary_deg(storedMaxIndex));
fprintf('Largest individual component time: %s at row %d = %.15e s.\n', ...
    componentNames(componentIndex), pointIndex, componentMax);
rankMeans = [mean(rankValues{1}), mean(rankValues{2}), ...
    mean(rankValues{3}), mean(rankValues{4})];
rankFractions = 100*rankMeans/mean(computedTotal);
fprintf(['Mean cumulative-time shares: potential %.3f%%, first order %.3f%%, ', ...
    'second order %.3f%%, third order %.3f%%.\n'], rankFractions);
fprintf('All component samples finite: yes.\n');

writetable(componentTable, fullfile(resultsDir, ...
    'runtime_component_statistics.csv'));
writetable(rankTable, fullfile(resultsDir, ...
    'runtime_rank_region_statistics.csv'));
writeLatex(fullfile(resultsDir, 'runtime_statistics_tables.tex'), ...
    componentTable, rankTable);

fprintf('\nGenerated outputs:\n');
fprintf('  %s\n', fullfile(resultsDir,'runtime_component_statistics.csv'));
fprintf('  %s\n', fullfile(resultsDir,'runtime_rank_region_statistics.csv'));
fprintf('  %s\n', fullfile(resultsDir,'runtime_statistics_tables.tex'));
fprintf('============================================================\n');
fprintf('Runtime audit completed successfully.\n');
fprintf('============================================================\n');
end

function s = stats(x)
    x = x(:);
    s = [numel(x), min(x), max(x), mean(x), ...
        prctile(x,[50 90 99])];
end

function writeLatex(fileName, componentTable, rankTable)
    fid = fopen(fileName, 'w');
    assert(fid ~= -1, 'Cannot write %s', fileName);
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid,'%% Auto-generated by RunTimeTest1/Analyze_RuntimeTest1.m.\n');
    fprintf(fid,'\\subsection{Statistical audit of Test No.~12}\n');
    fprintf(fid,['The tables are regenerated from all 160,801 archived timing records. ', ...
        'P50, P90, and P99 are empirical percentiles; no timing sample is removed.\\par\n']);

    fprintf(fid,'\\begin{landscape}\n\\begin{table}[p]\\centering\\scriptsize\n');
    fprintf(fid,'\\setlength{\\tabcolsep}{4pt}\n');
    fprintf(fid,['\\caption{Per-component single-core timing statistics for Test No.~12. ', ...
        'Each point is the mean of ten timed evaluations after two warm-up evaluations.}', ...
        '\\label{tab:s-runtime-components}\n']);
    fprintf(fid,'\\resizebox{\\linewidth}{!}{%%\n');
    fprintf(fid,'\\begin{tabular}{lrrrrrrr}\\toprule\n');
    fprintf(fid,'Component & $N$ & Minimum & Maximum & Mean & P50 & P90 & P99 \\\\ \\midrule\n');
    for k=1:height(componentTable)
        fprintf(fid,'%s & %d & %s & %s & %s & %s & %s & %s \\\\\n', ...
            texComponent(componentTable.Component(k)), componentTable.Count(k), ...
            texSci(componentTable.Minimum(k)), texSci(componentTable.Maximum(k)), ...
            texSci(componentTable.Mean(k)), texSci(componentTable.P50(k)), ...
            texSci(componentTable.P90(k)), texSci(componentTable.P99(k)));
    end
    fprintf(fid,'\\bottomrule\\end{tabular}}\n\\end{table}\n\\end{landscape}\n');

    allRows = rankTable(rankTable.Region=="all points",:);
    fprintf(fid,'\\begin{landscape}\n\\begin{table}[p]\\centering\\small\n');
    fprintf(fid,'\\setlength{\\tabcolsep}{4pt}\n');
    fprintf(fid,['\\caption{Derivative-rank and cumulative timing statistics for Test No.~12. ', ...
        'The final column compares mean costs inside and outside the tesseroid projection.}', ...
        '\\label{tab:s-runtime-ranks}\n']);
    fprintf(fid,'\\resizebox{\\linewidth}{!}{%%\n');
    fprintf(fid,'\\begin{tabular}{lrrrrrrrr}\\toprule\n');
    fprintf(fid,['Quantity & $N$ & Minimum & Maximum & Mean & P50 & P90 & P99 ', ...
        '& Inside/outside mean \\\\ \\midrule\n']);
    for k=1:height(allRows)
        fprintf(fid,'%s & %d & %s & %s & %s & %s & %s & %s & %.2f \\\\\n', ...
            allRows.Quantity(k), allRows.Count(k), texSci(allRows.Minimum(k)), ...
            texSci(allRows.Maximum(k)), texSci(allRows.Mean(k)), ...
            texSci(allRows.P50(k)), texSci(allRows.P90(k)), ...
            texSci(allRows.P99(k)), allRows.InsideOutsideMeanRatio(k));
    end
    fprintf(fid,'\\bottomrule\\end{tabular}}\n\\end{table}\n\\end{landscape}\n');
    fprintf(fid,'\\FloatBarrier\n');
end

function out = texSci(x)
    if x==0, out='$0$'; return; end
    exponent = floor(log10(abs(x)));
    mantissa = x/10^exponent;
    out = sprintf('$%.2f\\times10^{%d}$',mantissa,exponent);
end

function out = texComponent(name)
    name = char(name);
    if strcmp(name,'V'), out='$V$'; else, out=sprintf('$V_{%s}$',name(2:end)); end
end

function [x,y] = projected_rectangle(projection,longitude,latitude)
west = longitude(1); east = longitude(2);
south = latitude(1); north = latitude(2);
lon = [linspace(west,east,101) east*ones(1,101) linspace(east,west,101) west*ones(1,101)];
lat = [south*ones(1,101) linspace(south,north,101) north*ones(1,101) linspace(north,south,101)];
[x,y] = projfwd(projection,lat,lon);
end

function draw_map(ax,values,m,edges,latitudeLabels,longitudeLabels,width)
sampled = values(m.sampleIndex);
band = discretize(sampled,[-Inf edges(2:end-1).' Inf]);
rgb = reshape(m.palette(band(:),:),[size(sampled) 3]);
image(ax,'XData',m.bounds(1:2),'YData',m.bounds(3:4),'CData',rgb,'AlphaData',double(m.mask));
hold(ax,'on'); set(ax,'YDir','normal'); axis(ax,'equal'); axis(ax,'off');
xlim(ax,m.bounds(1:2)); ylim(ax,m.bounds(3:4));
for longitude = [105 120 135]
    [x,y] = projfwd(m.projection,linspace(m.lat(1),m.lat(end),151),longitude*ones(1,151));
    plot(ax,x,y,':','Color',[.65 .72 .74],'LineWidth',.35);
end
for latitude = [25 40 55]
    [x,y] = projfwd(m.projection,latitude*ones(1,151),linspace(m.lon(1),m.lon(end),151));
    plot(ax,x,y,':','Color',[.65 .72 .74],'LineWidth',.35);
end
plot(ax,m.sourceX,m.sourceY,'Color','white','LineWidth',1.9);
plot(ax,m.sourceX,m.sourceY,'Color',m.ink,'LineWidth',.8);
plot(ax,m.edgeX,m.edgeY,'Color',m.ink,'LineWidth',width,'Clipping','off');
for latitude = m.lat([1 end]).'
    for longitude = 100:4:140
        [x,y] = projfwd(m.projection,latitude*ones(1,15), ...
            linspace(max(longitude,m.lon(1)),min(longitude+2,m.lon(end)),15));
        plot(ax,x,y,'w','LineWidth',.62*width,'Clipping','off');
    end
end
for longitude = m.lon([1 end]).'
    for latitude = 20:4:60
        [x,y] = projfwd(m.projection, ...
            linspace(max(latitude,m.lat(1)),min(latitude+2,m.lat(end)),15),longitude*ones(1,15));
        plot(ax,x,y,'w','LineWidth',.62*width,'Clipping','off');
    end
end
if latitudeLabels
    for latitude = [25 40 55]
        [x,y] = projfwd(m.projection,latitude,m.lon(1));
        text(ax,x-.035*diff(m.bounds(1:2)),y,sprintf('$%d^\\circ$N',latitude), ...
            'Interpreter','latex','FontSize',9,'HorizontalAlignment','right','Color',m.ink);
    end
end
if longitudeLabels
    for longitude = [105 120 135]
        [x,y] = projfwd(m.projection,m.lat(1),longitude);
        text(ax,x,y-.025*diff(m.bounds(3:4)),sprintf('$%d^\\circ$E',longitude), ...
            'Interpreter','latex','FontSize',9,'HorizontalAlignment','center', ...
            'VerticalAlignment','top','Color',m.ink);
    end
end
end

function style_axes(ax,ink,fontSize)
set(ax,'TickLabelInterpreter','latex','FontSize',fontSize,'LineWidth',.65, ...
    'XColor',ink,'YColor',ink,'Box','on','TickDir','in','TickLength',[.018 .018], ...
    'XMinorTick','on','YMinorTick','on','XGrid','on','YGrid','on', ...
    'XMinorGrid','on','YMinorGrid','on','GridColor',[.65 .72 .75], ...
    'GridAlpha',.28,'MinorGridAlpha',.12,'MinorGridLineStyle',':','Layer','top');
end

function time_bar(fig,position,edges,palette,ink,vertical,label)
ax = axes(fig,'Position',position);
if vertical
    image(ax,'XData',[.5 .5],'YData',[.5 7.5],'CData',reshape(palette,[8 1 3]));
    set(ax,'YDir','normal','XLim',[0 1],'YLim',[-.4 8.4], ...
        'XTick',[],'YTick',0:2:8,'YAxisLocation','right', ...
        'YTickLabel',compose('%.2f',edges(1:2:end)));
    hold(ax,'on');
    patch(ax,[0 .5 1],[0 -.4 0],palette(1,:),'EdgeColor',ink,'LineWidth',.45);
    patch(ax,[0 .5 1],[8 8.4 8],palette(end,:),'EdgeColor',ink,'LineWidth',.45);
else
    image(ax,'XData',[.5 7.5],'YData',[.5 .5],'CData',reshape(palette,[1 8 3]));
    set(ax,'XLim',[-.4 8.4],'YLim',[0 1],'YTick',[],'XTick',0:2:8, ...
        'XTickLabel',compose('%.2f',edges(1:2:end)));
    hold(ax,'on');
    patch(ax,[0 -.4 0],[0 .5 1],palette(1,:),'EdgeColor',ink,'LineWidth',.45);
    patch(ax,[8 8.4 8],[0 .5 1],palette(end,:),'EdgeColor',ink,'LineWidth',.45);
end
set(ax,'TickLabelInterpreter','latex','FontSize',8.1,'Box','on','LineWidth',.45, ...
    'XColor',ink,'YColor',ink,'TickDir','out','TickLength',[.035 .035]);
title(ax,label,'Interpreter','latex','FontSize',8.5,'Color',ink,'FontWeight','normal');
end
