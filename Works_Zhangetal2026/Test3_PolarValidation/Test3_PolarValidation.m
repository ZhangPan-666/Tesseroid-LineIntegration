function Test3_PolarValidation(outputDir, analyticalFolder, options)
arguments
    outputDir (1,1) string = ""
    analyticalFolder (1,1) string = ""
    options.PlotOnly (1,1) logical = false
end

here = fileparts(mfilename('fullpath'));
figureDir = outputDir;
if outputDir == ""
    outputDir = fullfile(here,'results');
    figureDir = here;
end
if ~options.PlotOnly
    compareProfiles(here,outputDir,analyticalFolder);
end
data = load(fullfile(outputDir,'polar_validation.mat'));
titles = ["V","V_{z}","V_{xx}","V_{yy}","V_{zz}","V_{xxz}","V_{yyz}","V_{zzz}"];
units = ["km^2","km","1","1","1","km^{-1}","km^{-1}","km^{-1}"];
profiles = ["Absolute error","Relative error","Field values"];
fileSuffix = ["AbsoluteError","RelativeError","Values"];
referenceColor = [0.06 0.22 0.40];
numericalColor = [0.72 0.25 0.11];
zeroColor = [0.52 0.55 0.60];

for k = 1:numel(data.cases)
    for kind = 1:numel(profiles)
        fig = figure('Visible','off','Color','w','Position',[80 80 1240 760]);
        layout = tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
        title(layout,data.cases(k).name + " | " + profiles(kind),'FontSize',16);
        y = data.height;
        heightTicks = -1000:500:1000;
        tickPositions = heightTicks;
        if kind ~= 3
            p = data.cases(k).parameters;
            thickness = p(6)-p(5);
            scale = max(0.005,thickness/10);
            if thickness > 2
                heightTicks = [-1000 -100 -30 -10 0 10 30 100 1000];
            elseif thickness > 0.1
                heightTicks = [-1000 -30 -3 -1 0 1 3 30 1000];
            else
                heightTicks = [-1000 -30 -1 -0.1 -0.01 0 0.01 0.1 1 30 1000];
            end
            y = asinh(data.height/scale);
            tickPositions = asinh(heightTicks/scale);
            subtitle(layout,sprintf(['Blue markers show the 1 km grid. Orange markers show added points. ' ...
                'Height ticks use asinh spacing with scale %.3g km.'],scale));
        end
        for j = 1:numel(data.componentNames)
            ax = nexttile(layout);
            hold(ax,'on');
            if kind == 3
                analytical = plot(ax,data.analytical(:,j,k),data.height,'-', ...
                    'LineWidth',1.25,'Color',referenceColor);
                numerical = plot(ax,data.numerical(:,j,k),data.height,'o', ...
                    'MarkerIndices',1:100:numel(data.height),'MarkerSize',3, ...
                    'Color',numericalColor,'LineWidth',0.8);
                if j == 1
                    key = legend(ax,[analytical,numerical],{'Analytical','C++ TLI'}, ...
                        'Orientation','horizontal');
                    key.Layout.Tile = 'south';
                end
                label = unitLabel("Field value",units(j));
            else
                if kind == 1
                    values = data.absoluteError(:,j,k);
                    label = unitLabel("Absolute error",units(j));
                else
                    values = data.relativeError(:,j,k);
                    label = "Relative error";
                end
                showErrors(ax,values,y,data.baselineMask,referenceColor,numericalColor,zeroColor);
            end
            title(ax,titles(j),'FontWeight','bold');
            xlabel(ax,label);
            ylim(ax,[y(1),y(end)]);
            yticks(ax,tickPositions);
            yticklabels(ax,compose("%g",heightTicks));
            if j == 1 || j == 5
                ylabel(ax,'Height above R_E (km)');
            end
            set(ax,'FontName','Arial','FontSize',9,'TickDir','out','Box','on', ...
                'XMinorGrid','off','YMinorGrid','off','GridAlpha',0.15);
            grid(ax,'on');
        end
        exportgraphics(fig,fullfile(figureDir,"Test3_" + string(data.cases(k).name) + ...
            "_" + fileSuffix(kind) + ".png"),'Resolution',180);
        close(fig);
    end
end
end

function label = unitLabel(label,unit)
if unit ~= "1"
    label = label + " (" + unit + ")";
end
end

function showErrors(ax,values,height,baseline,color,addedColor,zeroColor)
positive = values > 0;
if ~any(positive)
    plot(ax,zeros(size(height)),height,'.','Color',zeroColor,'MarkerSize',4);
    xlim(ax,[-1,1]);
    xticks(ax,0);
    return
end

set(ax,'XScale','log');
minimum = floor(log10(min(values(positive))));
maximum = max(minimum+1,ceil(log10(max(values))));
step = ceil((maximum-minimum)/3);
ticks = minimum:step:maximum;
labels = compose("10^{%d}",ticks);
minimumVisible = minimum;
regular = positive & baseline;
added = positive & ~baseline;
plot(ax,values(regular),height(regular),'.','Color',color,'MarkerSize',5);
plot(ax,values(added),height(added),'.','Color',addedColor,'MarkerSize',4);
if any(~positive)
    minimumVisible = minimum-1;
    plot(ax,repmat(10^minimumVisible,nnz(~positive),1),height(~positive), ...
        '.','Color',zeroColor,'MarkerSize',4);
    ticks = [minimumVisible,ticks];
    labels = ["0",labels];
end
xlim(ax,10.^[minimumVisible-0.2,maximum+0.2]);
xticks(ax,10.^ticks);
xticklabels(ax,labels);
end

function compareProfiles(here,outputDir,analyticalFolder)
latitudeObs = 90;
longitudeObs = 0;
precisionDigits = 128;
absoluteTolerance = 1e-14;
relativeTolerance = 1e-14;
cases = struct('name', {'Normal','Small','Thin','ZonalBand'}, ...
    'label', {'(a)','(b)','(c)','(d)'}, ...
    'parameters', {[69.99,89.99,-10,10,6341.2,6371.2], ...
        [89.89,89.99,-0.05,0.05,6370.2,6371.2], ...
        [69.99,89.99,-10,10,6371.19,6371.2], ...
        [69.99,89.99,-180,180,6341.2,6371.2]});
componentNames = {'V','Vz','Vxx','Vyy','Vzz','Vxxz','Vyyz','Vzzz'};
numComponent = numel(componentNames);
numCase = numel(cases);
cpp = readtable(fullfile(outputDir,'polar_cpp_results.csv'), ...
    'VariableNamingRule','preserve','TextType','string');
height = cpp.height(cpp.('case')==string(cases(1).name));
numPoint = numel(height);
assert(isequal(cpp.Properties.VariableNames,[{'case','height'},componentNames]) && ...
    isequal(cpp.('case'),repelem(string({cases.name}).',numPoint)) && ...
    isequal(cpp.height,repmat(height,numCase,1)) && all(isfinite(height)) && ...
    all(diff(height)>0) && all(ismember((-1000:1000).',height)), ...
    'C++ results do not contain the complete ordered polar profiles.');
radius = 6371.2 + height;
baselineMask = height==fix(height);
numerical = permute(reshape(cpp{:,componentNames},numPoint,numCase,numComponent),[1,3,2]);
assert(all(isfinite(numerical),'all'), 'C++ results contain nonfinite values.');

sourceFile = fullfile(here,'results','polar_validation.mat');
analytical = zeros(numPoint,numComponent,numCase);
cached = false(numPoint,1);
referenceInfo = struct('decimal_digits',precisionDigits,'function_file',"");
if strlength(analyticalFolder)==0 && isfile(sourceFile)
    source = load(sourceFile,'height','radius','analytical','componentNames','cases', ...
        'precisionDigits','latitudeObs','longitudeObs');
    assert(all(diff(source.height)>0) && isequal(source.radius,6371.2+source.height) && ...
        isequal(source.componentNames,componentNames) && ...
        isequal({source.cases.name},{cases.name}) && ...
        isequal({source.cases.parameters},{cases.parameters}) && ...
        isequal(source.precisionDigits,precisionDigits) && ...
        isequal(source.latitudeObs,latitudeObs) && isequal(source.longitudeObs,longitudeObs), ...
        'Saved analytical reference does not match the test geometry or precision.');
    [cached,cacheRow] = ismember(height,source.height);
    analytical(cached,:,:) = source.analytical(cacheRow(cached),:,:);
end
missingRows = find(~cached);
if ~isempty(missingRows)
    if strlength(analyticalFolder)==0
        analyticalFolder = fullfile(here,'..','..','..','Tesseroid','Functions');
    end
    previousPath = path;
    restorePath = onCleanup(@() path(previousPath));
    addpath(analyticalFolder);
    referenceInfo.function_file = string(which('Tesseroid_AnalyticalPolar_vpa'));
    assert(strlength(referenceInfo.function_file)>0,'Cannot locate the polar analytical reference.');
    for k = 1:numCase
        fprintf('Computing %d new %d-digit reference heights for %s.\n', ...
            numel(missingRows),precisionDigits,cases(k).name);
        p = num2cell(cases(k).parameters);
        for start = 1:32:numel(missingRows)
            rows = missingRows(start:min(start+31,end));
            [v,vz,vxx,vyy,vzz,vxxz,vyyz,vzzz] = Tesseroid_AnalyticalPolar_vpa( ...
                p{1:4},longitudeObs,p{5:6},radius(rows),precisionDigits);
            analytical(rows,:,k) = double([v,vz,vxx,vyy,vzz,vxxz,vyyz,vzzz]);
        end
    end
end
assert(all(isfinite(analytical),'all'), ...
    'Expected a finite analytical reference for every observation and component.');
referenceInfo.reused_heights_per_case = nnz(cached);
referenceInfo.evaluated_heights_per_case = numel(missingRows);
writelines(jsonencode(referenceInfo),fullfile(outputDir,'reference.json'));

absoluteError = abs(numerical-analytical);
relativeError = absoluteError ./ max(abs(analytical),realmin('double'));
[maxAbs,absRow] = max(absoluteError,[],1);
rmseAbs = sqrt(mean(absoluteError.^2,1));
[maxRel,relRow] = max(relativeError,[],1);
rmseRel = sqrt(mean(relativeError.^2,1));
baselineRmseRel = sqrt(mean(relativeError(baselineMask,:,:).^2,1));
for k = 1:numCase
    cases(k).maxAbsoluteError = maxAbs(:,:,k);
    cases(k).rmseAbsoluteError = rmseAbs(:,:,k);
    cases(k).maxRelativeError = maxRel(:,:,k);
    cases(k).rmseRelativeError = rmseRel(:,:,k);
end
relativePeakAbsolute = absoluteError(sub2ind(size(absoluteError),relRow(:), ...
    repmat((1:numComponent).',numCase,1),repelem((1:numCase).',numComponent)));
summary = table(repelem(string({cases.name}).',numComponent), ...
    repmat(string(componentNames(:)),numCase,1), maxAbs(:),rmseAbs(:),maxRel(:),rmseRel(:), ...
    height(absRow(:)),height(relRow(:)),relativePeakAbsolute,baselineRmseRel(:), ...
    'VariableNames',{'case','component','max_abs','rmse_abs','max_rel','rmse_rel', ...
    'max_abs_height_km','max_rel_height_km','abs_at_max_rel','baseline_rmse_rel'});
writetable(summary,fullfile(outputDir,'polar_summary.csv'));
save(fullfile(outputDir,'polar_validation.mat'), ...
    'cases','height','radius','componentNames','analytical','numerical','absoluteError','relativeError', ...
    'summary','baselineMask','latitudeObs','longitudeObs','precisionDigits','absoluteTolerance', ...
    'relativeTolerance','-v7.3');
fprintf('Compared %d numerical and analytical values.\n',numel(analytical));
end
