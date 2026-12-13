function plot_shell_results(dataDir, figureDir)
here = fileparts(mfilename('fullpath'));
if nargin < 1, dataDir = fullfile(here,'Results_Shell'); end
if nargin < 2, figureDir = fullfile(dataDir,'Figures'); end

suffix = ["1km","-31km","-15km"];
labels = ["Above the shell, $+1\,\mathrm{km}$", ...
    "Inside the cavity, $-31\,\mathrm{km}$", "Within the shell, $-15\,\mathrm{km}$"];
components = ["V","V_x","V_y","V_z","V_{xx}","V_{xy}","V_{xz}","V_{yy}", ...
    "V_{yz}","V_{zz}","V_{xxx}","V_{xxy}","V_{xxz}","V_{xyy}","V_{xyz}", ...
    "V_{xzz}","V_{yyy}","V_{yyz}","V_{yzz}","V_{zzz}"];
fromWork = [1 2 3 4 5 6 8 7 9 10 11 12 13 15 14 18 16 17 19 20];
orders = [0 ones(1,3) 2*ones(1,6) 3*ones(1,10)];
lon = -179.5:179.5;
lat = (-89.5:89.5)';
nLat = numel(lat);
[latGrid,lonGrid] = ndgrid(lat,lon);
pointCount = numel(latGrid);
meridian = (find(lon==0.5)-1)*nLat+(1:nLat)';
radii = 6371.2 + [1 -31 -15];
summary = cell(60,13);
errors = zeros(pointCount,20,3);
reference = zeros(3,20);

for k = 1:3
    direct = read_work(fullfile(dataDir,"ShellDirect_"+suffix(k)+".dat"),pointCount);
    assert(isequal(direct(:,1),lonGrid(:)) && isequal(direct(:,2),latGrid(:)) && ...
        all(direct(:,3)==radii(k)), 'Invalid global 1-degree mesh for Test %d',k+5);
    numerical = direct(:,3+fromWork);
    reference(k,:) = shellReference(radii(k));
    errors(:,:,k) = abs(numerical-reference(k,:));

    for j = 1:20
        x = errors(:,j,k);
        d = reshape(numerical(:,j),nLat,[]) - numerical(meridian,j);
        d(:,lon==0.5) = [];
        summary((k-1)*20+j,:) = {k+5,radii(k),regexprep(components(j),'[_{}]',''), ...
            orders(j),pointCount,0,min(x),max(x),mean(x),sqrt(mean(x.^2)),nnz(x==0), ...
            max(abs(d),[],'all'),sqrt(mean(d.^2,'all'))};
    end
end
names = {'test','r_km','component','order','count','nan','min_abs','max_abs', ...
    'mean_abs','rmse_abs','exact_zero_count','max_longitude_difference','rmse_longitude_difference'};
writetable(cell2table(summary,'VariableNames',names),fullfile(dataDir,'shell_summary.csv'));

positiveLog = log10(errors(errors>0));
limits = [-24 -22];
if ~isempty(positiveLog)
    upper = 2*ceil(max(positiveLog)/2);
    limits = [min(upper-2,max(-32,2*floor(min(positiveLog)/2))) upper];
end
[~,panelOrder] = sort(fromWork);
panelNames = components(panelOrder);
panelNames([8 9 15 18 19]) = ["V_{zx}","V_{zy}","V_{yyx}","V_{zzx}","V_{zzy}"];

if ~isfolder(figureDir), mkdir(figureDir); end
for k = 1:3
    fig = plot_maps(lon,lat,errors(:,panelOrder,k),reference(k,panelOrder), ...
        panelNames,orders(panelOrder),sprintf('Test %d  %s',k+5,labels(k)),limits);
    closeFigure = onCleanup(@() close(fig));
    base = fullfile(figureDir,sprintf('Results%d_TLImmSI_%s',k,suffix(k)));
    exportgraphics(fig,base+".png",'Resolution',300);
    clear closeFigure
end
end

function fig = plot_maps(lon,lat,errors,reference,components,orders,description,limits)
hex = ['5E73A5';'7FAFD0';'79BCBD';'A5C893';'E5CF81';'E7A274';'CC7F94';'AE526A'];
palette = [hex2dec(hex(:,1:2)),hex2dec(hex(:,3:4)),hex2dec(hex(:,5:6))]/255;
zeroColour = [233 233 233]/255;
units = ["\mathrm{km^2\,s^{-2}}","\mathrm{km\,s^{-2}}", ...
    "\mathrm{s^{-2}}","\mathrm{km^{-1}\,s^{-2}}"];
fig = figure('Visible','off','Color','w','Position',[50 50 1850 1345]);
annotation(fig,'textbox',[0.02 0.95 0.96 0.045],'String',description, ...
    'Interpreter','latex','FontSize',30,'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle');
annotation(fig,'textbox',[0.02 0.92 0.96 0.03],'String', ...
    '$R_1=6341.2\,\mathrm{km},\quad R_2=6371.2\,\mathrm{km},\quad G\rho=1\,\mathrm{s^{-2}}$', ...
    'Interpreter','latex','FontSize',20,'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle');

width = 0.169;
height = width*1850/(2*1345);
longitudeTicks = {'$180^\circ\mathrm{W}$','$0^\circ$','$180^\circ\mathrm{E}$'};
align = {'left','center','right'};
for j = 1:20
    position = [0.072+0.185*mod(j-1,5),(1345-210-260*floor((j-1)/5))/1345-height,width,height];
    ax = axes(fig,'Position',position);
    map = reshape(errors(:,j),numel(lat),numel(lon));
    im = imagesc(ax,lon,lat,log10(max(map,10^limits(1))),limits);
    im.AlphaData = double(map>0);
    set(ax,'YDir','normal','XLim',[-180 180],'YLim',[-90 90], ...
        'XTick',[-180 0 180],'YTick',[-90 0 90],'FontSize',19.5,'TickLabelInterpreter','latex', ...
        'XColor','k','YColor','k','LineWidth',0.85,'TickLength',[0.018 0.018], ...
        'TickDir','out','Box','on','Layer','top','Color',zeroColour,'XTickLabel',[],'YTickLabel',[]);
    pbaspect(ax,[2 1 1]);

    if j>15
        for q = 1:3
            text(ax,(q-1)/2,-0.10,longitudeTicks{q},'Units','normalized','Interpreter','latex', ...
                'FontSize',19.5,'HorizontalAlignment',align{q},'VerticalAlignment','top','Clipping','off');
        end
        label = xlabel(ax,'Longitude','Interpreter','latex','FontSize',21);
        label.Units = 'normalized';
        label.Position = [0.5 -0.29 0];
        label.VerticalAlignment = 'top';
    end
    if mod(j-1,5)==0
        ax.YTickLabel = {'$90^\circ\mathrm{S}$','$0^\circ$','$90^\circ\mathrm{N}$'};
        ylabel(ax,'Latitude','Interpreter','latex','FontSize',21);
    end

    variable = components(j);
    heading = sprintf('$\\mathrm{(%c)}\\quad %s\\quad[%s]$',char('a'+j-1),variable,units(orders(j)+1));
    text(ax,0.5,1.28,heading,'Units','normalized','Interpreter','latex','FontSize',25.5, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
    value = reference(j);
    formatted = "0";
    if value~=0
        exponent = floor(log10(abs(value)));
        formatted = sprintf('%.3f\\times10^{%d}',value/10^exponent,exponent);
    end
    text(ax,0.5,1.045,"$"+variable+"^{\mathrm{ref}}="+formatted+"$", ...
        'Units','normalized','Interpreter','latex','FontSize',18.75, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');
end

colormap(fig,palette);
cbar = colorbar(ax,'southoutside');
ax.Position = position;
cbar.Position = [0.18 0.037 0.64 0.014];
cbar.Color = 'k';
cbar.FontSize = 21;
cbar.LineWidth = 0.8;
cbar.TickDirection = 'out';
cbar.Ticks = linspace(limits(1),limits(2),size(palette,1)+1);
cbar.TickLabelInterpreter = 'latex';
labels = compose("$%g$",cbar.Ticks);
labels(1) = sprintf('$\\leq %g$',limits(1));
cbar.TickLabels = labels;
annotation(fig,'rectangle',[0.06 0.037 0.025 0.014],'FaceColor',zeroColour,'Color','k','LineWidth',0.8);
annotation(fig,'textbox',[0.09 0.029 0.07 0.03],'String','Zero', ...
    'Interpreter','latex','FontSize',21,'EdgeColor','none', ...
    'HorizontalAlignment','left','VerticalAlignment','middle');
annotation(fig,'textbox',[0.15 0.056 0.70 0.028],'String', ...
    '$\log_{10}(|\Delta V_{\alpha}|/u_{\alpha})\quad\mathrm{(absolute\ error\ in\ panel\ units)}$', ...
    'Interpreter','latex','FontSize',21,'EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle');
end

function a = read_work(path,n)
fid = fopen(path,'r','ieee-le');
assert(fid >= 0,'Cannot open %s',path);
cleanup = onCleanup(@() fclose(fid));
assert(isequal(fread(fid,1,'int32=>double'),n),'Expected %d directly evaluated points in %s',n,path);
[a,count] = fread(fid,[n 23],'double=>double');
assert(count==23*n && isempty(fread(fid,1,'uint8')) && ...
    all(isfinite(a),'all'),'Unexpected Work file dimensions or values in %s',path);
end

function a = shellReference(r)
    r1 = 6341.2; r2 = 6371.2;
    d2 = (r2-r1)*(r2+r1);
    d3 = (r2-r1)*(r2^2+r2*r1+r1^2);
    a = zeros(1,20);
    if r >= r2
        V = 4*pi*d3/(3*r); Vz = -4*pi*d3/(3*r^2);
        Vxx = -4*pi*d3/(3*r^3); Vzz = 8*pi*d3/(3*r^3);
        Vxxz = 4*pi*d3/r^4; Vzzz = -8*pi*d3/r^4;
    elseif r <= r1
        a(1) = 2*pi*d2;
        return
    else
        dr = (r-r1)*(r^2+r*r1+r1^2);
        V = 2*pi*(d2-(r-r1)^2*(r+2*r1)/(3*r));
        Vz = -4*pi*dr/(3*r^2); Vxx = -4*pi*dr/(3*r^3);
        Vzz = -4*pi/3*(1+2*r1^3/r^3);
        Vxxz = -4*pi*r1^3/r^4; Vzzz = 8*pi*r1^3/r^4;
    end
    a([1 4 5 8 10 13 18 20]) = [V Vz Vxx Vxx Vzz Vxxz Vxxz Vzzz];
end
