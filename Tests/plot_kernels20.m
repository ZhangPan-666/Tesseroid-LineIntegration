%% Twenty cancellation-resistant one-dimensional tesseroid kernels
% Local Cartesian axes: x = north, y = east, z = radial outward.

clc; close all;

%% USER PARAMETERS
prism.lat1_deg = 30.0;
prism.lat2_deg = 50.0;
prism.lon1_deg = 110.0;
prism.lon2_deg = 130.0;
prism.r1_km    = 6341.2;
prism.r2_km    = 6371.2;
prism.density  = 1.0;

point.lat_deg = 40.0;
point.lon_deg = 129.9;
point.r_km    = 6372.2;

nSamples = 1601;             % Number of samples on each paired line kernel
usePhysicalScale = false;   % true: multiply by G*rho*dr*dlat*dlon/4
G = 6.67430e-20;            % km^3 kg^-1 s^-2; set G=1 for normalized tests
normalizeEachPanel = false; % true: divide both curves by their common max

if exist('kernelOverrides','var')
    if isfield(kernelOverrides,'prism')
        f = fieldnames(kernelOverrides.prism);
        for ii=1:numel(f), prism.(f{ii})=kernelOverrides.prism.(f{ii}); end
    end
    if isfield(kernelOverrides,'point')
        f = fieldnames(kernelOverrides.point);
        for ii=1:numel(f), point.(f{ii})=kernelOverrides.point.(f{ii}); end
    end
    if isfield(kernelOverrides,'nSamples'), nSamples=kernelOverrides.nSamples; end
    if isfield(kernelOverrides,'usePhysicalScale'), usePhysicalScale=kernelOverrides.usePhysicalScale; end
    if isfield(kernelOverrides,'normalizeEachPanel'), normalizeEachPanel=kernelOverrides.normalizeEachPanel; end
    if isfield(kernelOverrides,'G'), G=kernelOverrides.G; end
end

%% Geometry and sampling
p.lat1 = deg2rad(prism.lat1_deg); p.lat2 = deg2rad(prism.lat2_deg);
p.lon1 = deg2rad(prism.lon1_deg); p.lon2 = deg2rad(prism.lon2_deg);
p.r1 = prism.r1_km; p.r2 = prism.r2_km; p.density = prism.density;
q.lat = deg2rad(point.lat_deg); q.lon = deg2rad(point.lon_deg); q.r = point.r_km;

assert(p.lat2 > p.lat1 && p.lon2 > p.lon1 && p.r2 > p.r1 && p.r1 > 0, ...
    'The prism bounds must be strictly increasing.');
assert(q.r > 0, 'The observation radius must be positive.');
assert(nSamples >= 9 && mod(nSamples,2) == 1, 'Use an odd nSamples >= 9.');

zeta = linspace(-1,1,nSamples);
lonMid = (p.lon1+p.lon2)/2; lonHalf = (p.lon2-p.lon1)/2;
latMid = (p.lat1+p.lat2)/2; latHalf = (p.lat2-p.lat1)/2;

fprintf('Sampling %d points for two paired kernels...\n',nSamples);
startTime = tic;
Kphi = tli_paired_kernel20(p,q,'latitude',lonMid+lonHalf*zeta);
Klam = tli_paired_kernel20(p,q,'longitude',latMid+latHalf*zeta);
fprintf('Kernel sampling finished in %.3f s.\n',toc(startTime));

if usePhysicalScale
    commonScale = G*p.density*(p.r2-p.r1)*(p.lat2-p.lat1)*(p.lon2-p.lon1)/4;
    Kphi = commonScale*Kphi;
    Klam = commonScale*Klam;
end

%% 4 x 5 plot
names = {'V','V_x','V_y','V_z', ...
    'V_{xx}','V_{xy}','V_{xz}','V_{yy}','V_{yz}','V_{zz}', ...
    'V_{xxx}','V_{xxy}','V_{xxz}','V_{xyy}','V_{xyz}', ...
    'V_{xzz}','V_{yyy}','V_{yyz}','V_{yzz}','V_{zzz}'};

figureVisible = 'on';
if exist('kernelFigureVisible','var'), figureVisible=kernelFigureVisible; end
figure('Color','w','Name','Twenty tesseroid line kernels','Visible',figureVisible);
tiledlayout(4,5,'TileSpacing','compact','Padding','compact');
for k = 1:20
    nexttile;
    y1 = Kphi(k,:); y2 = Klam(k,:);
    if normalizeEachPanel
        s = max([abs(y1),abs(y2)]);
        if s > 0, y1 = y1/s; y2 = y2/s; end
    end
    A = min([y1,y2]);
    B = max([y1,y2]);
    C = B-A;
    if C == 0
        C = max(1,abs(A));
    end
    plot(zeta,y1,'LineWidth',1.15); hold on;
    plot(zeta,y2,'LineWidth',1.15);
    yline(0,':','Color',[0.45 0.45 0.45]);
    xlim([-1 1]); ylim([A-0.1*C,B+0.1*C]); grid on; box on;
    title(['$',names{k},'$'],'Interpreter','latex');
    if k > 15, xlabel('$\xi,\eta$','Interpreter','latex'); end
    if any(k == [1 6 11 16]), ylabel('kernel'); end
    if k == 1
        legend('$K_\varphi$','$K_\lambda$','Interpreter','latex', ...
            'Location','best','FontSize',8);
    end
end
sgtitle(sprintf(['Paired one-dimensional kernels: prism [%g,%g]^\\circ x ', ...
    '[%g,%g]^\\circ, r=[%g,%g] km; point=(%g^\\circ,%g^\\circ,%g km)'], ...
    prism.lat1_deg,prism.lat2_deg,prism.lon1_deg,prism.lon2_deg, ...
    prism.r1_km,prism.r2_km,point.lat_deg,point.lon_deg,point.r_km));

if exist('kernelExportFile','var') && ~isempty(kernelExportFile)
    exportgraphics(gcf,kernelExportFile,'Resolution',240);
    fprintf('Exported: %s\n',kernelExportFile);
end

clear kernelOverrides kernelExportFile kernelFigureVisible figureVisible
