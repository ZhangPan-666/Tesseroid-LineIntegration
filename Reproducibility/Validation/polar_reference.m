function summary = polar_reference(csvFile)
% Axial Newtonian field at longitude zero for the four polar source geometries.
previous = digits(128);
cleanup = onCleanup(@() digits(previous));
data = readtable(csvFile,'VariableNamingRule','preserve','TextType','string');
names = ["Normal","Small","Thin","ZonalBand"];
% South latitude, longitude half-width and inner radius. North is 89.99 degrees.
geometry = [69.99 10 6341.2; 89.89 0.05 6370.2; 69.99 10 6371.19; 69.99 180 6341.2];
components = ["V","Vz","Vxx","Vyy","Vzz","Vxxz","Vyyz","Vzzz"];
assert(isequal(string(data.Properties.VariableNames),["case","height",components]));
height = data.height(data.("case")==names(1));
n = numel(height);
assert(n>0 && all(diff(height)>0) && isequal(data.height,repmat(height,4,1)) && ...
    isequal(data.("case"),repelem(names.',n)));
reference = zeros(4*n,8);
for k = 1:4
    p = vpa(geometry(k,:));
    width = 2*p(2)*vpa(pi)/180;
    for first = 1:64:n
        rows = first:min(first+63,n);
        r = vpa(6371.2+height(rows));
        values = corner(vpa(6371.2)./r,p(1)) - corner(p(3)./r,p(1)) ...
               - corner(vpa(6371.2)./r,vpa(89.99)) + corner(p(3)./r,vpa(89.99));
        v = width*r.^2.*values(:,1);
        vz = width*r.*values(:,2);
        vzz = width*values(:,3);
        vzzz = width./r.*values(:,4);
        % The polar axis is outside the mass. Recover the horizontal pair
        % from its trace and the cos(2*longitude) moment of the source.
        d = -sin(width)*values(:,5);
        dz = sin(width)./r.*values(:,6);
        reference((k-1)*n+rows,:) = double([v,vz,(d-vzz)/2,(-d-vzz)/2,vzz, ...
            (dz-vzzz)/2,(-dz-vzzz)/2,vzzz]);
    end
end
assert(all(isfinite(reference),'all') && all(isfinite(data{:,components}),'all'));
errors = abs(data{:,components}-reference);
relative = errors./max(abs(reference),realmin);
stats = zeros(32,4);
for k = 1:4
    rows = (k-1)*n+(1:n);
    a = errors(rows,:);
    b = relative(rows,:);
    stats((k-1)*8+(1:8),:) = [max(a); sqrt(mean(a.^2)); max(b); sqrt(mean(b.^2))].';
end
summary = table(repelem(names.',8),repmat(components.',4,1),stats(:,1),stats(:,2), ...
    stats(:,3),stats(:,4),'VariableNames',{'case','component','max_abs','rmse_abs','max_rel','rmse_rel'});
writetable(summary,fullfile(fileparts(csvFile),'polar_summary.csv'));
end

function values = corner(t,latitude)
% Dimensionless radius t = source radius / observer radius. The first
% primitive integrates t*L. The second integrates the horizontal difference.
u = sind(latitude);
s2 = 1-u^2;
x = t-u;
L = sqrt(x.^2+s2);
A = asinh(x./sqrt(s2));
J = (x.*L+s2*A)/2;
F = L.^3/3+u*J;
Ft = t.*L;
Ftt = L+t.*x./L;
Fttt = 2*x./L+s2*t./L.^3;
Q = t.^3.*x./L-3*t.^2.*L+8*F+2*u*(t.*L-J+u*(L+u*A));
Qt = s2*t.^3./L.^3+2*u*t.^2./L+2*t.*L;
values = [F,2*F-t.*Ft,2*F-2*t.*Ft+t.^2.*Ftt,-t.^3.*Fttt,Q,t.*Qt];
end
