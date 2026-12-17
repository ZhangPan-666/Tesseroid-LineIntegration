function prepare_model(sourceDir, outputDir, spacing)
% Supply ETOPO spacing in degrees for Test 13. Omit it for the Test 14 VIM grid.
if ~isfolder(outputDir)
    mkdir(outputDir);
end
magnetic = nargin == 2;
if magnetic
    spacing = 0.25;
    model = readmatrix(fullfile(sourceDir,'7-VIMModel.dat'));
    assert(isequal(size(model),[1440*720 9]),'Unexpected VIM grid size.');
    file = 'MSIM.ForPar';
else
    model = load(fullfile(sourceDir,sprintf('ETOPO_%gDegree.dat',spacing)));
    assert(isequal(size(model),[prod(round([360 180]/spacing)) 3]),'Unexpected ETOPO grid size.');
    file = sprintf('MSIG_%g.ForPar',spacing);
end
dims = round([360 180]/spacing);
fid = fopen(fullfile(outputDir,file),'w','ieee-le');
assert(fid>=0,'Cannot open %s.',file);
cleanup = onCleanup(@() fclose(fid));
west = -180+spacing/2;
south = -90+spacing/2;
fwrite(fid,[1e-16 1e-16 west -west south -south spacing spacing],'double');
fwrite(fid,dims,'int32');
if magnetic
    fwrite(fid,model(:,[6 5 7 8 9]),'double');
else
    a = 6378137;
    b = a-(1/298.257223563)*a;
    e2 = (sqrt(a^2-b^2)/a)^2;
    sinLat = sind(model(:,2));
    cosLat = cosd(model(:,2));
    N = a./sqrt(1-e2.*sinLat.^2);
    for height = {model(:,3)*1000,-20000}
        xy = (N+height{1}).*cosLat;
        z = (N*(1-e2)+height{1}).*sinLat;
        [~,~,radius] = cart2sph(xy.*cosd(model(:,1)),xy.*sind(model(:,1)),z);
        fwrite(fid,radius/1000,'double');
    end
    fwrite(fid,ones(prod(dims),1),'double');
end
[lon,lat] = meshgrid(130:0.05:150,10:0.05:40);
fwrite(fid,numel(lon),'int32');
fwrite(fid,[lon(:),lat(:),6386.2*ones(numel(lon),1)],'double');
assert(isempty(ferror(fid)),'Error writing %s.',file);
end
