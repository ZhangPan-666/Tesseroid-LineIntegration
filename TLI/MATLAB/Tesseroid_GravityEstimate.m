function varargout = Tesseroid_GravityEstimate(TesseroidParameters,PointParameters,AT,RT,component)
%TESSEROID_GRAVITYESTIMATE Line-integral tesseroid gravity, serial mode.
%   Angles are degrees and radii use one consistent
%   length unit. TesseroidParameters is N-by-7:
%   [lat1 lat2 lon1 lon2 r1 r2 density].
%   PointParameters is M-by-3: [latitude longitude radius].
%   Pass 'Vz' for one component or 'vector' for [Vx,Vy,Vz].
if nargin < 5
    component = '';
end
[varargout{1:max(1,nargout)}] = tli_lineintegration_mex('gravity', ...
    TesseroidParameters,PointParameters,AT,RT,false,char(component));
end
