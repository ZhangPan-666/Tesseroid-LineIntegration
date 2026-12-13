function varargout = Tesseroid_MagneticEstimate(TesseroidParameters,PointParameters,AT,RT,component)
%TESSEROID_MAGNETICESTIMATE Line-integral tesseroid magnetic field, serial.
%   TesseroidParameters is N-by-9:
%   [lat1 lat2 lon1 lon2 r1 r2 Mx My Mz], using the magnetization-coordinate
%   convention implemented by C++Codes/_TLI_estimate.h.
%   PointParameters is M-by-3: [latitude longitude radius].
%   Pass 'Vz' for one component or 'vector' for [Vx,Vy,Vz].
if nargin < 5
    component = '';
end
[varargout{1:max(1,nargout)}] = tli_lineintegration_mex('magnetic', ...
    TesseroidParameters,PointParameters,AT,RT,false,char(component));
end
