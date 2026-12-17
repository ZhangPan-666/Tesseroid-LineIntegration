function varargout = Tesseroid_MagneticEstimateP(TesseroidParameters,PointParameters,AT,RT,component)
%TESSEROID_MAGNETICESTIMATEP Line-integral tesseroid magnetic field, OpenMP.
%   OpenMP distributes observation points across native threads.
%   Pass 'Vz' for one component or 'vector' for [Vx,Vy,Vz].
if nargin < 5
    component = '';
end
[varargout{1:max(1,nargout)}] = tli_lineintegration_mex('magnetic', ...
    TesseroidParameters,PointParameters,AT,RT,true,char(component));
end
