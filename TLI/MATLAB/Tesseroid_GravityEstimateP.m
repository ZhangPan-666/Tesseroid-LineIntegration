function varargout = Tesseroid_GravityEstimateP(TesseroidParameters,PointParameters,AT,RT,component)
%TESSEROID_GRAVITYESTIMATEP Line-integral tesseroid gravity, OpenMP mode.
%   OpenMP distributes observation points across native threads.
%   Pass 'Vz' for one component or 'vector' for [Vx,Vy,Vz].
if nargin < 5
    component = '';
end
[varargout{1:max(1,nargout)}] = tli_lineintegration_mex('gravity', ...
    TesseroidParameters,PointParameters,AT,RT,true,char(component));
end
