function build_Tesseroid_LineIntegration_mex
%BUILD_TESSEROID_LINEINTEGRATION_MEX Build the current TLI MEX gateway.

functionsDirectory=fileparts(mfilename('fullpath'));
buildScript=fullfile(functionsDirectory,'build_mex_intel.bat');
clear tli_lineintegration_mex
setenv('TLI_MATLAB_ROOT',matlabroot);
[status,commandOutput]=system(['"' buildScript '"']);
fprintf('%s',commandOutput);
if status~=0
    error('TesseroidLineIntegration:BuildFailed',...
        'Intel MEX build failed with exit status %d.',status);
end
rehash
fprintf('MEX build completed: %s\n',...
    fullfile(functionsDirectory,['tli_lineintegration_mex.' mexext]));
end
