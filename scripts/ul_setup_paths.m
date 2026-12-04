function ul_setup_paths()
%UL_SETUP_PATHS  Add the frozen model (src, unified, data_lit) and the reproduction scripts to the path.
here = fileparts(mfilename('fullpath')); m = ul_root();
addpath(fullfile(m, 'src')); addpath(fullfile(m, 'unified')); addpath(fullfile(m, 'data_lit'));
for d = {'loudness', 'id', 'am'}, addpath(fullfile(here, d{1})); end
addpath(here); ul_work();
if ~exist('OCTAVE_VERSION', 'builtin'), addpath(fullfile(here, 'compat_matlab')); end  % fflush/stdout stand-ins for MATLAB
end
