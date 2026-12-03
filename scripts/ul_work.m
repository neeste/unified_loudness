function w = ul_work()
%UL_WORK  Folder for caches and results (repository work/). Override with the UL_WORK environment variable.
w = getenv('UL_WORK'); if isempty(w), w = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'work'); end
for d = {'', 'cache', 'id', 'fig', 'dng'}, if ~exist(fullfile(w, d{1}), 'dir'), mkdir(fullfile(w, d{1})); end, end
end
