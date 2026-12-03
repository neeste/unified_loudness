function r = ul_root()
%UL_ROOT  Folder of the frozen model code (repository model/). Override with the UL_ROOT environment variable.
r = getenv('UL_ROOT'); if isempty(r), r = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'model'); end
end
