function rows = ul_read_xlsx_sheet(xlsx_path, sheet_name)
%UL_READ_XLSX_SHEET  Read one worksheet of an .xlsx file as a struct array.
%   rows = ul_read_xlsx_sheet(xlsx_path, sheet_name) returns a 1 x R struct
%   array with one field per header cell of row 1. Numeric cells are double,
%   string cells are char, empty cells are [].
%   Uses only unzip and regexp, so it runs in base MATLAB and base Octave
%   without the Spreadsheet toolbox or the Octave io package. Mirrors
%   read_xlsx_sheet() in SuppPub3.py.

tmp = tempname();
mkdir(tmp);
cleanup = onCleanup(@() rmdir_quiet(tmp));
unzip(xlsx_path, tmp);

% Shared strings
shared = {};
ssf = fullfile(tmp, 'xl', 'sharedStrings.xml');
if exist(ssf, 'file')
    txt = fileread(ssf);
    si = regexp(txt, '<si>(.*?)</si>', 'tokens');
    shared = cell(1, numel(si));
    for i = 1:numel(si)
        tt = regexp(si{i}{1}, '<t[^>]*>(.*?)</t>', 'tokens');
        s = '';
        for k = 1:numel(tt), s = [s, tt{k}{1}]; end %#ok<AGROW>
        shared{i} = xml_unescape(s);
    end
end

% Sheet name -> target xml
wb = fileread(fullfile(tmp, 'xl', 'workbook.xml'));
rels = fileread(fullfile(tmp, 'xl', '_rels', 'workbook.xml.rels'));
sh = regexp(wb, '<sheet\s[^>]*>', 'match');
rid = '';
for i = 1:numel(sh)
    nm = regexp(sh{i}, 'name="([^"]*)"', 'tokens', 'once');
    if ~isempty(nm) && strcmp(xml_unescape(nm{1}), sheet_name)
        r = regexp(sh{i}, 'r:id="([^"]*)"', 'tokens', 'once');
        rid = r{1};
        break;
    end
end
if isempty(rid)
    error('ul_read_xlsx_sheet:noSheet', 'Sheet ''%s'' not found in %s', sheet_name, xlsx_path);
end
rl = regexp(rels, '<Relationship\s[^>]*>', 'match');
target = '';
for i = 1:numel(rl)
    idv = regexp(rl{i}, 'Id="([^"]*)"', 'tokens', 'once');
    if ~isempty(idv) && strcmp(idv{1}, rid)
        tg = regexp(rl{i}, 'Target="([^"]*)"', 'tokens', 'once');
        target = tg{1};
        break;
    end
end
target = regexprep(target, '^/', '');
if strncmp(target, 'xl/', 3), target = target(4:end); end
ws = fileread(fullfile(tmp, 'xl', strrep(target, '/', filesep)));

% Rows and cells
rowsx = regexp(ws, '<row[^>]*>(.*?)</row>', 'tokens');
raw = {};
for i = 1:numel(rowsx)
    % Two flat groups (attributes, rest). MATLAB does not return nested
    % groups as tokens, so the cell body is taken from the second group.
    cells = regexp(rowsx{i}{1}, '<c\s([^>]*?)(/>|>.*?</c>)', 'tokens');
    vals = {};
    for k = 1:numel(cells)
        attr = cells{k}{1};
        body = '';
        if numel(cells{k}) >= 2, body = cells{k}{2}; end
        ref = regexp(attr, 'r="([A-Z]+)\d+"', 'tokens', 'once');
        ci = col_to_idx(ref{1});
        ty = regexp(attr, 't="([^"]*)"', 'tokens', 'once');
        if isempty(ty), ty = ''; else, ty = ty{1}; end
        v = regexp(body, '<v>(.*?)</v>', 'tokens', 'once');
        if isempty(v)
            if strcmp(ty, 'inlineStr')
                t = regexp(body, '<t[^>]*>(.*?)</t>', 'tokens', 'once');
                if ~isempty(t), vals{ci} = xml_unescape(t{1}); end %#ok<AGROW>
            end
            continue;
        end
        v = v{1};
        if strcmp(ty, 's')
            vals{ci} = shared{str2double(v) + 1}; %#ok<AGROW>
        else
            d = str2double(v);
            if isnan(d) && ~strcmpi(strtrim(v), 'nan')
                vals{ci} = xml_unescape(v); %#ok<AGROW>
            else
                vals{ci} = d; %#ok<AGROW>
            end
        end
    end
    if ~isempty(vals), raw{end+1} = vals; end %#ok<AGROW>
end

hdr = raw{1};
names = cell(1, numel(hdr));
for i = 1:numel(hdr)
    h = hdr{i};
    if isnumeric(h), h = num2str(h); end
    names{i} = h;
end
rows = struct();
for r = 2:numel(raw)
    for i = 1:numel(names)
        if isempty(names{i}), continue; end
        fn = ul_valid_name(names{i});
        if i <= numel(raw{r}), rows(r-1).(fn) = raw{r}{i};
        else, rows(r-1).(fn) = []; end
    end
end
end

function idx = col_to_idx(letters)
idx = 0;
for ch = letters
    idx = idx * 26 + (double(upper(ch)) - double('A') + 1);
end
end

function s = xml_unescape(s)
s = strrep(s, '&lt;', '<'); s = strrep(s, '&gt;', '>');
s = strrep(s, '&quot;', '"'); s = strrep(s, '&apos;', '''');
s = strrep(s, '&amp;', '&');
end

function rmdir_quiet(d)
try, confirm_recursive_rmdir(false); catch, end %#ok<CTCH>
try, rmdir(d, 's'); catch, end %#ok<CTCH>
end
