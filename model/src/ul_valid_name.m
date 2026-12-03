function fn = ul_valid_name(s)
%UL_VALID_NAME  Field name from a header string (same rule in MATLAB and Octave).
fn = regexprep(s, '[^A-Za-z0-9_]', '_');
if isempty(fn) || ~isletter(fn(1)), fn = ['x', fn]; end
fn = fn(1:min(end, 63));
end
