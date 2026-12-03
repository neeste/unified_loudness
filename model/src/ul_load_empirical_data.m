function emp = ul_load_empirical_data(xlsx_path)
%UL_LOAD_EMPIRICAL_DATA  BTNRH, UW SAM and Leibold et al. (2007) data from SuppPub2.xlsx.
%   Port of load_empirical_data_from_xlsx() in SuppPub3.py. Arrays are
%   indexed (frequency, level[, condition]) with frequencies
%   250..8000 Hz (10) and levels 30..100 dB SPL (8).

freqs_all = [250 500 750 1000 1500 2000 3000 4000 6000 8000];
levels_eval = 30:10:100;
emp.freqs_all = freqs_all;
emp.levels_eval = levels_eval;

nanmat = nan(10, 8);
emp.bt_sones_tone = nanmat; emp.bt_cu_tone = nanmat;
emp.bt_ddb_qoct = nanmat; emp.bt_ddb_1oct = nanmat; emp.bt_se_1oct = nanmat;
emp.uw_cu_tone = nanmat;
emp.uw_ddb = nan(10, 8, 4); emp.uw_ddb_se = nan(10, 8, 4);

R = ul_read_xlsx_sheet(xlsx_path, 'BTNRH_NH_LoudnessGrowth');
for r = R
    [fi, li] = fl_index(r.Freq_Hz, r.Level_dB_SPL, freqs_all, levels_eval);
    if fi && li
        if isnumeric(r.Tone_Sones) && ~isempty(r.Tone_Sones), emp.bt_sones_tone(fi, li) = r.Tone_Sones; end
        if isnumeric(r.Tone_CU) && ~isempty(r.Tone_CU), emp.bt_cu_tone(fi, li) = r.Tone_CU; end
    end
end

R = ul_read_xlsx_sheet(xlsx_path, 'BTNRH_NH_BandwidthMaps');
for r = R
    [fi, li] = fl_index(r.Freq_Hz, r.Level_dB_SPL, freqs_all, levels_eval);
    if fi && li
        emp.bt_ddb_qoct(fi, li) = num_or_nan(r.BT_QOct_Noise_dB);
        emp.bt_ddb_1oct(fi, li) = num_or_nan(r.BT_OneOct_Noise_dB);
        emp.bt_se_1oct(fi, li)  = num_or_nan(r.BT_OneOct_SE_dB);
    end
end

uw_cols = {'UW_SAM_QOct_dB', 'UW_SAM_QOct_SE'; 'UW_SAM_1Oct_dB', 'UW_SAM_1Oct_SE'; ...
           'UW_SAM_20Hz_dB', 'UW_SAM_20Hz_SE'; 'UW_SAM_100Hz_dB', 'UW_SAM_100Hz_SE'};
R = ul_read_xlsx_sheet(xlsx_path, 'UW_NH_SAM_Maps');
for r = R
    [fi, li] = fl_index(r.Freq_Hz, r.Level_dB_SPL, freqs_all, levels_eval);
    if fi && li
        emp.uw_cu_tone(fi, li) = num_or_nan(r.UW_Tone_CU);
        for ic = 1:4
            emp.uw_ddb(fi, li, ic) = num_or_nan(r.(uw_cols{ic, 1}));
            emp.uw_ddb_se(fi, li, ic) = num_or_nan(r.(uw_cols{ic, 2}));
        end
    end
end

R = ul_read_xlsx_sheet(xlsx_path, 'Leibold2007_Matching');
emp.leib_bw = arrayfun(@(r) double(r.Bandwidth_Hz), R);
emp.leib_ddb = arrayfun(@(r) double(r.Influence_of_BW_dB), R);
end

function [fi, li] = fl_index(f, L, freqs, levels)
fi = 0; li = 0;
if ~isnumeric(f) || isempty(f) || ~isnumeric(L) || isempty(L), return; end
k = find(freqs == round(f), 1); if ~isempty(k), fi = k; end
k = find(levels == round(L), 1); if ~isempty(k), li = k; end
end

function v = num_or_nan(x)
% Python: "if row[c] is not None: arr = float(row[c])". A cell that holds
% the text "nan" would be read as NaN there too.
if isempty(x), v = NaN; elseif isnumeric(x), v = double(x); else, v = str2double(x); end
end
