function C = ul_setup_context(peri, emp)
%UL_SETUP_CONTEXT  Constants shared by the benchmark (port of the set-up in main()).
C.peri = peri;
C.FS_ENV = peri.fs_env;
C.cfs = peri.cfs; C.z_ch = peri.z_ch; C.dz = peri.dz;
C.FREQS_8 = emp.freqs_all(1:8);
C.L_EVAL = emp.levels_eval;
C.L_TONE_GRID = -10:5:120;
C.SS_START = floor(0.12 * C.FS_ENV);          % Python int(): 480 (0-based)
C.SS_END = floor(0.38 * C.FS_ENV);            % 1520 (exclusive)
C.N_SS = C.SS_END - C.SS_START;
C.MOD_FREQS = (0:floor(C.N_SS/2)) * C.FS_ENV / C.N_SS;   % rfftfreq
n = 0:C.N_SS-1;
C.SS_WIN = 0.5 - 0.5 * cos(2*pi*n / (C.N_SS - 1));        % numpy.hanning (not MATLAB hanning)
C.PARSEVAL_DEN = C.N_SS * sum(C.SS_WIN .^ 2);
C.Z_DIST = abs(bsxfun(@minus, C.z_ch(:), C.z_ch(:).'));

% 12-band modulation filterbank, f_m = 5..1000 Hz, Q = 1.5 (used by M3a, M4b, M5)
C.MFB_CFS = [5 10 16 25 40 64 100 160 250 400 640 1000];
F = C.MOD_FREQS;
C.MFB_MAT = zeros(numel(C.MFB_CFS), numel(F));
for im = 1:numel(C.MFB_CFS)
    fm = C.MFB_CFS(im); bw = fm / 1.5;
    H2 = 1 ./ (1 + ((F.^2 - fm^2) ./ (max(F, 1e-6) * bw)) .^ 2);
    H2(1) = 0;
    C.MFB_MAT(im, :) = H2;
end
C.MFB_MAT = C.MFB_MAT / max(max(sum(C.MFB_MAT, 1)), 1);

C.ALL_K = {'BT_qoct', 'BT_1oct', 'UW_qoct', 'UW_1oct', 'UW_20Hz', 'UW_100Hz'};
C.BT_K = {'BT_qoct', 'BT_1oct'};
C.UW_K = {'UW_qoct', 'UW_1oct', 'UW_20Hz', 'UW_100Hz'};
T.BT_qoct = emp.bt_ddb_qoct(1:8, :);
T.BT_1oct = emp.bt_ddb_1oct(1:8, :);
T.UW_qoct = emp.uw_ddb(1:8, :, 1);
T.UW_1oct = emp.uw_ddb(1:8, :, 2);
T.UW_20Hz = emp.uw_ddb(1:8, :, 3);
T.UW_100Hz = emp.uw_ddb(1:8, :, 4);
C.TARGETS_8 = T;
SE.BT_1oct = emp.bt_se_1oct(1:8, :);
SE.UW_qoct = emp.uw_ddb_se(1:8, :, 1);
SE.UW_1oct = emp.uw_ddb_se(1:8, :, 2);
SE.UW_20Hz = emp.uw_ddb_se(1:8, :, 3);
SE.UW_100Hz = emp.uw_ddb_se(1:8, :, 4);
C.SE_8 = SE;
C.TONE_SONES_8 = emp.bt_sones_tone(1:8, :);
C.LEIB_BW = emp.leib_bw; C.LEIB_DDB = emp.leib_ddb;

u_raw = log10(C.cfs / 1000);
C.u_clamp8 = min(max(u_raw, log10(0.25)), log10(4));
C.env_tone_mean_8 = mean(peri.env_tone(1:8, :, C.SS_START+1:C.SS_END), 3);   % 8 x 60
C.bounds_13 = [-0.5 0.5; -0.8 0.8; -1 1; -1 1; 0.5 1.5; -0.3 0.3; 0.002 0.04; ...
               -0.01 0.01; -3e-5 -1e-7; -1e-5 1e-5; 0.15 0.70; 0 2.5; -3 2];
C.models = ul_models(C.dz, C.Z_DIST, C.MFB_CFS);
end
