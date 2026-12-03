function P = uni_params(varargin)
%UNI_PARAMS  Default parameters of the unified loudness DV model (stages 4 to 6).
%   P = uni_params('name', value, ...) overrides defaults.
%   Stage 4a  tau0    : loudness-channel lowpass time constant (s)
%             l_read  : 'max' (peak of pooled short-term loudness) or 'mean'
%   Stage 4b  mod_cfs : modulation channel centre frequencies (Hz), Q = 1
%             mod_Q   : resonator quality factor
%             env_lp  : envelope lowpass before the modulation channels (Hz)
%             cf_ratio: channels with fm > CF/cf_ratio are excluded
%   Stage 5   w0, wm  : NEA weights for the loudness and modulation channels
%   Stage 6   sigma0, sigmam : internal noise SD (natural-log units)
P.tau0 = 0.100;
P.tau_pre = 0;           % intensity integration before Eq. 1 (s); 0 = none
P.adapt_g = 0;           % adaptation overshoot gain (onset/steady ratio minus 1); 0 = none
P.tau_a = 0.050;         % adaptation time constant (s)
P.l_read = 'max';
% Version 8 default: channels to 256 Hz, 300-Hz envelope lowpass, highpass at fm/2 (training fit
% 2.63 dB). Channels above about 150 Hz stand for a small population of high-BMF IC units.
% Version 7 and earlier scripts used mod_cfs = [4 ... 128], env_lp = 150 (set them to reproduce).
% Adaptation on the MFB branch (mfb_diff_vnorm, mfb_adapt_g, mfb_dau_loops) is off by default.
P.mod_cfs = [4 8 16 32 64 128 256];
P.mod_Q = 1;
P.env_lp = 300;
P.mod_hp_ratio = 0.5;
P.cf_ratio = 4;
% Stage 5 loudness pooling (Version 12 default, 2026-12-02): local divisive normalization at every
% time sample (JASA EL Eq. 3 applied to the loudness channel L0; fitted to CLS on the v14 periphery,
% 1.69 dB). l_pool = 'nea' restores Eq. 2 (NEA with weight w0; CLS 1.64 dB with w0 = 0.693).
P.l_pool = 'dn';
P.dn_p = 2.117;          % normalization exponent p
P.dn_sigma = 3.51;       % Gaussian pooling SD (ERB)
P.dn_log_s0 = 0.592;     % log10 semi-saturation s0 (rate units)
% Intensity discrimination (Version 12 default, 2026-12-02): Poisson spike-count noise on two fiber
% groups per CF passed through the same DN (uni_id_poisson). id_read = 'sat2' gives the groups without DN.
% CLS response variance is a separate category-criterion model and does not use these parameters.
P.id_read = 'dng';
P.id_dng = [1947.7 0.074 1.0083 0.0050];    % [c Tm(s) Asat w], DN on the groups at every sample, with spontaneous rate
P.id_time = 'sample';     % 'sample': DN per time sample (inputs 60 x nt x ntok); 'mean': on window means
P.id_dng_mean = [1344.7 0.1056 1.0083 0.0050]; % same, DN applied to window means (exact only for steady stimuli)
P.id_spont = 0.1;        % spontaneous rate added to A (rate units); sets the threshold in quiet (2.2 dB SPL at 1 kHz)
P.id_sat2 = [169.41 0.12124 2.0703 0.010648]; % [c Tm(s) Asat w], step-3 joint set
P.w0 = 0.619;
P.wm = 0.619;
P.sigma0 = 0.1;
P.sigmam = 0.5;
P.mod_floor = 1e-4;     % floor on normalized modulation power (prevents log(0))
for i = 1:2:numel(varargin), P.(varargin{i}) = varargin{i+1}; end
end
