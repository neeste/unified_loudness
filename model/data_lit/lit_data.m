function D = lit_data()
%LIT_DATA  Digitized literature data used in validation steps 2 to 5.
%   Digitized on 2026-11-30 from open-access PDFs (see README_digitization.md
%   and the CSVs on the Mac in ~/unified-loudness-matlab-run/data_lit):
%   vector figures in Jepsen, Ewert and Dau (2008) JASA 124:422 (+/-0.02 dB),
%   scanned figures in Dau et al. (1997a,b) (+/-0.1 to 0.5 dB).
%
%   D.viemeister : broadband TMTF, Viemeister (1979) via Jepsen 2008 Fig. 8D.
%                  Noise 1-6000 Hz, 77 dB SPL, 800 ms, 150-ms ramps, no level compensation.
%   D.dau97a_nb  : narrowband-carrier TMTFs, Dau 1997a means via Jepsen 2008 Fig. 8A-C.
%                  5-kHz centre, 65 dB SPL, 1 s, 200-ms ramps, equal power per interval;
%                  314-Hz band filtered after modulation, 3 and 31 Hz not.
%   D.dau97a_fig9: masking (dB) of AM by a 90-210 Hz harmonic modulation complex,
%                  Dau 1997a Fig. 9; 5-kHz tone, 65 dB SPL, 400 ms, 20-ms ramps,
%                  components 3-7 of 30 Hz, each m = 0.16, random phases.
%   D.houtgast89 : masked thresholds, Houtgast (1989) via Dau 1997b Fig. 6 (masker depth not stated there).
%   D.dau97b_dur : TMTF versus signal duration, Dau 1997b Fig. 9 (subjects TD, AS).
%   D.houtsma80  : intensity JNDs, Houtsma et al. (1980) via Jepsen 2008 Fig. 3.
%                  1-kHz tone 800 ms (125-ms ramps); broadband noise 500 ms (50-ms ramps).
%   D.tin_dur    : 2-kHz tone in noise versus duration, Jepsen 2008 Fig. 4 (4-subject mean).
%                  Tone 2.5-ms ramps centred in noise 0.02-5 kHz, 65 dB SPL, 500 ms.
D.viemeister.fm  = [4 8 16 32 64 125 250 500 1000];
D.viemeister.thr = [-24.99 -24.99 -24.00 -22.99 -20.01 -17.00 -13.99 -11.99 -9.00];

D.dau97a_nb.fm = [3 5 7 10 20 30 50 100];
D.dau97a_nb.bw = [3 31 314];
D.dau97a_nb.thr = [ -6.98 -18.01 -22.99 -26.00 -28.00 -28.00 -29.01 -30.00; ...
                    -9.00  -6.98  -7.99  -6.98  -9.00  -9.99 -13.99 -22.01; ...
                   -15.00 -17.00 -17.00 -15.00 -13.99 -13.00 -11.99  -9.00];

D.dau97a_fig9.fm = [20 25 30 40 50 60 70 80 90 100 110 120];
D.dau97a_fig9.TD = [6.01 6.51 7.51 7.01 7.51 8.50 12.00 11.01 14.50 15.25 15.50 16.00];
D.dau97a_fig9.JV = [5.01 6.02 7.01 7.50 7.52 8.77 10.51 11.00 15.75 13.25 15.99 17.00];
D.dau97a_fig9.mean = (D.dau97a_fig9.TD + D.dau97a_fig9.JV) / 2;

D.houtgast89.unmasked = [2 -20.37; 4 -21.62; 8 -19.60; 16 -15.93; 32 -14.86; 64 -10.90];
D.houtgast89.m4  = [2 -12.84; 3 -7.85; 4 -4.33; 6 -8.78; 8 -12.31; 12 -13.33];
D.houtgast89.m8  = [3 -12.98; 4 -11.99; 6 -9.00; 8 -2.95; 12 -7.97; 16 -11.47; 24 -11.47];
D.houtgast89.m16 = [6 -17.63; 8 -14.63; 12 -9.60; 16 -5.13; 24 -7.12; 32 -8.14; 48 -9.14];

D.dau97b_dur.TD400 = [2.5 -18.99; 5 -22.51; 10 -23.54; 20 -21.52; 40 -21.48; 80 -20.02; 160 -17.25; 320 -13.47; 640 -8.47];
D.dau97b_dur.TD50  = [20 -16.29; 40 -15.24; 80 -13.96; 160 -10.93; 320 -7.42; 640 -3.49];

D.houtsma80.L = [20 30 40 50 60 70];
D.houtsma80.tone  = [1.10 1.20 1.10 0.80 0.60 0.50];
D.houtsma80.noise = [0.75 0.60 0.60 0.60 0.75 0.80];

D.tin_dur.dur_ms = [5 15 20 35 50 100 200];
D.tin_dur.thr = [67.85 59.34 57.91 55.09 54.05 51.93 50.12];

% Loudness versus duration: Buus, Florentine and Poulsen (1999) JASA 105:3464, Fig. 8 bottom,
% normal-hearing mean (7 listeners, 18 functions, 0.5/1/4 kHz pooled). delta = L(5 ms) - L(200 ms)
% at equal loudness versus the SPL of the 200-ms tone. Tones: 5-ms ERD = 6.67-ms raised-cosine rise
% and fall; 200-ms ERD = 195-ms steady state with 6.67-ms ramps. Traced curve, about +/-0.2 dB.
D.buus99.L = 16:2:98;
D.buus99.delta = [12.18 13.43 14.77 16.12 17.41 18.63 19.72 20.67 21.53 22.21 22.76 23.21 23.53 23.76 ...
    23.94 24.05 24.06 24.05 24.00 23.91 23.76 23.60 23.38 23.12 22.85 22.54 22.18 21.77 21.37 20.86 ...
    20.37 19.83 19.26 18.63 18.01 17.31 16.62 15.97 15.20 14.36 13.81 13.02];

% Florentine, Buus and Poulsen (1996) measured summary functions for 1-kHz tones, replotted as the
% thin lines of Buus et al. (1997) Fig. 7. delta = L(short) - L(long) at equal loudness versus the
% SPL of the SHORTER tone. Digitized every 5 dB, about +/-0.15 dB.
D.flor96.L530 = 20:5:95;
D.flor96.d530 = [7.55 7.40 7.56 8.08 8.72 9.20 9.38 9.21 8.76 8.18 7.62 7.19 6.90 6.66 6.29 5.72];
D.flor96.L30200 = 15:5:95;
D.flor96.d30200 = [4.21 4.18 4.47 5.02 5.70 6.38 6.91 7.19 7.17 6.84 6.30 5.62 4.96 4.49 4.29 4.45 4.87];
end
