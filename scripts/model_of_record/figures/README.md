# Draft 14 figures (PLT), model of record

Render on the Mac (PLT 5.16) in a scratch folder:

    python3 make_plt_fig1.py; python3 make_plt_figs.py; python3 make_plt_fig8.py; python3 make_plt_figS1.py
    for f in fig1_model fig2_cls fig3_mbld fig4_duration fig5_id fig6_am_train fig7_am_heldout fig8_mechanism figS1_cls_freq; do
      plt -m8 $f.plt | python3 tools/crop_svg.py /dev/stdin $f.svg && python3 tools/svg_to_pdf.py $f.svg $f pt=11; done
    cat plt.log

Draft 14, after STN noted that the axes had no tick marks:
- PLT's xint/yint is the number of equal tick intervals from min to max. xannot/yannot only place labels. Earlier
  drafts set xint=1 : yint=1, so every frame (Figs. 2 to 8 and S1) had ticks only at its corners.
- frame() now sets xint/yint to the interval count when the annotated values fall on an equal grid from min to
  max (Fig. 2 y, Fig. 4, Fig. 8, S1 y, some y axes of Figs. 3, 5, 6). Otherwise (log axes, offset grids) it draws
  inward ticks itself at each annotated value, bare ticks included, on both sides of the frame, 0.047 in long
  (PLT's default length) at the frame's printed weight.

Draft 13, after STN's measurements of the Draft 12 renders:
- PLT scales weight and symbol size with the mean frame side: printed pt = 0.194 x pltlwt x (xlen + ylen)/2
  (fits all nine figures within 1%). lwt_for, axlwt_for and sym_for use that rule (PT_PER 0.194).
- Frames print 1.5 times as heavy as lines of equal nominal weight, so axlwt = pltlwt/1.5: frames and curves
  both 0.75 pt (LINE_PT). Set AX_FACTOR or call axlwt_for with another pt for heavier frames.
- Fig. 3(b) zero line 0.55 pt. Symbols: symsiz 1.0 at a 2.1-in mean side (Figs. 3 to 5), scaled for the rest.
- Fig. 8: bottom y label of each panel blank (it met the 0.1-kHz label). Fig. 5(c): duration axis in ms (2, 10, 100,
  1000), so the y "0" is kept.
  check() now pads label boxes by 0.025 in and compares a frame's x and y tick labels with each other.
- Fig. 1: pltlwt from the mean side of its frame.

Draft 12, after STN's review of the Draft 11 renders:
- Line weights: PLT scales pltlwt, axlwt and symsiz with the frame. From the Draft 11 renders, printed pt is about
  0.20 x pltlwt x min(frame width, height). plt_common.py now sets pltlwt and axlwt per frame for 0.75 pt printed
  (LINE_PT), and symsiz so that symbols print at the Draft 11 size of Figs. 3 to 5 in every figure. Fig. 3(b) zero
  line 0.4 pt. Fig. 1 uses the same rule for its 7.2-in frame (pltlwt 0.52 instead of 1.5).
  Please measure again: if any figure is off, change PT_PER.
- Fig. 1: "DN across CF (Eq. 3)" and "intensity JND", so no word is broken.
- Fig. 6(a): 1000 Hz is a bare tick. Fig. 7(a): title "(a) broadband" (the caption names the study).
- Fig. 8: make_plt_fig8.py here, with plt_common.py (data/mech.json from adaptation-test/draft8/).

Draft 11, after STN's review of the Draft 10 renders:
- plt_common.py: every non-solid line is drawn as separate solid pieces (Fig. 8 routine), so dashes stay dashes.
  Line types: 0 solid, 2 dashed, 4 dash-dot. No dotted lines. Per-series line weight (Fig. 3b zero line, 0.5).
  Titles can sit at any corner (title_pos). overlay() adds headings outside the frames in page inches.
  write() runs check(): it estimates label extents (0.10 in per character at lettering 0.12, from the Draft 10
  Fig. 1 render) and reports y labels longer than their frame, titles that meet data or model lines, labels that
  overlap frames or each other, and the plot extent. All eight files report 0 issues.
- Fig. 1: shared box is the neural-excitation pattern (rate per CF); 5-ms lowpass (loudness channel) feeds loudness
  and the fiber groups; 300-Hz lowpass on the AM branch; "compression (Eq. 1)"; box lines at most 11 characters;
  plot extent 7.93 in, about 6.7 in rendered (scale 7.62/9.07 from the Draft 10 render).
- Fig. 2: frames 1.75 in high, y label "level diff. (dB)".
- Fig. 3: (b) moved right (gap 0.95 in), y label "model-data (dB)"; x labels at 50, 200, 500, 2000 Hz only;
  zero line solid and thin.
- Fig. 4: x labels "200-ms tone (dB SPL)" and "shorter tone (dB SPL)"; gap widened.
- Fig. 5: right column moved right (gap 0.95 in); (d) y axis to 2.5, numbered 0 to 2; dash-dot third line type.
- Fig. 6: x label "mod. freq. (Hz)", y label "20 log m (dB)" on (a) and (d) only; (e) has its own y axis
  ("masking (dB)", 0 to 25) after a 0.95-in gap, title top left; shorter titles.
- Fig. 7: frames 2.1 in, title "(a) Shen, Richards", same short labels; Dau et al. (1997b) dashed.
- Fig. S1: 0.75-in frames, y -8 to 8, symbols 1.5, rows 0.30 in apart; frequency headings above the columns
  ("4 kHz" once); stimulus headings at the right; one y label (on the third row) and one x label.

Model curves in Figs. 5c and 5d include the per-study factors of the model of record (kF 0.765, kV 1.178).
