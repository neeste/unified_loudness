function M = ul_models(dz, zdist, mfb_cfs)
%UL_MODELS  The nine central read-out models of SuppPub3.py (same order).
%   Each element has fields:
%     name, fn (handle fn(s, mfb, p)), bounds (k x 2), k, leib_pidx
%     (1-based index of the parameter refit to Leibold, or 0), need_mfb.
sum_ = @(s) ul_readout_sum(s, dz);
nea = @(s, varargin) ul_readout_nea(s, dz, varargin{:});
dn = @(s, p, sg, ls) ul_readout_dn_eq2(s, dz, zdist, p, sg, ls);
vcn = @(s, varargin) ul_readout_vcn(s, dz, zdist, varargin{:});
mfb = @(s, m, p) ul_apply_mfb(s, m, mfb_cfs, p(1), p(2), p(3));

M = struct('name', {}, 'fn', {}, 'bounds', {}, 'k', {}, 'leib_pidx', {}, 'need_mfb', {});
M(end+1) = mk('M0_Classical_Sum',    @(s, m, p) sum_(s), zeros(0, 2), 0, false);
M(end+1) = mk('M3a_MFB_Only',        @(s, m, p) sum_(mfb(s, m, p)), [0 8; 20 400; -0.8 0.8], 0, true);
M(end+1) = mk('M2a_VCN_SubWBI',      @(s, m, p) vcn(s, p(1), p(2)), [0 0.35; 1.5 50], 1, false);
M(end+1) = mk('M2b_VCN_SubWBI_Sat',  @(s, m, p) vcn(s, p(1), p(2), 10^p(3), 10^p(4)), [0 0.5; 1.5 50; -2 3; 0.5 5], 1, false);
M(end+1) = mk('M1a_NEA_Const',       @(s, m, p) nea(s, p(1)), [0 1.3], 1, false);
M(end+1) = mk('M1b_NEA_CausalGate',  @(s, m, p) nea(s, p(1), p(2), p(3)), [0 1.3; -0.5 4; 0.3 5], 1, false);
M(end+1) = mk('M2c_DivNorm_Eq2',     @(s, m, p) dn(s, p(1), p(2), p(3)), [1 3; 1.5 40; -2 3], 1, false);
M(end+1) = mk('M4b_MFB+DivNorm_Eq2', @(s, m, p) dn(mfb(s, m, p(1:3)), p(4), p(5), p(6)), ...
              [0 8; 20 400; -0.8 0.8; 1 3; 1.5 40; -2 3], 4, true);
M(end+1) = mk('M5_MFB+NEA_Causal',   @(s, m, p) nea(mfb(s, m, p(1:3)), p(4), p(5), p(6)), ...
              [0 8; 20 400; -0.8 0.8; 0 1.3; -0.5 4; 0.3 5], 4, true);
end

function m = mk(name, fn, bounds, leib_pidx, need_mfb)
m.name = name; m.fn = fn; m.bounds = bounds; m.k = size(bounds, 1);
m.leib_pidx = leib_pidx; m.need_mfb = need_mfb;
end
