function old = ul_rng_state(seed_or_state)
%UL_RNG_STATE  Seed rand/randi/randperm the same way in MATLAB and Octave.
%   old = ul_rng_state(seed) seeds the generator and returns the previous
%   state; ul_rng_state(old) restores it.
if exist('OCTAVE_VERSION', 'builtin')
    old = rand('state');
    if isscalar(seed_or_state), rand('state', seed_or_state); randn('state', seed_or_state);
    else, rand('state', seed_or_state); end
else
    old = rng;
    if isnumeric(seed_or_state), rng(seed_or_state, 'twister'); else, rng(seed_or_state); end
end
end
