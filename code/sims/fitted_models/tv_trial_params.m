function q = tv_trial_params(S)
% TV_TRIAL_PARAMS  Per-trial parameters of an exported .mat, as 1 x nTrials vectors.
%
%   Fills in the "off" value of anything an older export did not write (no start spread, no short
%   pool, one process).

    n = size(S.signal, 1);
    q.bias  = vec('bias', 0);            q.gain  = vec('gain', 0);
    q.leak  = vec('leak', 0);            q.bound = vec('bound', NaN);
    q.x0    = vec('initial_value', 0);   q.sd    = vec('initial_sd', 0);
    q.delay = vec('rt_shift_delay', 0);  q.censor = vec('censor_times', NaN);
    q.pmix  = vec('pmix', 1);            % share of process 1; 1 = one process
    q.bias2 = vec('bias_2', 0);          q.gain2 = vec('gain_2', 0);
    q.leak2 = vec('leak_2', 0);          q.bound2 = vec('bound_2', NaN);
    q.x02   = vec('initial_value_2', 0);
    q.short_prob  = vec('short_prob', 0);
    q.short_shape = vec('short_shape', 1);
    q.short_scale = vec('short_scale', 1);

    function v = vec(name, default)
        if isfield(S, name) && ~isempty(S.(name)), v = double(S.(name)(:)).'; else, v = default; end
        if isscalar(v), v = v*ones(1, n); end
        assert(numel(v) == n, 'tv_trial_params:size', '%s has %d values for %d trials.', name, numel(v), n);
    end
end
