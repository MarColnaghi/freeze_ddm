function S = simple_model(varargin)
% SIMPLE_MODEL  Build a model from parameters you type in, to simulate without a fit.
%
%   S = simple_model('bias', 0.8, 'bound', 1);              % plain drift-diffusion, 1 trial
%   rts = sim_tv_dataset(S, 'n_rep', 5000, 'seed', 1);      % 5000 durations, -1 = censored
%   [traj, t] = sim_tv_trial_paths(S, 1, 50, 'seed', 1);    % 50 paths
%
%   dx = (bias + gain*s(t) - leak*x) dt + sigma dW,  ends at the bound.
%
%   Each value is a scalar, or one value per trial (trials with different starts, contact times...).
%
%   'bias' 0, 'gain' 0, 'leak' 0, 'sigma' 1, 'bound' 1
%   'start' 0           start point; or give 'gap' instead: start = bound - gap
%   'start_sd' 0        spread of the start point
%   'delay' 0           added to the first-passage time, s
%   'signal' 0          s(t): scalar, 1 x T (shared by all trials) or nTrials x T. Each sample is held
%                       for signal_dt, and the last one until the end.
%   'signal_dt' 1/60    s per sample
%   't_max' 10.5        end of the observation window, s
%   'censor' t_max      censor time of each trial, s
%   't_trunc' 0         durations at or below this are redrawn, as in the fits
%   'x_min' -Inf        reflecting lower wall (the fits have one, e.g. -3.5); -Inf = none
%   'short_prob' 0, 'short_shape' 1, 'short_scale' 1       Weibull pool of short freezes

    p = inputParser;
    addParameter(p, 'bias', 0);          addParameter(p, 'gain', 0);
    addParameter(p, 'leak', 0);          addParameter(p, 'sigma', 1);
    addParameter(p, 'bound', 1);         addParameter(p, 'start', 0);
    addParameter(p, 'gap', []);          addParameter(p, 'start_sd', 0);
    addParameter(p, 'delay', 0);         addParameter(p, 'signal', 0);
    addParameter(p, 'signal_dt', 1/60);  addParameter(p, 't_max', 10.5);
    addParameter(p, 'censor', []);       addParameter(p, 't_trunc', 0);
    addParameter(p, 'x_min', -Inf);      addParameter(p, 'short_prob', 0);
    addParameter(p, 'short_shape', 1);   addParameter(p, 'short_scale', 1);
    parse(p, varargin{:});  o = p.Results;

    if ~isempty(o.gap)
        assert(ismember('start', p.UsingDefaults), 'simple_model:start', 'Give start or gap, not both.');
        o.start = o.bound(:) - o.gap(:);
    end
    if isempty(o.censor), o.censor = o.t_max; end

    % number of trials = the longest per-trial input
    v = {o.bias, o.gain, o.leak, o.sigma, o.bound, o.start, o.start_sd, o.delay, o.censor, ...
         o.short_prob, o.short_shape, o.short_scale};
    n = max([cellfun(@numel, v), size(o.signal, 1)]);
    sig = o.signal;
    if size(sig, 1) == 1, sig = repmat(sig, n, 1); end
    assert(size(sig, 1) == n, 'simple_model:size', 'signal has %d rows for %d trials.', size(sig, 1), n);

    hold_steps = 6;                             % 1/360 s grid at 60 Hz, as in the exported fits
    S = struct('format_version', 2, 'model_code', 'simple_model');
    S.signal        = repelem(double(sig), 1, hold_steps);
    S.solver_dt     = o.signal_dt / hold_steps;
    S.diffusion_sq  = each(o.sigma).^2;
    S.bias          = each(o.bias);             S.gain          = each(o.gain);
    S.leak          = each(o.leak);             S.bound         = each(o.bound);
    S.initial_value = each(o.start);            S.initial_sd    = each(o.start_sd);
    S.rt_shift_delay = each(o.delay);           S.censor_times  = min(each(o.censor), o.t_max);
    S.short_prob    = each(o.short_prob);       S.short_shape   = each(o.short_shape);
    S.short_scale   = each(o.short_scale);
    S.x_min = o.x_min;   S.reflecting = 1;   S.t_trunc = o.t_trunc;   S.t_max = o.t_max;
    assert(all(S.initial_value < S.bound), 'simple_model:start', 'The start must be below the bound.');

    function c = each(x)
        c = double(x(:));
        if isscalar(c), c = repmat(c, n, 1); end
        assert(numel(c) == n, 'simple_model:size', 'An input has %d values for %d trials.', numel(c), n);
    end
end
