function [rts, info] = sim_tv_dataset(S, varargin)
% SIM_TV_DATASET  Simulate the freeze durations of a fitted model, trial by trial.
%
%   S   = load('fit.mat');                              % written by bayes_fpe_fork/sim/export_trials_for_matlab.py
%   rts = sim_tv_dataset(S, 'n_rep', 10, 'seed', 1);    % nTrials x 10
%
%   Row i is trial i of the fit, with its own signal, parameters and censor time, so a column is one
%   synthetic copy of the whole dataset. Compare it with S.real_rts. Same process as _simulate in
%   bayes_fpe_fork/sim/tv_generate.py:
%     1. with probability short_prob the freeze comes from the Weibull short pool; otherwise it is a
%        first passage of process 1 (probability pmix) or process 2, after a fresh start draw;
%     2. it is censored at the trial's censor time (coded -1);
%     3. a freeze that ends at or before t_trunc is thrown away and redrawn from step 1, because the
%        fit only sees freezes longer than t_trunc.
%
%   Options (name/value)
%     'n_rep'     1       synthetic datasets to draw
%     'seed'      []      rng seed
%     'dt_sim'    1e-3    simulation step, s
%     'trials'    []      rows to simulate (default all)
%     't_trunc'   []      override the fit's truncation; 0 keeps every freeze
%     'max_draws' 4096    draws per freeze before giving up on reaching t_trunc
%     'chunk'     20000   paths integrated at once (memory against speed)
%     'dynamics'  'exact_ou' | 'euler',   'crossing'  'bridge' | 'endpoint'
%
%   rts  : nTrials x n_rep observed freeze durations in seconds, -1 = censored.
%   info : struct with frac_below_trunc (share of FIRST draws at or below t_trunc) and n_still_below
%          (freezes that never passed t_trunc, left as drawn; a warning is given when not 0).

    p = inputParser;
    addParameter(p, 'n_rep', 1);
    addParameter(p, 'seed', []);
    addParameter(p, 'dt_sim', 1e-3);
    addParameter(p, 'trials', []);
    addParameter(p, 't_trunc', []);
    addParameter(p, 'max_draws', 4096);
    addParameter(p, 'chunk', 20000);
    addParameter(p, 'dynamics', 'exact_ou', @(v) any(strcmp(v, {'exact_ou', 'euler'})));
    addParameter(p, 'crossing', 'bridge', @(v) any(strcmp(v, {'bridge', 'endpoint'})));
    parse(p, varargin{:});  o = p.Results;
    if ~isfield(S, 'format_version') || double(S.format_version) < 2
        error('sim_tv_dataset:oldExport', ['This .mat comes from the old exporter, which left out the start ' ...
              'spread, the short pool and the second process. Export the fit again.']);
    end
    if ~isempty(o.seed), rng(o.seed); end

    q = tv_trial_params(S);
    xmin = double(S.x_min);
    trunc = o.t_trunc;    if isempty(trunc), trunc = double(S.t_trunc); end
    trials = o.trials;    if isempty(trials), trials = 1:size(S.signal, 1); end
    trials = trials(:).';
    k = struct('dt', o.dt_sim, 'x_min', xmin, 'reflecting', logical(S.reflecting), ...
               'exact', strcmp(o.dynamics, 'exact_ou'), 'bridge', strcmp(o.crossing, 'bridge'));

    trialOf = repmat(trials, 1, o.n_rep);           % the trial behind each freeze
    out = draw(trialOf);
    below = find(out > 0 & out <= trunc);
    info.frac_below_trunc = numel(below) / numel(out);

    % Redraw the truncated ones. Late on only a few are left, so give each several candidates at once
    % and keep the first that passes: the same distribution as redrawing one at a time.
    used = 1;
    while ~isempty(below) && used < o.max_draws
        m   = min([max(1, floor(o.chunk / numel(below))), 64, o.max_draws - used]);
        c   = reshape(draw(repmat(trialOf(below), 1, m)), numel(below), m);
        ok  = ~(c > 0 & c <= trunc);
        [found, first] = max(double(ok), [], 2);
        hitrow = find(found);
        out(below(hitrow)) = c(sub2ind(size(c), hitrow, first(hitrow)));
        below(hitrow) = [];
        used = used + m;
    end
    info.n_still_below = numel(below);
    if ~isempty(below)
        warning('sim_tv_dataset:stillBelow', '%d freezes still end before t_trunc after %d draws.', numel(below), used);
    end
    rts = reshape(out, numel(trials), o.n_rep);

    function T = draw(idx)
        T = -ones(1, numel(idx));
        pool = false(1, numel(idx));
        if any(q.short_prob > 0), pool = rand(1, numel(idx)) < q.short_prob(idx); end
        j = idx(pool);
        if ~isempty(j)                          % on the observed time: no delay, no signal
            d = q.short_scale(j) .* (-log(rand(1, numel(j)))) .^ (1 ./ max(q.short_shape(j), 1e-3));
            d(d >= min(q.censor(j), double(S.t_max))) = -1;
            T(pool) = d;
        end
        isOne = true(1, numel(idx));
        if any(q.pmix < 1), isOne = rand(1, numel(idx)) < q.pmix(idx); end
        T = passages(T, idx, find(~pool & isOne), 1);
        T = passages(T, idx, find(~pool & ~isOne), 2);
    end

    function T = passages(T, idx, sel, process)
        sig = S.signal;   dsq = S.diffusion_sq;
        if process == 2 && isfield(S, 'signal_2'), sig = S.signal_2;  dsq = S.diffusion_sq_2; end
        for lo = 1:o.chunk:numel(sel)
            at = sel(lo:min(lo + o.chunk - 1, numel(sel)));
            j  = idx(at);
            if process == 1
                a = struct('bias', q.bias(j), 'gain', q.gain(j), 'leak', q.leak(j), 'bound', q.bound(j));
                a.x0 = tv_draw_starts(q.x0(j), q.sd(j), xmin, a.bound);
            else
                a = struct('bias', q.bias2(j), 'gain', q.gain2(j), 'leak', q.leak2(j), 'bound', q.bound2(j));
                a.x0 = tv_draw_starts(q.x02(j), 0*j, xmin, a.bound);
            end
            a.tmax = max(q.censor(j) - q.delay(j), 0);
            h = tv_first_passage(sig, dsq, j, double(S.solver_dt), a, k);
            t = -ones(1, numel(j));
            t(h > 0) = h(h > 0) + q.delay(j(h > 0));
            t(t >= q.censor(j)) = -1;
            T(at) = t;
        end
    end
end
