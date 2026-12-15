function [traj, tproc, rts, hit] = sim_tv_trial_paths(S, i, nTraj, varargin)
% SIM_TV_TRIAL_PATHS  Decision-variable paths of one exported trial, to look at or plot.
%
%   S = load('fit.mat');                      % written by bayes_fpe_fork/sim/export_trials_for_matlab.py
%   [traj, tproc, rts, hit] = sim_tv_trial_paths(S, 1, 200);
%
%   For freeze durations to compare with data use SIM_TV_DATASET: this function shows the accumulator
%   as it is, so it does NOT drop freezes shorter than t_trunc and does not draw the short pool.
%
%   S, i   : struct from the .mat file and the ROW of the trial in it (1-based).
%            S.trial_index_py(i) is that trial's 0-based index in the Python design.
%   nTraj  : number of independent paths to draw for this trial.
%
%   Options (name/value): 'dt_sim' (1e-3), 'seed' ([]), 'process' (1; 2 = second process of a 2P fit),
%                         'dynamics' ('exact_ou'|'euler'), 'crossing' ('bridge'|'endpoint').
%       The defaults match the fitted likelihood. 'euler' + 'endpoint' misses crossings inside a step
%       and ends freezes late, badly so when the start is close to the bound.
%
%   traj  : nSteps x nTraj accumulator state at t = tproc (PROCESS time; add S.rt_shift_delay(i) for
%           the observed axis). NaN after a path crosses; the crossing itself is drawn at the bound.
%   tproc : (1:nSteps)'*dt_sim.      hit : 1 x nTraj first-passage process time, -1 = none.
%   rts   : 1 x nTraj observed RT = hit + delay, -1 = censored (none, or >= censor time).

    p = inputParser;
    addParameter(p, 'dt_sim', 1e-3);
    addParameter(p, 'dynamics', 'exact_ou', @(v) any(strcmp(v, {'exact_ou', 'euler'})));
    addParameter(p, 'crossing', 'bridge', @(v) any(strcmp(v, {'bridge', 'endpoint'})));
    addParameter(p, 'process', 1, @(v) isequal(v, 1) || isequal(v, 2));
    addParameter(p, 'seed', []);
    parse(p, varargin{:});  o = p.Results;
    if ~isempty(o.seed), rng(o.seed); end

    q = tv_trial_params(S);
    one = ones(1, nTraj);
    sig = S.signal(i, :);   dsq = S.diffusion_sq(i, :);
    if o.process == 1
        a = struct('bias', q.bias(i)*one, 'gain', q.gain(i)*one, 'leak', q.leak(i)*one, 'bound', q.bound(i)*one);
        center = q.x0(i);   sd = q.sd(i);
    else
        assert(isfield(S, 'bound_2'), 'sim_tv_trial_paths:oneProcess', 'This fit has one process.');
        a = struct('bias', q.bias2(i)*one, 'gain', q.gain2(i)*one, 'leak', q.leak2(i)*one, 'bound', q.bound2(i)*one);
        center = q.x02(i);  sd = 0;
        if isfield(S, 'signal_2'), sig = S.signal_2(i, :);  dsq = S.diffusion_sq_2(i, :); end
    end
    a.tmax = max(q.censor(i) - q.delay(i), 0)*one;
    a.x0   = tv_draw_starts(center*one, sd*one, double(S.x_min), a.bound);

    k = struct('dt', o.dt_sim, 'x_min', double(S.x_min), 'reflecting', logical(S.reflecting), ...
               'exact', strcmp(o.dynamics, 'exact_ou'), 'bridge', strcmp(o.crossing, 'bridge'));
    [hit, traj] = tv_first_passage(double(sig), double(dsq), one, double(S.solver_dt), a, k);
    tproc = (1:size(traj, 1))' * o.dt_sim;

    rts = -one;
    rts(hit > 0) = hit(hit > 0) + q.delay(i);
    rts(rts >= q.censor(i)) = -1;
end
