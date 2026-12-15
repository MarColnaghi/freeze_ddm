function ok = test_matlab_vs_python(matFile, varargin)
% TEST_MATLAB_VS_PYTHON  Check that MATLAB simulates a fitted model as Python does.
%
%   ok = test_matlab_vs_python('fit.mat')                    % a few minutes
%   ok = test_matlab_vs_python('fit.mat', 'n_rep', 2, 'n_ref', 10000)     % quicker, less sensitive
%
%   Run it once for every .mat you export, before using it. The file carries the two answers:
%
%   (1) ref_cdf: the exact distribution for a few trials, from a fine Fokker-Planck solution
%       (bayes_fpe_fork/sim/reference_first_passage.py). It does not use any simulator, so it would also catch a
%       mistake that the MATLAB and Python simulators share.
%   (2) py_rts: whole synthetic datasets drawn by the Python simulator with the same parameters.
%       Checked per loom speed: share censored, and distribution of the recorded freezes.
%
%   Tolerances are the sampling error at about p = 0.001 per check; (1) also allows 0.01 for the 1 ms step.

    p = inputParser;
    addParameter(p, 'n_rep', 5);
    addParameter(p, 'n_ref', 50000);
    addParameter(p, 'seed', 1);
    parse(p, varargin{:});  o = p.Results;
    addpath(fileparts(mfilename('fullpath')));
    S = load(matFile);
    nFail = 0;
    fprintf('\n%s\n%d trials, t_trunc %.3g s\n', S.model_code, size(S.signal, 1), S.t_trunc);

    % ---- (1) against the exact distribution: no contact censoring, no truncation -----------------
    fprintf('\n(1) MATLAB vs exact distribution, %d freezes per trial\n', o.n_ref);
    fprintf('    %6s %6s %12s %12s %16s\n', 'row', 'loom', 'all freezes', 'allowed', 'after t_trunc');
    t = S.ref_t(:).';
    R = S;   R.censor_times = S.t_max * ones(1, size(S.signal, 1));
    for r = 1:numel(S.ref_rows)
        i = S.ref_rows(r);
        T = sim_tv_dataset(R, 'trials', i, 'n_rep', o.n_ref, 't_trunc', 0, 'seed', o.seed + r);
        F = S.ref_cdf(r, :);                    M = ecdf_on(T, t);
        gap = max(abs(M - F));                  tol = 1.95/sqrt(o.n_ref) + 0.01;
        late = t >= S.t_trunc;
        F0 = interp1(t, F, S.t_trunc);          M0 = ecdf_on(T, S.t_trunc);
        gapLate = max(abs((M(late) - M0)/(1 - M0) - (F(late) - F0)/(1 - F0)));
        tolLate = 1.95/sqrt(max(o.n_ref*(1 - F0), 1)) + 0.01;
        pass = gap < tol && gapLate < tolLate;  nFail = nFail + ~pass;
        fprintf('    %6d %6g %12.4f %12.4f %8.4f / %.4f  %s\n', i, S.sloom(i), gap, tol, gapLate, tolLate, word(pass));
    end

    % ---- (2) against the Python simulator: the dataset as it is fitted ---------------------------
    if isfield(S, 'py_rts') && ~isempty(S.py_rts)
        fprintf('\n(2) MATLAB vs Python simulator, %d and %d synthetic datasets\n', o.n_rep, size(S.py_rts, 2));
        [M, info] = sim_tv_dataset(S, 'n_rep', o.n_rep, 'seed', o.seed);
        fprintf('    first draws at or below t_trunc: MATLAB %.4f, Python %.4f\n', info.frac_below_trunc, S.py_frac_below_trunc);
        fprintf('    %6s %21s %17s %19s %9s\n', 'loom', 'censored (M / P)', 'median (M / P)', 'CDF gap / allowed', '');
        for lev = unique(S.sloom(:)).'
            row = S.sloom(:) == lev;
            a = M(row, :);   a = a(:);          b = S.py_rts(row, :);   b = b(:);
            ca = mean(a < 0);  cb = mean(b < 0);  c = (sum(a < 0) + sum(b < 0)) / (numel(a) + numel(b));
            seC = sqrt(max(c*(1 - c), 1e-6) * (1/numel(a) + 1/numel(b)));
            ao = a(a > 0);   bo = b(b > 0);
            gap = max(abs(ecdf_on(ao, t) - ecdf_on(bo, t)));
            tol = 1.95 * sqrt(1/numel(ao) + 1/numel(bo));
            pass = abs(ca - cb) < 3.3*seC && gap < tol;   nFail = nFail + ~pass;
            fprintf('    %6g %12.4f / %.4f %9.3f / %.3f %10.4f / %.4f  %s\n', lev, ca, cb, median(ao), median(bo), gap, tol, word(pass));
        end
    else
        fprintf('\n(2) skipped: no py_rts in this file (exported with --py-reps 0)\n');
    end

    ok = nFail == 0;
    if ok, fprintf('\nAll checks passed.\n\n'); else, fprintf('\n%d check(s) FAILED.\n\n', nFail); end
end

function F = ecdf_on(T, t)
% Share of all freezes that ended by each time in t. Censored freezes (-1) count as not ended.
    n = numel(T);
    T = T(T > 0);
    F = cumsum(histcounts(T(:), [-inf, t(:).' + 1e-9])) / n;
end

function s = word(pass)
    if pass, s = 'PASS'; else, s = 'FAIL'; end
end
