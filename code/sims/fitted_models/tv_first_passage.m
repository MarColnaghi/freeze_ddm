function [hit, traj] = tv_first_passage(sig, dsq, row, sdt, q, o)
% TV_FIRST_PASSAGE  The one integration loop behind every MATLAB simulation of a fitted model.
%
%   [hit, traj] = tv_first_passage(sig, dsq, row, sdt, q, o)
%
%   dx = (bias + gain*s(t) - leak*x) dt + sqrt(D(t)) dW,  absorbed at the bound, wall at o.x_min.
%   The MATLAB twin of _simulate_tv_chunk_paths_jax in bayes_fpe_fork/sim/tv_path_simulator.py: change them together.
%   You normally call sim_tv_dataset (freeze durations) or sim_tv_trial_paths (paths to plot) instead.
%
%   sig  : [nTrials x T] preprocessed signal on the solver grid (t = 0, sdt, 2*sdt, ...).
%   dsq  : diffusion variance, [nTrials x T], or [nTrials x 1] when it does not change in time.
%   row  : 1 x n, the row of sig/dsq that drives each path.
%   q    : struct of 1 x n vectors: bias, gain, leak, bound, x0, tmax (process time to simulate).
%   o    : struct: dt, x_min, reflecting, exact, bridge.
%
%   hit  : 1 x n first-passage process time, -1 = no crossing by tmax.
%   traj : nSteps x n state after each step (NaN once a path has ended; the crossing is drawn at the
%          bound). Only built when asked for: it is nSteps*n doubles.

    trace = nargout > 1;
    n   = numel(row);   ns = size(sig, 2);   dt = o.dt;
    hit = -ones(1, n);
    nsteps = max(1, ceil(max([q.tmax 0]) / dt));
    if trace, traj = nan(nsteps, n); end

    id = 1:n;                                   % the paths still running; everything below is cut to these
    x  = min(max(q.x0, o.x_min), q.bound);
    r  = row;  b = q.bias;  g = q.gain;  lk = q.leak;  th = q.bound;  tm = q.tmax;

    % Exact OU step (Smith 2000, eq 28); the small-leak branch is the Python one, term by term.
    if o.exact
        big  = lk > 1e-8;   safe = lk;   safe(~big) = 1;
        dec  = exp(-lk*dt);
        dfac = dt*ones(1, n);   dfac(big) = (1 - dec(big)) ./ safe(big);
        vfac = dt*ones(1, n);   vfac(big) = (1 - exp(-2*lk(big)*dt)) ./ (2*safe(big));
    else
        dec = 1 - lk*dt;   dfac = dt*ones(1, n);   vfac = dfac;
    end

    for k = 1:nsteps
        tprev = (k-1) * dt;
        live  = tprev < tm;
        if ~all(live), cut(live); end
        if isempty(id), break; end

        % linear interpolation on the solver grid, held at the end; signal at the START of the step
        pos = min(tprev/sdt + 1, ns);
        i0  = floor(pos);   i1 = min(i0 + 1, ns);   w = pos - i0;
        s   = (sig(r, i0)*(1-w) + sig(r, i1)*w).';
        if size(dsq, 2) > 1
            d2 = (dsq(r, i0)*(1-w) + dsq(r, i1)*w).';
        else
            d2 = dsq(r, 1).';
        end
        vs = max(max(d2, 1e-12) .* vfac, 1e-24);

        % With traj, draw for every path at every step, so that a seed keeps giving the same picture.
        if trace, e = randn(1, n);  e = e(id);  else, e = randn(1, numel(id)); end
        xp = x.*dec + (b + g.*s).*dfac + sqrt(vs).*e;

        xc = xp;
        if o.reflecting
            low = xp < o.x_min;
            xc(low) = o.x_min + abs(xp(low) - o.x_min);
        end
        done = xc >= th;
        if o.bridge                             % crossings inside the step (Brownian bridge)
            if trace, u = rand(1, n);  u = u(id);  else, u = rand(1, numel(id)); end
            gp = th - x;   gc = th - xc;
            done = done | (gp > 0 & gc > 0 & u < exp(-2*gp.*gc ./ vs));
        end
        if ~o.reflecting, done = done | xp <= o.x_min; end

        hit(id(done)) = k * dt;
        if trace
            at = xc;   at(done) = th(done);
            traj(k, id) = at;
        end
        x = xc;
        if any(done), cut(~done); end
        if isempty(id)
            if trace, traj = traj(1:k, :); end
            break
        end
    end

    function cut(keep)
        id = id(keep);  x = x(keep);  r = r(keep);  b = b(keep);  g = g(keep);  lk = lk(keep);
        th = th(keep);  tm = tm(keep);  dec = dec(keep);  dfac = dfac(keep);  vfac = vfac(keep);
    end
end
