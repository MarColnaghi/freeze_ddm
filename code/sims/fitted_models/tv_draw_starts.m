function x0 = tv_draw_starts(center, sd, x_min, bound)
% TV_DRAW_STARTS  Start points ~ N(center, sd) cut to (x_min, bound); sd = 0 keeps the point start.
%
%   Twin of draw_truncated_normal_starts in bayes_fpe_fork/sim/tv_path_simulator.py. All inputs 1 x n except x_min.
%   Uses no random numbers when every sd is 0.

    x0 = min(max(center, x_min), bound);
    todo = find(sd > 0);
    for k = 1:1000
        if isempty(todo), return; end
        x  = center(todo) + sd(todo).*randn(1, numel(todo));
        ok = x > x_min & x < bound(todo);
        x0(todo(ok)) = x(ok);
        todo = todo(~ok);
    end
    error('tv_draw_starts:outside', '%d start draws stayed outside (x_min, bound).', numel(todo));
end
