function h = data_arrow(ax, X, Y, col, lw, head_px)
%DATA_ARROW  Arrow along the polyline (X, Y), in the axes' data units.
%   h = data_arrow(ax, X, Y, col, lw, head_px)
%
%   Shaft = plot, head = filled patch: ordinary vector objects, not figure
%   annotations. The head is built in pixel space and mapped back, so it keeps
%   its shape whatever the x/y scales or YDir are -- the same arrow looks the
%   same horizontal, vertical or along a curve. The tip is at (X(end), Y(end)).
%   Axes limits and position must be final before calling (drawnow first).
%
%   lw      : shaft line width (default 2.5)
%   head_px : [length width] of the head in pixels (default [11 9]); shrunk on
%             arrows shorter than the head
%   h       : [shaft patch] handles, empty for a zero-length arrow (so arrows
%             can be collected and deleted later)
    if nargin < 5 || isempty(lw),      lw = 2.5;         end
    if nargin < 6 || isempty(head_px), head_px = [11 9]; end
    h = gobjects(1, 0);
    X = X(:);  Y = Y(:);

    u0 = ax.Units;  ax.Units = 'pixels';  pos = ax.Position;  ax.Units = u0;
    xl = ax.XLim;  yl = ax.YLim;
    sx = pos(3)/diff(xl);
    sy = pos(4)/diff(yl) * (1 - 2*strcmp(ax.YDir, 'reverse'));
    PX = (X - xl(1))*sx;  PY = (Y - yl(1))*sy;
    toX = @(px) px/sx + xl(1);  toY = @(py) py/sy + yl(1);

    seg = hypot(diff(PX), diff(PY));
    L   = sum(seg);
    if L < 1e-6, return, end
    hl  = min(head_px(1), 0.7*L);  hw = head_px(2)*hl/head_px(1);

    % tip direction: last bit of the polyline
    E = [PX(end) PY(end)];
    s_from_end = flipud(cumsum(flipud([seg; 0])));     % path length to the tip
    j = find(s_from_end >= hl, 1, 'last');  if isempty(j), j = 1; end
    d = E - [PX(j) PY(j)];  d = d/norm(d);
    B = E - hl*d;                                      % base of the head
    nrm = [-d(2) d(1)];

    keep = s_from_end > hl;
    sx_ = [PX(keep); B(1)];  sy_ = [PY(keep); B(2)];
    h(1) = plot(ax, toX(sx_), toY(sy_), 'Color', col, 'LineWidth', lw);
    H = [E; B + nrm*hw/2; B - nrm*hw/2];
    h(2) = patch(ax, toX(H(:,1)), toY(H(:,2)), col, 'EdgeColor', col, 'LineWidth', 0.5);
end
