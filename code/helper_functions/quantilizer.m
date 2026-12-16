function [bouts_filtered, mask] = quantilizer(bouts, varargin)
% QUANTILIZER  Select the bouts that fall in one sm x fs (x ls x nloom) condition.
%
%   [bouts_filtered, mask] = quantilizer(bouts, 'indexed_quantile', struct('sm', 2, 'fs', 1, 'ls', 25))
%
% Name-value inputs
%   indexed_quantile  struct('ls', 1, 'fs', 1, 'sm', 1)   the condition to select
%                       sm, fs   index of the quantile bin
%                       ls       loom speed, as a value (optional: without it, all speeds)
%                       ln       index of the nloom bin (optional: without it, all looms)
%   total_quantiles   struct('sm', 3, 'fs', 2)   number of bins per variable
%   mode              'global'  quantile edges computed on all the bouts
%                     'local'   quantile edges computed within the selected loom speed
%   edges             struct()  edges to use instead of the quantiles (fields sm, fs, ln).
%                               Bouts outside the edges are never selected.
%                               Default for ln is 0:5:20
%
% Outputs
%   bouts_filtered    the selected rows of bouts
%   mask              their row indices in bouts

opt = inputParser;
addParameter(opt, 'mode', 'global');
addParameter(opt, 'total_quantiles', struct('sm', 3, 'fs', 2));
addParameter(opt, 'indexed_quantile', struct('ls', 1, 'fs', 1, 'sm', 1));
addParameter(opt, 'edges', struct());
parse(opt, varargin{:});

mode   = validatestring(opt.Results.mode, {'global', 'local'});
q      = opt.Results.total_quantiles;
target = opt.Results.indexed_quantile;
edges  = opt.Results.edges;

% Loom speed
if isfield(target, 'ls')
    is_ls = bouts.ls == target.ls;
elseif strcmp(mode, 'local')
    error('quantilizer:noLoomSpeed', 'Mode ''local'' needs a loom speed (ls) in indexed_quantile.');
else
    is_ls = true(height(bouts), 1);
end

% Bouts on which the quantile edges are computed
if strcmp(mode, 'local')
    ref = bouts(is_ls, :);
else
    ref = bouts;
end

% Bin edges, unless given
for var = {'sm', 'fs'}
    v = var{1};
    if ~isfield(edges, v)
        edges.(v) = quantile(ref.(v), linspace(0, 1, q.(v) + 1));
    end
end

% Selection
selected = is_ls & ...
    discretize(bouts.sm, edges.sm) == target.sm & ...
    discretize(bouts.fs, edges.fs) == target.fs;

if isfield(target, 'ln')
    if ~isfield(edges, 'ln')
        edges.ln = 0:5:20;
    end
    selected = selected & discretize(bouts.nloom, edges.ln) == target.ln;
end

mask = find(selected);
bouts_filtered = bouts(mask, :);
end
