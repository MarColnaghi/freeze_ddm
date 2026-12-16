function col = cmapper(~, quantiles)
% CMAPPER  Centralized color manager
%   col = cmapper([], quantiles)
%
%   quantiles controls the number of discrete levels (+1 for background)

if nargin < 2 || isempty(quantiles)
    quantiles = 4;
end

nq = quantiles + 1;

%% =====================================================================
%% Base palettes
%% =====================================================================

pal.purple  = cbrewer2('Purples', nq);
pal.blue    = cbrewer2('Blues',   nq);
pal.red     = cbrewer2('Reds',    nq);
pal.orange  = cbrewer2('Oranges', nq);
pal.green   = cbrewer2('Greens',  nq);
pal.grey    = cbrewer2('Greys',   nq);

%% =====================================================================
%% Empirical / generic
%% =====================================================================

col.empirical.col = [cbrewer2('Set2',3); cbrewer2('Dark2',3)];
col.empirical.col = col.empirical.col([1,4,2,5,3,6],:);
col.empirical.gray = [[240, 167, 164]; [226, 155, 152]; [213, 133, 130];[240, 167, 164]; [226, 155, 152]; [213, 133, 130]] /255;
col.empirical.gray = col.empirical.gray([1,4,2,5,3,6],:);
col.empirical.gray2 = [[.8, .8, .8]; [.75, .75, .75]; [.7, .7, .7];[.8, .8, .8]; [.75, .75, .75]; [.7, .7, .7]];
col.empirical.gray2 = col.empirical.gray2([1,4,2,5,3,6],:);
% col.empirical.reds = [pal.red([2 3 4], :); pal.red([2 3 4], :) - 0.1];
% col.empirical.reds = col.empirical.reds([1,4,2,5,3,6],:);

col.pmix_map = 'L17';

%% =====================================================================
%% Process / model colors (single hex values)
%% =====================================================================

col.single_proc = '#E69665';
col.double_proc = '#CE55C2';
col.triple_proc = '#F1A208';

col.processes.short   = '#E36588';
col.processes.long    = '#648DE5';
col.processes.contam = '#E69665';

col.period.bsl  = col.processes.contam;
col.period.loom = '#778EE4';

%%%

col.param.theta = '#0000FF';
col.param.mu = '#DF3365';

%% =====================================================================
%% Model colors
%% =====================================================================

col.model.e0   = '#ED7B84';
col.model.w0   = '#E2DE6F';
col.model.g0   = '#7EB77F';
col.model.p0   = '#749FB6';

col.model.de1   = '#7DEE9F';
col.model.dde1  = '#3AD067';
col.model.dkde1 = '#83C0E9';
col.model.ddkde1 = '#1690E2';

col.closedform = '#AF8BD1';
col.extremadetection = '#DF2CC7';

%% =====================================================================
%% Variable → palette mapping
%% =====================================================================
% One hue per kind of variable:
%   loom number     purple
%   loom speed      blue
%   social motion   red
%   focal speed     green
%   moving flies    colorcet I2
%   any other       greys
% A variable listed here uses its palette, any other uses col.vars.default. A new
% variable of one of the kinds above has to be added to its list, or it comes out grey.

col.vars.default = pal.grey;

% Loom number, purple
col.vars.ln   = pal.purple;
col.vars.nloom = pal.purple;
col.vars.nloom1 = pal.purple;

% Loom speed, blue
col.vars.ls   = pal.blue;
col.vars.sloom = pal.blue;
col.vars.sloom1 = pal.blue;

% Social motion, red
col.vars.sm   = pal.red;
col.vars.avg_sm = pal.red;
col.vars.avg_sm_freeze_norm = pal.red;
col.vars.am_post = pal.red;
col.vars.sm_post = pal.red;
col.vars.sm_pre  = pal.red;
col.vars.smp     = pal.red;
col.vars.sm_1s   = pal.red;
col.vars.sm_2s   = pal.red;

% Focal speed, green
col.vars.fs   = pal.green;
col.vars.sf   = pal.green;
col.vars.sf1  = pal.green;
col.vars.fs_loom = pal.green;
col.vars.avg_fs = pal.green;
col.vars.avg_fs_1s = pal.green;
col.vars.avg_fs_loom = pal.green;
col.vars.avg_fs_freeze_norm = pal.green;
col.vars.avg_fs_1s_norm = pal.green;

% Moving flies
col.vars.n_mov_flies1  = pal.grey;
col.vars.moving_flies = colorcet('I2','N', 6);

col.vars.intercept   = [1 1 1];

%% =====================================================================
%% Visual aids / misc
%% =====================================================================

col.visual_aid.spontaneous = '#D664BE';
col.visual_aid.mu    = '#EE4266';
col.visual_aid.theta = '#007FFF';

col.opto = '#EE6464';

col.genotype = {'#784770', '#0F4D60', '#B34B4B'};

% DGRP lines. dgrp.col is the set in use, one of
%   alex   the colours of Alex's % flies freezing figure
%   c6     colorcet C6 in 14 even steps, in the line order of that figure, so every line
%          keeps about its hue
%   i1     colorcet I1 in 14 steps, given to the lines so that the hues are as close to
%          Alex's as they can be. I1 goes from blue to green to orange, so the purple and
%          pink lines (859, 315, 375, 362) cannot match
% Rows go with dgrp.line; look a line up by its number:
%   [~, k] = ismember(line_ids, col.dgrp.line);  c = col.dgrp.col(k, :);
dgrp = [ ...
    399  232 125 114
    589  215 141  49
    531  189 156  51
    129  156 168  52
    627  109 178  52
    355   84 185  98
     57   86 189 151
    313   86 188 194
    774   81 179 230
    303   73 162 248
    859  161 139 248
    315  209 118 241
    375  233 107 210
    362  237 112 166];
col.dgrp.line = dgrp(:, 1);
col.dgrp.alex = dgrp(:, 2:4) / 255;

% Not colorcet('C6', 'N', 14): the map is cyclic, its first and last colours would match
c6 = colorcet('C6', 'N', 256);
n_dgrp = size(dgrp, 1);
col.dgrp.c6 = c6(round((0:n_dgrp - 1) * 256 / n_dgrp) + 1, :);

% Step of I1 of each line, from matchpairs on the distance in Lab a, b
i1 = colorcet('I1', 'N', n_dgrp);
col.dgrp.i1 = i1([14 11 10 9 8 7 6 4 2 1 3 5 12 13], :);

col.dgrp.col = col.dgrp.c6;

col.areas = cbrewer2('RdPu', 12);
col.areas(11,:) = [87 167 115]/255;

%% =====================================================================
%% Convenience colors
%% =====================================================================

col.loom = pal.blue(round(end/2),:);
col.bsl  = 'k';

%%

col.n_mov_flies = colorcet('I2','N', 5);

col.ll = cbrewer2('RdBu', 5);

%%
col.stationary_sm = '#FF595E';
col.timevarying_sm = '#1982C4';


%%
col.early_sm = '#FF715B';
col.late_sm = '#1EA896';


% Initialize the primary palette (limit Set2 to its max of 8)
col.pca = cbrewer2('Set2', min(nq, 8));

% Check if we need to append more colors
if nq > 8
    % Append colors from Dark2 for the remaining count
    extra_colors = cbrewer2('Dark2', nq - 8);
    col.pca = [col.pca; extra_colors];
end

col.pca = cbrewer2('Spectral', nq);
% col.pca = colorcet('I2','N', nq);

% standard colors
col.var.sm = cbrewer2('Reds', 1);
col.var.ss = cbrewer2('Greens', 1);
col.var.sa = [243 128 234]./255;
col.var.mindist = [239 122 133] ./255;
col.var.distance = [239 122 133] ./255;
col.var.pc = [40 40 40] ./255;


end

function cmap = get_var_cmap(col, varname)
%GET_VAR_CMAP  Safe access to variable colormap
if isfield(col.vars, varname)
    cmap = col.vars.(varname);
else
    cmap = col.vars.default;
end


end
