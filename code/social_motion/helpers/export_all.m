function export_all(fh, paths, name, formats)
% EXPORT_ALL  Save one figure to paths.fig in every format, with exporter.
%
%   export_all(fh, paths, 'corr_timeshifts')                 % .pdf .png .svg
%   export_all(fh, paths, 'corr_timeshifts', {'pdf', 'png'})
%
% name has no extension, and the folder is made if it is not there. exporter does the
% work: pdf and svg keep the size of the figure window, with a transparent background
% and Helvetica Light.

if nargin < 4, formats = {'pdf', 'png', 'svg'}; end
if ~isfolder(paths.fig), mkdir(paths.fig); end
for f = formats
    exporter(fh, paths, [name '.' f{1}])
end
end
