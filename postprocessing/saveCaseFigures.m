function saveCaseFigures(opts, prefix)
%SAVECASEFIGURES  Save every not-yet-saved open figure as a PNG in opts.OutDir.
%
%   saveCaseFigures(opts, prefix)
%
%   opts.SaveFigs (true) switch, opts.OutDir folder, opts.FigResolution (150) dpi. Figures
%   stay open; each is saved once (tagged), so a sweep over several cases does not re-save earlier ones.
if ~opts.SaveFigs, return, end
if ~isfolder(opts.OutDir), mkdir(opts.OutDir); end
figs = findall(groot, 'Type', 'figure');
for f = flip(figs(:)).'
    if isappdata(f, 'MCRTE_saved'), continue, end
    nm = regexprep(strtrim(f.Name), '[^\w\-]+', '_');
    if isempty(nm), nm = sprintf('fig%d', f.Number); end
    if ~startsWith(nm, prefix), nm = [prefix '_' nm]; end
    file = fullfile(opts.OutDir, [nm '.png']);
    print(f, '-dpng', sprintf('-r%d', opts.FigResolution), file);
    setappdata(f, 'MCRTE_saved', true);
end
fprintf('    figures saved in %s\n', opts.OutDir);
end
