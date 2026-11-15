function file = gifPath(name)
% gifPath  Path of an example GIF in <repository>/Examples/tempdirGif (created if needed).
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Examples', 'tempdirGif');
if ~isfolder(folder), mkdir(folder); end
file = fullfile(folder, [name '.gif']);
end
