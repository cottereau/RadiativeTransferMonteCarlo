function legendToggle(~, event)
% legendToggle  Click a legend entry to hide/show its line.
%   legendToggle                             every legend created afterwards
%                                            becomes clickable (root default)
%   legend(..., 'ItemHitFcn', @legendToggle) a single legend
if nargin < 2
    set(groot, 'defaultLegendItemHitFcn', @legendToggle);
    return
end
event.Peer.Visible = ~event.Peer.Visible;
end
