function appendGifFrame(gifFile, fig, isFirst)
% appendGifFrame  Append the current content of figure fig to an animated GIF
%   (isFirst = true starts a new, looping file).
[im, map] = rgb2ind(frame2im(getframe(fig)), 256);
if isFirst
    imwrite(im, map, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', 0.06);
else
    imwrite(im, map, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', 0.06);
end
end
