function [colors, cmap] = angleColors(angles, period, options)
% ANGLECOLORS - Colors for angles, from a circular color map
%
% [COLORS, CMAP] = vis.oridir.cellmap.angleColors(ANGLES, PERIOD, ...)
%
% COLORS is an N x 3 matrix with the color of each of ANGLES (degrees), taken
% from a circular color map that spans PERIOD degrees (360 for direction, 180
% for orientation). CMAP is the color map. NaN angles get the color [0 0 0].
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'NumColors' (256)     | The number of colors of the map.                   |
% | 'ColorMap' ([])       | The map to use (M x 3). Default hsv('NumColors').  |
% |-----------------------|----------------------------------------------------|

    arguments
        angles (:,1) double
        period (1,1) double {mustBePositive} = 360
        options.NumColors (1,1) double {mustBePositive, mustBeInteger} = 256
        options.ColorMap double = []
    end

    cmap = options.ColorMap;
    if isempty(cmap)
        cmap = hsv(options.NumColors);
    end
    n = size(cmap, 1);
    colors = zeros(numel(angles), 3);
    good = ~isnan(angles);
    index = min(1 + floor(mod(angles(good), period) / period * n), n);
    colors(good, :) = cmap(index, :);
end
