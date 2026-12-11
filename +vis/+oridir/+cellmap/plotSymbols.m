function [T, colorbarHandle] = plotSymbols(ax, T, options)
% PLOTSYMBOLS - Draw orientation bars and direction arrows for a table of cells
%
% [T, COLORBARHANDLE] = vis.oridir.cellmap.plotSymbols(AX, T, ...)
%
% Draws, in the axes AX, the cells of the table T (the variables 'x', 'y',
% 'directionPreference', 'directionIndex' and 'visualResponseP' are used; see
% vis.oridir.cellmap.fieldData). Each cell that passes 'PThreshold' gets
% a bar at its preferred orientation; cells with a direction index at or
% above 'DirectionIndexThreshold' also get an arrow in the preferred
% direction. Angles are compass degrees: 0 is up on the image, 90 is right.
%
% T is returned with the variables 'plotted' and 'hasArrow' added.
%
% This function takes name/value pairs that modify its behavior:
% |---------------------------|------------------------------------------------|
% | 'PThreshold' (0.05)       | Cells are plotted if their visual response p   |
% |                           | value is at or below this.                     |
% | 'DirectionIndexThreshold' | Cells with a direction index at or above this  |
% |   (0.5)                   | get an arrow.                                  |
% | 'ScaleArrowByIndex' (false)| If true, the length of each arrow is          |
% |                           | proportional to the direction index.           |
% | 'ColorBy' ("direction")   | "direction": cells with an arrow are colored   |
% |                           | by preferred direction and the others are      |
% |                           | 'OrientationColor'. "orientation": all cells   |
% |                           | are colored by preferred orientation. "depth": |
% |                           | all cells are colored by the variable 'depth'. |
% |                           | "none": arrows are 'DirectionColor'.           |
% | 'OrientationColor'        | Color of cells with no arrow.                  |
% |   ([0.7 0.7 0.7])         |                                                |
% | 'DirectionColor' ([1 1 0])| Color of cells with an arrow if 'ColorBy' is   |
% |                           | "none".                                        |
% | 'SymbolSize' (12)         | Half the length of the bars, in pixels.        |
% | 'LineWidth' (1.5)         | The width of the lines.                        |
% | 'ShowColorbar' (true)     | Add a color bar when colors have a meaning.    |
% |---------------------------|------------------------------------------------|
%
% See also: vis.oridir.cellmap.drawBarsAndArrows, vis.oridir.cellmap.angleColors

    arguments
        ax (1,1)
        T table
        options.PThreshold (1,1) double = 0.05
        options.DirectionIndexThreshold (1,1) double = 0.5
        options.ScaleArrowByIndex (1,1) logical = false
        options.ColorBy (1,1) string {mustBeMember(options.ColorBy, ["direction" "orientation" "depth" "none"])} = "direction"
        options.OrientationColor (1,3) double = [0.7 0.7 0.7]
        options.DirectionColor (1,3) double = [1 1 0]
        options.SymbolSize (1,1) double {mustBePositive} = 12
        options.LineWidth (1,1) double {mustBePositive} = 1.5
        options.ShowColorbar (1,1) logical = true
    end

    colorbarHandle = [];
    T.plotted = T.visualResponseP <= options.PThreshold & ~isnan(T.directionPreference) & ~isnan(T.x);
    T.hasArrow = T.plotted & T.directionIndex >= options.DirectionIndexThreshold;
    P = T(T.plotted, :);

    colors = repmat(options.OrientationColor, height(P), 1);
    cmap = []; colorbarLabel = ''; colorLimits = [0 1];
    switch options.ColorBy
        case "direction"
            [c, cmap] = vis.oridir.cellmap.angleColors(P.directionPreference, 360);
            colors(P.hasArrow, :) = c(P.hasArrow, :);
            colorbarLabel = 'Preferred direction (compass degrees)';
            colorLimits = [0 360];
        case "orientation"
            [colors, cmap] = vis.oridir.cellmap.angleColors(P.directionPreference, 180);
            colorbarLabel = 'Preferred direction modulo 180 (compass degrees)';
            colorLimits = [0 180];
        case "depth"
            known = ~isnan(P.depth);
            if any(known)
                cmap = parula(256);
                colorLimits = [min(P.depth(known)) max(P.depth(known))];
                if colorLimits(2) <= colorLimits(1)
                    colorLimits(2) = colorLimits(1) + 1;
                end
                index = 1 + round(255 * (P.depth(known) - colorLimits(1)) / diff(colorLimits));
                colors(known, :) = cmap(index, :);
                colorbarLabel = 'Depth';
            end
        case "none"
            colors(P.hasArrow, :) = repmat(options.DirectionColor, sum(P.hasArrow), 1);
    end

    arrowLength = repmat(options.SymbolSize, height(P), 1);
    if options.ScaleArrowByIndex
        arrowLength = options.SymbolSize * min(max(P.directionIndex, 0), 1);
    end

    vis.oridir.cellmap.drawBarsAndArrows(ax, P.x, P.y, P.directionPreference, P.hasArrow, colors, ...
        'SymbolSize', options.SymbolSize, 'ArrowLength', arrowLength, 'LineWidth', options.LineWidth);

    if ~isempty(cmap) && options.ShowColorbar
        colormap(ax, cmap);
        clim(ax, colorLimits);
        colorbarHandle = colorbar(ax);
        if options.ColorBy ~= "depth"
            colorbarHandle.Ticks = linspace(colorLimits(1), colorLimits(2), 5);
        end
        colorbarHandle.Label.String = colorbarLabel;
    end
end
