function h = drawBarsAndArrows(ax, x, y, directionAngle, hasArrow, colors, options)
% DRAWBARSANDARROWS - Draw orientation bars and direction arrows at points of an image
%
% H = vis.oridir.cellmap.drawBarsAndArrows(AX, X, Y, DIRECTIONANGLE, HASARROW, COLORS, ...)
%
% At each point (X(i), Y(i)) of the axes AX (image coordinates: Y increases
% downward), draws a bar at the preferred orientation of a cell and, if
% HASARROW(i) is true, an arrow from the centre of the bar that points in the
% preferred direction of motion.
%
% DIRECTIONANGLE(i) is the preferred direction in compass degrees: 0 is
% up, 90 is to the right. The bar is drawn orthogonal to the direction of
% motion, as a grating that moves in that direction is oriented.
% COLORS is an N x 3 matrix of the color of each symbol.
%
% H is a column vector of the handles of the lines that were drawn.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'SymbolSize' (12)     | Half the length of the bar and the length of the   |
% |                       | arrow, in pixels.                                  |
% | 'ArrowLength' ([])    | The length of each arrow in pixels (a scalar or    |
% |                       | one value per point). Default is 'SymbolSize'.     |
% | 'LineWidth' (1.5)     | The width of the lines.                            |
% |-----------------------|----------------------------------------------------|

    arguments
        ax (1,1)
        x (:,1) double
        y (:,1) double
        directionAngle (:,1) double
        hasArrow (:,1) logical
        colors (:,3) double
        options.SymbolSize (1,1) double {mustBePositive} = 12
        options.ArrowLength double = []
        options.LineWidth (1,1) double {mustBePositive} = 1.5
    end

    n = numel(x);
    arrowLength = options.ArrowLength;
    if isempty(arrowLength)
        arrowLength = options.SymbolSize;
    end
    if isscalar(arrowLength)
        arrowLength = repmat(arrowLength, n, 1);
    end
    L = options.SymbolSize;
    headLength = 0.4; % as a fraction of the arrow
    headAngle = 25 * pi/180;

    wasHeld = ishold(ax);
    hold(ax, 'on');
    h = gobjects(0,1);
    for i = 1:n
        if any(isnan([x(i) y(i) directionAngle(i)]))
            continue;
        end
        a = directionAngle(i) * pi/180;
        u = [sin(a) -cos(a)]; % direction of motion, in image coordinates
        v = [cos(a) sin(a)];  % along the bar
        h(end+1,1) = plot(ax, x(i) + L*v(1)*[-1 1], y(i) + L*v(2)*[-1 1], '-', ...
            'Color', colors(i,:), 'LineWidth', options.LineWidth); %#ok<AGROW>
        if hasArrow(i)
            tip = [x(i) y(i)] + arrowLength(i) * u;
            back = pi + atan2(u(2), u(1));
            b1 = tip + headLength * arrowLength(i) * [cos(back + headAngle) sin(back + headAngle)];
            b2 = tip + headLength * arrowLength(i) * [cos(back - headAngle) sin(back - headAngle)];
            h(end+1,1) = plot(ax, [x(i) tip(1) NaN b1(1) tip(1) b2(1)], ...
                [y(i) tip(2) NaN b1(2) tip(2) b2(2)], '-', ...
                'Color', colors(i,:), 'LineWidth', options.LineWidth); %#ok<AGROW>
        end
    end
    if ~wasHeld
        hold(ax, 'off');
    end
end
