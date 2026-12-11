function h = cumulativeHistogram(ax, values, names, options)
% CUMULATIVEHISTOGRAM - Plot the cumulative distribution of an index for several groups of cells
%
% H = vis.oridir.cellmap.cumulativeHistogram(AX, VALUES, NAMES, ...)
%
% VALUES is a cell array with one vector per group (for example the direction
% index of the cells before and after training). In the axes AX, draws for
% each group the fraction of cells with a value at or below x, as a function
% of x. NaN values are left out. NAMES is a string array with the name of
% each group for the legend; the number of cells is added to each name.
%
% H holds the handles of the lines.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'XLabel' ('')         | The label of the x axis.                           |
% | 'XLim' ([0 1])        | The limits of the x axis. Values outside are shown |
% |                       | at the limit.                                      |
% | 'LineWidth' (1.5)     | The width of the lines.                            |
% |-----------------------|----------------------------------------------------|

    arguments
        ax (1,1)
        values cell
        names (1,:) string
        options.XLabel (1,:) char = ''
        options.XLim (1,2) double = [0 1]
        options.LineWidth (1,1) double {mustBePositive} = 1.5
    end

    wasHeld = ishold(ax);
    hold(ax, 'on');
    h = gobjects(0,1);
    labels = strings(0,1);
    for g = 1:numel(values)
        v = values{g}(:);
        v = sort(v(~isnan(v)));
        if isempty(v)
            continue;
        end
        v = min(max(v, options.XLim(1)), options.XLim(2));
        f = (1:numel(v))' / numel(v);
        h(end+1,1) = stairs(ax, [options.XLim(1); v; options.XLim(2)], [0; f; 1], ...
            'LineWidth', options.LineWidth); %#ok<AGROW>
        labels(end+1,1) = names(g) + " (n=" + numel(v) + ")"; %#ok<AGROW>
    end
    xlim(ax, options.XLim);
    ylim(ax, [0 1]);
    xlabel(ax, options.XLabel);
    ylabel(ax, 'Fraction of cells');
    if ~isempty(h)
        legend(ax, h, labels, 'Location', 'southeast');
    end
    box(ax, 'off');
    if ~wasHeld
        hold(ax, 'off');
    end
end
