function [fig, T, fields] = plotStack(S, options)
% PLOTSTACK - Plot orientation bars and direction arrows for all fields of a stack, from NDI
%
% [FIG, T, FIELDS] = vis.oridir.cellmap.plotStack(S, ...)
%
% Like vis.oridir.cellmap.plotField, but combines the cells of all of
% the imaging fields (imaging locations, usually at different depths) of the
% ndi.session S in one plot, in the coordinates of the stack. This is how
% the field plots of Li et al. (2008) were made: every cell of the stack on
% one canvas.
%
% The position of a cell in the stack is its position in its 'imageROI'
% document minus the initial drift of its recording and minus the offset of
% its imaging location, both from the 'imageFieldRegistration' document of
% the recording (ndi.setup.conv.vhlab.twophoton.importStackRegistration).
%
% One recording is used for each imaging probe: by default the first of its
% recordings with fits. Use 'Epochs' to name the recordings instead.
%
% The background is black unless 'BackgroundEpoch' names a recording; then
% the mean of its first frames is drawn, placed in stack coordinates.
%
% FIG is the figure. T is the table of cells and FIELDS the table of fields
% of vis.oridir.cellmap.stackData, T with 'plotted' and 'hasArrow' added.
%
% This function takes name/value pairs that modify its behavior:
% |---------------------------|------------------------------------------------|
% | 'Epochs' ({})             | Use these recordings (cell array of epoch ids).|
% | 'ProbeReferences' ([])    | Only use the imaging probes with these         |
% |                           | reference numbers.                             |
% | 'DepthRange' ([-Inf Inf]) | Only use fields with a depth in this range.    |
% | 'IncludeBootstrap' (true) | Add the direction index and preference of each |
% |                           | bootstrap simulation to T.                     |
% | 'BackgroundEpoch' ('')    | Draw the image of this recording behind the    |
% |                           | cells.                                         |
% | 'CanvasSize' ([512 512])  | The size [rows columns] of the black canvas.   |
% | 'NumFrames' (50), 'Channel' (1), 'ImageRange' ([1 99.5])                   |
% |                           | As in vis.oridir.cellmap.plotField.        |
% | 'ShowOutlines' (false)    | Also draw the outline of every cell.           |
% | 'PThreshold' (0.05), 'DirectionIndexThreshold' (0.5),                      |
% | 'ScaleArrowByIndex' (false), 'ColorBy' ("direction"),                      |
% | 'OrientationColor', 'DirectionColor', 'SymbolSize' (12), 'LineWidth' (1.5) |
% |                           | As in vis.oridir.cellmap.plotSymbols.      |
% |                           | 'ColorBy' "depth" colors the cells by depth.   |
% |---------------------------|------------------------------------------------|
%
% Example:
%   S = ndi.session.dir('/data/2008NaturePaper/2006-09-11');
%   [fig, T, fields] = vis.oridir.cellmap.plotStack(S);
%   vis.oridir.cellmap.plotStack(S, 'ColorBy', "depth");
%
% See also: vis.oridir.cellmap.stackData, vis.oridir.cellmap.plotField,
%   vis.oridir.cellmap.plotSymbols

    arguments
        S (1,1)
        options.Epochs cell = {}
        options.ProbeReferences double = []
        options.DepthRange (1,2) double = [-Inf Inf]
        options.IncludeBootstrap (1,1) logical = true
        options.BackgroundEpoch (1,:) char = ''
        options.CanvasSize (1,2) double = [512 512]
        options.NumFrames (1,1) double {mustBePositive, mustBeInteger} = 50
        options.Channel (1,1) double {mustBePositive, mustBeInteger} = 1
        options.ImageRange (1,2) double = [1 99.5]
        options.ShowOutlines (1,1) logical = false
        options.PThreshold (1,1) double = 0.05
        options.DirectionIndexThreshold (1,1) double = 0.5
        options.ScaleArrowByIndex (1,1) logical = false
        options.ColorBy (1,1) string {mustBeMember(options.ColorBy, ["direction" "orientation" "depth" "none"])} = "direction"
        options.OrientationColor (1,3) double = [0.7 0.7 0.7]
        options.DirectionColor (1,3) double = [1 1 0]
        options.SymbolSize (1,1) double {mustBePositive} = 12
        options.LineWidth (1,1) double {mustBePositive} = 1.5
    end

    [T, fields, probes] = vis.oridir.cellmap.stackData(S, 'Epochs', options.Epochs, ...
        'ProbeReferences', options.ProbeReferences, 'DepthRange', options.DepthRange, ...
        'IncludeBootstrap', options.IncludeBootstrap);

    fig = figure;
    ax = axes(fig);

    if isempty(options.BackgroundEpoch)
        ndi.fun.plot.fieldImage(ax, zeros(options.CanvasSize), 'ImageRange', [0 100]);
    else
        % find the imaging probe of the background recording and where it sits in the stack
        regT = ndi.fun.docTable.imageFieldRegistration(S);
        probeIds = cellfun(@(p) string(p.id()), probes);
        k = find(regT.epochid == string(options.BackgroundEpoch) & ismember(regT.probeId, probeIds), 1);
        if isempty(k)
            error('vis:oridir:cellmap:plotStack:NoBackground', ...
                'Recording %s has no imageFieldRegistration document, so its image cannot be placed.', ...
                options.BackgroundEpoch);
        end
        probe = probes{find(probeIds == regT.probeId(k), 1)};
        im = ndi.fun.data.meanImage(probe, options.BackgroundEpoch, 'NumFrames', options.NumFrames, ...
            'Channel', options.Channel);
        ndi.fun.plot.fieldImage(ax, im, 'ImageRange', options.ImageRange, ...
            'Offset', [regT.offsetX(k) regT.offsetY(k)]);
    end

    if options.ShowOutlines
        ndi.fun.plot.roiOutlines(ax, T.verticesX, T.verticesY);
    end
    T = vis.oridir.cellmap.plotSymbols(ax, T, 'PThreshold', options.PThreshold, ...
        'DirectionIndexThreshold', options.DirectionIndexThreshold, ...
        'ScaleArrowByIndex', options.ScaleArrowByIndex, 'ColorBy', options.ColorBy, ...
        'OrientationColor', options.OrientationColor, 'DirectionColor', options.DirectionColor, ...
        'SymbolSize', options.SymbolSize, 'LineWidth', options.LineWidth);

    % make sure that every cell is in view
    good = T.plotted;
    if any(good)
        m = 2 * options.SymbolSize;
        xl = xlim(ax); yl = ylim(ax);
        xlim(ax, [min(xl(1), min(T.x(good)) - m) max(xl(2), max(T.x(good)) + m)]);
        ylim(ax, [min(yl(1), min(T.y(good)) - m) max(yl(2), max(T.y(good)) + m)]);
    end
    set(ax, 'Color', [0 0 0]);

    sessionName = ndi.fun.session.name(S);
    depthText = '';
    if any(~isnan(fields.depth))
        depthText = sprintf(', depths %g to %g', min(fields.depth), max(fields.depth));
    end
    title(ax, sprintf('%s, %d fields%s: %d of %d cells (p <= %g), %d with arrows (DI >= %g)', ...
        sessionName, height(fields), depthText, sum(T.plotted), height(T), options.PThreshold, ...
        sum(T.hasArrow), options.DirectionIndexThreshold), 'Interpreter', 'none');
    hold(ax, 'off');
end
