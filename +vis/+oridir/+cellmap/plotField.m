function [fig, T, im] = plotField(S, options)
% PLOTFIELD - Plot orientation bars and direction arrows on a two-photon field, from NDI
%
% [FIG, T, IM] = vis.oridir.cellmap.plotField(S, ...)
%
% Makes a field plot in the manner of Figure 2 of Li et al. (2008): on a
% reference image of an imaging field, each visually responsive cell is drawn
% as a bar at its preferred orientation, and cells that are direction
% selective also get an arrow that points in the preferred direction.
%
% Everything is read from the ndi.session S:
%   - the reference image is the mean of the first frames of the recording,
%     read from the two-photon imaging probe;
%   - the preferences are those of the 'oridirtuning_calc' documents of the
%     ROI elements of that probe;
%   - the position of each cell is that of its 'imageROI' document.
%
% An imaging field with fits is an imaging probe (a stack location) and a
% recording. If the session has more than one and 'Epoch' is not given, a
% list is shown to choose from.
%
% The cells are placed with the initial drift of the recording removed (its
% 'imageFieldRegistration' document), so that they sit on the image of its
% first frames. To combine the fields of a stack across depths, see
% vis.oridir.cellmap.plotStack.
%
% Angles are drawn as stored: compass degrees, 0 is up on the image and 90
% is to the right. For the Li et al. (2008) import the stored angles are
% relative to the animal (the head roll is already removed), so no further
% rotation is applied here.
%
% FIG is the figure, T is the table of cells of
% vis.oridir.cellmap.fieldData with the variables 'plotted' and
% 'hasArrow' added, and IM
% is the reference image.
%
% This function takes name/value pairs that modify its behavior:
% |---------------------------|------------------------------------------------|
% | 'Epoch' ('')              | The recording whose fits are plotted, e.g.     |
% |                           | 't00004'.                                      |
% | 'ProbeReference' ([])     | Only consider the imaging probe with this      |
% |                           | reference number.                              |
% | 'ImageEpoch' ('')         | The recording for the reference image. Default |
% |                           | is 'Epoch'.                                    |
% | 'NumFrames' (50)          | The number of frames averaged for the image.   |
% | 'Channel' (1)             | The channel of the image.                      |
% | 'PThreshold' (0.05)       | Cells are plotted if their visual response p   |
% |                           | value is at or below this.                     |
% | 'DirectionIndexThreshold' | Cells with a direction index at or above this  |
% |   (0.5)                   | get an arrow.                                  |
% | 'ScaleArrowByIndex' (false)| If true, the length of each arrow is          |
% |                           | proportional to the direction index.           |
% | 'ColorBy' ("direction")   | "direction": cells with an arrow are colored   |
% |                           | by preferred direction and the others are      |
% |                           | 'OrientationColor'. "orientation": all cells   |
% |                           | are colored by preferred orientation. "none":  |
% |                           | arrows are 'DirectionColor'.                   |
% | 'OrientationColor'        | Color of cells with no arrow.                  |
% |   ([0.7 0.7 0.7])         |                                                |
% | 'DirectionColor' ([1 1 0])| Color of cells with an arrow if 'ColorBy' is   |
% |                           | "none".                                        |
% | 'SymbolSize' (12)         | Half the length of the bars, in pixels.        |
% | 'LineWidth' (1.5)         | The width of the lines.                        |
% | 'ShowOutlines' (false)    | Also draw the outline of every cell (a check   |
% |                           | that the cells line up with the image).        |
% | 'ImageRange' ([1 99.5])   | Percentiles of the image shown as black and    |
% |                           | white.                                         |
% |---------------------------|------------------------------------------------|
%
% Example:
%   S = ndi.session.dir('/data/2008NaturePaper/2010-03-04');
%   vis.oridir.cellmap.plotField(S);                    % choose from a list
%   vis.oridir.cellmap.plotField(S, 'Epoch', 't00004'); % before training
%
% See also: vis.oridir.cellmap.plotStack, vis.oridir.cellmap.fieldData, ndi.fun.data.meanImage,
%   vis.oridir.cellmap.drawBarsAndArrows

    arguments
        S (1,1)
        options.Epoch (1,:) char = ''
        options.ProbeReference double = []
        options.ImageEpoch (1,:) char = ''
        options.NumFrames (1,1) double {mustBePositive, mustBeInteger} = 50
        options.Channel (1,1) double {mustBePositive, mustBeInteger} = 1
        options.PThreshold (1,1) double = 0.05
        options.DirectionIndexThreshold (1,1) double = 0.5
        options.ScaleArrowByIndex (1,1) logical = false
        options.ColorBy (1,1) string {mustBeMember(options.ColorBy, ["direction" "orientation" "depth" "none"])} = "direction"
        options.OrientationColor (1,3) double = [0.7 0.7 0.7]
        options.DirectionColor (1,3) double = [1 1 0]
        options.SymbolSize (1,1) double {mustBePositive} = 12
        options.LineWidth (1,1) double {mustBePositive} = 1.5
        options.ShowOutlines (1,1) logical = false
        options.ImageRange (1,2) double = [1 99.5]
    end

    fig = [];
    im = [];

    [T, probe, epoch] = vis.oridir.cellmap.fieldData(S, 'Epoch', options.Epoch, ...
        'ProbeReference', options.ProbeReference);
    if isempty(probe) % the user cancelled
        return;
    end

    imageEpoch = options.ImageEpoch;
    if isempty(imageEpoch)
        imageEpoch = epoch;
    end
    im = ndi.fun.data.meanImage(probe, imageEpoch, 'NumFrames', options.NumFrames, ...
        'Channel', options.Channel);

    % --- the plot ---

    fig = figure;
    ax = axes(fig);
    ndi.fun.plot.fieldImage(ax, im, 'ImageRange', options.ImageRange);
    if options.ShowOutlines
        ndi.fun.plot.roiOutlines(ax, T.verticesX, T.verticesY);
    end
    T = vis.oridir.cellmap.plotSymbols(ax, T, 'PThreshold', options.PThreshold, ...
        'DirectionIndexThreshold', options.DirectionIndexThreshold, ...
        'ScaleArrowByIndex', options.ScaleArrowByIndex, 'ColorBy', options.ColorBy, ...
        'OrientationColor', options.OrientationColor, 'DirectionColor', options.DirectionColor, ...
        'SymbolSize', options.SymbolSize, 'LineWidth', options.LineWidth);

    sessionName = ndi.fun.session.name(S);
    title(ax, sprintf('%s, %s | %d, %s: %d of %d cells (p <= %g), %d with arrows (DI >= %g)', ...
        sessionName, probe.name, probe.reference, epoch, sum(T.plotted), height(T), options.PThreshold, ...
        sum(T.hasArrow), options.DirectionIndexThreshold), 'Interpreter', 'none');
    hold(ax, 'off');
end
