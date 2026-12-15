function out = computeTables(S, afterEpoch)
% COMPUTETABLES - The vis.oridir.cellmap tables of a session, as a structure for JSON
%
% OUT = vis.symmetry.cellmap.computeTables(S, AFTEREPOCH)
%
% Runs the vis.oridir.cellmap functions (and the NDI image reader) on the
% ndi.session S, whose "after" recording is the epoch AFTEREPOCH, and returns
% the results as a structure of columns: what a makeArtifacts test writes
% with jsonencode as 'expected.json', and what a readArtifacts test computes
% again, with the functions of its own language, to compare.
%
% Rows are in a fixed order (by epoch id, then cell name) and cells are
% named, so nothing depends on document ids or on the order in which the
% database returns documents. Nothing here is an index, so the two languages
% do not have to agree on counting from 0 or 1.
%
% Python counterpart: tests/symmetry/cellmap/cases.py (compute_tables) in
% NDIcalc-vis-python. The two must produce the same fields.

    arguments
        S (1,1)
        afterEpoch (1,:) char
    end

    c = vis.symmetry.cellmap.constants();
    out = struct();
    out.afterEpoch = afterEpoch;

    % --- fitTable, with the name of each cell ---
    fitT = vis.oridir.cellmap.fitTable(S);
    roiT = ndi.fun.docTable.roiElement(S);
    fitT = innerjoin(fitT, roiT(:, {'elementId', 'elementName'}), 'Keys', 'elementId');
    fitT = sortrows(fitT, {'epochid', 'elementName'});
    out.fitTable.elementName = cellstr(fitT.elementName);
    out.fitTable.epochid = cellstr(fitT.epochid);
    out.fitTable.directionPreference = fitT.directionPreference;
    out.fitTable.directionIndex = fitT.directionIndex;
    out.fitTable.orientationIndex = fitT.orientationIndex;
    out.fitTable.visualResponseP = fitT.visualResponseP;
    out.fitTable.acrossStimuliP = fitT.acrossStimuliP;

    % --- epochConditions ---
    condT = sortrows(vis.oridir.cellmap.epochConditions(S), 'epochid');
    approach = cell(height(condT), 1);
    for i = 1:height(condT)
        % the names in the order of the alphabet, not of the database
        approach{i} = strjoin(sort(strsplit(char(condT.approach(i)), ',')), '|');
    end
    out.epochConditions.epochid = cellstr(condT.epochid);
    out.epochConditions.approach = approach;
    out.epochConditions.isBefore = condT.isBefore;
    out.epochConditions.isAfter = condT.isAfter;
    out.epochConditions.isDirection = condT.isDirection;

    % --- fieldChoices ---
    choices = sortrows(vis.oridir.cellmap.fieldChoices(S), 'epochid');
    out.fieldChoices.probeName = cellstr(choices.probeName);
    out.fieldChoices.probeReference = choices.probeReference;
    out.fieldChoices.epochid = cellstr(choices.epochid);
    out.fieldChoices.numFits = choices.numFits;

    % --- fieldData, in each coordinate system ---
    coordinates = {'image', 'stack', 'stored'};
    for k = 1:numel(coordinates)
        T = vis.oridir.cellmap.fieldData(S, 'Epoch', afterEpoch, 'Coordinates', coordinates{k});
        T = sortrows(T, 'elementName');
        name = ['fieldData_' coordinates{k}];
        out.(name).elementName = cellstr(T.elementName);
        out.(name).x = T.x;
        out.(name).y = T.y;
        out.(name).depth = T.depth;
    end

    % --- which cells are drawn, and which get an arrow ---
    [T, probe] = vis.oridir.cellmap.fieldData(S, 'Epoch', afterEpoch);
    fig = figure('Visible', 'off');
    closer = onCleanup(@() close(fig));
    ax = axes(fig);
    T = vis.oridir.cellmap.plotSymbols(ax, T);
    T = sortrows(T, 'elementName');
    out.symbols.elementName = cellstr(T.elementName);
    out.symbols.plotted = logical(T.plotted);
    out.symbols.hasArrow = logical(T.hasArrow);

    % --- the image, read from the ingested segments ---
    out.meanImage = ndi.fun.data.meanImage(probe, afterEpoch, 'NumFrames', 3);
    n = probe.numframes(afterEpoch);
    tLast = probe.samples2times(afterEpoch, n);
    frames = probe.readframes(afterEpoch, tLast - 1e-6, tLast + 1e-6);
    out.numFrames = n;
    out.lastFrameTime = tLast;
    out.lastFrame = double(frames(:,:,1,1,1));

    out.angleColors = vis.oridir.cellmap.angleColors(c.angles, 360);
end
