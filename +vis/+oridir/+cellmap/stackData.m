function [T, fields, probes] = stackData(S, options)
% STACKDATA - Orientation and direction fits of the cells of all imaging fields of a stack
%
% [T, FIELDS, PROBES] = vis.oridir.cellmap.stackData(S, ...)
%
% Combines, from the ndi.session S, the cells of several imaging fields (the
% imaging locations of a stack, usually at different depths) into one table,
% with the positions of the cells in the coordinates of the stack.
%
% One recording is used for each imaging probe that has fits: by default the
% first (in alphabetical order) of its recordings with fits. Use 'Epochs' to
% name the recordings instead, for example the recordings after training.
%
% T has the variables of vis.oridir.cellmap.assembleFieldTable; 'depth',
% 'probeReference' and 'fieldEpochid' say which field each cell is from. It
% also has 'subjectId', 'subjectName' and 'ageDays' (see
% ndi.fun.docTable.subjectAge), and 'numBootstrap',
% 'bootstrapDirectionIndex', 'bootstrapDirectionPreference' and
% 'bootstrapSignedDirectionIndex': for each cell, a row vector with the
% direction index, the direction preference and the signed direction index
% of each bootstrap simulation (see vis.oridir.cellmap.bootstrapTable).
% FIELDS is a table of the fields that were used, with the variables
% 'probeIndex' (the index in the cell array PROBES), 'probeName',
% 'probeReference', 'epochid', 'numFits', 'depth', 'offsetX', 'offsetY' and
% 'registered' (false if the recording has no 'imageFieldRegistration'
% document, in which case its cells are not shifted; a warning is given).
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'Epochs' ({})         | Use these recordings (a cell array of epoch ids).  |
% |                       | Probes with no fits in them are left out.          |
% | 'ProbeReferences' ([])| Only use the imaging probes with these reference   |
% |                       | numbers.                                           |
% | 'DepthRange' ([-Inf Inf]) | Only use fields with a depth in this range.    |
% |                       | Fields with no known depth are kept only if the    |
% |                       | range is the default.                              |
% | 'IncludeBootstrap' (true) | Read the bootstrap simulations of each cell    |
% |                       | (vis.oridir.cellmap.bootstrapTable).           |
% |-----------------------|----------------------------------------------------|
%
% See also: vis.oridir.cellmap.plotStack, vis.oridir.cellmap.fieldData

    arguments
        S (1,1)
        options.Epochs cell = {}
        options.ProbeReferences double = []
        options.DepthRange (1,2) double = [-Inf Inf]
        options.IncludeBootstrap (1,1) logical = true
    end

    fitT = vis.oridir.cellmap.fitTable(S);
    [roiT, probes] = ndi.fun.docTable.roiElement(S);
    regT = ndi.fun.docTable.imageFieldRegistration(S);
    choices = vis.oridir.cellmap.fieldChoices(S, fitT, roiT, probes);
    if isempty(choices)
        error('vis:oridir:cellmap:stackData:NoFits', ...
            'The session has no orientation / direction fits on a two-photon imaging probe.');
    end

    keep = true(height(choices), 1);
    if ~isempty(options.Epochs)
        keep = keep & ismember(choices.epochid, string(options.Epochs));
    end
    if ~isempty(options.ProbeReferences)
        keep = keep & ismember(choices.probeReference, options.ProbeReferences);
    end
    choices = sortrows(choices(keep, :), {'probeIndex', 'epochid'});
    [~, first] = unique(choices.probeIndex, 'first'); % one recording per probe
    fields = choices(first, :);

    n = height(fields);
    fields.depth = NaN(n,1); fields.offsetX = NaN(n,1); fields.offsetY = NaN(n,1);
    fields.registered = false(n,1);
    parts = cell(n, 1);
    for i = 1:n
        parts{i} = vis.oridir.cellmap.assembleFieldTable(S, fitT, roiT, regT, probes{fields.probeIndex(i)}, ...
            fields.probeIndex(i), char(fields.epochid(i)), "stack");
        u = parts{i}.Properties.UserData;
        fields.registered(i) = u.registered;
        if u.registered
            fields.offsetX(i) = u.offset(1);
            fields.offsetY(i) = u.offset(2);
            k = find(regT.probeId == string(probes{fields.probeIndex(i)}.id()) & regT.epochid == fields.epochid(i), 1);
            fields.depth(i) = regT.depth(k);
        end
    end

    inRange = fields.depth >= options.DepthRange(1) & fields.depth <= options.DepthRange(2);
    if isequal(options.DepthRange, [-Inf Inf])
        inRange(:) = true;
    end
    fields = fields(inRange, :);
    parts = parts(inRange);
    T = vertcat(parts{:});

    % --- the subject of each cell ---

    subjectT = ndi.fun.docTable.subjectAge(S);
    T.subjectName = strings(height(T), 1);
    T.ageDays = NaN(height(T), 1);
    [found, loc] = ismember(T.subjectId, subjectT.subjectId);
    T.subjectName(found) = subjectT.subjectName(loc(found));
    T.ageDays(found) = subjectT.ageDays(loc(found));

    % --- the bootstrap simulations of each cell ---

    T.numBootstrap = zeros(height(T), 1);
    T.bootstrapDirectionIndex = cell(height(T), 1);
    T.bootstrapDirectionPreference = cell(height(T), 1);
    T.bootstrapSignedDirectionIndex = cell(height(T), 1);
    if options.IncludeBootstrap && ~isempty(T)
        bootT = vis.oridir.cellmap.bootstrapTable(S, 'Epochs', cellstr(unique(T.fieldEpochid))', ...
            'ElementIds', unique(T.elementId));
        [found, loc] = ismember(T.elementId + "|" + T.fieldEpochid, bootT.elementId + "|" + bootT.epochid);
        T.numBootstrap(found) = bootT.numBootstrap(loc(found));
        T.bootstrapDirectionIndex(found) = bootT.bootstrapDirectionIndex(loc(found));
        T.bootstrapDirectionPreference(found) = bootT.bootstrapDirectionPreference(loc(found));
        T.bootstrapSignedDirectionIndex(found) = bootT.bootstrapSignedDirectionIndex(loc(found));
    end

    if any(~fields.registered)
        warning('vis:oridir:cellmap:stackData:NoRegistration', ...
            ['%d of %d fields have no imageFieldRegistration document, so their cells are not ' ...
            'corrected for drift or offset.'], sum(~fields.registered), height(fields));
    end
end
