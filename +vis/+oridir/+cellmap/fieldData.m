function [T, probe, epoch] = fieldData(S, options)
% FIELDDATA - Orientation and direction fits of the cells of one imaging field, with positions
%
% [T, PROBE, EPOCH] = vis.oridir.cellmap.fieldData(S, ...)
%
% Reads, from the ndi.session S, the orientation / direction fits of the ROI
% elements of one two-photon imaging probe for one recording, and the
% position of each cell. If the session has more than one imaging field with
% fits and the options do not single one out, a list is shown to choose
% from. T is empty if the user cancels.
%
% T has one row per cell with a fit: the variables of
% vis.oridir.cellmap.fitTable plus 'elementName', 'x', 'y', 'verticesX'
% and 'verticesY' (see ndi.fun.docTable.imageROI). PROBE is the
% imaging probe and EPOCH the id of the recording.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'Epoch' ('')          | The recording whose fits are read, e.g. 't00004'.  |
% | 'ProbeReference' ([]) | Only consider the imaging probe with this          |
% |                       | reference number.                                  |
% | 'Coordinates' ("image")| The coordinates of the positions. "image": those  |
% |                       | of the first frames of the recording (the stored   |
% |                       | position minus the initial drift). "stack": those  |
% |                       | of the stack (also minus the offset of the imaging |
% |                       | location). "stored": as in the 'imageROI'          |
% |                       | documents. The corrections come from the           |
% |                       | 'imageFieldRegistration' document of the           |
% |                       | recording; without one, a warning is given and the |
% |                       | stored positions are returned.                     |
% |-----------------------|----------------------------------------------------|
%
% T also has the variable 'depth' (NaN if not known).
%
% See also: vis.oridir.cellmap.plotField

    arguments
        S (1,1)
        options.Epoch (1,:) char = ''
        options.ProbeReference double = []
        options.Coordinates (1,1) string {mustBeMember(options.Coordinates, ["image" "stack" "stored"])} = "image"
    end

    T = table(); probe = []; epoch = '';

    fitT = vis.oridir.cellmap.fitTable(S);
    [roiT, probes] = ndi.fun.docTable.roiElement(S);
    choices = vis.oridir.cellmap.fieldChoices(S, fitT, roiT, probes);
    if isempty(choices)
        error('vis:oridir:cellmap:fieldData:NoFits', ...
            'The session has no orientation / direction fits on a two-photon imaging probe.');
    end
    pick = vis.oridir.cellmap.chooseField(choices, 'Epoch', options.Epoch, ...
        'ProbeReference', options.ProbeReference);
    if isempty(pick)
        return;
    end
    probe = probes{choices.probeIndex(pick)};
    epoch = char(choices.epochid(pick));

    regT = ndi.fun.docTable.imageFieldRegistration(S);
    T = vis.oridir.cellmap.assembleFieldTable(S, fitT, roiT, regT, probe, choices.probeIndex(pick), ...
        epoch, options.Coordinates);
    if ~T.Properties.UserData.registered && options.Coordinates ~= "stored"
        warning('vis:oridir:cellmap:fieldData:NoRegistration', ...
            ['Recording %s has no imageFieldRegistration document, so the positions of the cells ' ...
            'are not corrected for drift or offset.'], epoch);
    end
end
