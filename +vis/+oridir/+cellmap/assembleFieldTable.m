function T = assembleFieldTable(S, fitT, roiT, regT, probe, probeIndex, epoch, coordinates)
% ASSEMBLEFIELDTABLE - Join the fits, cells and positions of one imaging field
%
% T = vis.oridir.cellmap.assembleFieldTable(S, FITT, ROIT, REGT, PROBE, PROBEINDEX, EPOCH, COORDINATES)
%
% Builds the table of cells of one imaging field (the imaging probe PROBE,
% which has the index PROBEINDEX in ROIT, and the recording EPOCH) from
% tables that were read once for the whole session:
%   FITT - vis.oridir.cellmap.fitTable
%   ROIT - ndi.fun.docTable.roiElement
%   REGT - ndi.fun.docTable.imageFieldRegistration
%
% T has one row per cell with a fit in EPOCH: the variables of FITT plus
% 'elementName', 'subjectId', 'x', 'y', 'verticesX', 'verticesY', 'depth',
% 'probeReference' and 'fieldEpochid'.
%
% COORDINATES says which coordinates the positions are in:
%   "stored" - as in the 'imageROI' documents
%   "image"  - those of the first frames of the recording (stored minus the
%              initial drift)
%   "stack"  - those of the stack (also minus the offset of the location)
% T.Properties.UserData.registered is false if the recording has no
% 'imageFieldRegistration' document; the positions are then the stored ones.

    arguments
        S (1,1)
        fitT table
        roiT table
        regT table
        probe (1,1)
        probeIndex (1,1) double
        epoch (1,:) char
        coordinates (1,1) string {mustBeMember(coordinates, ["image" "stack" "stored"])} = "image"
    end

    mine = roiT(roiT.probeIndex == probeIndex, {'elementId', 'elementName', 'subjectId'});
    T = innerjoin(fitT(fitT.epochid == string(epoch), :), mine, 'Keys', 'elementId');
    posT = ndi.fun.docTable.imageROI(S, probe, epoch);
    T = outerjoin(T, posT(:, {'elementId', 'x', 'y', 'verticesX', 'verticesY'}), ...
        'Keys', 'elementId', 'Type', 'left', 'MergeKeys', true);

    T.depth = NaN(height(T), 1);
    T.probeReference = repmat(probe.reference, height(T), 1);
    T.fieldEpochid = repmat(string(epoch), height(T), 1);
    registered = false;
    driftX = 0; driftY = 0; offsetX = 0; offsetY = 0;
    k = find(regT.probeId == string(probe.id()) & regT.epochid == string(epoch), 1);
    if ~isempty(k)
        registered = true;
        T.depth(:) = regT.depth(k);
        driftX = regT.driftX(k); driftY = regT.driftY(k);
        offsetX = regT.offsetX(k); offsetY = regT.offsetY(k);
    end
    switch coordinates
        case "image"
            T = ndi.fun.table.shiftPositions(T, driftX, driftY);
        case "stack"
            T = ndi.fun.table.shiftPositions(T, driftX + offsetX, driftY + offsetY);
        case "stored"
    end
    T.Properties.UserData = struct('registered', registered, 'coordinates', coordinates, ...
        'offset', [offsetX offsetY], 'drift', [driftX driftY]);
end
