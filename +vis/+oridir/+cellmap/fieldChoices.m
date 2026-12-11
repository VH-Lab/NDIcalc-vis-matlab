function [choices, probes] = fieldChoices(S, fitT, roiT, probes)
% FIELDCHOICES - The imaging fields of a session that have orientation / direction fits
%
% [CHOICES, PROBES] = vis.oridir.cellmap.fieldChoices(S)
% [CHOICES, PROBES] = vis.oridir.cellmap.fieldChoices(S, FITT, ROIT, PROBES)
%
% An imaging field with fits is a two-photon imaging probe (a stack
% location) and a recording. CHOICES has one row for each, with the
% variables 'probeIndex' (the index in the cell array PROBES), 'probeName',
% 'probeReference', 'epochid' and 'numFits'.
%
% FITT, ROIT and PROBES are the outputs of vis.oridir.cellmap.fitTable
% and ndi.fun.docTable.roiElement; they are read if not given.

    arguments
        S (1,1)
        fitT table = table()
        roiT table = table()
        probes cell = {}
    end

    if isempty(fitT)
        fitT = vis.oridir.cellmap.fitTable(S);
    end
    if isempty(roiT) && isempty(probes)
        [roiT, probes] = ndi.fun.docTable.roiElement(S);
    end

    probeIndex = zeros(0,1); probeName = strings(0,1); probeReference = zeros(0,1);
    epochid = strings(0,1); numFits = zeros(0,1);
    if ~isempty(fitT) && ~isempty(roiT)
        [found, loc] = ismember(fitT.elementId, roiT.elementId);
        fitProbe = zeros(height(fitT), 1);
        fitProbe(found) = roiT.probeIndex(loc(found));
        for k = 1:numel(probes)
            epochsHere = unique(fitT.epochid(fitProbe == k & fitT.epochid ~= ""));
            for e = 1:numel(epochsHere)
                probeIndex(end+1,1) = k; %#ok<AGROW>
                probeName(end+1,1) = string(probes{k}.name); %#ok<AGROW>
                probeReference(end+1,1) = probes{k}.reference; %#ok<AGROW>
                epochid(end+1,1) = epochsHere(e); %#ok<AGROW>
                numFits(end+1,1) = sum(fitProbe == k & fitT.epochid == epochsHere(e)); %#ok<AGROW>
            end
        end
    end
    choices = table(probeIndex, probeName, probeReference, epochid, numFits);
end
