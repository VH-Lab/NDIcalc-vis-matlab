function T = epochConditions(S)
% EPOCHCONDITIONS - Which recordings of a session were made before and after artificial visual stimulation
%
% T = vis.oridir.cellmap.epochConditions(S)
%
% Reads the stimulus approach documents ('openminds_stimulus') of the
% ndi.session S and returns a table with one row per epoch that has any,
% with the variables:
%   epochid      : the id of the epoch (recording)
%   approach     : the names of its approaches and purposes, separated by
%                  commas
%   isBefore     : true if it was made before artificial visual stimulation
%                  (training)
%   isAfter      : true if it was made after artificial visual stimulation
%   isDirection  : true if its purpose was assessing direction of motion tuning
%
% T has no rows if the session has no stimulus approach documents.

    arguments
        S (1,1)
    end

    docs = S.database_search(ndi.query('', 'isa', 'openminds_stimulus'));
    docEpoch = strings(0,1); docName = strings(0,1);
    for i = 1:numel(docs)
        p = docs{i}.document_properties;
        if ~isfield(p, 'epochid') || ~isfield(p, 'openminds') || ~isfield(p.openminds, 'fields') ...
                || ~isfield(p.openminds.fields, 'name')
            continue
        end
        docEpoch(end+1,1) = string(p.epochid.epochid); %#ok<AGROW>
        docName(end+1,1) = string(p.openminds.fields.name); %#ok<AGROW>
    end
    epochid = unique(docEpoch);
    approach = strings(numel(epochid), 1);
    for i = 1:numel(epochid)
        approach(i) = strjoin(unique(docName(docEpoch == epochid(i)), 'stable'), ",");
    end
    low = lower(approach);
    isBefore = contains(low, "before artificial visual stimulation");
    isAfter = contains(low, "after artificial visual stimulation");
    isDirection = contains(low, "direction of motion tuning");
    T = table(epochid, approach, isBefore, isAfter, isDirection);
end
