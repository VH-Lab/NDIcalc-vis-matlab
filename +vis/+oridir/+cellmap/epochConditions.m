function T = epochConditions(S)
% EPOCHCONDITIONS - Which recordings of a session were made before and after artificial visual stimulation
%
% T = vis.oridir.cellmap.epochConditions(S)
%
% Reads the stimulus approaches of the epochs of the ndi.session S
% (ndi.fun.docTable.epoch) and returns a table with one row per epoch, with
% the variables:
%   epochid      : the id of the epoch (recording)
%   approach     : the names of its approaches and purposes
%   isBefore     : true if it was made before artificial visual stimulation
%                  (training)
%   isAfter      : true if it was made after artificial visual stimulation
%   isDirection  : true if its purpose was assessing direction of motion tuning
%
% T has no rows if the session has no stimulus approach documents.

    arguments
        S (1,1)
    end

    epochid = strings(0,1); approach = strings(0,1);
    try
        E = ndi.fun.docTable.epoch(S);
        if ismember('ApproachName', E.Properties.VariableNames)
            epochid = string(E.EpochDocumentIdentifier);
            approach = string(E.ApproachName);
            epochid = epochid(:); approach = approach(:);
            approach(ismissing(approach)) = "";
        end
    catch
    end
    low = lower(approach);
    isBefore = contains(low, "before artificial visual stimulation");
    isAfter = contains(low, "after artificial visual stimulation");
    isDirection = contains(low, "direction of motion tuning");
    T = table(epochid, approach, isBefore, isAfter, isDirection);
end
