function T = bootstrapTable(S, options)
% BOOTSTRAPTABLE - Direction index and preference of every bootstrap simulation, per cell
%
% T = vis.oridir.cellmap.bootstrapTable(S, ...)
%
% Reads the 'orientation_direction_tuning_bootstrap' documents of the
% ndi.session S. Each holds the double gaussian fit parameters
% [Rsp Rp Op sigma Rn] of each bootstrap simulation of one cell in one
% recording. For each simulation the fit is evaluated at 0:359 degrees and:
%
%   - the direction index is computed with vis.oridir.index.fit2fitdi,
%     (Rpref - Rnull) / Rpref (see vis.oridir.cellmap.fitParams2indexes);
%   - the direction preference is the angle where the fit is largest;
%   - the signed direction index is the direction index with a sign: positive
%     if the direction preference of the simulation is within 90 degrees of
%     the direction preference of the fit to the real data (the point
%     estimate of the document), negative if it is closer to the opposite
%     direction.
%
% T has one row per document, with the variables 'bootstrapDocumentId',
% 'elementId', 'epochid', 'numBootstrap', and 'bootstrapDirectionIndex',
% 'bootstrapDirectionPreference' and 'bootstrapSignedDirectionIndex' (cell arrays, each entry a row vector with
% one value per simulation; NaN for simulations with no fit).
%
% Angles are as stored. For the Li et al. (2008) import they are compass
% degrees relative to the animal.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'Epochs' ({})         | Only read the documents of these recordings.       |
% | 'ElementIds' ([])     | Only read the documents of these elements (a       |
% |                       | string array).                                     |
% |-----------------------|----------------------------------------------------|
%
% See also: vis.oridir.cellmap.fitParams2indexes, vis.oridir.index.fit2fitdi

    arguments
        S (1,1)
        options.Epochs cell = {}
        options.ElementIds string = string.empty
    end

    docs = {};
    try
        docs = S.database_search(ndi.query('', 'isa', 'orientation_direction_tuning_bootstrap'));
    catch
    end
    tcEpoch = vis.oridir.cellmap.tuningCurveEpochs(S);

    bootstrapDocumentId = strings(0,1); elementId = strings(0,1); epochid = strings(0,1);
    numBootstrap = zeros(0,1); bootstrapDirectionIndex = {}; bootstrapDirectionPreference = {};
    bootstrapSignedDirectionIndex = {};
    fitsFile = 'oridir_tuning_bootstrap_fits.ngrid';
    for i = 1:numel(docs)
        eId = string(ndi.fun.doc.dependencyValue(docs{i}, 'element_id'));
        tcId = ndi.fun.doc.dependencyValue(docs{i}, 'stimulus_tuningcurve_id');
        ep = "";
        if ~isempty(tcId) && isKey(tcEpoch, tcId)
            ep = string(tcEpoch(tcId));
        end
        if ~isempty(options.Epochs) && ~ismember(ep, string(options.Epochs))
            continue;
        end
        if ~isempty(options.ElementIds) && ~ismember(eId, options.ElementIds)
            continue;
        end
        dim = docs{i}.document_properties.ngrid.data_dim(:)';
        params = vis.oridir.cellmap.readBinaryDoc(S, docs{i}, fitsFile, 'double');
        params = reshape(params, dim);
        n = size(params, 1);
        pref0 = docs{i}.document_properties.orientation_direction_tuning_bootstrap.point_estimate.direction_angle_preference;
        if isempty(pref0)
            pref0 = NaN;
        end
        [di, pref, signedDi] = vis.oridir.cellmap.fitParams2indexes(params, pref0);
        bootstrapDocumentId(end+1,1) = string(docs{i}.id()); %#ok<AGROW>
        elementId(end+1,1) = eId; %#ok<AGROW>
        epochid(end+1,1) = ep; %#ok<AGROW>
        numBootstrap(end+1,1) = n; %#ok<AGROW>
        bootstrapDirectionIndex{end+1,1} = di; %#ok<AGROW>
        bootstrapDirectionPreference{end+1,1} = pref; %#ok<AGROW>
        bootstrapSignedDirectionIndex{end+1,1} = signedDi; %#ok<AGROW>
    end
    T = table(bootstrapDocumentId, elementId, epochid, numBootstrap, bootstrapDirectionIndex, ...
        bootstrapDirectionPreference, bootstrapSignedDirectionIndex);
end
