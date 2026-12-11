function m = tuningCurveEpochs(S)
% TUNINGCURVEEPOCHS - The recording that each tuning curve document of a session comes from
%
% M = vis.oridir.cellmap.tuningCurveEpochs(S)
%
% M is a containers.Map from the id of each 'stimulus_tuningcurve' document
% of the ndi.session S to the id of the epoch (recording) of the element
% whose responses it holds. The epoch is that of the
% 'stimulus_response_scalar' document the tuning curve depends on.

    arguments
        S (1,1)
    end

    srsDocs = S.database_search(ndi.query('', 'isa', 'stimulus_response_scalar'));
    srsEpoch = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for i = 1:numel(srsDocs)
        srsEpoch(srsDocs{i}.id()) = srsDocs{i}.document_properties.stimulus_response.element_epochid;
    end
    tcDocs = S.database_search(ndi.query('', 'isa', 'stimulus_tuningcurve'));
    m = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for i = 1:numel(tcDocs)
        srsId = ndi.fun.doc.dependencyValue(tcDocs{i}, 'stimulus_response_scalar_id');
        if ~isempty(srsId) && isKey(srsEpoch, srsId)
            m(tcDocs{i}.id()) = srsEpoch(srsId);
        end
    end
end
