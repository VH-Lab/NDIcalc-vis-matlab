function T = fitTable(S)
% FITTABLE - All orientation / direction fits of a session, as a table
%
% T = vis.oridir.cellmap.fitTable(S)
%
% Reads every 'oridirtuning_calc' document of the ndi.session S. T has one
% row per document, with the variables:
%   documentId, elementId      : the fit document and the element it is of
%   epochid                    : the recording the responses come from ("" if
%                                it cannot be traced)
%   directionPreference        : fit.direction_angle_preference
%   directionIndex             : fit.direction_preferred_null_ratio
%   orientationIndex           : fit.orientation_preferred_orthogonal_ratio
%   visualResponseP            : significance.visual_response_anova_p
%   acrossStimuliP             : significance.across_stimuli_anova_p
%
% Angles are as stored. For the Li et al. (2008) import they are compass
% degrees relative to the animal (0 is up, 90 is right).
%
% See also: vis.oridir.cellmap.tuningCurveEpochs

    arguments
        S (1,1)
    end

    docs = S.database_search(ndi.query('', 'isa', 'oridirtuning_calc'));
    tcEpoch = vis.oridir.cellmap.tuningCurveEpochs(S);
    n = numel(docs);
    documentId = strings(n,1); elementId = strings(n,1); epochid = strings(n,1);
    directionPreference = NaN(n,1); directionIndex = NaN(n,1); orientationIndex = NaN(n,1);
    visualResponseP = NaN(n,1); acrossStimuliP = NaN(n,1);
    for i = 1:n
        documentId(i) = string(docs{i}.id());
        elementId(i) = string(ndi.fun.doc.dependencyValue(docs{i}, 'element_id'));
        tcId = ndi.fun.doc.dependencyValue(docs{i}, 'stimulus_tuningcurve_id');
        if ~isempty(tcId) && isKey(tcEpoch, tcId)
            epochid(i) = string(tcEpoch(tcId));
        end
        d = docs{i}.document_properties.orientation_direction_tuning;
        directionPreference(i) = d.fit.direction_angle_preference;
        directionIndex(i) = d.fit.direction_preferred_null_ratio;
        orientationIndex(i) = d.fit.orientation_preferred_orthogonal_ratio;
        visualResponseP(i) = d.significance.visual_response_anova_p;
        acrossStimuliP(i) = d.significance.across_stimuli_anova_p;
    end
    T = table(documentId, elementId, epochid, directionPreference, directionIndex, ...
        orientationIndex, visualResponseP, acrossStimuliP);
end
