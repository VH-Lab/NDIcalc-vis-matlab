function [across_stimuli_p, visual_response_p] = tuningcurve_significance(tuning_doc)
% TUNINGCURVE_SIGNIFICANCE - does a cell respond, and do its responses differ across stimuli?
%
%  [ACROSS_STIMULI_P, VISUAL_RESPONSE_P] = vis.tuningcurve_significance(TUNING_DOC)
%
%  Given a 'stimulus_tuningcurve' document, returns the P values of two
%  one-way ANOVAs of the responses on single trials:
%
%  ACROSS_STIMULI_P   - across all stimuli
%  VISUAL_RESPONSE_P  - across all stimuli and the control stimulus
%
%  The responses are NOT control-subtracted, unlike those that are used for
%  tuning curves and fits. Here the control stimulus is a group of its own. If
%  it were also subtracted from the other groups, a cell that does not respond
%  would differ from the control by its baseline activity.
%
%  Complex responses (such as F1) are replaced by their magnitudes.
%
%  See also: NEURAL_RESPONSE_SIGNIFICANCE,
%    ndi.app.stimulus.tuning_response.tuningcurvedoc2vhlabrespstruct

    tuning_doc = ndi.app.stimulus.tuning_response.tuningdoc_fixcellarrays_static(tuning_doc);
    tc = tuning_doc.document_properties.stimulus_tuningcurve;

    raw = struct();
    raw.ind = cell(1,numel(tc.individual_responses_real));
    for i=1:numel(raw.ind)
        raw.ind{i} = real_or_magnitude(tc.individual_responses_real{i}, ...
            tc.individual_responses_imaginary{i});
    end
    raw.blankind = real_or_magnitude(tc.control_individual_responses_real{1}, ...
        tc.control_individual_responses_imaginary{1});

    [across_stimuli_p, visual_response_p] = neural_response_significance(raw);

end % tuningcurve_significance()

function r = real_or_magnitude(real_part, imaginary_part)
    r = real_part + sqrt(-1)*imaginary_part;
    if ~isreal(r)
        r = abs(r);
    end
end % real_or_magnitude()
