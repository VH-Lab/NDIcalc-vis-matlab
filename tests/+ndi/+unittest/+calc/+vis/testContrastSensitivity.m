classdef testContrastSensitivity < ndi.unittest.calc.sessionSetup
	methods (Test)
		function test_calculation(testCase)
			obj = ndi.calc.vis.contrast_sensitivity(testCase.S);
			% Every self-test the calculator declares, not just the first.
			% Omitting testIndexes runs 1:numberOfSelfTests, so this stays
			% correct if that number changes.
			obj.verifySelfTests(testCase);
		end

		function testTwoPresentations(testCase)
			% each document uses the responses to its own stimulus presentation
			S = testCase.S;
			mock = ndi.mock.fun.subject_stimulator_neuron(S);
			rmax = [20 6];
			for i=1:2
				[presentation_id{i},scalar_id{i}] = testCase.addPresentation(mock,rmax(i));
			end
			ndi.calc.vis.contrast_tuning(S).run('Replace');

			calc = ndi.calc.vis.contrast_sensitivity(S);
			parameters = calc.default_search_for_input_parameters();
			parameters.query.query = ndi.query('element.type','exact_string','spikes','');
			docs = calc.run('Replace',parameters);

			testCase.assertNumElements(docs,2);
			found = cellfun(@(d) d.dependency_value('stimulus_presentation_id'),docs,'UniformOutput',false);
			for i=1:2
				match = find(strcmp(presentation_id{i},found));
				testCase.assertNumElements(match,1);
				doc = docs{match};
				testCase.verifyEqual(doc.dependency_value('stimulus_response_scalar_id'),scalar_id{i});
				cs = doc.document_properties.contrastsensitivity_calc;
				% the maximum responses of the fits, one per spatial frequency
				testCase.verifyEqual(cs.parameters_RBN(1,:),rmax(i)*[1 0.5 0.25],'RelTol',0.05);
			end
		end
	end

	methods (Access = private)
		function [presentation_id,scalar_id] = addPresentation(testCase,mock,rmax)
			% a presentation of 11 contrasts at 3 spatial frequencies and a
			% blank, and the responses to it of a cell with the maximum RMAX
			S = testCase.S;
			frequencies = [0.05 0.1 0.2];
			contrasts = 0:0.1:1;
			n = numel(contrasts);
			reps = 5;

			stimuli = struct('parameters',{});
			for f = frequencies
				for c = contrasts
					stimuli(end+1).parameters = struct('sFrequency',f,'contrast',c,'is_blank',0);
				end
			end
			stimuli(end+1).parameters = struct('sFrequency',[],'contrast',[],'is_blank',1);
			blank = numel(stimuli);

			times = vlt.data.emptystruct('clocktype','stimopen','onset','offset','stimclose','stimevents');
			for m=1:blank
				onset = 3*(m-1);
				times(m) = struct('clocktype','dev_local_time','stimopen',onset,'onset',onset,...
					'offset',onset+2,'stimclose',onset+2,'stimevents',[onset 1]);
			end
			filename = ndi.file.temp_name();
			ndi.database.fun.write_presentation_time_structure(filename,times);

			doc = ndi.document('stimulus_presentation','stimulus_presentation',...
				struct('stimuli',stimuli,'presentation_order',1:blank)) + S.newdocument();
			doc = doc.set_dependency_value('stimulus_element_id',mock.mock_stimulator.id());
			doc = doc.add_file('presentation_time.bin',filename);
			S.database_add(doc);
			presentation_id = doc.id();

			element_id = mock.mock_spikes.id();
			doc = ndi.document('stimulus_response_scalar') + S.newdocument();
			doc = doc.setproperties('stimulus_response_scalar.response_type','mean');
			% the calculators do not look at the last two
			for name = {'element_id','stimulator_id','stimulus_control_id',...
					'stimulus_response_scalar_parameters_id'}
				doc = doc.set_dependency_value(name{1},element_id);
			end
			doc = doc.set_dependency_value('stimulus_presentation_id',presentation_id);
			S.database_add(doc);
			scalar_id = doc.id();

			stream = RandStream('twister','Seed',1);
			for j=1:numel(frequencies)
				response = rmax*2^(1-j) * contrasts.^2 ./ (0.3^2+contrasts.^2);
				zero = zeros(reps,n);
				% one row per trial, one column per stimulus
				curve = struct('independent_variable_label',{{'Contrast'}},...
					'independent_variable_value',contrasts,'stimid',(j-1)*n+(1:n),...
					'stimulus_presentation_number',1,'response_units','Hz',...
					'response_mean',response,'response_stddev',zeros(1,n),'response_stderr',zeros(1,n),...
					'individual_responses_real',repmat(response,reps,1)+0.01*randn(stream,reps,n),...
					'individual_responses_imaginary',zero,'control_stimid',blank,...
					'control_response_mean',zeros(1,n),'control_response_stddev',zeros(1,n),...
					'control_response_stderr',zeros(1,n),'control_individual_responses_real',zero,...
					'control_individual_responses_imaginary',zero);
				doc = ndi.document('stimulus_tuningcurve','stimulus_tuningcurve',curve) + S.newdocument();
				doc = doc.set_dependency_value('element_id',element_id);
				doc = doc.set_dependency_value('stimulus_response_scalar_id',scalar_id);
				S.database_add(doc);
			end
		end
	end
end
