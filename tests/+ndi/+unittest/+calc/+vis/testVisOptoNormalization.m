classdef testVisOptoNormalization < ndi.unittest.calc.sessionSetup
	% Tests for ndi.calc.vis.vis_opto_normalization
	%
	% The fitting functions (vis.normalization.*) have their own unit tests in
	% tests/+vis/+normalization.

	methods (Test)

		function test_construction(testCase)
			obj = ndi.calc.vis.vis_opto_normalization(testCase.S);
			testCase.verifyClass(obj, 'ndi.calc.vis.vis_opto_normalization');
		end

		function test_documentation_files(testCase)
			for t = {'general', 'searching for inputs', 'output'}
				txt = ndi.calculator.docfiletext('ndi.calc.vis.vis_opto_normalization', t{1});
				testCase.verifyNotEmpty(txt, ['Empty documentation: ' t{1}]);
			end
		end

		function test_default_input_parameters(testCase)
			ip = ndi.calc.vis.vis_opto_normalization.default_input_parameters();
			testCase.verifyEqual(ip.method, 'twoStage');
			testCase.verifyEqual(ip.max_opto_drive, 100);
			testCase.verifyEqual(ip.num_starts, 50);
			ip2 = ndi.calc.vis.vis_opto_normalization.complete_input_parameters(struct('method', "oneStage"));
			testCase.verifyEqual(ip2.method, 'oneStage');
			testCase.verifyEqual(ip2.seed, 0);
			testCase.verifyError(@() ndi.calc.vis.vis_opto_normalization.complete_input_parameters( ...
				struct('method', 'threeStage')), 'ndi:calc:vis:vis_opto_normalization:badMethod');
		end

		function test_run(testCase)
			% Run the calculator on a tuning curve made from known parameters
			% and check the stored fit, the nested tests, the data table and
			% the plot.
			p = [0.3 2 1.5 0.3 0.2 0.5 1.2 0.8 3 30];
			[cp, co, lp, lo] = vis.normalization.test_normalization.design();
			r = vis.normalization.predict(p, cp, co, lp/100, lo/100);
			tc = struct('independent_variable_label', ...
				{{'vis_pref_contrast,vis_orth_contrast,opto_pref_drive,opto_orth_drive'}}, ...
				'independent_variable_value', [cp co lp lo], ...
				'stimid', 1:numel(cp), ...
				'stimulus_presentation_number', [], ...
				'response_mean', r', ...
				'response_stddev', ones(1, numel(cp)), ...
				'response_stderr', ones(1, numel(cp)), ...
				'individual_responses_real', [], ...
				'individual_responses_imaginary', [], ...
				'control_stimid', [], ...
				'control_response_mean', [], ...
				'control_response_stddev', [], ...
				'control_response_stderr', [], ...
				'control_individual_responses_real', [], ...
				'control_individual_responses_imaginary', [], ...
				'response_units', 'spikes/s');
			tdoc = ndi.document('stimulus_tuningcurve', 'stimulus_tuningcurve', tc) + testCase.S.newdocument();
			tdoc = tdoc.set_dependency_value('element_id', ndi.ido().id());
			tdoc = tdoc.set_dependency_value('stimulus_response_scalar_id', ndi.ido().id());
			testCase.S.database_add(tdoc);

			obj = ndi.calc.vis.vis_opto_normalization(testCase.S);
			parameters = obj.default_search_for_input_parameters();
			parameters.input_parameters.num_starts = 8;
			docs = obj.run('Replace', parameters);
			testCase.verifyNumElements(docs, 1);
			v = docs{1}.document_properties.vis_opto_normalization;
			testCase.verifyEqual(v.properties.method, 'twoStage');
			testCase.verifyEqual(v.properties.response_units, 'spikes/s');
			testCase.verifyEqual(v.fit.N, 73);
			testCase.verifyGreaterThan(v.fit.r2_overall, 0.9999);
			testCase.verifyEqual(v.fit.parameters(:)', p, 'RelTol', 0.05);
			testCase.verifyEqual(docs{1}.dependency_value('stimulus_tuningcurve_id'), tdoc.id());
			% the model has light weights, so removing them is significant
			testCase.verifyLessThan(v.nested_tests.opto_test.p_value, 0.001);
			testCase.verifyEqual(v.nested_tests.opto_test.df1, 4);
			testCase.verifyEqual(v.nested_tests.orth_test.df1, 2);

			T = ndi.calc.vis.vis_opto_normalization.data_table(v);
			testCase.verifyEqual(height(T), 73);
			testCase.verifyEqual(sum(T.Condition == 1), 25);
			testCase.verifyTrue(all(isnan(T.Vis_Orth_Contrast(T.Condition == 2))));
			testCase.verifyTrue(all(isnan(T.Vis_Pref_Contrast(T.Condition == 3))));

			f = figure('Visible', 'off');
			cleanup = onCleanup(@() close(f));
			h = obj.plot(docs{1}, 'newfigure', 0);
			testCase.verifyNumElements(h.axes, 3);
		end
	end
end
