classdef testResponseSignificance < ndi.unittest.calc.sessionSetup
	% TESTRESPONSESIGNIFICANCE - the ANOVAs compare raw responses with the raw control
	%
	% The self-tests of the calculators have a control response of 0, so they do
	% not show whether the control is subtracted from the responses.

	properties (TestParameter)
		calculator = struct( ...
			'oridir', struct('name','oridir_tuning','type','orientation_direction_tuning','label','angle'), ...
			'contrast', struct('name','contrast_tuning','type','contrast_tuning','label','contrast'), ...
			'spatial', struct('name','spatial_frequency_tuning','type','spatial_frequency_tuning','label','spatial_frequency'), ...
			'temporal', struct('name','temporal_frequency_tuning','type','temporal_frequency_tuning','label','temporal_frequency'), ...
			'speed', struct('name','speed_tuning','type','speed_tuning','label','speed'));
	end

	methods (Test)
		function testBaselineIsNotAResponse(testCase,calculator)
			% every stimulus, and the control, has the same 20 spikes/s with some noise
			noise = testCase.noise();
			[tuning_doc,x] = testCase.makeTuningDoc(calculator.label,20+noise(1:8,:),20+noise(9,:));
			p = testCase.significance(calculator,tuning_doc,x);

			groups = repelem((1:9)',5);
			values = reshape(20+noise',[],1);
			testCase.verifyEqual(p.visual_response_anova_p,anova1(values,groups,'off'),'RelTol',1e-6);
			testCase.verifyEqual(p.across_stimuli_anova_p,...
				anova1(values(1:40),groups(1:40),'off'),'RelTol',1e-6);
			testCase.verifyGreaterThan(p.visual_response_anova_p,0.001);
		end

		function testResponseOfTwiceTheControl(testCase,calculator)
			% minus the control these responses equal the control, but the cell does respond
			noise = testCase.noise();
			[tuning_doc,x] = testCase.makeTuningDoc(calculator.label,20+noise(1:8,:),10+noise(9,:));
			p = testCase.significance(calculator,tuning_doc,x);
			testCase.verifyLessThan(p.visual_response_anova_p,1e-6);
			testCase.verifyGreaterThan(p.across_stimuli_anova_p,0.001);
		end

		function testComplexResponses(testCase)
			noise = testCase.noise();
			response = (5+noise(1:8,:)) * exp(0.7i);
			control = (5+noise(9,:)) * exp(-2i);
			tuning_doc = testCase.makeTuningDoc('angle',response,control);
			[p_across,p_visual] = vis.tuningcurve_significance(tuning_doc);
			groups = repelem((1:9)',5);
			values = reshape(5+noise',[],1);
			testCase.verifyEqual(p_visual,anova1(values,groups,'off'),'RelTol',1e-6);
			testCase.verifyEqual(p_across,anova1(values(1:40),groups(1:40),'off'),'RelTol',1e-6);
		end
	end

	methods (Access = private)
		function noise = noise(~)
			% one row per stimulus (the last is the control), one column per trial
			noise = 0.5*randn(RandStream('twister','Seed',1),9,5);
		end

		function p = significance(testCase,calculator,tuning_doc,x)
			if strcmp(calculator.name,'speed_tuning')
				tc = vis.speed.extract_tuning_curve(testCase.S,tuning_doc);
				p = tc.significance;
				mean_response = tc.tuning_curve.mean;
			else
				method = struct('oridir_tuning','calculate_oridir_indexes',...
					'contrast_tuning','calculate_contrast_indexes',...
					'spatial_frequency_tuning','calculate_spatial_frequency_indexes',...
					'temporal_frequency_tuning','calculate_temporal_frequency_indexes');
				calc = feval(['ndi.calc.vis.' calculator.name],testCase.S);
				doc = calc.(method.(calculator.name))(tuning_doc);
				result = doc.document_properties.(calculator.type);
				p = result.significance;
				mean_response = result.tuning_curve.mean;
			end
			% the tuning curve, which the fits use, still has the control subtracted
			testCase.verifyEqual(mean_response(:),x.mean_minus_control(:),'AbsTol',1e-9);
		end

		function [tuning_doc,x] = makeTuningDoc(testCase,label,response,control)
			S = testCase.S;
			n = size(response,1);
			reps = size(response,2);
			switch label
				case 'angle'
					value = (0:n-1)'*360/n;
				case 'contrast'
					value = (1:n)'/n;
				case 'speed'
					value = [ repelem([0.05;0.1],n/2) repmat(2.^(0:n/2-1)',2,1) ];
				otherwise
					value = 0.05*2.^(0:n-1)';
			end
			labels = {label};
			if strcmp(label,'speed')
				labels = {'spatial_frequency','temporal_frequency'};
			end
			x.mean_minus_control = mean(response-control,2);
			if ~isreal(x.mean_minus_control)
				x.mean_minus_control = abs(x.mean_minus_control);
			end

			mock = ndi.mock.fun.subject_stimulator_neuron(S);
			element_id = mock.mock_spikes.id();

			scalar_doc = ndi.document('stimulus_response_scalar') + S.newdocument();
			scalar_doc = scalar_doc.setproperties('stimulus_response_scalar.response_type','mean');
			for name = {'element_id','stimulator_id','stimulus_presentation_id',...
					'stimulus_control_id','stimulus_response_scalar_parameters_id'}
				scalar_doc = scalar_doc.set_dependency_value(name{1},element_id);
			end
			S.database_add(scalar_doc);

			% one row per trial, one column per stimulus
			control = repmat(control,n,1);
			curve = struct('independent_variable_label',{labels},...
				'independent_variable_value',value,'stimid',(1:n)',...
				'response_mean',abs(mean(response,2))','response_stddev',zeros(1,n),...
				'response_stderr',zeros(1,n),...
				'individual_responses_real',real(response).',...
				'individual_responses_imaginary',imag(response).',...
				'stimulus_presentation_number',reshape(1:n*reps,n,reps)',...
				'control_stimid',(n+1)*ones(n,1),...
				'control_response_mean',abs(mean(control,2))',...
				'control_response_stddev',zeros(1,n),'control_response_stderr',zeros(1,n),...
				'control_individual_responses_real',real(control).',...
				'control_individual_responses_imaginary',imag(control).',...
				'response_units','Spikes/s');
			tuning_doc = ndi.document('stimulus_tuningcurve','stimulus_tuningcurve',curve) + S.newdocument();
			tuning_doc = tuning_doc.set_dependency_value('element_id',element_id);
			tuning_doc = tuning_doc.set_dependency_value('stimulus_response_scalar_id',scalar_doc.id());
		end
	end
end
