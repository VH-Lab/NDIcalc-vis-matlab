classdef testHartleySpikeWindow < ndi.unittest.calc.sessionSetup
	% TESTHARTLEYSPIKEWINDOW - the hartley calculator reads the spikes from stimulus onset to offset
	%
	% The self-test of the calculator has a stimulus that starts at 0 and no
	% spikes near its end, so it does not show which spikes are read.

	properties (Access = private)
		SavedPixelsPerCm
	end

	methods (TestClassSetup)
		function setupNewStimGlobals(testCase)
			% hartleystim needs the scale of the display; see testHartley
			NewStimGlobals;
			global pixels_per_cm
			testCase.SavedPixelsPerCm = pixels_per_cm;
			pixels_per_cm = 20;
		end
	end

	methods (TestClassTeardown)
		function restoreNewStimGlobals(testCase)
			global pixels_per_cm
			pixels_per_cm = testCase.SavedPixelsPerCm;
		end
	end

	methods (Test)
		function testSpikesFromOnsetToOffset(testCase)
			S = testCase.S;

			P = struct('M',20,'L_absmax',3,'K_absmax',3,'sfmax',100,'fps',10,...
				'chromhigh',[255 255 255],'chromlow',[0 0 0],'rect',[0 0 20 20],...
				'reps',5,'windowShape',0,'distance',30,'contrast',1,...
				'background',0.5,'backdrop',0.5,'randState',[(1:32)'/33; 0; 0; 2^-21]);
			P.dispprefs = {};
			s = hartleynumbers(hartleystim(P));

			onset = 3;
			frameTimes = onset + (0:numel(s)-1)' / P.fps;
			offset = frameTimes(end);
			inside = [onset+0.05; onset+1.5; offset-2.5; offset-1; offset-0.05];
			spikes = [0.5; onset-0.05; inside; offset+0.05; offset+2];

			mock = ndi.mock.fun.subject_stimulator_neuron(S);
			t0_t1 = [0 offset+5; 0 offset+5];
			mock.mock_spikes.addepoch('mockepoch','dev_local_time,utc',t0_t1,spikes,ones(size(spikes)));
			mock.mock_stimulator.addepoch('mockepoch','dev_local_time,utc',t0_t1,[],[]);

			presentation = struct('presentation_order',1,'stimuli',struct('parameters',P));
			stim_doc = ndi.document('stimulus_presentation','stimulus_presentation',presentation,...
				'epochid',struct('epochid','mockepoch')) + S.newdocument();
			stim_doc = stim_doc.set_dependency_value('stimulus_element_id',mock.mock_stimulator.id());
			timing = struct('clocktype','dev_local_time','stimopen',onset,'onset',onset,...
				'offset',offset,'stimclose',offset,'stimevents',[frameTimes ones(size(frameTimes))]);
			filename = ndi.file.temp_name();
			ndi.database.fun.write_presentation_time_structure(filename,timing);
			S.database_add(stim_doc.add_file('presentation_time.bin',filename));

			calc = ndi.calc.vis.hartley(S);
			docs = calc.run('Replace',calc.default_search_for_input_parameters());
			testCase.assertNumElements(docs,1);

			[~,~,spikesRead] = calc.read_stimulus_and_spikes(docs{1});
			testCase.verifyEqual(spikesRead(:),inside,'AbsTol',1e-6);
		end
	end
end
