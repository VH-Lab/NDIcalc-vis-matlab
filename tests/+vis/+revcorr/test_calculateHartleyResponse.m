classdef test_calculateHartleyResponse < matlab.unittest.TestCase
    % TEST_CALCULATEHARTLEYRESPONSE - unit tests for the simulated response to a Hartley stimulus
    %
    % calculateHartleyResponse and generate_STA never draw the movie of the
    % stimulus. These tests compare them with the definition: the mean of the
    % movie times the receptive field, and the mean of the movies of all spikes.

    properties
        M = 6
        s
        kx
        ky
        frameTimes
    end

    methods (TestMethodSetup)
        function makeStimulus(testCase)
            % 60 frames that start at 3 s, with negative numbers too
            i = (0:59)';
            testCase.frameTimes = 3 + 0.1*i;
            testCase.s = 1 - 2*mod(floor(i/7), 2);
            testCase.kx = mod(i, 5) - 2;
            testCase.ky = mod(floor(i/5), 4) - 1;
        end
    end

    methods (Test)

        function testResponseIsMeanOfMovieTimesRF(testCase)
            steps = 8;
            [r,c,k] = ndgrid(1:testCase.M, 1:testCase.M, 1:steps);
            rf = sin(r + 2*c.^2 + 3*k); % no symmetry in any dimension
            dt = 0.025;
            [response, spikeTimes] = vis.revcorr.calculateHartleyResponse(testCase.s, ...
                testCase.kx, testCase.ky, testCase.frameTimes, rf, 'rfDeltaT', dt, ...
                'responseDeltaT', 0.07, 'threshold', 0.01, 'Verbose', false);

            times = testCase.frameTimes(1):0.07:testCase.frameTimes(end)+steps*dt;
            expected = zeros(numel(times),1);
            for i = 1:numel(times)
                movie = testCase.movie(times(i)-steps*dt, times(i), steps);
                expected(i) = mean(movie .* rf(:,:,end:-1:1), 'all');
            end
            testCase.assertGreaterThan(max(abs(expected)), 0.01);
            testCase.verifyEqual(response, expected, 'AbsTol', 1e-12);
            testCase.verifyEqual(spikeTimes, times(expected>0.01), 'AbsTol', 1e-12);
        end

        function testSTAIsMeanOfMovies(testCase)
            % spikes before, during and after the stimulus, so that some lags
            % show a grey screen
            spikes = [2.9; 3.07; 4.123; 5.5551; 8.95; 9.03];
            T = (-0.10:0.05:0.25)';
            expected = zeros(testCase.M, testCase.M, numel(T));
            for i = 1:numel(spikes)
                expected = expected + testCase.movie(spikes(i)-T(end), spikes(i)-T(1), numel(T));
            end
            sta = vis.revcorr.generate_STA(testCase.s, testCase.kx, testCase.ky, ...
                testCase.frameTimes, spikes, T(end)-T(1), T, numel(T), testCase.M);
            testCase.verifyEqual(sta, expected/numel(spikes), 'AbsTol', 1e-12);
        end

        function testSignificanceOfEachValue(testCase)
            sta = reshape([-1 -0.3 -0.1 -0.01 0 0.01 0.1 0.3 1 NaN 0.2 -0.2], 2, 3, 2);
            [p_val, cdf, rescale] = vis.revcorr.calc_significance(sta, 50);
            testCase.verifySize(rescale, size(sta));
            for i = 1:numel(sta)
                c = vis.revcorr.get_cdf_val(sta(i), 50);
                if c >= 0.5
                    p = -log10(2*(1-c));
                else
                    p = log10(2*c);
                end
                r = 0;
                if p >= -log10(2*0.05)
                    r = vlt.math.rescale(p, [-log10(2*0.05) -log10(2*1e-8)], [193 256]);
                elseif p <= log10(2*0.05)
                    r = vlt.math.rescale(p, [log10(2*1e-8) log10(2*0.05)], [0 64]);
                end
                testCase.verifyEqual([cdf(i) p_val(i) rescale(i)], [c p r]);
            end
        end

    end

    methods (Access = private)
        function b = movie(testCase, t0, t1, n)
            [p, times] = vis.revcorr.get_frames(testCase.s, testCase.kx, testCase.ky, ...
                testCase.frameTimes, t0, t1);
            b = vis.revcorr.hartley_stimulus_resampled_time(testCase.M, p, times, t0, t1, n);
        end
    end

end
