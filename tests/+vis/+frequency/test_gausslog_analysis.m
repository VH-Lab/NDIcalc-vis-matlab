classdef test_gausslog_analysis < matlab.unittest.TestCase
    % TEST_GAUSSLOG_ANALYSIS - L50, Pref and H50 of fit_gausslog are frequencies of the fitted curve

    properties (TestParameter)
        analysis = struct('spatial', @vis.frequency.spatial_frequency_analysis, ...
            'temporal', @vis.frequency.temporal_frequency_analysis);
    end

    methods (Test)

        function testKnownCurve(testCase, analysis)
            % a log-Gaussian with its peak at 1.5 and a width of 0.3 decades
            peak = 1.5;
            width = 0.3;
            f = 0.1*2.^(0:0.5:7);
            r = vlt.math.gausslog(f, [0 10 peak width]);
            fit = analysis(struct('curve', [f; r; 0.1*ones(size(f)); 0.1*ones(size(f))])).fit_gausslog;

            testCase.verifyEqual(fit.parameters(:)', [0 10 peak width], 'RelTol', 1e-3);
            % half the maximum is this factor below and above the peak
            half = 10^(width*sqrt(2*log(2)));
            % the 100 frequencies at which the fit is examined are 10% apart
            testCase.verifyEqual(fit.Pref, peak, 'RelTol', 0.1);
            testCase.verifyEqual(fit.L50, peak/half, 'RelTol', 0.1);
            testCase.verifyEqual(fit.H50, peak*half, 'RelTol', 0.1);
            testCase.verifyEqual(fit.bandwidth, log2(fit.H50/fit.L50), 'RelTol', 1e-9);
        end

    end
end
