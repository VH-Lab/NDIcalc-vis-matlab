classdef test_fitParams2indexes < matlab.unittest.TestCase

    methods (Test)

        function testDirectionIndexAndPreference(testCase)
            % Rsp=0, Rp=10, Op=90, sigma=20, Rn=5: index is about (10-5)/10
            params = [0 10 90 20 5];
            [di, pref] = vis.oridir.cellmap.fitParams2indexes(params);
            testCase.verifyEqual(pref, 90);
            testCase.verifyEqual(di, 0.5, 'AbsTol', 0.02);
        end

        function testPreferenceFollowsLargerPeak(testCase)
            % the second peak is larger, so the preference is Op + 180
            params = [0 5 90 20 10];
            [di, pref] = vis.oridir.cellmap.fitParams2indexes(params);
            testCase.verifyEqual(pref, 270);
            testCase.verifyEqual(di, 0.5, 'AbsTol', 0.02);
        end

        function testSignedIndex(testCase)
            params = [0 10 90 20 5; 0 5 90 20 10];
            [di, ~, signedDi] = vis.oridir.cellmap.fitParams2indexes(params, 80);
            testCase.verifyGreaterThan(signedDi(1), 0);
            testCase.verifyLessThan(signedDi(2), 0);
            testCase.verifyEqual(abs(signedDi), di, 'AbsTol', 1e-12);
        end

        function testNaNRowsAndNoReference(testCase)
            params = [0 10 90 20 5; NaN 10 90 20 5];
            [di, pref, signedDi] = vis.oridir.cellmap.fitParams2indexes(params);
            testCase.verifyTrue(isnan(di(2)) && isnan(pref(2)));
            testCase.verifyTrue(all(isnan(signedDi)));
            [~, ~, signedDi] = vis.oridir.cellmap.fitParams2indexes(params, 90);
            testCase.verifyFalse(isnan(signedDi(1)));
            testCase.verifyTrue(isnan(signedDi(2)));
        end

    end
end
