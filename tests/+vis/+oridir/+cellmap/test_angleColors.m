classdef test_angleColors < matlab.unittest.TestCase

    methods (Test)

        function testPeriodAndNaN(testCase)
            [c, cmap] = vis.oridir.cellmap.angleColors([0; 360; 180; NaN], 360);
            testCase.verifySize(c, [4 3]);
            testCase.verifyEqual(c(1,:), c(2,:));       % 0 and 360 are the same direction
            testCase.verifyNotEqual(c(1,:), c(3,:));
            testCase.verifyEqual(c(4,:), [0 0 0]);      % NaN is black
            testCase.verifyEqual(c(1,:), cmap(1,:));
        end

        function testOrientationPeriod(testCase)
            c = vis.oridir.cellmap.angleColors([45; 225], 180);
            testCase.verifyEqual(c(1,:), c(2,:));       % same orientation
        end

    end
end
