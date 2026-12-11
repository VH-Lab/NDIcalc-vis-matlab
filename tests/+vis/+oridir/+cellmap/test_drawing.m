classdef test_drawing < matlab.unittest.TestCase

    properties
        fig
        ax
    end

    methods (TestMethodSetup)
        function makeAxes(testCase)
            testCase.fig = figure('Visible', 'off');
            testCase.ax = axes(testCase.fig);
            testCase.addTeardown(@() close(testCase.fig));
        end
    end

    methods (Test)

        function testBarsAndArrows(testCase)
            % two cells, one with an arrow, plus one with no position
            h = vis.oridir.cellmap.drawBarsAndArrows(testCase.ax, [10; 20; NaN], [10; 20; 5], ...
                [0; 90; 45], [false; true; true], repmat([1 0 0], 3, 1), 'SymbolSize', 4);
            testCase.verifyNumElements(h, 3); % bar, bar and arrow

            % direction 0 is up: the bar is horizontal
            testCase.verifyEqual(h(1).YData, [10 10], 'AbsTol', 1e-9);
            testCase.verifyEqual(h(1).XData, [6 14], 'AbsTol', 1e-9);

            % direction 90 is right: the arrow goes from the centre to the right
            testCase.verifyEqual(h(3).XData(1:2), [20 24], 'AbsTol', 1e-9);
            testCase.verifyEqual(h(3).YData(1:2), [20 20], 'AbsTol', 1e-9);
        end

        function testPlotSymbols(testCase)
            T = table([10; 20; 30], [10; 20; 30], [0; 90; 180], [0.2; 0.8; 0.9], [0.01; 0.01; 0.5], ...
                'VariableNames', {'x', 'y', 'directionPreference', 'directionIndex', 'visualResponseP'});
            T = vis.oridir.cellmap.plotSymbols(testCase.ax, T);
            testCase.verifyEqual(T.plotted, [true; true; false]);
            testCase.verifyEqual(T.hasArrow, [false; true; false]);
        end

        function testCumulativeHistogram(testCase)
            h = vis.oridir.cellmap.cumulativeHistogram(testCase.ax, {[0.1 0.5 NaN], [0.2 0.4 0.9]}, ...
                ["a" "b"], 'XLabel', 'index');
            testCase.verifyNumElements(h, 2);
            testCase.verifyEqual(h(1).YData(end), 1);
            testCase.verifyEqual(numel(h(1).XData), 4); % two values and the two ends
        end

    end
end
