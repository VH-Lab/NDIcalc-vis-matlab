classdef test_exportCellTable < matlab.unittest.TestCase

    methods (Test)

        function testCsvRoundTrip(testCase)
            folder = tempname;
            mkdir(folder);
            testCase.addTeardown(@() rmdir(folder, 's'));

            T = table(["s1"; "s1"], ["e1"; "e2"], ["t1"; "t1"], [0.3; 0.7], ...
                {[0.1 0.2 0.3]; [0.5 0.6]}, {[10 20 30]; [40 50]}, {[0.1 -0.2 0.3]; [0.5 0.6]}, ...
                {[1; 2]; [3; 4]}, ...
                'VariableNames', {'sessionId', 'elementId', 'fieldEpochid', 'directionIndex', ...
                'bootstrapDirectionIndex', 'bootstrapDirectionPreference', ...
                'bootstrapSignedDirectionIndex', 'verticesX'});
            files = vis.oridir.cellmap.exportCellTable(T, fullfile(folder, 'out'), 'Format', "csv");
            testCase.verifyNumElements(files, 2);

            cells = readtable(files(1), 'TextType', 'string');
            testCase.verifyEqual(height(cells), 2);
            testCase.verifyFalse(ismember('verticesX', cells.Properties.VariableNames));

            boot = readtable(files(2), 'TextType', 'string');
            testCase.verifyEqual(height(boot), 5);
            testCase.verifyEqual(boot.simulation', [1 2 3 1 2]);
            testCase.verifyEqual(boot.bootstrapSignedDirectionIndex(2), -0.2, 'AbsTol', 1e-12);
            testCase.verifyEqual(boot.elementId(4), "e2");
        end

    end
end
