classdef fieldTables < matlab.unittest.TestCase
    % FIELDTABLES - read the vis.oridir.cellmap symmetry artifact of either language
    %
    % Opens the session that a makeArtifacts test wrote, computes the
    % vis.oridir.cellmap tables with the MATLAB functions, and compares them
    % with the 'expected.json' that its maker wrote. For 'pythonArtifacts'
    % this shows that MATLAB reads what Python wrote (documents, and image
    % frames ingested in compressed segments) and gets the numbers Python got.
    %
    % A source whose artifact is missing is an assumption failure
    % (Incomplete), not a pass.
    %
    % Python counterpart:
    % tests/symmetry/read_artifacts/cellmap/test_field_tables.py (NDIcalc-vis-python)

    properties (TestParameter)
        SourceType = {'matlabArtifacts', 'pythonArtifacts'};
    end

    methods (Test)
        function testFieldTablesArtifacts(testCase, SourceType)
            c = vis.symmetry.cellmap.constants();
            artifactDir = fullfile(tempdir(), 'NDI', 'symmetryTest', SourceType, ...
                'cellmap', 'fieldTables', 'testFieldTablesArtifacts');
            expectedFile = fullfile(artifactDir, 'expected.json');
            if ~isfile(expectedFile)
                testCase.assumeFail(['No cellmap artifact from ' SourceType ' at ' artifactDir '.']);
            end

            expected = jsondecode(fileread(expectedFile));
            S = ndi.session.dir(c.sessionReference, artifactDir);
            actual = vis.symmetry.cellmap.computeTables(S, expected.afterEpoch);

            vis.symmetry.cellmap.compareTables(testCase, actual, expected, SourceType);
        end
    end
end
