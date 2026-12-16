classdef fieldTables < matlab.unittest.TestCase
    % FIELDTABLES - make the vis.oridir.cellmap symmetry artifact
    %
    % Builds the session of vis.symmetry.cellmap.buildSession and writes it,
    % with the tables that the MATLAB vis.oridir.cellmap functions read from
    % it ('expected.json'), to
    %
    %   <tempdir>/NDI/symmetryTest/matlabArtifacts/cellmap/fieldTables/testFieldTablesArtifacts/
    %
    % for the readArtifacts tests of both languages. The artifact is left in
    % place on purpose.
    %
    % Python counterpart:
    % tests/symmetry/make_artifacts/cellmap/test_field_tables.py (NDIcalc-vis-python)

    methods (Test)
        function testFieldTablesArtifacts(testCase)
            c = vis.symmetry.cellmap.constants();
            artifactDir = fullfile(tempdir(), 'NDI', 'symmetryTest', 'matlabArtifacts', ...
                'cellmap', 'fieldTables', 'testFieldTablesArtifacts');
            if isfolder(artifactDir)
                rmdir(artifactDir, 's');
            end

            workParent = tempname();
            workDir = fullfile(workParent, c.sessionReference);
            mkdir(workDir);
            testCase.addTeardown(@() vis.symmetry.makeArtifacts.cellmap.fieldTables.removeDir(workParent));

            [S, afterEpoch] = vis.symmetry.cellmap.buildSession(workDir);
            expected = vis.symmetry.cellmap.computeTables(S, afterEpoch);

            % the whole session folder, hidden database folder included
            if ~isfolder(fileparts(artifactDir))
                mkdir(fileparts(artifactDir));
            end
            copyfile(workDir, artifactDir);
            fid = fopen(fullfile(artifactDir, 'expected.json'), 'w');
            testCase.assertGreaterThan(fid, 0, 'Could not create expected.json.');
            fprintf(fid, '%s', jsonencode(expected, 'ConvertInfAndNaN', true, 'PrettyPrint', true));
            fclose(fid);

            % a maker that wrote nonsense would make every reader fail for
            % the wrong reason, so check a few values against the constants
            testCase.verifyEqual(expected.numFrames, c.T);
            testCase.verifyEqual(expected.fitTable.elementName, repmat({c.cells.name}', 2, 1));
            testCase.verifyEqual(expected.symbols.hasArrow, [true; true; false; false]);
            [yy, xx] = ndgrid(0:c.Y-1, 0:c.X-1);
            testCase.verifyEqual(expected.lastFrame, 200 + 100*(c.T-1) + 5*yy + xx);
        end
    end

    methods (Static)
        function removeDir(dirname)
            % REMOVEDIR - remove a folder, without an error if that fails
            if isfolder(dirname)
                try
                    rmdir(dirname, 's');
                catch
                end
            end
        end
    end
end
