function compareTables(testCase, actual, expected, where)
% COMPARETABLES - Verify that two results of vis.symmetry.cellmap.computeTables agree
%
% vis.symmetry.cellmap.compareTables(TESTCASE, ACTUAL, EXPECTED)
%
% ACTUAL is the structure that vis.symmetry.cellmap.computeTables returned
% here; EXPECTED is one that was written as JSON, by either language, and
% read back with jsondecode. Every field is verified with TESTCASE: text
% exactly, numbers to within 1e-9.
%
% A JSON array of one element comes back as a bare value and a list of
% numbers as a column, so vectors are compared as columns and text as cell
% arrays of character vectors.

    arguments
        testCase (1,1)
        actual
        expected
        where (1,:) char = ''
    end

    if isstruct(actual)
        testCase.verifyTrue(isstruct(expected), [where ': expected a structure.']);
        if ~isstruct(expected)
            return;
        end
        names = fieldnames(actual);
        testCase.verifyEqual(sort(fieldnames(expected)), sort(names), [where ': the fields differ.']);
        for i = 1:numel(names)
            if isfield(expected, names{i})
                vis.symmetry.cellmap.compareTables(testCase, actual.(names{i}), expected.(names{i}), ...
                    [where '.' names{i}]);
            end
        end
        return;
    end

    if ischar(actual) || iscellstr(actual) || isstring(actual)
        testCase.verifyEqual(reshape(cellstr(expected), [], 1), reshape(cellstr(actual), [], 1), ...
            [where ': text differs.']);
        return;
    end

    a = double(actual);
    e = double(expected);
    if isvector(a) || isvector(e)
        a = a(:);
        e = e(:);
    end
    testCase.verifyEqual(size(e), size(a), [where ': sizes differ.']);
    if isequal(size(a), size(e))
        testCase.verifyEqual(e, a, 'AbsTol', 1e-9, [where ': values differ.']);
    end
end
