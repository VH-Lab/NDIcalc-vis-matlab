function files = exportCellTable(T, fileBase, options)
% EXPORTCELLTABLE - Write a table of cells so that Matlab and Python can both read it
%
% FILES = vis.oridir.cellmap.exportCellTable(T, FILEBASE, ...)
%
% Writes the table of cells T (from vis.oridir.cellmap.plotStackBySubject or
% vis.oridir.cellmap.stackData) as two files with plain columns:
%
%   FILEBASE_cells      one row per cell (and recording): every variable of
%                       T that has one value per row.
%   FILEBASE_bootstrap  one row per cell and bootstrap simulation, with the
%                       variables 'sessionId', 'elementId', 'fieldEpochid',
%                       'simulation', 'bootstrapDirectionIndex',
%                       'bootstrapDirectionPreference' and
%                       'bootstrapSignedDirectionIndex'. Join it to the cells
%                       file on the first three.
%
% The variables of T that hold a list per cell (the bootstrap simulations)
% are unrolled into the second file because lists inside a table cell do not
% survive every reader; the outlines of the cells are left out.
%
% The default format is Apache Parquet, which keeps the types of the columns
% and is read by parquetread in Matlab and pandas.read_parquet in Python:
%
%   cells = parquetread('older_cells.parquet');             % Matlab
%   cells = pandas.read_parquet('older_cells.parquet')      # Python
%
% FILES is a string array with the names of the files that were written.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'Format' ("parquet")  | "parquet" or "csv".                                |
% |-----------------------|----------------------------------------------------|

    arguments
        T table
        fileBase (1,:) char
        options.Format (1,1) string {mustBeMember(options.Format, ["parquet" "csv"])} = "parquet"
    end

    names = T.Properties.VariableNames;
    isList = cellfun(@(v) iscell(T.(v)), names);
    cells = T(:, names(~isList));

    key = {'sessionId', 'elementId', 'fieldEpochid'};
    key = key(ismember(key, names));
    haveBoot = all(ismember({'bootstrapDirectionIndex', 'bootstrapDirectionPreference'}, names));
    boot = table();
    if haveBoot
        n = cellfun(@numel, T.bootstrapDirectionIndex);
        rows = repelem((1:height(T))', n);
        boot = T(rows, key);
        simulation = arrayfun(@(k) (1:k)', n, 'UniformOutput', false);
        boot.simulation = vertcat(simulation{:});
        di = cellfun(@(v) v(:), T.bootstrapDirectionIndex, 'UniformOutput', false);
        pref = cellfun(@(v) v(:), T.bootstrapDirectionPreference, 'UniformOutput', false);
        boot.bootstrapDirectionIndex = vertcat(di{:});
        boot.bootstrapDirectionPreference = vertcat(pref{:});
        if ismember('bootstrapSignedDirectionIndex', names)
            signedDi = cellfun(@(v) v(:), T.bootstrapSignedDirectionIndex, 'UniformOutput', false);
            boot.bootstrapSignedDirectionIndex = vertcat(signedDi{:});
        end
    end

    ext = "." + options.Format;
    files = string(fileBase) + "_cells" + ext;
    if haveBoot && ~isempty(boot)
        files(2) = string(fileBase) + "_bootstrap" + ext;
    end
    tables = {cells, boot};
    for i = 1:numel(files)
        switch options.Format
            case "parquet"
                parquetwrite(files(i), tables{i});
            case "csv"
                writetable(tables{i}, files(i));
        end
    end
end
