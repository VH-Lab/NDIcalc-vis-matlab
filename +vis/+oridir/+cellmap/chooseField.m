function pick = chooseField(choices, options)
% CHOOSEFIELD - Pick one imaging field from a table of choices, asking if needed
%
% PICK = vis.oridir.cellmap.chooseField(CHOICES, ...)
%
% CHOICES is a table with the variables 'probeName', 'probeReference' and
% 'epochid', such as that of vis.oridir.cellmap.fieldChoices; other
% numeric variables are shown in the list. PICK is the row that was chosen,
% or [] if the user cancelled. If 'Epoch' and 'ProbeReference' leave a
% single row, no list is shown.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'Epoch' ('')          | Only consider this recording, e.g. 't00004'.       |
% | 'ProbeReference' ([]) | Only consider the imaging probe with this          |
% |                       | reference number.                                  |
% |-----------------------|----------------------------------------------------|

    arguments
        choices table
        options.Epoch (1,:) char = ''
        options.ProbeReference double = []
    end

    keep = true(height(choices), 1);
    if ~isempty(options.Epoch)
        keep = keep & choices.epochid == string(options.Epoch);
    end
    if ~isempty(options.ProbeReference)
        keep = keep & choices.probeReference == options.ProbeReference;
    end
    rows = find(keep);
    if isempty(rows)
        error('vis:oridir:cellmap:chooseField:NoSuchField', ...
            'No imaging field matches the recording and probe that were asked for.');
    end
    pick = rows(1);
    if numel(rows) > 1
        labels = choices.probeName(rows) + " | " + string(choices.probeReference(rows)) + ", " + choices.epochid(rows);
        if ismember('numFits', choices.Properties.VariableNames)
            labels = labels + " (" + string(choices.numFits(rows)) + " fits)";
        end
        [k, ok] = listdlg('ListString', cellstr(labels), 'SelectionMode', 'single', ...
            'PromptString', 'Which imaging field?', 'ListSize', [300 200]);
        if ~ok
            pick = [];
            return;
        end
        pick = rows(k);
    end
end
