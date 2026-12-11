function [T, subjects, figs] = plotStackBySubject(sessions, options)
% PLOTSTACKBYSUBJECT - Plot the orientation / direction stack of each subject that meets criteria
%
% [T, SUBJECTS, FIGS] = vis.oridir.cellmap.plotStackBySubject(SESSIONS, ...)
%
% SESSIONS is an ndi.dataset, or a cell array of ndi.session objects. Finds
% the sessions whose subject meets the criteria below (age on the day of the
% experiment, days since eye opening) and makes the plot of
% vis.oridir.cellmap.plotStack for each. With no criteria, every session
% is used.
%
% The age is the date of the experiment minus the date of birth, and the
% days of eye opening the date of the experiment minus the date of eye
% opening, all read from the session (ndi.fun.docTable.subjectAge).
%
% T is one table with the cells of all of the sessions that were plotted:
% the table of vis.oridir.cellmap.plotStack, with 'sessionName' and
% 'sessionId' added. It includes 'subjectId', 'subjectName', 'ageDays', and
% the direction index and direction preference of every bootstrap
% simulation of each cell. Write it with vis.oridir.cellmap.exportCellTable.
%
% SUBJECTS is the table of ndi.fun.docTable.subjectAgeAcrossSessions for all of
% the sessions, with the variable 'selected' added. FIGS holds the figures;
% the 'Name' of each is the name of its session.
%
% This function takes name/value pairs that modify its behavior:
% |-----------------------|----------------------------------------------------|
% | 'MinAge' (-Inf)       | Use subjects at least this many days old.          |
% | 'MaxAge' (Inf)        | Use subjects no older than this many days.         |
% | 'MinDaysEyesOpen' (-Inf) | Use subjects whose eyes had been open for at    |
% |                       | least this many days. The analysis of Li et al.    |
% |                       | (2008) called an animal experienced if its eyes    |
% |                       | had been open for more than 2 days: use 3.         |
% | 'MakePlots' (true)    | If false, only the tables are made.                |
% | 'PlotArguments' ({})  | Name/value pairs passed on to                      |
% |                       | vis.oridir.cellmap.plotStack, for example      |
% |                       | {'ColorBy', "depth"}.                              |
% |-----------------------|----------------------------------------------------|
%
% Example:
%   D = ndi.dataset.dir('/data/2008NaturePaper/ds');
%   [T, subjects] = vis.oridir.cellmap.plotStackBySubject(D, 'MinDaysEyesOpen', 3);
%   vis.oridir.cellmap.exportCellTable(T, '/data/2008NaturePaper/olderAnimals');
%
% See also: vis.oridir.cellmap.plotStack, vis.oridir.cellmap.exportCellTable

    arguments
        sessions
        options.MinAge (1,1) double = -Inf
        options.MaxAge (1,1) double = Inf
        options.MinDaysEyesOpen (1,1) double = -Inf
        options.MakePlots (1,1) logical = true
        options.PlotArguments cell = {}
    end

    sessions = ndi.fun.dataset.sessions(sessions);
    subjects = ndi.fun.docTable.subjectAgeAcrossSessions(sessions);
    subjects.selected = true(height(subjects), 1);
    if isfinite(options.MinAge)
        subjects.selected = subjects.selected & subjects.ageDays >= options.MinAge;
    end
    if isfinite(options.MaxAge)
        subjects.selected = subjects.selected & subjects.ageDays <= options.MaxAge;
    end
    if isfinite(options.MinDaysEyesOpen)
        subjects.selected = subjects.selected & subjects.daysEyesOpen >= options.MinDaysEyesOpen;
    end
    disp(subjects(:, {'sessionName', 'subjectName', 'subjectId', 'dateOfBirth', 'experimentDate', 'ageDays', 'daysEyesOpen', 'selected'}));

    T = table();
    figs = gobjects(0,1);
    picked = unique(subjects.sessionIndex(subjects.selected))';
    for i = picked
        S = sessions{i};
        name = ndi.fun.session.name(S);
        try
            if options.MakePlots
                [fig, t] = vis.oridir.cellmap.plotStack(S, options.PlotArguments{:});
                fig.Name = name;
                figs(end+1,1) = fig; %#ok<AGROW>
            else
                t = vis.oridir.cellmap.stackData(S);
            end
        catch ME
            warning('vis:oridir:cellmap:plotStackBySubject:SessionFailed', '%s: %s', name, ME.message);
            continue;
        end
        t.sessionName = repmat(string(name), height(t), 1);
        t.sessionId = repmat(string(S.id()), height(t), 1);
        if isempty(T)
            T = t;
        else
            T = [T; t]; %#ok<AGROW>
        end
    end
    if ~isempty(T)
        first = {'sessionName', 'subjectName', 'subjectId', 'ageDays', 'elementName', 'elementId'};
        T = T(:, [first setdiff(T.Properties.VariableNames, first, 'stable')]);
    end
end
