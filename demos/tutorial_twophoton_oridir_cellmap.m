%% Two-photon orientation and direction selectivity: field plots and population summaries
%
% This tutorial uses the two-photon dataset of Li, Van Hooser, Mazurek, White
% and Fitzpatrick (2008), "Experience with moving visual stimuli drives the
% early development of cortical direction selectivity", Nature 456:952-956.
% Visually naive ferrets were imaged before and after several hours of
% training with a moving grating.
%
% It shows how to:
%
% # open the dataset and list its animals;
% # find the animals that had motion training, and their recordings before
%   and after training;
% # plot the imaging field before and after training, with a bar at each
%   cell's preferred orientation and an arrow for direction-selective cells;
% # make cumulative histograms of orientation and direction selectivity for
%   all cells before and after training.
%
% It needs NDI-matlab and NDIcalc-vis-matlab on the Matlab path.
%
% To publish this as a Live Script for NDI Cloud, open it in Matlab, choose
% Save As > Live Script, and name it tutorial_CLOUDDATASETID.mlx.

%% Open the dataset
% Give the identifier of the dataset on NDI Cloud and a folder to keep it
% in. If you already have the dataset, open it with ndi.dataset.dir instead.

cloudDatasetId = 'CLOUDDATASETID'; % replace with the identifier of the dataset
dataPath = fullfile(userpath, 'Datasets');

if isfolder(fullfile(dataPath, cloudDatasetId))
    D = ndi.dataset.dir(fullfile(dataPath, cloudDatasetId));
else
    D = ndi.cloud.downloadDataset(cloudDatasetId, dataPath);
end

%% List the animals
% Each experiment is one session of the dataset. The table gives each
% animal's age and how long its eyes had been open on the day of the
% experiment.

sessions = ndi.fun.dataset.sessions(D);
subjects = ndi.fun.docTable.subjectAgeAcrossSessions(sessions);
disp(subjects(:, {'sessionName', 'subjectName', 'ageDays', 'daysEyesOpen'}));

%% Find the animals that had motion training
% Training is recorded as a treatment of the subject. We look for the
% treatment "grating direction-of-motion visual stimulation".

trained = false(1, numel(sessions));
for i = 1:numel(sessions)
    q = ndi.query('', 'isa', 'treatment') & ...
        ndi.query('treatment.name', 'contains_string', 'direction-of-motion visual stimulation');
    trained(i) = ~isempty(sessions{i}.database_search(q));
end
trainedSessions = sessions(trained);
fprintf('%d of %d sessions had motion training.\n', numel(trainedSessions), numel(sessions));

%% Find the recordings before and after training in one session
% Every recording (epoch) is labeled with its purpose and with whether it
% was made before or after the training. "fields" lists the recordings that
% have orientation / direction fits.

S = trainedSessions{1};
conditions = vis.oridir.cellmap.epochConditions(S);
disp(conditions);

fields = vis.oridir.cellmap.fieldChoices(S);
disp(fields);

beforeEpoch = intersect(fields.epochid, conditions.epochid(conditions.isBefore & conditions.isDirection));
afterEpoch = intersect(fields.epochid, conditions.epochid(conditions.isAfter & conditions.isDirection));
beforeEpoch = char(beforeEpoch(1));
afterEpoch = char(afterEpoch(1));

%% Plot the field before and after training
% Each visually responsive cell (p <= 0.05) is drawn as a bar at its
% preferred orientation. Cells with a direction index of 0.5 or more also
% get an arrow that points in the preferred direction, and are colored by
% that direction. Angles are relative to the animal: 0 is up.
%
% The background is the mean of the first 50 frames of the recording.

[figBefore, cellsBefore] = vis.oridir.cellmap.plotField(S, 'Epoch', beforeEpoch);
[figAfter, cellsAfter] = vis.oridir.cellmap.plotField(S, 'Epoch', afterEpoch);

%%
% The second output is the table of cells behind the plot.

disp(head(cellsAfter(:, {'elementName', 'x', 'y', 'directionPreference', 'directionIndex', ...
    'orientationIndex', 'visualResponseP', 'plotted', 'hasArrow'})));

%% Gather all cells before and after training
% Now we collect the fits of every trained animal. vis.oridir.cellmap.fitTable
% gives one row per cell and recording; we label each row as before or after
% training and keep the visually responsive cells.

pThreshold = 0.05;
all = table();
for i = 1:numel(trainedSessions)
    S = trainedSessions{i};
    fits = vis.oridir.cellmap.fitTable(S);
    conditions = vis.oridir.cellmap.epochConditions(S);
    conditions = conditions(conditions.isDirection, {'epochid', 'isBefore', 'isAfter'});
    fits = innerjoin(fits, conditions, 'Keys', 'epochid');
    fits = fits(fits.visualResponseP <= pThreshold, :);
    fits.sessionName = repmat(string(ndi.fun.session.name(S)), height(fits), 1);
    all = [all; fits]; %#ok<AGROW>
end
fprintf('%d responsive cells before training, %d after.\n', sum(all.isBefore), sum(all.isAfter));

%% Cumulative histograms of orientation and direction selectivity
% For each index, the curve shows the fraction of cells with a value at or
% below x. A curve that lies to the right has more selective cells.

figure;
ax = subplot(1, 2, 1);
vis.oridir.cellmap.cumulativeHistogram(ax, ...
    {all.orientationIndex(all.isBefore), all.orientationIndex(all.isAfter)}, ...
    ["Before training" "After motion training"], 'XLabel', 'Orientation index');
title(ax, 'Orientation selectivity');

ax = subplot(1, 2, 2);
vis.oridir.cellmap.cumulativeHistogram(ax, ...
    {all.directionIndex(all.isBefore), all.directionIndex(all.isAfter)}, ...
    ["Before training" "After motion training"], 'XLabel', 'Direction index');
title(ax, 'Direction selectivity');
