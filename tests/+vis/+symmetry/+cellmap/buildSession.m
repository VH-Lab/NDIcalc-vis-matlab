function [S, afterEpoch] = buildSession(dirname)
% BUILDSESSION - Build the session of the vis.oridir.cellmap symmetry case
%
% [S, AFTEREPOCH] = vis.symmetry.cellmap.buildSession(DIRNAME)
%
% Builds, in the empty folder DIRNAME, the session described by
% vis.symmetry.cellmap.constants: a two-photon imaging probe with one movie,
% four ROI elements with 'imageROI' positions, an 'imageFieldRegistration'
% document, 'openminds_stimulus' approach documents, and
% 'stimulus_response_scalar' / 'stimulus_tuningcurve' / 'oridirtuning_calc'
% documents for a recording before and a recording after artificial visual
% stimulation. S is the ndi.session.dir and AFTEREPOCH the id of the epoch of
% the movie, which is the "after" recording.
%
% The movie is ingested, in segments of a few frames, and the raw files are
% then DELETED, so that a reader can only get frames from the ingested
% documents. That is the situation of a dataset downloaded from NDI Cloud.
%
% Python counterpart: tests/symmetry/cellmap/cases.py (build_session) in
% NDIcalc-vis-python.

    arguments
        dirname (1,:) char {mustBeFolder}
    end

    c = vis.symmetry.cellmap.constants();

    % --- the raw recording: 200 + 100*t + 5*y + x, counting t, y, x from 0 ---
    [yy, xx] = ndgrid(0:c.Y-1, 0:c.X-1);
    rawFiles = {fullfile(dirname, 'movie.tif'), fullfile(dirname, 'movie_frametimes.txt'), ...
        fullfile(dirname, 'movie.epochprobemap.ndi')};
    t = Tiff(rawFiles{1}, 'w');
    for i = 1:c.T
        tags = struct();
        tags.ImageLength = c.Y;
        tags.ImageWidth = c.X;
        tags.Photometric = Tiff.Photometric.MinIsBlack;
        tags.BitsPerSample = 16;
        tags.SamplesPerPixel = 1;
        tags.SampleFormat = Tiff.SampleFormat.UInt;
        tags.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
        tags.Compression = Tiff.Compression.None;
        t.setTag(tags);
        t.write(uint16(200 + 100*(i-1) + 5*yy + xx));
        if i < c.T
            t.writeDirectory();
        end
    end
    t.close();
    writeText(rawFiles{2}, sprintf('%.10g\n', c.frameTimes));
    writeText(rawFiles{3}, sprintf('name\treference\ttype\tdevicestring\tsubjectstring\n%s\t%d\t%s\t%s:image1\t%s\n', ...
        c.probeName, c.probeReference, c.probeType, c.daqSystem, c.subject));

    % --- the session and its imaging DAQ system ---
    S = ndi.session.dir(c.sessionReference, dirname);
    subject = ndi.subject(c.subject, '');
    S.database_add(subject.newdocument());
    nav = ndi.file.navigator(S, {'#.tif', '#.epochprobemap.ndi'}, ...
        'ndi.epoch.epochprobemap_daqsystem', {'(.*)\.epochprobemap.ndi'});
    dev = ndi.daq.system.image(c.daqSystem, nav, ndi.daq.reader.image.ndr('tiffstack'));
    S.daqsystem_add(dev);
    S.cache.clear();

    % --- ingest, in small segments; put the preferences back afterwards ---
    oldSize = ndi.preferences.get('Ingestion.Image.Segment_Size');
    oldCodec = ndi.preferences.get('Ingestion.Image.Segment_Codec');
    restorer = onCleanup(@() restorePreferences(oldSize, oldCodec));
    ndi.preferences.set('Ingestion.Image.Segment_Size', c.framesPerSegment * c.Y * c.X * 2);
    ndi.preferences.set('Ingestion.Image.Segment_Codec', 'blosc-zstd');
    dev = S.daqsystem_load('name', c.daqSystem);
    b = dev.ingest('ShowProgress', false);
    assert(logical(b), 'Ingestion of the movie failed.');
    clear restorer;
    S.cache.clear();

    p = S.getprobes('type', c.probeType);
    assert(numel(p) == 1, 'Expected one two-photon imaging probe.');
    probe = p{1};
    et = probe.epochtable();
    assert(numel(et) == 1, 'Expected one epoch.');
    afterEpoch = et(1).epoch_id;

    % --- which recording was made when ---
    approaches = { ...
        c.beforeEpoch, c.approachBefore; c.beforeEpoch, c.purposeDirection; ...
        afterEpoch,    c.approachAfter;  afterEpoch,    c.purposeDirection; ...
        c.otherEpoch,  c.purposeOther};
    for i = 1:size(approaches, 1)
        d = S.newdocument('openminds_stimulus', 'epochid.epochid', approaches{i,1}, ...
            'openminds.fields', struct('name', approaches{i,2}));
        d = d.set_dependency_value('stimulus_element_id', probe.id());
        S.database_add(d);
    end

    r = c.registration;
    d = S.newdocument('imageFieldRegistration', 'epochid.epochid', afterEpoch, ...
        'imageFieldRegistration.group_name', 'stack1', ...
        'imageFieldRegistration.reference_epochid', afterEpoch, ...
        'imageFieldRegistration.depth', r.depth, ...
        'imageFieldRegistration.offset_x', r.offset_x, ...
        'imageFieldRegistration.offset_y', r.offset_y, ...
        'imageFieldRegistration.initial_drift_x', r.drift_x, ...
        'imageFieldRegistration.initial_drift_y', r.drift_y, ...
        'imageFieldRegistration.has_drift_correction', 1);
    d = d.set_dependency_value('image_element_id', probe.id());
    S.database_add(d);

    % --- the cells, their positions and their fits ---
    % the least a 'stimulus_tuningcurve' document needs to pass its schema;
    % the viewers do not read these values
    tc = struct('independent_variable_label', {{'Direction'}}, ...
        'independent_variable_value', [0; 180], 'stimid', [1; 2], ...
        'response_mean', [1 2], 'response_stddev', [0 0], 'response_stderr', [0 0], ...
        'individual_responses_real', [1 2], 'individual_responses_imaginary', [0 0], ...
        'stimulus_presentation_number', [1 2], 'control_stimid', 3, ...
        'control_response_mean', [0 0], 'control_response_stddev', [0 0], ...
        'control_response_stderr', [0 0], ...
        'control_individual_responses_real', [0 0], 'control_individual_responses_imaginary', [0 0], ...
        'response_units', 'Spikes/s');
    blank = ndi.document('oridirtuning_calc');
    blankTuning = blank.document_properties.orientation_direction_tuning;

    for k = 1:numel(c.cells)
        cellHere = c.cells(k);
        % constructing an element adds its document to the session; its
        % subject is that of the probe it is built on
        el = ndi.element.timeseries(S, cellHere.name, 1, 'roi', probe, 0);
        cx = cellHere.x; cy = cellHere.y;
        d = S.newdocument('imageROI', 'epochid.epochid', afterEpoch, ...
            'imageROI.centroid_x', cx, 'imageROI.centroid_y', cy, ...
            'imageROI.n_vertices', 4, ...
            'imageROI.vertices_x', [cx-1; cx+1; cx+1; cx-1], ...
            'imageROI.vertices_y', [cy-1; cy-1; cy+1; cy+1], ...
            'imageROI.image_size', [c.Y c.X]);
        d = d.set_dependency_value('element_id', el.id());
        d = d.set_dependency_value('image_element_id', probe.id());
        S.database_add(d);

        epochs = {c.beforeEpoch, afterEpoch};
        fits = {cellHere.before, cellHere.after};
        for e = 1:2
            srs = S.newdocument('stimulus_response_scalar', ...
                'stimulus_response_scalar.response_type', 'mean', ...
                'stimulus_response', struct('stimulator_epochid', epochs{e}, 'element_epochid', epochs{e}));
            srs = srs.set_dependency_value('element_id', el.id());
            % the viewers follow only element_id; the others just must not be empty
            srs = srs.set_dependency_value('stimulator_id', probe.id());
            srs = srs.set_dependency_value('stimulus_presentation_id', probe.id());
            srs = srs.set_dependency_value('stimulus_control_id', probe.id());
            srs = srs.set_dependency_value('stimulus_response_scalar_parameters_id', probe.id());

            tcDoc = S.newdocument('stimulus_tuningcurve', 'stimulus_tuningcurve', tc);
            tcDoc = tcDoc.set_dependency_value('element_id', el.id());
            tcDoc = tcDoc.set_dependency_value('stimulus_response_scalar_id', srs.id());

            f = fits{e};
            tuning = blankTuning;
            tuning.fit.direction_angle_preference = f(1);
            tuning.fit.direction_preferred_null_ratio = f(2);
            tuning.fit.orientation_preferred_orthogonal_ratio = f(3);
            tuning.significance.visual_response_anova_p = f(4);
            tuning.significance.across_stimuli_anova_p = f(4);
            calcDoc = S.newdocument('oridirtuning_calc', 'orientation_direction_tuning', tuning);
            calcDoc = calcDoc.set_dependency_value('element_id', el.id());
            calcDoc = calcDoc.set_dependency_value('stimulus_tuningcurve_id', tcDoc.id());

            S.database_add({srs, tcDoc, calcDoc});
        end
    end

    % --- only the ingested copy of the movie is left ---
    for i = 1:numel(rawFiles)
        if isfile(rawFiles{i})
            delete(rawFiles{i});
        end
    end
    side = dir(fullfile(dirname, '.movie*')); % the epoch id / probe map side files of the raw epoch
    for i = 1:numel(side)
        if ~side(i).isdir
            delete(fullfile(side(i).folder, side(i).name));
        end
    end
    S.cache.clear();
end

function writeText(filename, text)
% WRITETEXT - write text to a new file
    fid = fopen(filename, 'wt');
    assert(fid > 0, ['Could not open ' filename ' for writing.']);
    closer = onCleanup(@() fclose(fid));
    fprintf(fid, '%s', text);
end

function restorePreferences(oldSize, oldCodec)
% RESTOREPREFERENCES - put the image-ingestion preferences back
    ndi.preferences.set('Ingestion.Image.Segment_Size', oldSize);
    ndi.preferences.set('Ingestion.Image.Segment_Codec', oldCodec);
end
