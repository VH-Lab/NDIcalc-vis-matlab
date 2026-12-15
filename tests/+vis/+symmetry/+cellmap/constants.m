function c = constants()
% CONSTANTS - The session of the vis.oridir.cellmap symmetry case
%
% C = vis.symmetry.cellmap.constants()
%
% Returns a structure that describes the small session that both languages
% build for the vis.oridir.cellmap symmetry test: one two-photon imaging
% probe with one movie, four cells with positions, and orientation /
% direction fits for a recording before and a recording after artificial
% visual stimulation.
%
% THE PYTHON SIDE MUST DESCRIBE THE SAME SESSION. Every value here has a twin
% in tests/symmetry/cellmap/cases.py of NDIcalc-vis-python. Change them
% together.

    c.sessionReference = 'f576';
    c.subject = 'f576@nosuchlab.org';
    c.daqSystem = 'vhprairieview';
    c.probeName = 'tp';
    c.probeReference = 1;
    c.probeType = 'two-photon-imaging';

    c.Y = 24; c.X = 32; c.T = 6;
    c.framesPerSegment = 4; % so the six frames fall in two segment files
    c.frameTimes = (0:c.T-1)' * 0.5 + 10;
    c.beforeEpoch = 't00001'; % exists only as documents; the "after" recording is the movie

    % name, x, y, then [direction preference, direction index, orientation
    % index, p] before and after
    c.cells = struct( ...
        'name',   {'cell_1', 'cell_2', 'cell_3', 'cell_4'}, ...
        'x',      {8, 20, 12, 26}, ...
        'y',      {6, 10, 18, 20}, ...
        'before', {[0 0.2 0.6 0.01], [45 0.1 0.3 0.20], [270 0.6 0.5 0.04], [135 0.7 0.8 0.03]}, ...
        'after',  {[90 0.8 0.7 0.01], [180 0.9 0.9 0.001], [270 0.3 0.4 0.04], [135 0.7 0.8 0.50]});

    c.registration = struct('depth', 150, 'offset_x', 3, 'offset_y', 2, 'drift_x', 1, 'drift_y', 0.5);
    c.approachBefore = 'approach: before artificial visual stimulation';
    c.approachAfter = 'approach: after artificial visual stimulation';
    c.purposeDirection = 'purpose: assessing direction of motion tuning';
    c.purposeOther = 'purpose: assessing spatial frequency tuning';
    c.otherEpoch = 't00009';
    c.angles = [0; 90; 180; 270; 45];
end
