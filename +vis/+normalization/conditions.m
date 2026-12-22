function data = conditions(cp, co, lp, lo, r, se, maxDrive)
% CONDITIONS - split stimuli into the three conditions of the normalization fit
%
% DATA = vis.normalization.conditions(CP, CO, LP, LO, R, SE, MAXDRIVE)
%
% Each stimulus k has a visual contrast CP(k) at the cell's preferred
% orientation, a visual contrast CO(k) at the orthogonal orientation, and
% optogenetic drives LP(k) and LO(k) to the preferred and the orthogonal
% orientation columns (in the units of the stimulus, for example percent of
% the projector's intensity). R(k) is the mean response and SE(k) its
% standard error. All inputs are vectors of the same length.
%
% The stimuli are sorted into the three conditions of Wang et al. (2026):
%   1  vision-vision: no optogenetic drive (LP = LO = 0), any CP and CO.
%      This includes the blank (all four 0).
%   2  vision-opto:   preferred visual contrast and orthogonal optogenetic
%      drive (CO = LP = 0), except the blank.
%   3  opto-opto:     optogenetic drive only (CP = CO = 0), except the blank.
% A stimulus can be in more than one condition: a grating at the preferred
% orientation alone is in conditions 1 and 2, and orthogonal light alone is in
% conditions 2 and 3. Stimuli that are in none (for example an orthogonal
% grating with preferred light) are not used. Stimuli with a NaN value or a
% NaN response are left out.
%
% The optogenetic drives are divided by MAXDRIVE so that they run from 0 to 1.
% In Wang et al. (2026) MAXDRIVE is 100, the largest drive used in any cell
% (it is the same for every cell; it is not each cell's own maximum).
%
% DATA has fields c1, c2 and c3, each a structure with column vectors cp,
% co, lp, lo (normalized), r, se, and index (the positions of the stimuli in
% the inputs).
%
% See also: vis.normalization.fit

    arguments
        cp (:,1) double
        co (:,1) double
        lp (:,1) double
        lo (:,1) double
        r (:,1) double
        se (:,1) double
        maxDrive (1,1) double {mustBePositive}
    end

    n = numel(cp);
    if ~isequal(numel(co), n) || ~isequal(numel(lp), n) || ~isequal(numel(lo), n) || ...
            ~isequal(numel(r), n) || ~isequal(numel(se), n)
        error('vis:normalization:conditions:sizeMismatch', ...
            'CP, CO, LP, LO, R and SE must have the same number of elements.');
    end

    ok = ~isnan(cp) & ~isnan(co) & ~isnan(lp) & ~isnan(lo) & ~isnan(r);
    blank = cp == 0 & co == 0 & lp == 0 & lo == 0;

    in1 = ok & lp == 0 & lo == 0;
    in2 = ok & co == 0 & lp == 0 & ~blank;
    in3 = ok & cp == 0 & co == 0 & ~blank;

    data.c1 = pick(find(in1), cp, co, 0*lp, 0*lo, r, se);
    data.c2 = pick(find(in2), cp, 0*co, 0*lp, lo / maxDrive, r, se);
    data.c3 = pick(find(in3), 0*cp, 0*co, lp / maxDrive, lo / maxDrive, r, se);
end

function c = pick(idx, cp, co, lp, lo, r, se)
    c = struct('cp', cp(idx), 'co', co(idx), 'lp', lp(idx), 'lo', lo(idx), ...
        'r', r(idx), 'se', se(idx), 'index', idx(:));
end
