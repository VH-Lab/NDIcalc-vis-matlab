function [directionIndex, directionPreference, signedDirectionIndex] = fitParams2indexes(params, referencePreference)
% FITPARAMS2INDEXES - Direction index and preference from double gaussian fit parameters
%
% [DIRECTIONINDEX, DIRECTIONPREFERENCE, SIGNEDDIRECTIONINDEX] = ...
%     vis.oridir.cellmap.fitParams2indexes(PARAMS, REFERENCEPREFERENCE)
%
% PARAMS is an N x 5 matrix; each row is [Rsp Rp Op sigma Rn], the parameters
% of a double gaussian fit of a direction tuning curve (the order of
% vlt.fit.otfit_carandini and of the 'orientation_direction_tuning_bootstrap'
% documents). For each row the fit is evaluated at 0:359 degrees
% (vis.oridir.doublegaussianfunc) and:
%
%   DIRECTIONINDEX(i)      is vis.oridir.index.fit2fitdi of the fit,
%                          (Rpref - Rnull) / Rpref;
%   DIRECTIONPREFERENCE(i) is the angle where the fit is largest;
%   SIGNEDDIRECTIONINDEX(i) is DIRECTIONINDEX(i) with a sign: positive if
%                          DIRECTIONPREFERENCE(i) is within 90 degrees of
%                          REFERENCEPREFERENCE, negative if it is closer to
%                          the opposite direction.
%
% All three are 1 x N. Rows of PARAMS with a NaN give NaN. If
% REFERENCEPREFERENCE is not given or is NaN, SIGNEDDIRECTIONINDEX is NaN.

    arguments
        params (:,5) double
        referencePreference (1,1) double = NaN
    end

    n = size(params, 1);
    directionIndex = NaN(1, n);
    directionPreference = NaN(1, n);
    angles = 0:359;
    for j = 1:n
        if any(isnan(params(j,:)))
            continue;
        end
        % vis.oridir.doublegaussianfunc takes [Rsp Rp Rn Op sigma]
        r = vis.oridir.doublegaussianfunc(angles, params(j, [1 2 5 3 4]));
        directionIndex(j) = vis.oridir.index.fit2fitdi([angles; r]);
        [~, k] = max(r);
        directionPreference(j) = angles(k);
    end
    signedDirectionIndex = NaN(1, n);
    if ~isnan(referencePreference)
        agrees = abs(mod(directionPreference - referencePreference + 180, 360) - 180) <= 90;
        signedDirectionIndex = directionIndex .* (2*agrees - 1);
        signedDirectionIndex(isnan(directionPreference)) = NaN;
    end
end
