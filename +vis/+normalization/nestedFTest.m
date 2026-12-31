function result = nestedFTest(sseReduced, sseFull, pReduced, pFull, N)
% NESTEDFTEST - F test of a reduced model nested in a full model
%
% RESULT = vis.normalization.nestedFTest(SSEREDUCED, SSEFULL, PREDUCED, PFULL, N)
%
% Compares the sums of squared errors of a reduced model (SSEREDUCED, with
% PREDUCED free parameters) and of a full model in which it is nested
% (SSEFULL, PFULL free parameters), fit to N data points:
%
%   F = ((SSEREDUCED - SSEFULL) / (PFULL - PREDUCED)) / (SSEFULL / (N - PFULL))
%
% with PFULL - PREDUCED and N - PFULL degrees of freedom. If the reduced
% model fits as well as or better than the full one, F is 0 (p = 1).
%
% RESULT is a structure with fields F, df1, df2, pValue, sseReduced,
% sseFull, pReduced, pFull and N.
%
% This is wangetal2026.fit.nestedFTest of vhlab-ssncontext-matlab.

    arguments
        sseReduced (1,1) double
        sseFull (1,1) double
        pReduced (1,1) double {mustBeNonnegative}
        pFull (1,1) double {mustBeNonnegative}
        N (1,1) double
    end

    df1 = pFull - pReduced;
    df2 = N - pFull;
    if df1 <= 0
        error('vis:normalization:nestedFTest:badDf1', ...
            'The full model must have more parameters than the reduced model (pFull = %g, pReduced = %g).', ...
            pFull, pReduced);
    end
    if df2 <= 0
        error('vis:normalization:nestedFTest:badDf2', ...
            'Not enough data points: N (%g) must exceed the number of full-model parameters (%g).', N, pFull);
    end
    extraSS = sseReduced - sseFull;
    if extraSS <= 0
        F = 0;
    else
        F = (extraSS / df1) / (sseFull / df2);
    end
    pValue = 1 - fcdf(F, df1, df2);
    result = struct('F', F, 'df1', df1, 'df2', df2, 'pValue', pValue, ...
        'sseReduced', sseReduced, 'sseFull', sseFull, 'pReduced', pReduced, ...
        'pFull', pFull, 'N', N);
end
