function result = fit(data, options)
% FIT - fit the visual/optogenetic normalization model to one cell
%
% RESULT = vis.normalization.fit(DATA, ...)
%
% Fits the divisive normalization model of Wang et al. (2026) (see
% vis.normalization.predict) to the responses of one cell, split into its
% three conditions by vis.normalization.conditions (DATA has fields c1, c2
% and c3). Responses are fit in their own units (spikes/s), with no blank
% subtraction or scaling, by least squares with fmincon from many starting
% points. The parameter bounds are:
%   c50 in [1e-4, 1], n in [0.5, 4], the p and q weights in [0, 10],
%   R_0 and R_max in [0, 200].
%
% Two procedures are available ('Method'):
%   "twoStage" (default) - Stage 1 fits c50, n, p_VisOrth, q_VisOrth, R_0
%      and R_max to condition 1 (vision-vision) with the optogenetic weights
%      at 0. Stage 2 holds those six fixed and fits the four optogenetic
%      weights (p_OpPref, p_OpOrth, q_OpPref, q_OpOrth) to conditions 2 and
%      3. This is wangetal2026.fit.fitNormalizationTwoStage.
%   "oneStage" - all ten parameters are fit to all three conditions at once.
%      This is wangetal2026.fit.fitNormalization.
% Either way the model is the same, and RESULT.resnorm is the sum of squared
% errors over all three conditions.
%
% The random starting points are drawn from a private random stream made
% from 'Seed', in the same order as the functions of vhlab-ssncontext-matlab
% after rng(Seed), so that the same seed gives the same fit as those
% functions. The global random stream is not used or changed.
%
% This function takes name/value pairs:
% |-------------------------|---------------------------------------------------|
% | Method ("twoStage")     | "twoStage" or "oneStage" (see above)              |
% | NumStarts (50)          | Starting points for each fit (for each stage)     |
% | Bootstrap (0)           | Parametric bootstrap iterations for 95% intervals:|
% |                         |   each draws every response from a normal         |
% |                         |   distribution with its mean and standard error   |
% |                         |   and refits (both stages). 0 skips it.           |
% | BootStarts (3)          | Starting points for each bootstrap fit (the full  |
% |                         |   fit is always the first)                        |
% | Seed (0)                | Seed of the private random stream                 |
% | FixZero ([])            | Parameters held at 0, to fit a nested model for   |
% |                         |   an F test (e.g. ["p_OpOrth" "q_OpOrth"]). For   |
% |                         |   "twoStage" only the 4 optogenetic weights may be|
% |                         |   named.                                          |
% | Stage1Params ([])       | "twoStage" only: a 1x10 vector whose visual/scale |
% |                         |   entries are used as Stage 1 instead of fitting  |
% |                         |   it (so that a nested model shares the full      |
% |                         |   model's Stage 1)                                |
% |-------------------------|---------------------------------------------------|
%
% RESULT is a structure with fields:
%   method       - the procedure used
%   paramVector  - 1x10 fitted parameters (order of vis.normalization.parameterNames)
%   paramNames   - the parameter names
%   params       - the parameters as a structure
%   ci95         - 10x2 bootstrap 95% intervals (NaN without a bootstrap)
%   bootParams   - Bootstrap x 10 bootstrap fits (NaN where a fit failed)
%   r2           - variance explained: overall, condition1, condition2, condition3
%   resnorm      - sum of squared errors over all conditions
%   resnorm_stage1, resnorm_stage2 - over condition 1, and over conditions 2
%                  and 3 (they add up to resnorm)
%   exitflag     - fmincon's exit flag (of Stage 2 for "twoStage")
%   nFreeParams  - parameters that were fit (10 minus FixZero)
%   N            - number of data points (all conditions)
%   fixZero      - the parameters held at 0
%   condIndex    - the condition of each data point (c1; c2; c3)
%
% See also: vis.normalization.conditions, vis.normalization.predict,
%   vis.normalization.nestedFTest

    arguments
        data (1,1) struct
        options.Method (1,1) string {mustBeMember(options.Method, ["twoStage", "oneStage"])} = "twoStage"
        options.NumStarts (1,1) double {mustBeInteger, mustBePositive} = 50
        options.Bootstrap (1,1) double {mustBeInteger, mustBeNonnegative} = 0
        options.BootStarts (1,1) double {mustBeInteger, mustBePositive} = 3
        options.Seed (1,1) double = 0
        options.FixZero (1,:) string = string.empty(1,0)
        options.Stage1Params (1,:) double = double.empty(1,0)
    end

    stream = RandStream('mt19937ar', 'Seed', options.Seed);

    names = vis.normalization.parameterNames();
    nParam = numel(names);
    visualIdx = [1 2 5 8 9 10];
    optoIdx = [3 4 6 7];
    lb = [1e-4, 0.5, 0, 0, 0, 0, 0, 0, 0, 0];
    ub = [1, 4, 10, 10, 10, 10, 10, 10, 200, 200];

    fixZeroIdx = resolveFixZero(options.FixZero, names);
    if options.Method == "twoStage" && ~all(ismember(fixZeroIdx, optoIdx))
        error('vis:normalization:fit:nonOptoFixZero', ...
            'With Method "twoStage", FixZero may only name the optogenetic weights (%s).', ...
            strjoin(names(optoIdx), ', '));
    end

    all3 = stack(stack(data.c1, data.c2), data.c3);
    n1 = numel(data.c1.r);
    n2 = numel(data.c2.r);
    n3 = numel(data.c3.r);
    if isempty(all3.r)
        error('vis:normalization:fit:noData', 'There are no data points to fit.');
    end
    condIndex = [ones(n1, 1); 2*ones(n2, 1); 3*ones(n3, 1)];

    if options.Method == "twoStage"
        [best, s1resnorm, s2resnorm, exitflag] = twoStageFit(stream, data, options.NumStarts, ...
            lb, ub, visualIdx, optoIdx, fixZeroIdx, options.Stage1Params, [], []);
    else
        [best, ~, exitflag] = multiStartFit(stream, all3, options.NumStarts, [], lb, ub, fixZeroIdx);
        s1resnorm = sse(best, data.c1);
        s2resnorm = sse(best, stack(data.c2, data.c3));
    end

    % parametric bootstrap
    nBoot = options.Bootstrap;
    bootParams = nan(nBoot, nParam);
    if nBoot > 0
        se = all3.se;
        se(~isfinite(se) | se < 0) = 0;
        nonZero = se(se > 0);
        if ~isempty(nonZero)
            se(se == 0) = median(nonZero);
        end
        for b = 1:nBoot
            rStar = all3.r + se .* randn(stream, size(all3.r));
            try
                if options.Method == "twoStage"
                    dStar = data;
                    dStar.c1.r = rStar(1:n1);
                    dStar.c2.r = rStar(n1 + (1:n2));
                    dStar.c3.r = rStar(n1 + n2 + (1:n3));
                    bootParams(b, :) = twoStageFit(stream, dStar, options.BootStarts, lb, ub, ...
                        visualIdx, optoIdx, fixZeroIdx, options.Stage1Params, best(visualIdx), best(optoIdx));
                else
                    aStar = all3;
                    aStar.r = rStar;
                    [bp, ~, ef] = multiStartFit(stream, aStar, options.BootStarts, best, lb, ub, fixZeroIdx);
                    if ef > 0
                        bootParams(b, :) = bp;
                    end
                end
            catch
                % leave this bootstrap fit as NaN
            end
        end
        ci95 = prctile(bootParams, [2.5 97.5], 1)';
    else
        ci95 = nan(nParam, 2);
    end

    result.method = char(options.Method);
    result.paramVector = best;
    result.paramNames = names;
    result.params = cell2struct(num2cell(best(:)), names(:), 1);
    result.ci95 = ci95;
    result.bootParams = bootParams;
    result.r2 = struct('overall', rsquare(all3.r, vis.normalization.predict(best, all3.cp, all3.co, all3.lp, all3.lo)), ...
        'condition1', rsquareCond(best, data.c1), ...
        'condition2', rsquareCond(best, data.c2), ...
        'condition3', rsquareCond(best, data.c3));
    result.resnorm = s1resnorm + s2resnorm;
    result.resnorm_stage1 = s1resnorm;
    result.resnorm_stage2 = s2resnorm;
    result.exitflag = exitflag;
    result.nFreeParams = nParam - numel(fixZeroIdx);
    result.N = numel(all3.r);
    result.fixZero = names(fixZeroIdx);
    result.condIndex = condIndex;
end

function [best, s1resnorm, s2resnorm, s2exit] = twoStageFit(stream, data, numStarts, lb, ub, ...
        visualIdx, optoIdx, fixZeroIdx, stage1Params, seedVisual, seedOpto)
    % Stage 1 (visual/scale parameters on condition 1), then Stage 2 (opto
    % weights on conditions 2 and 3), as in fitNormalizationTwoStage
    nParam = numel(lb);
    if ~isempty(stage1Params)
        stage1Best = min(max(stage1Params(:)', lb), ub);
        stage1Best(optoIdx) = 0;
    else
        seedS1 = [];
        if ~isempty(seedVisual)
            seedS1 = zeros(1, nParam);
            seedS1(visualIdx) = seedVisual;
        end
        stage1Best = multiStartSubset(stream, visualIdx, zeros(1, nParam), lb, ub, data.c1, numStarts, seedS1);
    end
    s1resnorm = sse(stage1Best, data.c1);

    freeOptoIdx = setdiff(optoIdx, fixZeroIdx, 'stable');
    fixedForS2 = stage1Best;
    fixedForS2(optoIdx) = 0;
    optoData = stack(data.c2, data.c3);
    if isempty(freeOptoIdx) || isempty(optoData.r)
        best = fixedForS2;
        s2exit = 1;
    else
        seedS2 = [];
        if ~isempty(seedOpto)
            seedS2 = fixedForS2;
            seedS2(optoIdx) = seedOpto;
            seedS2(fixZeroIdx) = 0;
        end
        [best, ~, s2exit] = multiStartSubset(stream, freeOptoIdx, fixedForS2, lb, ub, optoData, numStarts, seedS2);
    end
    s2resnorm = sse(best, optoData);
end

function [best, bestResnorm, bestExitflag] = multiStartSubset(stream, freeIdx, fixedVec, lb, ub, cond, numStarts, seedPoint)
    % fit the parameters FREEIDX, holding the others at FIXEDVEC (fitNormalizationTwoStage)
    r = cond.r;
    bestResnorm = Inf;
    best = fixedVec;
    bestExitflag = -99;
    if isempty(r) || isempty(freeIdx)
        bestResnorm = sse(fixedVec, cond);
        bestExitflag = 1;
        return;
    end
    lbF = lb(freeIdx);
    ubF = ub(freeIdx);
    opts = fitOptions();

    R0guess = max(0, min(r, [], 'omitnan'));
    Rmaxguess = max(0, (max(r, [], 'omitnan') - R0guess));
    if ~(Rmaxguess > 0)
        Rmaxguess = 1;
    end
    defaultFull = fixedVec;
    defaultFull(1) = max(lb(1), min(ub(1), 0.2));
    defaultFull(2) = max(lb(2), min(ub(2), 2));
    for j = [3 4 5 6 7 8]
        defaultFull(j) = max(lb(j), min(ub(j), 1));
    end
    defaultFull(9) = min(R0guess, ub(9));
    defaultFull(10) = min(Rmaxguess, ub(10));

    starts = zeros(numStarts, numel(freeIdx));
    if ~isempty(seedPoint)
        starts(1, :) = min(max(seedPoint(freeIdx), lbF), ubF);
    else
        starts(1, :) = defaultFull(freeIdx);
    end
    for k = 2:numStarts
        starts(k, :) = lbF + (ubF - lbF) .* rand(stream, 1, numel(freeIdx));
    end

    for k = 1:numStarts
        try
            [x, f, ef] = fmincon(@(pf) subsetLoss(pf, freeIdx, fixedVec, cond), ...
                starts(k, :), [], [], [], [], lbF, ubF, [], opts);
            if f < bestResnorm
                bestResnorm = f;
                best = fixedVec;
                best(freeIdx) = x;
                bestExitflag = ef;
            end
        catch
            % skip a failed start
        end
    end
end

function [best, bestResnorm, bestExitflag] = multiStartFit(stream, cond, numStarts, seedPoint, lb, ub, fixZeroIdx)
    % fit all parameters (except FIXZEROIDX, held at 0) to COND (fitNormalization)
    r = cond.r;
    lb(fixZeroIdx) = 0;
    ub(fixZeroIdx) = 0;
    nParam = numel(lb);
    bestResnorm = Inf;
    best = nan(1, nParam);
    bestExitflag = -99;
    opts = fitOptions();

    if isempty(r)
        R0guess = 0;
        Rmaxguess = 1;
    else
        R0guess = max(0, min(r, [], 'omitnan'));
        Rmaxguess = max(0, (max(r, [], 'omitnan') - R0guess));
        if ~(Rmaxguess > 0)
            Rmaxguess = 1;
        end
    end
    R0guess = min(R0guess, ub(9));
    Rmaxguess = min(Rmaxguess, ub(10));

    starts = zeros(numStarts, nParam);
    if ~isempty(seedPoint)
        starts(1, :) = min(max(seedPoint(:)', lb), ub);
    else
        starts(1, :) = [0.2, 2, 1, 1, 1, 1, 1, 1, R0guess, Rmaxguess];
    end
    for k = 2:numStarts
        starts(k, :) = lb + (ub - lb) .* rand(stream, 1, nParam);
    end
    starts(:, fixZeroIdx) = 0;

    for k = 1:numStarts
        try
            [x, f, ef] = fmincon(@(p) sse(p, cond), starts(k, :), [], [], [], [], lb, ub, [], opts);
            if f < bestResnorm
                bestResnorm = f;
                best = x;
                bestExitflag = ef;
            end
        catch
            % skip a failed start
        end
    end
end

function opts = fitOptions()
    opts = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'interior-point', ...
        'MaxFunctionEvaluations', 5e3, 'MaxIterations', 1e3);
end

function loss = subsetLoss(pFree, freeIdx, fixedVec, cond)
    p = fixedVec;
    p(freeIdx) = pFree;
    loss = sse(p, cond);
end

function s = sse(params, cond)
    if isempty(cond.r)
        s = 0;
        return;
    end
    s = sum((vis.normalization.predict(params, cond.cp, cond.co, cond.lp, cond.lo) - cond.r).^2);
end

function out = stack(a, b)
    out = struct('cp', [a.cp; b.cp], 'co', [a.co; b.co], 'lp', [a.lp; b.lp], ...
        'lo', [a.lo; b.lo], 'r', [a.r; b.r], 'se', [a.se; b.se]);
end

function v = rsquareCond(params, cond)
    if isempty(cond.r)
        v = NaN;
        return;
    end
    v = rsquare(cond.r, vis.normalization.predict(params, cond.cp, cond.co, cond.lp, cond.lo));
end

function r2 = rsquare(y, yhat)
    if isempty(y)
        r2 = NaN;
        return;
    end
    ssTot = sum((y - mean(y)).^2);
    if ssTot == 0
        r2 = NaN;
    else
        r2 = 1 - sum((y - yhat).^2) ./ ssTot;
    end
end

function idx = resolveFixZero(fixNames, allNames)
    idx = zeros(1, 0);
    for i = 1:numel(fixNames)
        m = find(strcmp(allNames, fixNames(i)), 1);
        if isempty(m)
            error('vis:normalization:fit:badFixZero', 'Unknown parameter name in FixZero: "%s".', fixNames(i));
        end
        idx(end+1) = m; %#ok<AGROW>
    end
    idx = unique(idx);
end
