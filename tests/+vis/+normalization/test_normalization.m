classdef test_normalization < matlab.unittest.TestCase
    % Tests of vis.normalization: the model, the conditions, the fits and the F test

    properties (Constant)
        % c50 n p_OpPref p_OpOrth p_VisOrth q_OpPref q_OpOrth q_VisOrth R_0 R_max
        trueParams = [0.3 2 1.5 0.3 0.2 0.5 1.2 0.8 3 30];
    end

    methods (Static)
        function [cp, co, lp, lo] = design()
            % the stimulus set of Wang et al. (2026) for one cell: the blank,
            % plaids of 4 contrasts x (4 contrasts + 0), each grating alone,
            % preferred gratings with orthogonal light, and light alone (5 x 5
            % drives, without the blank)
            c = [0.16 0.32 0.64 1];
            d = [35 50 64 80];
            cp = 0; co = 0; lp = 0; lo = 0;
            for a = [0 c]
                for b = [0 c]
                    if a == 0 && b == 0, continue; end
                    cp(end+1) = a; co(end+1) = b; lp(end+1) = 0; lo(end+1) = 0; %#ok<AGROW>
                end
            end
            for a = c
                for b = d
                    cp(end+1) = a; co(end+1) = 0; lp(end+1) = 0; lo(end+1) = b; %#ok<AGROW>
                end
            end
            for a = [0 d]
                for b = [0 d]
                    if a == 0 && b == 0, continue; end
                    cp(end+1) = 0; co(end+1) = 0; lp(end+1) = a; lo(end+1) = b; %#ok<AGROW>
                end
            end
            % an orthogonal grating with preferred light belongs to no condition
            cp(end+1) = 0; co(end+1) = 0.5; lp(end+1) = 50; lo(end+1) = 0;
            cp = cp(:); co = co(:); lp = lp(:); lo = lo(:);
        end
    end

    methods (Test)
        function testPredict(testCase)
            p = testCase.trueParams;
            % the blank gives R_0
            testCase.verifyEqual(vis.normalization.predict(p, 0, 0, 0, 0), p(9), 'AbsTol', 1e-12);
            % the preferred grating at c50 alone gives R_0 + R_max/2
            testCase.verifyEqual(vis.normalization.predict(p, p(1), 0, 0, 0), p(9) + p(10)/2, 'AbsTol', 1e-12);
            % light: (p*l)/(c50^n + q*l)
            l = 0.5;
            expected = p(9) + p(10) * (p(3)*l) / (p(1)^p(2) + p(6)*l);
            testCase.verifyEqual(vis.normalization.predict(p, 0, 0, l, 0), expected, 'AbsTol', 1e-12);
            testCase.verifyEqual(numel(vis.normalization.parameterNames()), 10);
        end

        function testConditions(testCase)
            [cp, co, lp, lo] = vis.normalization.test_normalization.design();
            r = (1:numel(cp))';
            se = ones(size(r));
            data = vis.normalization.conditions(cp, co, lp, lo, r, se, 100);
            testCase.verifyEqual(numel(data.c1.r), 25);
            testCase.verifyEqual(numel(data.c2.r), 24);
            testCase.verifyEqual(numel(data.c3.r), 24);
            % the orthogonal-grating-with-preferred-light stimulus is in none
            used = [data.c1.index; data.c2.index; data.c3.index];
            testCase.verifyFalse(ismember(numel(cp), used));
            % the drives are normalized; condition 2 has no orthogonal contrast
            testCase.verifyEqual(max(data.c3.lp), 0.8);
            testCase.verifyTrue(all(data.c2.co == 0) && all(data.c2.lp == 0));
            % a preferred grating alone is in conditions 1 and 2
            k = find(cp == 1 & co == 0 & lp == 0 & lo == 0);
            testCase.verifyTrue(ismember(k, data.c1.index) && ismember(k, data.c2.index));
            % NaN responses are left out
            r(2) = NaN;
            data = vis.normalization.conditions(cp, co, lp, lo, r, se, 100);
            testCase.verifyEqual(numel(data.c1.r), 24);
            testCase.verifyError(@() vis.normalization.conditions(cp, co, lp, lo, r(1:3), se, 100), ...
                'vis:normalization:conditions:sizeMismatch');
        end

        function testTwoStageRecoversParameters(testCase)
            [cp, co, lp, lo] = vis.normalization.test_normalization.design();
            p = testCase.trueParams;
            r = vis.normalization.predict(p, cp, co, lp/100, lo/100);
            data = vis.normalization.conditions(cp, co, lp, lo, r, ones(size(r)), 100);
            res = vis.normalization.fit(data, 'NumStarts', 10);
            testCase.verifyEqual(res.method, 'twoStage');
            testCase.verifyLessThan(res.resnorm, 1e-3);
            testCase.verifyEqual(res.resnorm, res.resnorm_stage1 + res.resnorm_stage2, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(res.r2.overall, 0.9999);
            testCase.verifyEqual(res.paramVector, p, 'RelTol', 0.05);
            testCase.verifyEqual(vis.normalization.predict(res.paramVector, cp, co, lp/100, lo/100), r, 'AbsTol', 0.05);
            testCase.verifyEqual(res.N, 73);
            testCase.verifyEqual(res.nFreeParams, 10);
            testCase.verifyEqual(res.params.c50, res.paramVector(1));
        end

        function testOneStageRecoversParameters(testCase)
            [cp, co, lp, lo] = vis.normalization.test_normalization.design();
            p = testCase.trueParams;
            r = vis.normalization.predict(p, cp, co, lp/100, lo/100);
            data = vis.normalization.conditions(cp, co, lp, lo, r, ones(size(r)), 100);
            res = vis.normalization.fit(data, 'Method', "oneStage", 'NumStarts', 10);
            testCase.verifyEqual(res.method, 'oneStage');
            testCase.verifyLessThan(res.resnorm, 1e-2);
            testCase.verifyGreaterThan(res.r2.overall, 0.999);
        end

        function testSameSeedSameFit(testCase)
            [cp, co, lp, lo] = vis.normalization.test_normalization.design();
            r = vis.normalization.predict(testCase.trueParams, cp, co, lp/100, lo/100) + 0.5*sin(1:numel(cp))';
            data = vis.normalization.conditions(cp, co, lp, lo, r, ones(size(r)), 100);
            a = vis.normalization.fit(data, 'NumStarts', 4, 'Seed', 3);
            b = vis.normalization.fit(data, 'NumStarts', 4, 'Seed', 3);
            testCase.verifyEqual(a.paramVector, b.paramVector);
        end

        function testFixZeroAndBootstrap(testCase)
            [cp, co, lp, lo] = vis.normalization.test_normalization.design();
            p = testCase.trueParams;
            r = vis.normalization.predict(p, cp, co, lp/100, lo/100);
            data = vis.normalization.conditions(cp, co, lp, lo, r, ones(size(r)), 100);
            full = vis.normalization.fit(data, 'NumStarts', 5);
            red = vis.normalization.fit(data, 'NumStarts', 5, 'FixZero', ["p_OpOrth" "q_OpOrth"], ...
                'Stage1Params', full.paramVector);
            testCase.verifyEqual(red.paramVector([4 7]), [0 0]);
            testCase.verifyEqual(red.nFreeParams, 8);
            % the reduced model shares Stage 1
            testCase.verifyEqual(red.paramVector([1 2 5 8 9 10]), full.paramVector([1 2 5 8 9 10]), 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(red.resnorm, full.resnorm);
            testCase.verifyError(@() vis.normalization.fit(data, 'FixZero', "c50"), ...
                'vis:normalization:fit:nonOptoFixZero');
            testCase.verifyError(@() vis.normalization.fit(data, 'Method', "oneStage", 'FixZero', "nonsense"), ...
                'vis:normalization:fit:badFixZero');
            boot = vis.normalization.fit(data, 'NumStarts', 3, 'Bootstrap', 4, 'BootStarts', 1);
            testCase.verifySize(boot.bootParams, [4 10]);
            testCase.verifySize(boot.ci95, [10 2]);
        end

        function testNestedFTest(testCase)
            ft = vis.normalization.nestedFTest(20, 10, 6, 10, 73);
            testCase.verifyEqual(ft.df1, 4);
            testCase.verifyEqual(ft.df2, 63);
            testCase.verifyEqual(ft.F, (10/4)/(10/63), 'RelTol', 1e-12);
            testCase.verifyEqual(ft.pValue, 1 - fcdf(ft.F, 4, 63), 'AbsTol', 1e-12);
            ft = vis.normalization.nestedFTest(10, 12, 6, 10, 73);
            testCase.verifyEqual(ft.F, 0);
            testCase.verifyEqual(ft.pValue, 1);
            testCase.verifyError(@() vis.normalization.nestedFTest(1, 1, 10, 10, 73), ...
                'vis:normalization:nestedFTest:badDf1');
            testCase.verifyError(@() vis.normalization.nestedFTest(1, 1, 6, 10, 10), ...
                'vis:normalization:nestedFTest:badDf2');
        end
    end
end
