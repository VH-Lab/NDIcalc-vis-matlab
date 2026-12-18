classdef test_angle_normalization < matlab.unittest.TestCase
    % Tuning curves whose stimulus angles are not 0:dA:360-dA (e.g. -157.5:22.5:180)
    % must give the same indexes as the same curve given on 0:dA:360-dA.

    methods (Test)

        function testAngularSpan(testCase)
            span = @vis.oridir.index.angular_span;
            testCase.verifyEqual(span([0 45 90 135]), 135);
            testCase.verifyEqual(span([270 315 0 45]), 135);   % -90:45:45, wrapped
            testCase.verifyEqual(span(-157.5:22.5:180), 337.5);
            testCase.verifyEqual(span(0:22.5:337.5), 337.5);
            testCase.verifyEqual(span(0:45:180), 180);
        end

        function testNormalizeReordersCurveAndTrials(testCase)
            r.curve = [180 -90 0; 1 2 3; 0.1 0.2 0.3; 0.01 0.02 0.03];
            r.ind = {[1 1], [2 2], [3 3]};
            [n, hasdirection] = vis.oridir.index.normalize_respstruct(r);
            testCase.verifyEqual(n.curve(1,:), [0 180 270]);
            testCase.verifyEqual(n.curve(2:4,:), r.curve(2:4, [3 1 2]));
            testCase.verifyEqual(n.ind, r.ind([3 1 2]));
            testCase.verifyTrue(hasdirection);
        end

        function testOrientationOnlyHasNoDirection(testCase)
            r.curve = [-90 -45 0 45; 1 2 3 4; 0 0 0 0; 0 0 0 0];
            [n, hasdirection] = vis.oridir.index.normalize_respstruct(r);
            testCase.verifyFalse(hasdirection);
            testCase.verifyEqual(n.curve(1,:), [0 45 270 315]);
        end

        function testDuplicateAnglesAreAnError(testCase)
            r.curve = [0 90 360; 1 2 3; 0 0 0; 0 0 0];
            testCase.verifyError(@() vis.oridir.index.normalize_respstruct(r), ...
                'vis:oridir:index:normalize_respstruct:DuplicateAngles');
        end

        function testSignedDirectionsGiveSameVectorIndexes(testCase)
            [r0, r1] = vis.oridir.index.test_angle_normalization.twoForms();
            vi0 = vis.oridir.index.oridir_vectorindexes(r0);
            vi1 = vis.oridir.index.oridir_vectorindexes(r1);
            f = fieldnames(vi0);
            for i = 1:numel(f)
                testCase.verifyEqual(vi1.(f{i}), vi0.(f{i}), 'AbsTol', 1e-9, f{i});
            end
        end

        function testSignedDirectionsGiveSameFit(testCase)
            [r0, r1] = vis.oridir.index.test_angle_normalization.twoForms();
            fi0 = vis.oridir.index.oridir_fitindexes(r0);
            fi1 = vis.oridir.index.oridir_fitindexes(r1);
            % the fit's start points are drawn fresh on each call, so compare
            % what a noiseless curve pins down, within a small tolerance
            testCase.verifyEqual(mod(fi1.dirpref, 360), mod(fi0.dirpref, 360), 'AbsTol', 1);
            testCase.verifyEqual(fi1.tuning_width, fi0.tuning_width, 'AbsTol', 1);
            testCase.verifyEqual(fi1.ot_index, fi0.ot_index, 'AbsTol', 0.02);
            testCase.verifyEqual(fi1.dir_index, fi0.dir_index, 'AbsTol', 0.02);
        end
    end

    methods (Static)
        function [r0, r1] = twoForms()
            % one direction-tuned cell, given on 0:22.5:337.5 (R0) and, column
            % for column the same data, on -157.5:22.5:180 (R1)
            angles = 0:22.5:337.5;
            d = @(a, b) angle(exp(1i * (a - b) * pi / 180)) * 180 / pi;
            m = 1 + 10 * exp(-d(angles, 45).^2 / (2 * 25^2)) + 4 * exp(-d(angles, 225).^2 / (2 * 25^2));
            trials = m' + [-1 -0.5 0 0.5 1] .* (0.1 * m');
            r0.curve = [angles; mean(trials, 2)'; std(trials, 0, 2)'; std(trials, 0, 2)' / sqrt(5)];
            r0.ind = num2cell(trials', 1);
            signed = angles;
            signed(signed > 180) = signed(signed > 180) - 360;
            [~, order] = sort(signed);
            r1.curve = r0.curve(:, order);
            r1.curve(1,:) = signed(order);
            r1.ind = r0.ind(order);
        end
    end
end
