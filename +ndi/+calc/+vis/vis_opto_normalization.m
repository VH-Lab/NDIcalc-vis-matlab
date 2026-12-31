classdef vis_opto_normalization < ndi.calculator
    % VIS_OPTO_NORMALIZATION - fit a normalization model to visual and optogenetic responses
    %
    % VIS_OPTO_NORMALIZATION fits the divisive normalization model of Wang et
    % al. (2026) to a cell's responses to gratings at its preferred and
    % orthogonal orientations, optogenetic stimulation of the preferred and
    % orthogonal orientation columns, and their combinations:
    %
    %   R = R_0 + R_max * (cp^n + p_OpPref*lp + p_OpOrth*lo + p_VisOrth*co^n) / ...
    %                     (c50^n + cp^n + q_OpPref*lp + q_OpOrth*lo + q_VisOrth*co^n)
    %
    % (see vis.normalization.predict). The p weights say how much each input
    % drives the cell and the q weights how much it normalizes (suppresses) it.
    % The stimuli are sorted into three conditions (vision-vision, vision-opto,
    % opto-opto; see vis.normalization.conditions), and the model is fit by
    % vis.normalization.fit, by default in two stages: the visual parameters
    % on the vision-vision condition, then the optogenetic weights on the
    % other two. Nested F tests then ask whether the optogenetic weights, and
    % the orthogonal optogenetic weights, are needed.
    %
    % The input is a stimulus_tuningcurve whose independent variables are
    % 'vis_pref_contrast', 'vis_orth_contrast', 'opto_pref_drive' and
    % 'opto_orth_drive' (for Wang et al. 2026, made by
    % ndi.setup.conv.vhlab.wang2026ResponseDocuments in NDI-matlab).
    %
    % Output document type: 'vis_opto_normalization_calc' (a calculator
    % document that is also a 'vis_opto_normalization' document).
    %
    % See the documentation files for details:
    %   ndi.calculator.docfiletext('ndi.calc.vis.vis_opto_normalization', 'general')
    %   ndi.calculator.docfiletext('ndi.calc.vis.vis_opto_normalization', 'searching for inputs')
    %   ndi.calculator.docfiletext('ndi.calc.vis.vis_opto_normalization', 'output')
    %
    % See also: vis.normalization.fit, vis.normalization.conditions,
    %   vis.normalization.predict

    properties (Constant)
        % The independent variables of the input tuning curve, in the order used here
        variableNames = {'vis_pref_contrast', 'vis_orth_contrast', 'opto_pref_drive', 'opto_orth_drive'};
    end

    methods
        function obj = vis_opto_normalization(session)
            % VIS_OPTO_NORMALIZATION - create a vis_opto_normalization calculator
            %
            % OBJ = ndi.calc.vis.vis_opto_normalization(SESSION)
            %
            ndi.fun.checkCalcDirectory();

            obj = obj@ndi.calculator(session, 'vis_opto_normalization_calc', ...
                'vis_opto_normalization_calc');
            obj.defaultParametersCanFunction = true;
        end % vis_opto_normalization()

        function doc = calculate(obj, parameters)
            % CALCULATE - fit the normalization model to one tuning curve
            %
            % DOC = CALCULATE(OBJ, PARAMETERS)
            %
            % Creates a vis_opto_normalization_calc document for the
            % stimulus_tuningcurve named in PARAMETERS.depends_on. Missing
            % fields of PARAMETERS.input_parameters take the defaults of
            % ndi.calc.vis.vis_opto_normalization.default_input_parameters.
            %
            arguments
                obj
                parameters (1,1) struct {ndi.validators.mustHaveFields(parameters,{'input_parameters','depends_on'})}
            end

            tuning_doc = obj.session.database_search(ndi.query('base.id', 'exact_string', ...
                did.db.struct_name_value_search(parameters.depends_on, 'stimulus_tuningcurve_id'), ''));
            if numel(tuning_doc) ~= 1
                error('ndi:calc:vis:vis_opto_normalization:noInput', ...
                    'Could not find the stimulus_tuningcurve document.');
            end
            tuning_doc = tuning_doc{1};

            ip = ndi.calc.vis.vis_opto_normalization.complete_input_parameters(parameters.input_parameters);
            parameters.input_parameters = ip;

            result = ndi.calc.vis.vis_opto_normalization.fit_tuning_curve( ...
                tuning_doc.document_properties.stimulus_tuningcurve, ip);
            result.properties.response_type = obj.response_type(tuning_doc);

            app_doc = obj.newdocument();
            doc = ndi.document(obj.doc_document_types{1}, ...
                'vis_opto_normalization_calc', parameters, ...
                'vis_opto_normalization', result) + app_doc;
            doc = doc.setproperties('app', app_doc.document_properties.app);
            doc = doc.set_dependency_value('stimulus_tuningcurve_id', tuning_doc.id());
            doc = doc.set_dependency_value('element_id', tuning_doc.dependency_value('element_id'));
        end % calculate()

        function parameters = default_search_for_input_parameters(obj)
            % DEFAULT_SEARCH_FOR_INPUT_PARAMETERS - default parameters for searching for inputs
            %
            % PARAMETERS = DEFAULT_SEARCH_FOR_INPUT_PARAMETERS(OBJ)
            %
            % Every input_parameter is at its default (see
            % ndi.calc.vis.vis_opto_normalization.default_input_parameters),
            % and the query finds every stimulus_tuningcurve over the
            % optogenetic drives (see default_parameters_query).
            %
            parameters.input_parameters = ndi.calc.vis.vis_opto_normalization.default_input_parameters();
            parameters.depends_on = did.datastructures.emptystruct('name', 'value');
            parameters.query = obj.default_parameters_query(parameters);
        end % default_search_for_input_parameters()

        function query = default_parameters_query(obj, parameters_specification) %#ok<INUSD>
            % DEFAULT_PARAMETERS_QUERY - the query that finds inputs if none is given
            %
            % QUERY = DEFAULT_PARAMETERS_QUERY(OBJ, PARAMETERS_SPECIFICATION)
            %
            % Finds 'stimulus_tuningcurve' documents whose
            % independent_variable_label contains 'opto_orth_drive'.
            %
            q = ndi.query('', 'isa', 'stimulus_tuningcurve', '') & ...
                ndi.query('stimulus_tuningcurve.independent_variable_label', 'contains_string', 'opto_orth_drive', '');
            query = struct('name', 'stimulus_tuningcurve_id', 'query', q);
        end % default_parameters_query()

        function b = is_valid_dependency_input(obj, name, value) %#ok<INUSD>
            % IS_VALID_DEPENDENCY_INPUT - is a potential input valid for this calculator?
            %
            % B = IS_VALID_DEPENDENCY_INPUT(OBJ, NAME, VALUE)
            %
            % Always true: the default query already selects the inputs.
            %
            b = 1;
        end % is_valid_dependency_input()

        function h = plot(obj, doc_or_parameters, varargin)
            % PLOT - plot the responses and the fit in three panels
            %
            % H = PLOT(OBJ, DOC, ...)
            %
            % Plots, in three panels of the current figure, the responses of
            % the three conditions with their standard errors (symbols) and
            % the fitted model (lines):
            %   vision-vision: response against the preferred contrast, one
            %      line per orthogonal contrast;
            %   vision-opto:   response against the preferred contrast, one
            %      line per orthogonal optogenetic drive;
            %   opto-opto:     response against the preferred optogenetic
            %      drive, one line per orthogonal optogenetic drive.
            % The title gives the element name and the fit's r-squared.
            %
            % Takes the name/value pairs of ndi.calculator.plot_parameters,
            % and 'Display_element_name' (1) to put the element's name in the
            % title.
            %
            h = plot@ndi.calculator(obj, doc_or_parameters, varargin{:});
            Display_element_name = 1;
            vlt.data.assign(varargin{:});
            if ~isa(doc_or_parameters, 'ndi.document')
                error('ndi:calc:vis:vis_opto_normalization:plotNeedsDocument', ...
                    'PLOT needs a vis_opto_normalization document.');
            end
            props = doc_or_parameters.document_properties.vis_opto_normalization;
            name = '';
            if Display_element_name && ~h.params.suppress_title
                try
                    element = ndi.database.fun.ndi_document2ndi_object( ...
                        doc_or_parameters.dependency_value('element_id'), obj.session);
                    name = element.elementstring();
                catch
                    name = '';
                end
            end
            [h.axes, objects] = ndi.calc.vis.vis_opto_normalization.plot_conditions(props, h.figure);
            h.objects = [h.objects objects];
            if ~h.params.suppress_title
                h.title = sgtitle(h.figure, sprintf('%s  (r^2 = %.3f)', name, props.fit.r2_overall), ...
                    'interpreter', 'none');
            end
        end % plot()

        function response_type = response_type(obj, tuning_doc)
            % RESPONSE_TYPE - the response type of the response document behind a tuning curve
            %
            % RESPONSE_TYPE = RESPONSE_TYPE(OBJ, TUNING_DOC)
            %
            % Returns '' if the stimulus_response_scalar document is not found.
            %
            response_type = '';
            try
                rdoc = obj.session.database_search(ndi.query('base.id', 'exact_string', ...
                    tuning_doc.dependency_value('stimulus_response_scalar_id'), ''));
                if numel(rdoc) == 1
                    response_type = rdoc{1}.document_properties.stimulus_response_scalar.response_type;
                end
            catch
                response_type = '';
            end
        end % response_type()
    end % methods

    methods (Static)
        function ip = default_input_parameters()
            % DEFAULT_INPUT_PARAMETERS - every input parameter at its default value
            %
            % IP = ndi.calc.vis.vis_opto_normalization.default_input_parameters()
            %
            % See the 'searching for inputs' documentation for the meaning of
            % each field.
            %
            ip = struct('method', 'twoStage', 'max_opto_drive', 100, 'num_starts', 50, ...
                'bootstrap', 0, 'boot_starts', 3, 'seed', 0, 'nested_tests', 1);
        end % default_input_parameters()

        function ip = complete_input_parameters(ip_in)
            % COMPLETE_INPUT_PARAMETERS - fill in missing input parameters with defaults
            %
            % IP = ndi.calc.vis.vis_opto_normalization.complete_input_parameters(IP_IN)
            %
            % Returns the default input parameters with every field present in
            % IP_IN taking IP_IN's value.
            %
            ip = ndi.calc.vis.vis_opto_normalization.default_input_parameters();
            if isempty(ip_in)
                return;
            end
            names = fieldnames(ip_in);
            for k = 1:numel(names)
                ip.(names{k}) = ip_in.(names{k});
            end
            ip.method = char(ip.method);
            if ~ismember(ip.method, {'twoStage', 'oneStage'})
                error('ndi:calc:vis:vis_opto_normalization:badMethod', ...
                    'method must be ''twoStage'' or ''oneStage'', not ''%s''.', ip.method);
            end
        end % complete_input_parameters()

        function [cp, co, lp, lo, r, se] = tuning_curve_values(tc)
            % TUNING_CURVE_VALUES - the stimulus values and responses of an input tuning curve
            %
            % [CP, CO, LP, LO, R, SE] = ndi.calc.vis.vis_opto_normalization.tuning_curve_values(TC)
            %
            % TC is the stimulus_tuningcurve property structure of the input.
            % Its independent variables are found by name (see variableNames);
            % CP, CO, LP, LO, R (response_mean) and SE (response_stderr) are
            % column vectors with one entry per point of the tuning curve.
            %
            labels = tc.independent_variable_label;
            if iscell(labels)
                labels = strjoin(labels, ',');
            end
            labels = strtrim(strsplit(char(labels), ','));
            values = tc.independent_variable_value;
            if isvector(values) && numel(labels) > 1 && size(values, 2) ~= numel(labels)
                values = reshape(values, [], numel(labels));
            end
            want = ndi.calc.vis.vis_opto_normalization.variableNames;
            cols = zeros(1, numel(want));
            for k = 1:numel(want)
                m = find(strcmp(labels, want{k}), 1);
                if isempty(m)
                    error('ndi:calc:vis:vis_opto_normalization:missingVariable', ...
                        'The tuning curve has no independent variable ''%s''.', want{k});
                end
                cols(k) = m;
            end
            cp = values(:, cols(1));
            co = values(:, cols(2));
            lp = values(:, cols(3));
            lo = values(:, cols(4));
            r = tc.response_mean(:);
            se = tc.response_stderr(:);
        end % tuning_curve_values()

        function result = fit_tuning_curve(tc, ip)
            % FIT_TUNING_CURVE - fit the model to a tuning curve and run the nested tests
            %
            % RESULT = ndi.calc.vis.vis_opto_normalization.fit_tuning_curve(TC, IP)
            %
            % TC is a stimulus_tuningcurve property structure and IP a complete
            % input_parameters structure. RESULT is the vis_opto_normalization
            % property structure of the output document (response_type is
            % left empty).
            %
            % The nested fits are those of wangetal2026.fit.fullTableTwoStage
            % (and fullTable for 'oneStage'): with the four optogenetic weights
            % at 0 (no_opto) and with p_OpOrth and q_OpOrth at 0 (no_orth),
            % each with the same seed; for 'twoStage' they reuse the full
            % fit's Stage 1.
            %
            [cp, co, lp, lo, r, se] = ndi.calc.vis.vis_opto_normalization.tuning_curve_values(tc);
            data = vis.normalization.conditions(cp, co, lp, lo, r, se, ip.max_opto_drive);

            fitArgs = {'Method', string(ip.method), 'NumStarts', ip.num_starts, ...
                'Bootstrap', ip.bootstrap, 'BootStarts', ip.boot_starts, 'Seed', ip.seed};
            full = vis.normalization.fit(data, fitArgs{:});

            result.properties = struct('response_units', char(tc.response_units), 'response_type', '', ...
                'method', ip.method, 'max_opto_drive', ip.max_opto_drive);

            idx = [data.c1.index; data.c2.index; data.c3.index];
            result.data = struct('vis_pref_contrast', cp(idx), 'vis_orth_contrast', co(idx), ...
                'opto_pref_drive', lp(idx), 'opto_orth_drive', lo(idx), ...
                'mean', r(idx), 'stderr', se(idx), 'condition', full.condIndex, ...
                'stimulus_index', idx);

            result.fit = ndi.calc.vis.vis_opto_normalization.fit_structure(full);
            result.fit.ci95_lower = full.ci95(:, 1)';
            result.fit.ci95_upper = full.ci95(:, 2)';
            result.fit.bootstrap_parameters = full.bootParams;

            result.nested_tests = struct('no_opto', struct(), 'no_orth', struct(), ...
                'opto_test', struct(), 'orth_test', struct());
            if ip.nested_tests
                stage1 = double.empty(1, 0);
                if strcmp(ip.method, 'twoStage')
                    stage1 = full.paramVector;
                end
                nestedArgs = {'Method', string(ip.method), 'NumStarts', ip.num_starts, ...
                    'Bootstrap', 0, 'BootStarts', ip.boot_starts, 'Seed', ip.seed};
                if ~isempty(stage1)
                    nestedArgs = [nestedArgs {'Stage1Params', stage1}];
                end
                noOpto = vis.normalization.fit(data, nestedArgs{:}, ...
                    'FixZero', ["p_OpPref" "p_OpOrth" "q_OpPref" "q_OpOrth"]);
                noOrth = vis.normalization.fit(data, nestedArgs{:}, ...
                    'FixZero', ["p_OpOrth" "q_OpOrth"]);
                result.nested_tests.no_opto = ndi.calc.vis.vis_opto_normalization.fit_structure(noOpto);
                result.nested_tests.no_orth = ndi.calc.vis.vis_opto_normalization.fit_structure(noOrth);
                result.nested_tests.opto_test = ndi.calc.vis.vis_opto_normalization.f_structure( ...
                    vis.normalization.nestedFTest(noOpto.resnorm, full.resnorm, ...
                    noOpto.nFreeParams, full.nFreeParams, full.N));
                result.nested_tests.orth_test = ndi.calc.vis.vis_opto_normalization.f_structure( ...
                    vis.normalization.nestedFTest(noOrth.resnorm, full.resnorm, ...
                    noOrth.nFreeParams, full.nFreeParams, full.N));
            end
        end % fit_tuning_curve()

        function s = fit_structure(res)
            % FIT_STRUCTURE - the stored summary of a vis.normalization.fit result
            %
            % S = ndi.calc.vis.vis_opto_normalization.fit_structure(RES)
            %
            s = struct('parameter_names', {res.paramNames}, 'parameters', res.paramVector, ...
                'params', res.params, ...
                'r2_overall', res.r2.overall, 'r2_condition1', res.r2.condition1, ...
                'r2_condition2', res.r2.condition2, 'r2_condition3', res.r2.condition3, ...
                'resnorm', res.resnorm, 'resnorm_stage1', res.resnorm_stage1, ...
                'resnorm_stage2', res.resnorm_stage2, 'exitflag', res.exitflag, ...
                'n_free_parameters', res.nFreeParams, 'N', res.N);
        end % fit_structure()

        function s = f_structure(ft)
            % F_STRUCTURE - the stored summary of a vis.normalization.nestedFTest result
            %
            % S = ndi.calc.vis.vis_opto_normalization.f_structure(FT)
            %
            s = struct('df1', ft.df1, 'df2', ft.df2, 'F', ft.F, 'p_value', ft.pValue);
        end % f_structure()

        function T = data_table(props)
            % DATA_TABLE - the data points of a vis_opto_normalization document as a table
            %
            % T = ndi.calc.vis.vis_opto_normalization.data_table(PROPS)
            %
            % PROPS is the vis_opto_normalization property structure of an
            % output document. T has one row per data point that was fit,
            % with the columns of Wang et al. (2026)'s response tables:
            % Vis_Pref_Contrast, Vis_Orth_Contrast, Opto_Pref_Drive,
            % Opto_Orth_Drive, Mean_Resp, Stderr_Resp, and Condition. As in
            % those tables, an input that is not part of a condition is NaN:
            % Vis_Orth_Contrast in condition 2, and both visual contrasts in
            % condition 3.
            %
            d = props.data;
            cond = d.condition(:);
            vp = d.vis_pref_contrast(:);
            vo = d.vis_orth_contrast(:);
            vo(cond == 2) = NaN;
            vp(cond == 3) = NaN;
            vo(cond == 3) = NaN;
            T = table(vp, vo, d.opto_pref_drive(:), d.opto_orth_drive(:), d.mean(:), d.stderr(:), cond, ...
                'VariableNames', {'Vis_Pref_Contrast', 'Vis_Orth_Contrast', 'Opto_Pref_Drive', ...
                'Opto_Orth_Drive', 'Mean_Resp', 'Stderr_Resp', 'Condition'});
        end % data_table()

        function [ax, objects] = plot_conditions(props, fig)
            % PLOT_CONDITIONS - plot the three conditions and the fit in three panels
            %
            % [AX, OBJECTS] = ndi.calc.vis.vis_opto_normalization.plot_conditions(PROPS, FIG)
            %
            % PROPS is the vis_opto_normalization property structure of an
            % output document; FIG is the figure to draw in (default: the
            % current figure). AX are the three axes and OBJECTS the plotted
            % lines and error bars.
            %
            if nargin < 2 || isempty(fig)
                fig = gcf;
            end
            d = props.data;
            p = props.fit.parameters;
            maxDrive = props.properties.max_opto_drive;
            cond = d.condition(:);
            titles = {'vision-vision', 'vision-opto', 'opto-opto'};
            xLabels = {'Preferred contrast', 'Preferred contrast', 'Preferred opto drive'};
            legendTitles = {'Orth. contrast', 'Orth. opto drive', 'Orth. opto drive'};
            r2 = [props.fit.r2_condition1 props.fit.r2_condition2 props.fit.r2_condition3];
            ax = gobjects(1, 3);
            objects = [];
            for k = 1:3
                ax(k) = subplot(1, 3, k, 'Parent', fig);
                hold(ax(k), 'on');
                here = cond == k;
                switch k
                    case 1
                        x = d.vis_pref_contrast(here); z = d.vis_orth_contrast(here);
                        model = @(xx, zz) vis.normalization.predict(p, xx, zz, 0*xx, 0*xx);
                    case 2
                        x = d.vis_pref_contrast(here); z = d.opto_orth_drive(here);
                        model = @(xx, zz) vis.normalization.predict(p, xx, 0*xx, 0*xx, zz / maxDrive + 0*xx);
                    case 3
                        x = d.opto_pref_drive(here); z = d.opto_orth_drive(here);
                        model = @(xx, zz) vis.normalization.predict(p, 0*xx, 0*xx, xx / maxDrive, zz / maxDrive + 0*xx);
                end
                x = x(:); z = z(:);
                m = d.mean(here); m = m(:);
                s = d.stderr(here); s = s(:);
                levels = unique(z);
                colors = parula(numel(levels) + 1);
                for j = 1:numel(levels)
                    sel = z == levels(j);
                    [xs, order] = sort(x(sel));
                    ms = m(sel); ss = s(sel);
                    if numel(xs) > 1
                        xx = linspace(min(xs), max(xs), 50);
                    else
                        xx = xs(:)';
                    end
                    if k == 1
                        yy = model(xx, levels(j) + 0*xx);
                    else
                        yy = model(xx, levels(j));
                    end
                    hl = plot(ax(k), xx, yy, '-', 'Color', colors(j, :), 'LineWidth', 1.5, ...
                        'DisplayName', num2str(levels(j)));
                    he = errorbar(ax(k), xs, ms(order), ss(order), 'o', 'Color', colors(j, :), ...
                        'MarkerFaceColor', colors(j, :), 'LineStyle', 'none');
                    he.Annotation.LegendInformation.IconDisplayStyle = 'off';
                    objects = [objects hl he]; %#ok<AGROW>
                end
                xlabel(ax(k), xLabels{k});
                ylabel(ax(k), ['Response (' char(props.properties.response_units) ')']);
                title(ax(k), sprintf('%s (r^2 = %.3f)', titles{k}, r2(k)));
                lg = legend(ax(k), 'Location', 'northwest');
                title(lg, legendTitles{k});
                box(ax(k), 'off');
            end
        end % plot_conditions()
    end % methods (Static)
end % classdef
