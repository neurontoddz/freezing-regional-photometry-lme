%% FrA fixed-configuration analysis and plotting example
% Derived from PHOTOMETRY_correlation_loop.m, eval_direction_FrA.m and
% viz_FrA_configs.m. The example uses a user-supplied feature table.
%
% Example configuration: config_FrA_5s_dauc_FrA_2s_LME_tone1_dff
%   5s    : Input features should use events filtered for bouts >=5 seconds.
%   dff   : Use the original dF/F features without z-scoring.
%   FrA   : L5PN and PV are separate predictors; no E-I or E/I index is used.
%   dauc  : Current ~1-second AUC minus preceding ~1-second AUC, sliding by 0.05 s.
%   2s    : The freezing response window is 2 seconds, separate from the AUC window.
%   tone1 : Use only the first tone, defined as 120--150 s in the saved table.
%   LME   : Fit each group separately with an animal-specific random intercept.
%
% Feature and model definitions expected by this example:
%   1. AUC retains the original sample units; it is not multiplied by 1/20 s.
%   2. In each row, the current AUC and 2-second freezing windows start together.
%      They overlap by ~1 second, so these are not strictly prospective predictions.
%   3. Both FrA L5PN/PV channels are required; complete A1/AC channels are not required.
%   4. Fitting includes random intercepts; scatter colors use fixed effects only,
%      clipped to 0--100% for display. Raw predictions are saved separately;
%      display clipping does not change the model or its coefficients.
%
% Input: set PHOTOMETRY_INPUT_MAT to a MAT file containing the table tb_analysis.
% Alternatively, place that file at data/tb_analysis.mat (ignored by Git).
% See docs/input-format.md for the required columns and timing conventions.
% No data or generated results are distributed with this code example.
% This script consumes prepared features; it does not preprocess raw recordings.
%
% Usage: run this file directly in MATLAB / VS Code.
% Each run creates a new run_TIMESTAMP folder containing five scatter plots,
% one coefficient plot, editable FIG files, CSV files, model MAT and settings JSON.
% The original loop script is neither called nor modified. No clear / close all
% commands are used, preserving the existing workspace and open figures.

FrA_fixed_result = run_fixed_configuration();

function result = run_fixed_configuration()
    %% 1. Fixed settings; no configuration grid, selection or ranking
    settings.config = 'config_FrA_5s_dauc_FrA_2s_LME_tone1_dff';
    settings.project_root = fileparts(mfilename('fullpath'));
    settings.input_table = getenv('PHOTOMETRY_INPUT_MAT');
    if isempty(settings.input_table)
        settings.input_table = fullfile(settings.project_root, 'data', 'tb_analysis.mat');
    end
    settings.input_mode = 'user_supplied_feature_table';
    settings.output_root = fullfile(settings.project_root, 'results', 'runs');
    % These fields document the expected input feature definitions.
    % Changing bout/AUC metadata does not regenerate the supplied features.
    settings.normalization = 'dff';
    settings.bout_filter_seconds = 5;
    settings.sample_rate_hz = 20;
    settings.auc_window_seconds = 1;
    settings.auc_difference_shift_seconds = 1;
    settings.response_window_seconds = 2;
    settings.tone_start_seconds = 120;
    settings.tone_duration_seconds = 30;
    settings.recording_end_seconds = 335;
    settings.tone_epoch = 1;
    settings.predictors = {'dauc_FrA_L5PN', 'dauc_FrA_PV'};
    settings.response_column = 'frz_fu_filt_2s';
    settings.formula = 'frz_pct ~ dauc_FrA_L5PN + dauc_FrA_PV + (1|ani)';
    settings.prediction_conditional = false;
    settings.clip_for_display_only = [0 100];
    settings.color_limits = 'per_group';
    settings.p_values = 'unadjusted';
    settings.figure_visibility = 'off'; % Set to 'on' to show new figures during execution.
    settings.group_labels = {'G1_WT', 'G2_UNP', 'G3_KOF', ...
        'G4_KOFGQCNO', 'G5_KOFVECTORCNO'};
    settings.group_short = {'WT', 'UNP', 'KOF', 'KOFGQCNO', 'KOFVECTORCNO'};

    assert(isfile(settings.input_table), ...
        ['No input data is bundled. Set PHOTOMETRY_INPUT_MAT to a MAT file ', ...
         'containing tb_analysis. Requested file: %s'], settings.input_table);
    input_info = dir(settings.input_table);
    settings.input_file_bytes = input_info.bytes;
    settings.input_file_modified = char(datetime(input_info.datenum, ...
        'ConvertFrom','datenum','Format','yyyy-MM-dd HH:mm:ss'));
    assert(exist('fitlme', 'file') == 2, ...
        'This analysis requires Statistics and Machine Learning Toolbox (fitlme).');

    output_dir = create_run_folder(settings);
    fprintf('\nFixed configuration: %s\nOutput: %s\n', settings.config, output_dir);
    fprintf('Input: %s\n', settings.input_table);
    fprintf('Raw dF/F | FrA L5PN + PV | first tone | 2-s freezing response\n');
    fprintf('Model: %s\n', settings.formula);

    %% 2. Read the supplied feature table without rebuilding or overwriting it
    % Keep only columns needed for FrA, tone 1 and the 2-second freezing response.
    [tb_features, subject_audit] = load_fixed_features(settings);

    % Select tone 1 and remove incomplete model rows.
    tb_analysis = tb_features(tb_features.epo == settings.tone_epoch, :);
    response_samples = settings.response_window_seconds * settings.sample_rate_hz;
    tb_analysis.frz_pct = tb_analysis.(settings.response_column) / response_samples * 100;
    valid = isfinite(tb_analysis.frz_pct);
    for ip = 1:numel(settings.predictors)
        valid = valid & isfinite(tb_analysis.(settings.predictors{ip}));
    end
    tb_analysis = tb_analysis(valid, :);
    assert(~isempty(tb_analysis), 'No valid FrA rows remain after filtering.');
    assert(all(tb_analysis.frz_pct >= 0 & tb_analysis.frz_pct <= 100), ...
        'The observed freezing percentage must be between 0 and 100.');

    %% 3. Fixed model: iterate over the five groups, not over configurations
    n_groups = numel(settings.group_labels);
    models = cell(n_groups, 1);
    group_summary = table(string(settings.group_labels(:)), zeros(n_groups,1), ...
        zeros(n_groups,1), nan(n_groups,1), repmat("not_fitted",n_groups,1), ...
        strings(n_groups,1), 'VariableNames', ...
        {'group', 'n_rows', 'n_animals', 'AIC', 'status', 'error_message'});
    coefficients = table();
    predictions = table();
    betas = nan(n_groups, 2);
    p_values = nan(n_groups, 2);
    ci_low = nan(n_groups, 2);
    ci_high = nan(n_groups, 2);

    for ig = 1:n_groups
        tb_g = tb_analysis(tb_analysis.group == ig, :);
        group_summary.n_rows(ig) = height(tb_g);
        group_summary.n_animals(ig) = numel(unique(tb_g.ani));
        if height(tb_g) < 20 || numel(unique(tb_g.ani)) < 2
            group_summary.status(ig) = "insufficient_data";
            group_summary.error_message(ig) = "Need >=20 rows and >=2 animals for LME.";
            warning('FrA:InsufficientData', '%s: insufficient rows or animals.', ...
                settings.group_labels{ig});
            continue;
        end

        try
            % Retain LME fitting; exclude animal random intercepts only in predict.
            md = fitlme(tb_g, settings.formula);
            fixed_prediction = predict(md, tb_g, 'Conditional', false);
            ct = md.Coefficients;
            if isa(ct, 'dataset'), ct = dataset2table(ct); end
            intervals = coefCI(md);
            coef_names = string(md.CoefficientNames(:));
            for ip = 1:2
                row = find(coef_names == string(settings.predictors{ip}), 1);
                assert(~isempty(row), 'Missing coefficient: %s', settings.predictors{ip});
                betas(ig,ip) = ct.Estimate(row);
                p_values(ig,ip) = ct.pValue(row);
                ci_low(ig,ip) = intervals(row,1);
                ci_high(ig,ip) = intervals(row,2);
            end
        catch ME
            % Record failures explicitly; do not substitute observations or a different model.
            group_summary.status(ig) = "fit_failed";
            group_summary.error_message(ig) = string(ME.message);
            warning('FrA:FitFailed', '%s: %s', settings.group_labels{ig}, ME.message);
            continue;
        end

        models{ig} = md;
        group_summary.AIC(ig) = md.ModelCriterion.AIC; % Descriptive only; not used for ranking.
        group_summary.status(ig) = "ok";
        ct_export = table(repmat(string(settings.group_labels{ig}), height(ct),1), ...
            coef_names, ct.Estimate, ct.SE, ct.pValue, intervals(:,1), intervals(:,2), ...
            'VariableNames', {'group','term','estimate','SE','pValue','CI95_low','CI95_high'});
        coefficients = [coefficients; ct_export]; %#ok<AGROW>
        tb_pred = tb_g;
        tb_pred.predicted_fixed_raw = fixed_prediction;
        tb_pred.predicted_fixed_display = max(0, min(100, fixed_prediction));
        predictions = [predictions; tb_pred]; %#ok<AGROW>
        fprintf('%s: %d rows, %d animals | beta_E=%+.6g, beta_I=%+.6g\n', ...
            settings.group_labels{ig}, height(tb_g), group_summary.n_animals(ig), ...
            betas(ig,1), betas(ig,2));
    end

    %% 4. Save numerical results before plotting, all in the new run folder
    writetable(subject_audit, fullfile(output_dir, 'subject_audit.csv'));
    writetable(group_summary, fullfile(output_dir, 'group_summary.csv'));
    save(fullfile(output_dir, 'analysis.mat'), 'settings', 'tb_features', ...
        'tb_analysis', 'subject_audit', 'group_summary', 'models', ...
        'coefficients', 'predictions', '-v7.3');
    write_settings(settings, output_dir);
    assert(any(group_summary.status == "ok"), ...
        'All group models failed. See group_summary.csv in %s.', output_dir);
    writetable(coefficients, fullfile(output_dir, 'coefficients.csv'));
    writetable(predictions, fullfile(output_dir, 'fixed_effect_predictions.csv'));

    %% 5. Five scatter plots: x=FrA L5PN, y=FrA PV, color=fixed-effect prediction
    % Retain the original style: jet, per-group color limits and 0--100% display clipping.
    % Preserve raw predictions in CSV/MAT; only the display column is clipped.
    for ig = 1:n_groups
        if group_summary.status(ig) ~= "ok", continue; end
        tb_g = predictions(predictions.group == ig, :);
        fig = figure('Visible', settings.figure_visibility, 'Color','w', ...
            'Position',[100 100 780 660]);
        ax = axes('Parent',fig);
        c = tb_g.predicted_fixed_display;
        scatter(ax, tb_g.dauc_FrA_L5PN, tb_g.dauc_FrA_PV, 14, c, ...
            'filled', 'MarkerFaceAlpha',0.5);
        colormap(ax, jet(256));
        limits = [min(c), max(c)];
        if limits(1) == limits(2), limits(2) = limits(1) + 1; end
        clim(ax, limits);
        cb = colorbar(ax);
        cb.Label.String = 'Fixed-effect fitted freezing (%)';
        xlabel(ax, 'FrA L5PN \DeltaAUC (\DeltaF/F \times samples)');
        ylabel(ax, 'FrA PV \DeltaAUC (\DeltaF/F \times samples)');
        title(ax, {settings.group_labels{ig}, settings.config}, ...
            'Interpreter','none', 'FontSize',11);
        text(ax, 0.02, 0.98, sprintf([ ...
            'L5PN: beta=%+.4g, p=%.3g\nPV: beta=%+.4g, p=%.3g\n' ...
            'n=%d rows, %d animals'], betas(ig,1), p_values(ig,1), ...
            betas(ig,2), p_values(ig,2), height(tb_g), group_summary.n_animals(ig)), ...
            'Units','normalized', 'VerticalAlignment','top', 'FontSize',9, ...
            'Interpreter','none', 'BackgroundColor','w', 'EdgeColor',[0.4 0.4 0.4], ...
            'Margin',5);
        grid(ax,'on'); box(ax,'on');
        save_analysis_figure(fig, output_dir, ['scatter_' settings.group_labels{ig}]);
    end

    %% 6. Compare fixed-effect betas with 95% CIs and unadjusted p-value stars
    fig = figure('Visible',settings.figure_visibility, 'Color','w', ...
        'Position',[100 100 1050 580]);
    ax = axes(fig);
    b = bar(ax, betas, 'grouped');
    b(1).FaceColor = [0.2 0.5 0.9];
    b(2).FaceColor = [0.9 0.3 0.2];
    hold(ax,'on');
    extents = [0; ci_low(:); ci_high(:); betas(:)];
    extents = extents(isfinite(extents));
    span = max(max(extents)-min(extents), eps);
    for ip = 1:2
        errorbar(ax, b(ip).XEndPoints, betas(:,ip)', ...
            (betas(:,ip)-ci_low(:,ip))', (ci_high(:,ip)-betas(:,ip))', ...
            'k.', 'LineWidth',1, 'HandleVisibility','off');
        for ig = 1:n_groups
            stars = p_stars(p_values(ig,ip));
            if isempty(stars), continue; end
            if betas(ig,ip) >= 0
                y = ci_high(ig,ip) + 0.025*span; va = 'bottom';
            else
                y = ci_low(ig,ip) - 0.025*span; va = 'top';
            end
            text(ax, b(ip).XEndPoints(ig), y, stars, ...
                'HorizontalAlignment','center', 'VerticalAlignment',va, 'FontSize',11);
        end
    end
    yline(ax,0,'k--','HandleVisibility','off');
    ylim(ax,[min(extents)-0.18*span, max(extents)+0.18*span]);
    set(ax,'XTick',1:n_groups,'XTickLabel',settings.group_short,'FontSize',10);
    ylabel(ax,'Fixed-effect \beta (per unit \DeltaAUC)');
    legend(ax,b,{'FrA L5PN','FrA PV'},'Location','best');
    title(ax,settings.config,'Interpreter','none','FontSize',12);
    subtitle(ax,'95% CI; unadjusted p: * <0.05, ** <0.01, *** <0.001');
    grid(ax,'on'); box(ax,'on'); hold(ax,'off');
    save_analysis_figure(fig,output_dir,'beta_comparison');

    result = struct('config',settings.config, 'output_dir',output_dir, ...
        'coefficients',coefficients, 'group_summary',group_summary);
    fprintf('\nCompleted %d/%d group models. Saved results to:\n%s\n', ...
        nnz(group_summary.status == "ok"), n_groups, output_dir);
end

function [tb, audit] = load_fixed_features(s)
    %% Require both FrA channels, as before; complete A1/AC channels are not required
    d = load(s.input_table,'tb_analysis');
    assert(isfield(d,'tb_analysis') && istable(d.tb_analysis), ...
        'Input MAT must contain the table tb_analysis.');
    tb = d.tb_analysis;
    required = {'group','ani','epo','time','auc_FrA_L5PN','auc_FrA_PV', ...
        'dauc_FrA_L5PN','dauc_FrA_PV','frz_fu_filt_2s'};
    assert(all(ismember(required,tb.Properties.VariableNames)), ...
        'The input table lacks required FrA / 2-s response columns.');
    keep = true(height(tb),1);
    audit_rows = {};
    for ig = 1:numel(s.group_labels)
        for ia = unique(tb.ani(tb.group==ig))'
            rows = tb.group==ig & tb.ani==ia;
            has_both = ~all(isnan(tb.auc_FrA_L5PN(rows))) ...
                && ~all(isnan(tb.auc_FrA_PV(rows)));
            keep(rows) = has_both;
            tone_rows = rows & tb.epo==s.tone_epoch;
            model_rows = tone_rows & isfinite(tb.dauc_FrA_L5PN) ...
                & isfinite(tb.dauc_FrA_PV) & isfinite(tb.frz_fu_filt_2s);
            status = 'included';
            if ~has_both, status = 'excluded_missing_FrA';
            elseif ~any(model_rows), status = 'excluded_no_valid_tone1_rows';
            end
            audit_rows(end+1,:) = {s.group_labels{ig},ia,nnz(rows), ...
                nnz(tone_rows),nnz(model_rows),status}; %#ok<AGROW>
        end
    end
    % Retain the supplied group / ani IDs without inferring recording filenames.
    tb = tb(keep & tb.epo==s.tone_epoch,required);
    audit = cell2table(audit_rows,'VariableNames', ...
        {'group','ani','n_input_rows','n_tone1_rows','n_valid_model_rows','status'});

    % Expected dAUC definition (documentation only; do not recompute input features):
    % fs = 20 Hz; L = 20: each AUC spans ~1 second, sliding by 0.05 second.
    % cur_auc = (cur_sum*2 - cur_end - cur_1)./2;
    % cur_dacu = cur_auc(L+1:end,:) - cur_auc(1:end-L,:);
    % Subtract consecutive, non-overlapping ~1-second windows, not adjacent sliding steps.
    % freezing% = frz_fu_filt_2s / 40 * 100; the separate response window spans 2 seconds.
    % In each row, the later AUC and freezing windows start together and overlap.
end

function output_dir = create_run_folder(s)
    % Create a new folder for every run and preserve earlier local output.
    config_root = fullfile(s.output_root,s.config);
    run_name = ['run_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))];
    output_dir = fullfile(config_root,run_name);
    suffix = 1;
    while exist(output_dir,'file') || isfolder(output_dir)
        output_dir = fullfile(config_root,sprintf('%s_%d',run_name,suffix));
        suffix = suffix+1;
    end
    [ok,message] = mkdir(output_dir);
    assert(ok,'Cannot create output folder: %s',message);
end

function save_analysis_figure(fig,output_dir,stem)
    % Close only the new figure passed here; preserve other open figures.
    cleanup = onCleanup(@()close(fig));
    exportgraphics(fig,fullfile(output_dir,[stem '.png']),'Resolution',200);
    savefig(fig,fullfile(output_dir,[stem '.fig']));
end

function stars = p_stars(p)
    if ~isfinite(p) || p>=0.05, stars = '';
    elseif p<0.001, stars = '***';
    elseif p<0.01, stars = '**';
    else, stars = '*';
    end
end

function write_settings(settings,output_dir)
    fid = fopen(fullfile(output_dir,'configuration.json'),'w','n','UTF-8');
    assert(fid>=0,'Cannot write configuration.json.');
    cleanup = onCleanup(@()fclose(fid));
    fprintf(fid,'%s\n',jsonencode(settings,'PrettyPrint',true));
end
