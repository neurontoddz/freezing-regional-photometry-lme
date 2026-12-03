%% Validate the code example with a user-supplied input table.
% Set PHOTOMETRY_INPUT_MAT before running this file. No test data is bundled.
repo_root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(repo_root,'PHOTOMETRY_correlation_FrA_fixed.m'));
run_dir = FrA_fixed_result.output_dir;
actual = load(fullfile(run_dir,'analysis.mat'));
successful = find(actual.group_summary.status == "ok");
assert(~isempty(successful),'At least one group model must fit successfully.');
assert(height(actual.coefficients)==3*numel(successful), ...
    'Each fitted model must have an intercept and two predictor coefficients.');

%% Fitted values used in scatter plots must exclude animal random intercepts.
for ig=successful'
    tb = actual.predictions(actual.predictions.group==ig,:);
    md = actual.models{ig};
    fixed_only = [ones(height(tb),1),tb.dauc_FrA_L5PN,tb.dauc_FrA_PV] ...
        * fixedEffects(md);
    assert(max(abs(fixed_only-tb.predicted_fixed_raw))<1e-9, ...
        'Scatter predictions must use fixed effects only.');
    assert(isequal(max(0,min(100,tb.predicted_fixed_raw)),tb.predicted_fixed_display), ...
        'Display clipping differs from the expected 0-100 percent range.');
    assert(all(tb.frz_pct>=0 & tb.frz_pct<=100),'Observed freezing must be a percentage.');
    assert(height(tb)==actual.group_summary.n_rows(ig),'Group row count mismatch.');
    assert(numel(unique(tb.ani))==actual.group_summary.n_animals(ig), ...
        'Group animal count mismatch.');
end

expected_figures = numel(successful)+1;
assert(numel(dir(fullfile(run_dir,'*.png')))==expected_figures, ...
    'Expected one scatter plot per fitted group and one coefficient plot.');
assert(numel(dir(fullfile(run_dir,'*.fig')))==expected_figures, ...
    'Expected an editable FIG for each plot.');
configuration_text = fileread(fullfile(run_dir,'configuration.json'));
assert(all(double(configuration_text)<128),'Configuration output must use English/ASCII text.');
fprintf('Validation passed for %d group models using the supplied input.\n',numel(successful));
