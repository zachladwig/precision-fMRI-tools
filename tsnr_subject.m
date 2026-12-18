function tsnr_subject(subject, cfg)

% Subject-level tSNR
% Run tsnr_runwise for each run, then average the maps (not the BOLD).
% Edit the three settings below. Plotting is handled separately.
fmriprep_dir = cfg.fmriprep_dir;
if ~isfolder(cfg.results_dir), mkdir(cfg.results_dir); end
output_dir = fullfile(cfg.results_dir, 'tsnr', ['sub-' subject]);
if ~isfolder(output_dir), mkdir(output_dir); end
% Find the subject's resting-state runs across sessions. Calculate each run's tSNR and read its saved map

runs = dir(fullfile(fmriprep_dir, ['sub-' subject], 'ses-*', 'func', ...
    '*_task-rest_run-*_space-fsLR_den-91k_bold.dtseries.nii'));

for r = 1:numel(runs)
    input_file = fullfile(runs(r).folder, runs(r).name);
    fprintf('%s: run %d of %d\n', subject, r, numel(runs));
    run_map = tsnr_runwise(input_file, output_dir);

    if r == 1
        template = run_map;
        run_maps = nan(numel(run_map.data), numel(runs));
    end

    run_maps(:, r) = run_map.data(:);
end

% Average maps with equal weight per run
% Only locations with valid tSNR in EVERY run enter the subject map.
valid_all_runs = all(isfinite(run_maps), 2);
mean_tsnr = nan(size(run_maps, 1), 1);
mean_tsnr(valid_all_runs) = mean(run_maps(valid_all_runs, :), 2);
map = template;
map.data = single(mean_tsnr);
map.mapname = {'Mean run-wise tSNR'};
ft_write_cifti_mod(fullfile(output_dir, ['sub-' subject '_mean_tsnr.dscalar.nii']), ...
    map);

% Regional summaries of the averaged map
ids = template.brainstructure(:);
ids = ids(ids > 0);

labels = regexprep(template.brainstructurelabel, '^CIFTI_STRUCTURE_', '');
structures = labels(ids);
structures = structures(:);
region_names = {'cortex'; 'cerebellum'; 'subcortex'};
region_structures = { ...
    {'CORTEX_LEFT', 'CORTEX_RIGHT'}, ...
    {'CEREBELLUM_LEFT', 'CEREBELLUM_RIGHT'}, ...
    {'ACCUMBENS_LEFT', 'ACCUMBENS_RIGHT', 'AMYGDALA_LEFT', 'AMYGDALA_RIGHT', ...
     'CAUDATE_LEFT', 'CAUDATE_RIGHT', 'HIPPOCAMPUS_LEFT', 'HIPPOCAMPUS_RIGHT', ...
     'PALLIDUM_LEFT', 'PALLIDUM_RIGHT', 'PUTAMEN_LEFT', 'PUTAMEN_RIGHT', ...
     'THALAMUS_LEFT', 'THALAMUS_RIGHT'}};
% Brainstem and ventral diencephalon are excluded from these summaries.
rows = cell(3, 7);
for g = 1:3
    selected = ismember(structures, region_structures{g});
    values = mean_tsnr(selected & valid_all_runs);
    stats = nan(1, 4);
    if ~isempty(values)
        q = prctile(values, [25 75]);
        stats = [mean(values), median(values), q];
    end
    rows(g, :) = {subject, region_names{g}, numel(runs), ...
       stats(1), stats(2), stats(3), stats(4)};
end
subject_summary = cell2table(rows, 'VariableNames', ...
    {'Subject', 'Region', 'NumberOfRuns', ...
     'MeanTSNR', 'MedianTSNR', 'Q25TSNR', 'Q75TSNR'});
writetable(subject_summary, fullfile(output_dir, ['sub-' subject '_mean_tsnr_stats.csv']));
end
