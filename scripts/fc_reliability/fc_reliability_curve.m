function fc_reliability_curve(cfg)

% FC reliability for cortex, cerebellum, and subcortex.
% 5-minute increments
% Time is retained-data time after censoring, not original acquisition time.

sub = char(cfg.subject);
addpath(fullfile(cfg.resources_dir,'cifti-matlab-master'));
dtseries_file = fullfile(cfg.postfcproc_dir, ['sub-' sub], ...
    ['sub-' sub '_allsess_smooth3_tmasked.dtseries.nii']);
output_dir = fullfile(cfg.results_dir, 'fc_reliability', ['sub-' sub]);

% load sampling maps 
load(cfg.cortex_sample, 'cortex_sample');
load(cfg.cerebellum_sample, 'cerebellum_sample');

% Read time series
cifti = ft_read_cifti_mod(dtseries_file);
TR = cifti.time(2)-cifti.time(1);
timeseries = double(cifti.data);

% Separate timeseries into cortex, subcortex, cerebellum
ids = cifti.brainstructure(:);
ids = ids(ids > 0); % Exclude medial-wall metadata entries.
labels = regexprep(cifti.brainstructurelabel, '^CIFTI_STRUCTURE_', '');
structures = labels(ids);
structures = structures(:);

region_names = {'cortex', 'subcortex', 'cerebellum'};
region_structures = {
    {'CORTEX_LEFT', 'CORTEX_RIGHT'}
    {'ACCUMBENS_LEFT', 'ACCUMBENS_RIGHT', ...
     'AMYGDALA_LEFT', 'AMYGDALA_RIGHT', ...
     'CAUDATE_LEFT', 'CAUDATE_RIGHT', ...
     'HIPPOCAMPUS_LEFT', 'HIPPOCAMPUS_RIGHT', ...
     'PALLIDUM_LEFT', 'PALLIDUM_RIGHT', ...
     'PUTAMEN_LEFT', 'PUTAMEN_RIGHT', ...
     'THALAMUS_LEFT', 'THALAMUS_RIGHT'}
    {'CEREBELLUM_LEFT', 'CEREBELLUM_RIGHT'}
};

region_data = cell(numel(region_names), 1);

for g = 1:numel(region_names)
    selected = ismember(structures, region_structures{g});
    region_data{g} = timeseries(selected, :);

    fprintf('%s: %d locations.\n', ...
        region_names{g}, nnz(selected));
end

% Apply spatial sampling to make computation more feasible [does not change
% results much]
region_data{1} = region_data{1}(cortex_sample, :);
region_data{3} = region_data{3}(cerebellum_sample, :);


% Now split data into 5 min chunks and calculate chunk-chunk
% reliability for as much as as we can 
n_frames = size(timeseries, 2);
total_minutes = n_frames * TR / 60;

max_minutes = 5 * floor((total_minutes / 2) / 5);
durations_minutes = 5:5:max_minutes;

fprintf('Retained data: %.2f minutes.\n', total_minutes);
fprintf('Block durations: %s minutes.\n', num2str(durations_minutes));

for g = 1:numel(region_names)

    data = region_data{g};
    upper_triangle = triu(true(size(data, 1)), 1);
    fprintf('\n%s: %d locations\n', region_names{g}, size(data, 1));

    for d = 1:numel(durations_minutes)

        frames_per_block = round(durations_minutes(d) * 60 / TR);
        n_blocks = floor(n_frames / frames_per_block);
        pairs = nchoosek(1:n_blocks, 2);
        scores = nan(size(pairs, 1), 1);

        fprintf('  %g-minute blocks: %d blocks, %d comparisons\n', durations_minutes(d), n_blocks, size(pairs, 1));        

        for p = 1:size(pairs, 1)

            frames_A = (pairs(p, 1) - 1) * frames_per_block + (1:frames_per_block);
            frames_B = (pairs(p, 2) - 1) * frames_per_block + (1:frames_per_block);
        
            block_A = data(:, frames_A);
            block_B = data(:, frames_B);
            valid = valid_fc_locations(block_A) & valid_fc_locations(block_B);
            
            % Invalid rows become NaN; their connections are ignored below.
            block_A(~valid, :) = NaN;
            block_B(~valid, :) = NaN;
            fprintf('Valid in both blocks: %d/%d locations\n', nnz(valid), numel(valid));

            dconn_A = corr(block_A');
            dconn_B = corr(block_B');
        
            scores(p) = corr(dconn_A(upper_triangle), dconn_B(upper_triangle), 'Rows', 'complete');
        
            clear dconn_A dconn_B block_A block_B;

            fprintf('Comparison %d/%d: blocks %d vs %d | r = %.3f\n', p, size(pairs, 1), pairs(p, 1), pairs(p, 2), scores(p));
        end
    
        actual_minutes(d, 1) = frames_per_block * TR / 60;
        block_counts(d, 1) = n_blocks;
        pair_counts(d, 1) = numel(scores);
        
        median_r(d, 1) = median(scores, 'omitnan');
        quartiles = prctile(scores(isfinite(scores)), [25 75]);
        q25_r(d, 1) = quartiles(1);
        q75_r(d, 1) = quartiles(2);

    end
    results = table(durations_minutes(:), actual_minutes, ...
        block_counts, pair_counts, median_r, q25_r, q75_r, ...
        'VariableNames', {'NominalMinutesPerBlock', 'ActualMinutesPerBlock', ...
        'NumberOfBlocks', 'NumberOfComparisons', 'MedianR', 'Q25R', 'Q75R'});
    
    if ~isfolder(output_dir), mkdir(output_dir); end
    
    writetable(results, fullfile(output_dir,[region_names{g} '_fc_reliability.csv']));
    disp(results);
end
