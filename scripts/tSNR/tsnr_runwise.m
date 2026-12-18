function map = tsnr_runwise(dtseries_file, output_dir)

% Calculates tSNR on fMRIprep surface output 

repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cifti_toolbox = fullfile(repo_root, 'resources', 'cifti-matlab-master');
addpath(genpath(cifti_toolbox));

[~, run_name] = fileparts(dtseries_file);
run_name = erase(run_name, '.dtseries');

output_cifti_file = [output_dir '/' run_name '_tsnr.dscalar.nii'];
output_stats_file = [output_dir '/' run_name '_tsnr.csv'];

ndummy=5;

C = ft_read_cifti_mod(dtseries_file); % read in dtseries 
X = double(C.data(:, ndummy+1:end)); 
temporal_mean = mean(X, 2);
temporal_sd = std(X, 0, 2); 

valid = all(isfinite(X), 2) & temporal_mean > 0 & temporal_sd > 0; %only calc for valid vertices
tsnr = nan(size(X,1),1);
tsnr(valid) = temporal_mean(valid) ./ temporal_sd(valid);

% Save one scalar per grayordinate, retaining the input's spatial mapping.
map = C;
map.data = single(tsnr);
map.dimord = 'pos_scalar';
map.mapname = {'tSNR'};
ft_write_cifti_mod(output_cifti_file, map);


% Calculate avg 
ids = C.brainstructure(:);
ids = ids(ids > 0);

labels = regexprep(C.brainstructurelabel, '^CIFTI_STRUCTURE_', '');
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

% Brainstem and ventral diencephalon remain in the map, not these summaries.
rows = cell(3, 8);
for g = 1:3
    selected = ismember(structures, region_structures{g});
    values = tsnr(selected & valid);
    stats = nan(1, 4);
    if ~isempty(values)
        q = prctile(values, [25 75]);
        stats = [mean(values), median(values), q];
    end
    rows(g, :) = {dtseries_file, region_names{g}, ...
        nnz(selected), numel(values), stats(1), stats(2), stats(3), stats(4)};
end
regional_summary = cell2table(rows, 'VariableNames', ...
    {'InputFile', 'Region', 'TotalGrayordinates', ...
     'ValidGrayordinates', 'MeanTSNR', 'MedianTSNR', 'Q25TSNR', 'Q75TSNR'});

% Save one scalar per grayordinate, retaining the input's spatial mapping.

writetable(regional_summary, output_stats_file);
end
