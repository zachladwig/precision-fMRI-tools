function summaries = fc_profile_reliability_curve(sub, cfg)
% Per-location FC-profile reliability plus whole-DCONN reliability.
% Same input, samples, durations and nonoverlapping block pairs as
% fc_reliability_curve. Profiles contain ONLY the selected locations within
% the same region. Self-connections are excluded. No Fisher transformation.
% FC is processed in batches of 256 seeds; full DCONNs are never stored.
% Maps contain the mean per-location Pearson r across block pairs.
% Unsampled, invalid, brainstem and ventral-diencephalon locations are NaN.

smooth_tag = num2str(round(cfg.reliability_smoothing_mm / sqrt(8*log(2)), 2));
input_file = fullfile(cfg.postfcproc_dir, ['sub-' sub], ...
    ['sub-' sub '_allsess_smooth' smooth_tag '_tmasked.dtseries.nii']);
output_dir = fullfile(cfg.results_dir, 'fc_profile_reliability', ['sub-' sub]);
assert(~isfolder(output_dir), 'Output exists; choose a new results directory.');
load(cfg.cortex_sample, 'cortex_sample');
load(cfg.cerebellum_sample, 'cerebellum_sample');
C = ft_read_cifti_mod(input_file);
TR = C.time(2) - C.time(1);
assert(isfinite(TR) && TR > 0);
n_frames = size(C.data, 2);
durations = 5:5:5*floor(n_frames*TR/60/2/5);
assert(~isempty(durations), 'Need at least two five-minute blocks.');

ids = C.brainstructure(:);
ids = ids(ids > 0);
assert(numel(ids) == size(C.data, 1), 'Structure/data mismatch.');
labels = regexprep(C.brainstructurelabel, '^CIFTI_STRUCTURE_', '');
structures = labels(ids);
structures = structures(:);
region_names = {'cortex', 'subcortex', 'cerebellum'};
region_structures = { ...
    {'CORTEX_LEFT', 'CORTEX_RIGHT'}, ...
    {'ACCUMBENS_LEFT', 'ACCUMBENS_RIGHT', 'AMYGDALA_LEFT', 'AMYGDALA_RIGHT', ...
     'CAUDATE_LEFT', 'CAUDATE_RIGHT', 'HIPPOCAMPUS_LEFT', 'HIPPOCAMPUS_RIGHT', ...
     'PALLIDUM_LEFT', 'PALLIDUM_RIGHT', 'PUTAMEN_LEFT', 'PUTAMEN_RIGHT', ...
     'THALAMUS_LEFT', 'THALAMUS_RIGHT'}, ...
    {'CEREBELLUM_LEFT', 'CEREBELLUM_RIGHT'}};
region_rows = cell(3,1);
for g = 1:3
    region_rows{g} = find(ismember(structures, region_structures{g}));
end
assert(islogical(cortex_sample) && numel(cortex_sample) == numel(region_rows{1}));
assert(islogical(cerebellum_sample) && numel(cerebellum_sample) == numel(region_rows{3}));
region_rows{1} = region_rows{1}(cortex_sample);
region_rows{3} = region_rows{3}(cerebellum_sample);
mkdir(output_dir);
map_values = nan(size(C.data,1), numel(durations));
summaries = struct();
fprintf('PROFILE_START %s: %d retained frames, TR %.6f, %.2f minutes\n', ...
    sub, n_frames, TR, n_frames*TR/60);

for g = 1:3
    rows = region_rows{g};
    data = double(C.data(rows,:));
    summary_rows = cell(numel(durations), 14);
    details = cell(numel(durations), 1);
    fprintf('\n%s: %d sampled locations\n', region_names{g}, numel(rows));
    for d = 1:numel(durations)
        timer = tic;
        n = round(durations(d)*60/TR);
        n_blocks = floor(n_frames/n);
        pairs = nchoosek(1:n_blocks,2);
        profile_scores = nan(numel(rows), size(pairs,1));
        whole_scores = nan(size(pairs,1),1);
        for p = 1:size(pairs,1)
            frames_A = (pairs(p,1)-1)*n+(1:n);
            frames_B = (pairs(p,2)-1)*n+(1:n);
            [profile_scores(:,p), whole_scores(p)] = compare_profiles( ...
                data(:,frames_A), data(:,frames_B));
            fprintf('%s %s %gm pair %d/%d: mean profile %.6f | whole DCONN %.6f\n', ...
                sub, region_names{g}, durations(d), p, size(pairs,1), ...
                mean(profile_scores(:,p),'omitnan'), whole_scores(p));
        end
        location_mean = mean(profile_scores,2,'omitnan');
        map_values(rows,d) = location_mean;
        pair_mean = mean(profile_scores,1,'omitnan');
        q = prctile(pair_mean(isfinite(pair_mean)), [25 75]);
        whole_q = prctile(whole_scores(isfinite(whole_scores)), [25 75]);
        summary_rows(d,:) = {durations(d), n*TR/60, n_blocks, size(pairs,1), ...
            nnz(isfinite(location_mean)), mean(location_mean,'omitnan'), ...
            median(location_mean,'omitnan'), q(1), q(2), ...
            median(whole_scores,'omitnan'), mean(whole_scores,'omitnan'), ...
            whole_q(1), whole_q(2), toc(timer)};
        details{d} = struct('block_pairs',pairs,'profile_scores',profile_scores, ...
            'whole_dconn_scores',whole_scores,'valid_pair_counts',sum(isfinite(profile_scores),2));
        fprintf('Finished %s %gm: spatial mean %.6f, whole median %.6f\n', ...
            region_names{g}, durations(d), summary_rows{d,6}, summary_rows{d,10});
    end
    T = cell2table(summary_rows, 'VariableNames', ...
        {'NominalMinutesPerBlock','ActualMinutesPerBlock','NumberOfBlocks', ...
         'NumberOfComparisons','ValidLocations','MeanProfileR','MedianProfileR', ...
         'PairMeanQ25R','PairMeanQ75R','WholeDCONNMedianR','WholeDCONNMeanR', ...
         'WholeDCONNQ25R','WholeDCONNQ75R','Seconds'});
    % Historical CSVs used the old validity rule, so do not validate against
    % them. Direct corr() checks below still validate the profile calculation.
    writetable(T,fullfile(output_dir,[region_names{g} '_profile_reliability.csv']));
    save(fullfile(output_dir,[region_names{g} '_profile_details.mat']), ...
        'details','rows','durations','TR','input_file');
    summaries.(region_names{g}) = T;
end

%% Save one spatial map at every duration and a convenient maximum-duration map
template = C;
template.data = [];
if isfield(template,'time'), template = rmfield(template,'time'); end
template.dimord = 'pos_scalar';
for d = 1:numel(durations)
    map = template;
    map.data = single(map_values(:,d));
    map.mapname = {sprintf('Mean seed FC-profile reliability: %g min per block',durations(d))};
    filename = fullfile(output_dir,sprintf('sub-%s_%gmin_profile_reliability.dscalar.nii',sub,durations(d)));
    ft_write_cifti_mod(filename,map,'writesurface',false);
    check = ft_read_cifti_mod(filename);
    assert(isequaln(check.data,map.data), 'Map read-back failed.');
end
map.data = single(map_values(:,end));
map.mapname = {sprintf('Mean seed FC-profile reliability: maximum %g min per block',durations(end))};
ft_write_cifti_mod(fullfile(output_dir,['sub-' sub '_maxDuration_profile_reliability.dscalar.nii']), ...
    map,'writesurface',false);
save(fullfile(output_dir,'input_manifest.mat'),'input_file','TR','n_frames', ...
    'durations','region_rows','cfg');
fprintf('PROFILE_RELIABILITY_VERIFIED %s\n',sub);
end

function [location_scores, whole_score] = compare_profiles(A,B)
% One correlation per seed, plus a single correlation of all unique edges.
% A/B: selected locations x frames. Only targets valid in both halves enter.
valid = valid_fc_locations(A) & valid_fc_locations(B);
fprintf('Valid in both blocks: %d/%d locations\n', nnz(valid), numel(valid));
A = A-mean(A,2);
B = B-mean(B,2);
norm_A = sqrt(sum(A.^2,2));
norm_B = sqrt(sum(B.^2,2));
location_scores = nan(size(A,1),1);
valid_rows = find(valid);
A = A(valid,:)./norm_A(valid);
B = B(valid,:)./norm_B(valid);
N = size(A,1);
assert(N>=3,'Fewer than three valid locations in a block pair.');
% [edge count, sum(A), sum(B), sum(A^2), sum(B^2), sum(A*B)]
moments = zeros(1,6);
for first = 1:256:N
    seeds = first:min(first+255,N);
    fc_A = A(seeds,:)*A';
    fc_B = B(seeds,:)*B';
    % Unique edges above the diagonal, counted once for the whole DCONN.
    unique_edges = (1:N) > seeds';
    a = fc_A(unique_edges);
    b = fc_B(unique_edges);
    moments = moments + [numel(a),sum(a),sum(b),sum(a.^2),sum(b.^2),sum(a.*b)];
    % Each seed profile includes all other valid sampled locations.
    self = sub2ind(size(fc_A),(1:numel(seeds))',seeds');
    fc_A(self) = NaN;
    fc_B(self) = NaN;
    fc_A = fc_A-mean(fc_A,2,'omitnan');
    fc_B = fc_B-mean(fc_B,2,'omitnan');
    variance_A = sum(fc_A.^2,2,'omitnan');
    variance_B = sum(fc_B.^2,2,'omitnan');
    score = sum(fc_A.*fc_B,2,'omitnan')./sqrt(variance_A.*variance_B);
    score(variance_A<=0 | variance_B<=0) = NaN;
    location_scores(valid_rows(seeds)) = score;
    % Independently verify several seeds using MATLAB's explicit corr().
    if first == 1
        for k = 1:min(3,numel(seeds))
            seed = seeds(k);
            targets = [1:seed-1 seed+1:N];
            direct_A = corr(A(seed,:)',A(targets,:)');
            direct_B = corr(B(seed,:)',B(targets,:)');
            direct = corr(direct_A',direct_B');
            actual = location_scores(valid_rows(seed));
            assert((isnan(direct) && isnan(actual)) || abs(direct-actual)<1e-9, ...
                'Direct seed-profile validation failed.');
        end
    end
end
n = moments(1);
covariance = moments(6)-moments(2)*moments(3)/n;
variance_A = moments(4)-moments(2)^2/n;
variance_B = moments(5)-moments(3)^2/n;
whole_score = covariance/sqrt(variance_A*variance_B);
end
