function labels = cleanup_network_map(labels, cfg)
% Remove network pieces < 30mm^2, then fill gaps within 20mm.
output_dir = fullfile(cfg.results_dir, 'networks', sprintf('sub-%s',cfg.subject));
template_cifti = cfg.template_cifti;
prefix = char(cfg.surface_prefix);
addpath(fullfile(cfg.resources_dir,'cifti-matlab-master'));
left = [prefix '.L.midthickness.32k_fs_LR.surf.gii'];
right = [prefix '.R.midthickness.32k_fs_LR.surf.gii'];
wb = '/projects/illinois/las/psych/cgratton/Scripts/workbench2/bin_linux64/wb_command';

if ~exist(output_dir,'dir'), mkdir(output_dir); end
tmp = tempname(output_dir);
mkdir(tmp);

% use the network map
C = ft_read_cifti_mod(template_cifti);
C.data = single(labels);
filtered = C;
filtered.data = zeros(size(C.data),'single');
networks = unique(C.data(C.data > 0 & isfinite(C.data)));

% for each net, find clusters 
for network = networks(:)'
    binary = C;
    binary.data = single(C.data == network);
    binary_file = fullfile(tmp,sprintf('network-%d_binary.dscalar.nii',network));
    clusters_file = fullfile(tmp,sprintf('network-%d_clusters.dscalar.nii',network));
    ft_write_cifti_mod(binary_file,binary);

    % find clusters > 30mm^2 everything else will be 0s 
    cmd = ['"' wb '" -cifti-find-clusters "' binary_file ...
        '" 0 30 0 30 COLUMN "' clusters_file ...
        '" -left-surface "' left '" -right-surface "' right '" -merged-volume'];
    system(cmd);

    clusters = ft_read_cifti_mod(clusters_file);
    filtered.data(clusters.data ~= 0) = network;
end

% write out the filtered networks including only 30mm^2 or bigger 
filtered_file = fullfile(tmp,'filtered.dscalar.nii');
ft_write_cifti_mod(filtered_file,filtered);

% fill in 0s w nearby labels
cleaned_file = fullfile(tmp,'cleaned.dscalar.nii');
cmd = ['"' wb '" -cifti-dilate "' filtered_file ...
    '" COLUMN 20 20 -left-surface "' left '" -right-surface "' right ...
    '" "' cleaned_file '" -nearest'];
system(cmd);

cleaned = ft_read_cifti_mod(cleaned_file);
labels = cleaned.data(:);

rmdir(tmp,'s'); % remove temporary files
end
