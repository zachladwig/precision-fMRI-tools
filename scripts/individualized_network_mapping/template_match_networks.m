function dlabel = template_match_networks(cfg)
% Full-FC matching with a spatial gate, optional SCAN refinement, and cleanup.

addpath(fullfile(cfg.resources_dir,'cifti-matlab-master'));
input_cifti = cfg.postfcproc_cifti;
priors_file = cfg.priors_file;
template_cifti = cfg.template_cifti;
color_file = cfg.color_file;
output_dir = fullfile(cfg.results_dir, 'networks', sprintf('sub-%s',cfg.subject));
sub = cfg.subject;
do_refine_scan = cfg.do_refine_scan;
if ~exist(output_dir,'dir'), mkdir(output_dir); end

%load priors 
P = load(priors_file,'FC','Spatial');
Pz = zscore(single(P.FC),0,1); % z-score priors 
[nvert,nnet] = size(Pz);

% load cifti and prep for FC calc
C = ft_read_cifti_mod(input_cifti);
X = single(C.data(1:nvert,:));
clear C
X = X-mean(X,2);
sx = sqrt(sum(X.^2,2));
sx(sx==0) = 1; % if no change in signal, fix
X = X./sx;  % X(rows,:)*X' gives FC

% Calc correlation between FC and Priors 
% If you have a DCONN u can do this all at once but to save memory i do it
% in chunks 

scores = nan(nvert,nnet,'single');
for i=1:256:nvert
    rows = i:min(i+255,nvert);
    fc_block = X(rows,:)*X';
    scores(rows,:) = corr(fc_block',Pz);
    fprintf('Matched %d / %d vertices\n',rows(end),nvert);
end

% If Spatial priors show 0 probability, then override. I tend to do this
% when i don't have a ton of data, but wouldn't do it in a case with a ton
% of highly reliable data where u are interested in v unusual network locations
eligible = P.Spatial>0 & isfinite(scores);
scores(~eligible) = -Inf;

[winning_fc,base_labels] = max(scores,[],2);

% This helps differentiate SCAN from other motor networks
refined_scores = [];
refined_labels = base_labels;
if do_refine_scan
    [refined_labels,refined_scores] = refine_scan(X,Pz,P.Spatial,base_labels);
end

% clean up the networks - remove pieces smaller than 30mm^2
cleaned_labels = cleanup_network_map(refined_labels,cfg);

% write out the networks now 
stem = sprintf('sub-%s_networks',sub);
C = ft_read_cifti_mod(template_cifti);
dscalar = [tempname(output_dir) '.dscalar.nii'];
C.data = single(cleaned_labels);
ft_write_cifti_mod(dscalar,C);

% make label file 
dlabel = fullfile(output_dir,[stem '.dlabel.nii']);
wb = '/projects/illinois/las/psych/cgratton/Scripts/workbench2/bin_linux64/wb_command';
status = system(['"' wb '" -cifti-label-import "' dscalar '" "' color_file '" "' dlabel '" -discard-others']);

if status ~= 0 || ~isfile(dlabel), error('Network label import failed.'); end
delete(dscalar);

save(fullfile(output_dir,[stem '_scores.mat']), ...
    'scores','base_labels','refined_scores','refined_labels','cleaned_labels','-v7.3');
fprintf('Saved %s\n',dlabel);

if cfg.do_volume_mapping
    volume_file = fullfile(output_dir, [stem '_MNI2mm.nii.gz']);
    converter = fullfile(fileparts(mfilename('fullpath')), 'dlabel_to_mni_volume.sh');
    status = system(sprintf('bash "%s" "%s" "%s" "%s" "%s" "%s"', ...
        converter, dlabel, volume_file, cfg.surface_prefix, cfg.resources_dir, color_file));
    if status ~= 0, error('Surface-to-volume conversion failed.'); end
end
end
