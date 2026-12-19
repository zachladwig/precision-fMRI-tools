function cfg = config(subject)
    if nargin < 1, subject = 'UAB03'; end
    cfg.subject = char(subject);
    cfg.project_dir = '/projects/illinois/las/psych/cgratton/UAB/'; 
    cfg.derivatives_dir = '/projects/illinois/las/psych/cgratton/UAB/Nifti/derivatives/'; 
    cfg.results_dir = [cfg.project_dir 'results/'];
    repo_root = fileparts(fileparts(mfilename('fullpath')));
    cfg.resources_dir = fullfile(repo_root, 'resources');
    cfg.fmriprep_dir = [cfg.derivatives_dir 'fmriprep-24.1.1/'];    
    cfg.postfcproc_dir = [cfg.derivatives_dir 'postFCPreproc-24.1.1-MSM/'];
    cfg.postfcproc_cifti = fullfile(cfg.postfcproc_dir, ['sub-' cfg.subject],['sub-' cfg.subject '_allsess_smooth1.27_tmasked.dtseries.nii']);    

    % tSNR none for now

    % FC reliability 
    cfg.cortex_sample = fullfile(cfg.resources_dir, 'cortex_10k_spatial_sample.mat');
    cfg.cerebellum_sample = fullfile(cfg.resources_dir, 'cerebellum_5k_spatial_sample.mat');

    % Individualized network mapping
    cfg.priors_file = fullfile(cfg.resources_dir,'lynch17_priors_share.mat');
    cfg.template_cifti = fullfile(cfg.resources_dir,'networks_template.dscalar.nii');
    cfg.color_file = fullfile(cfg.resources_dir,'lynch17_colorfile.txt');
    cfg.do_refine_scan = true;
    cfg.do_volume_mapping = true; % Also save the networks in 2 mm MNI volume.
    cfg.surface_prefix = fullfile(cfg.fmriprep_dir, 'sourcedata', 'freesurfer','FREESURFER_fs_LR', ['sub-' cfg.subject], 'MNI', 'fsaverage_LR32k', ['sub-' cfg.subject]);    
    % cfg.surface_prefix = fullfile(cfg.resources_dir, '32k_ConteAtlas_v2_distribute', 'Conte69'); % Atlas fallback
end
