function cfg = config
    cfg.subject = 'TNTMS01'; % Shared ID without sub- (e.g. UAB05 for UAB analyses).
    cfg.project_dir = '/projects/illinois/las/psych/cgratton/UAB/';
    cfg.fmriprep_dir = [cfg.project_dir 'Nifti/derivatives/fmriprep-24.1.1/'];
    cfg.postfcproc_dir = [cfg.project_dir 'Nifti/derivatives/postFCPreproc-24.1.1-MSM/'];
    cfg.results_dir = [cfg.project_dir 'results/'];
    repo_root = fileparts(fileparts(mfilename('fullpath')));
    cfg.resources_dir = fullfile(repo_root, 'resources');
    cfg.cortex_sample = fullfile(cfg.resources_dir, 'cortex_10k_spatial_sample.mat');
    cfg.cerebellum_sample = fullfile(cfg.resources_dir, 'cerebellum_5k_spatial_sample.mat');

    % Individualized network mapping
    cfg.priors_file = fullfile(cfg.resources_dir,'lynch17_priors_share.mat');
    cfg.template_cifti = fullfile(cfg.resources_dir,'networks_template.dscalar.nii');
    cfg.color_file = fullfile(cfg.resources_dir,'lynch17_colorfile.txt');
    cfg.input_cifti = fullfile(repo_root, 'outputs', ...
        ['sub-' cfg.subject '_task-rest_acq-abcd_space-fsLR_den-91k_desc-denoisedSmoothed_concatSessions_bold.dtseries.nii']);
    cfg.output_dir = fullfile(repo_root, 'outputs', 'rerun');
    cfg.do_refine_scan = true;

    % MNI fsLR 32k prefix, before .L.white.32k_fs_LR.surf.gii etc.
    cfg.surface_prefix = fullfile(cfg.resources_dir, '32k_ConteAtlas_v2_distribute', 'Conte69');
    % For UAB, set subject and input above and uncomment these lines:
    % cfg.surface_prefix = fullfile(cfg.fmriprep_dir, 'sourcedata', 'freesurfer', ...
    %     'FREESURFER_fs_LR', ['sub-' cfg.subject], 'MNI', 'fsaverage_LR32k', ['sub-' cfg.subject]);
end
