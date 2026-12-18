function cfg = config
    cfg.project_dir = '/projects/illinois/las/psych/cgratton/UAB/';
    cfg.fmriprep_dir = [cfg.project_dir 'Nifti/derivatives/fmriprep-24.1.1/'];
    cfg.postfcproc_dir = [cfg.project_dir 'Nifti/derivatives/postFCPreproc-24.1.1-MSM/'];
    cfg.results_dir = [cfg.project_dir 'results/'];
    repo_root = fileparts(fileparts(mfilename('fullpath')));
    cfg.resources_dir = fullfile(repo_root, 'resources');
    cfg.cortex_sample = fullfile(cfg.resources_dir, 'cortex_10k_spatial_sample.mat');
    cfg.cerebellum_sample = fullfile(cfg.resources_dir, 'cerebellum_5k_spatial_sample.mat');
    cfg.reliability_smoothing_mm = 3; % FWHM; lab filenames record sigma.
end
