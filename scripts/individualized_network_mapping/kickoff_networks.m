function kickoff_networks(cfg)
% From the repo root: addpath(genpath('scripts')); kickoff_networks(config());
scripts_dir = fileparts(mfilename('fullpath'));
resources = cfg.resources_dir;

prefix = char(cfg.surface_prefix);
for hemi = {'L','R'}
    for kind = {'midthickness','white','pial'}
        surface = sprintf('%s.%s.%s.32k_fs_LR.surf.gii',prefix,hemi{1},kind{1});
        assert(isfile(surface),'Missing surface: %s',surface);
    end
end

template_match_networks(cfg);

stem = fullfile(cfg.output_dir,sprintf('sub-%s_networks',cfg.subject));
status = system(sprintf('bash "%s" "%s.dlabel.nii" "%s_MNI2mm.nii.gz" "%s" "%s" "%s"', ...
    fullfile(scripts_dir,'dlabel_to_mni_volume.sh'), stem, stem, prefix, resources, cfg.color_file));
if status ~= 0, error('Surface-to-volume conversion failed.'); end
end
