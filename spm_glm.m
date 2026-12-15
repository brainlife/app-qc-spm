% P5d / P5e from Di & Biswal (2023): denoising GLM on the normalised BOLD with 24 motion
% regressors and the first WM and CSF principal components (confounds.txt, written by qc.py
% prepare), 128 s high-pass filter, AR(1); residual images are written for Q6.
% Run by the SPM12 standalone: spm12 script spm_glm.m (from the work folder).

spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

work = pwd;
wbold = fullfile(work, 'func', 'wbold.nii');
v = spm_vol(wbold);
scans = cell(numel(v), 1);
for i = 1:numel(v)
    scans{i} = [wbold ',' num2str(i)];
end
glm = fullfile(work, 'glm_denoise');
if ~exist(glm, 'dir'), mkdir(glm); end

clear matlabbatch
matlabbatch{1}.spm.stats.fmri_spec.dir = {glm};
matlabbatch{1}.spm.stats.fmri_spec.timing.units = 'secs';
matlabbatch{1}.spm.stats.fmri_spec.timing.RT = v(1).private.timing.tspace;
matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t = 16;
matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t0 = 8;
matlabbatch{1}.spm.stats.fmri_spec.sess.scans = scans;
matlabbatch{1}.spm.stats.fmri_spec.sess.cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
matlabbatch{1}.spm.stats.fmri_spec.sess.multi = {''};
matlabbatch{1}.spm.stats.fmri_spec.sess.regress = struct('name', {}, 'val', {});
matlabbatch{1}.spm.stats.fmri_spec.sess.multi_reg = {fullfile(work, 'confounds.txt')};
matlabbatch{1}.spm.stats.fmri_spec.sess.hpf = 128;
matlabbatch{1}.spm.stats.fmri_spec.fact = struct('name', {}, 'levels', {});
matlabbatch{1}.spm.stats.fmri_spec.bases.hrf.derivs = [0 0];
matlabbatch{1}.spm.stats.fmri_spec.volt = 1;
matlabbatch{1}.spm.stats.fmri_spec.global = 'None';
matlabbatch{1}.spm.stats.fmri_spec.mthresh = 0.8;
matlabbatch{1}.spm.stats.fmri_spec.mask = {''};
matlabbatch{1}.spm.stats.fmri_spec.cvi = 'AR(1)';
matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(glm, 'SPM.mat')};
matlabbatch{2}.spm.stats.fmri_est.write_residuals = 1;
matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
spm_jobman('run', matlabbatch);
disp('spm_glm done');
