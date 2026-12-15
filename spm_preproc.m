% Preprocessing from Di & Biswal (2023), Preprocessing_and_QC/Codes (SPM12 r7771), for one
% participant. Run by the SPM12 standalone: spm12 script spm_preproc.m (from the work folder).
% Batch settings are the authors' (P1, P2, P3a, P3b, P4, P5a, P5b); only paths are changed.
%   anat/t1.nii   T1w            func/bold.nii   BOLD (4D)
% Writes the coregistration check (Q4, Results 3.3) to coreg_check.txt.

spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

work = pwd;
t1   = fullfile(work, 'anat', 't1.nii');
bold = fullfile(work, 'func', 'bold.nii');
tpm  = fullfile(spm('Dir'), 'tpm', 'TPM.nii');
copyfile(fullfile(spm('Dir'), 'canonical', 'avg152T1.nii'), fullfile(work, 'avg152T1.nii'));   % QC background (an average: shows no individual face)

nvol = numel(spm_vol(bold));
vols = cell(nvol, 1);
for i = 1:nvol
    vols{i} = [bold ',' num2str(i)];
end

%% P1 segmentation (bias-corrected image, native and MNI tissue maps, deformation field)
clear matlabbatch
matlabbatch{1}.spm.spatial.preproc.channel.vols = {[t1 ',1']};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel.write = [0 1];
ngaus = [1 1 2 3 4 2];
for k = 1:6
    matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm = {[tpm ',' num2str(k)]};
    matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus = ngaus(k);
    if k <= 3
        matlabbatch{1}.spm.spatial.preproc.tissue(k).native = [1 0];
        matlabbatch{1}.spm.spatial.preproc.tissue(k).warped = [1 1];
    else
        matlabbatch{1}.spm.spatial.preproc.tissue(k).native = [0 0];
        matlabbatch{1}.spm.spatial.preproc.tissue(k).warped = [0 0];
    end
end
matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
matlabbatch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write = [0 1];
matlabbatch{1}.spm.spatial.preproc.warp.vox = NaN;
matlabbatch{1}.spm.spatial.preproc.warp.bb = [NaN NaN NaN; NaN NaN NaN];
spm_jobman('run', matlabbatch);

%% P3a skull strip: bias-corrected T1w masked by GM+WM+CSF > 0.5
anat = fullfile(work, 'anat');
clear matlabbatch
matlabbatch{1}.spm.util.imcalc.input = {fullfile(anat, 'mt1.nii,1'); fullfile(anat, 'c1t1.nii,1'); ...
                                        fullfile(anat, 'c2t1.nii,1'); fullfile(anat, 'c3t1.nii,1')};
matlabbatch{1}.spm.util.imcalc.output = 'ss_mt1';
matlabbatch{1}.spm.util.imcalc.outdir = {anat};
matlabbatch{1}.spm.util.imcalc.expression = 'i1.*((i2+i3+i4)>0.5)';
matlabbatch{1}.spm.util.imcalc.var = struct('name', {}, 'value', {});
matlabbatch{1}.spm.util.imcalc.options.dmtx = 0;
matlabbatch{1}.spm.util.imcalc.options.mask = 0;
matlabbatch{1}.spm.util.imcalc.options.interp = 1;
matlabbatch{1}.spm.util.imcalc.options.dtype = 4;
spm_jobman('run', matlabbatch);

%% P2 realign: estimate, write the mean image only (rp_bold.txt, meanbold.nii)
clear matlabbatch
matlabbatch{1}.spm.spatial.realign.estwrite.data = {vols};
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.quality = 0.9;
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.sep = 4;
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.fwhm = 5;
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.rtm = 1;
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.interp = 2;
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.weight = '';
matlabbatch{1}.spm.spatial.realign.estwrite.roptions.which = [0 1];
matlabbatch{1}.spm.spatial.realign.estwrite.roptions.interp = 4;
matlabbatch{1}.spm.spatial.realign.estwrite.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.realign.estwrite.roptions.mask = 1;
matlabbatch{1}.spm.spatial.realign.estwrite.roptions.prefix = 'r';
spm_jobman('run', matlabbatch);

func = fullfile(work, 'func');
meanbold = fullfile(func, 'meanbold.nii');

%% Q4 / Results 3.3: distance between the functional image coregistered to the skull-stripped
% reference and to the raw reference (translation in mm and rotation in degrees, separately)
eo = struct('cost_fun', 'nmi', 'sep', [4 2], 'tol', [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001], 'fwhm', [7 7]);
copyfile(meanbold, fullfile(func, 'check_ss.nii'));
copyfile(meanbold, fullfile(func, 'check_raw.nii'));
refs = {fullfile(anat, 'ss_mt1.nii'), t1};
srcs = {fullfile(func, 'check_ss.nii'), fullfile(func, 'check_raw.nii')};
for k = 1:2
    clear matlabbatch
    matlabbatch{1}.spm.spatial.coreg.estimate.ref = {[refs{k} ',1']};
    matlabbatch{1}.spm.spatial.coreg.estimate.source = {[srcs{k} ',1']};
    matlabbatch{1}.spm.spatial.coreg.estimate.other = {''};
    matlabbatch{1}.spm.spatial.coreg.estimate.eoptions = eo;
    spm_jobman('run', matlabbatch);
end
p = spm_imatrix(spm_get_space(srcs{1}) / spm_get_space(srcs{2}));
fid = fopen(fullfile(work, 'coreg_check.txt'), 'w');
fprintf(fid, 'translation_mm %.4f\nrotation_deg %.4f\n', norm(p(1:3)), norm(p(4:6) * 180 / pi));
fclose(fid);
delete(srcs{1}); delete(srcs{2});

%% P3b coregister (estimate): mean functional to the skull-stripped T1w; the BOLD follows
clear matlabbatch
matlabbatch{1}.spm.spatial.coreg.estimate.ref = {fullfile(anat, 'ss_mt1.nii,1')};
matlabbatch{1}.spm.spatial.coreg.estimate.source = {[meanbold ',1']};
matlabbatch{1}.spm.spatial.coreg.estimate.other = vols;
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions = eo;
spm_jobman('run', matlabbatch);

%% P4 normalise (write) the BOLD with the T1w deformation, 3 mm voxels
clear matlabbatch
matlabbatch{1}.spm.spatial.normalise.write.subj.def = {fullfile(anat, 'y_t1.nii')};
matlabbatch{1}.spm.spatial.normalise.write.subj.resample = [vols; {[meanbold ',1']}];
matlabbatch{1}.spm.spatial.normalise.write.woptions.bb = [-78 -112 -70; 78 76 85];
matlabbatch{1}.spm.spatial.normalise.write.woptions.vox = [3 3 3];
matlabbatch{1}.spm.spatial.normalise.write.woptions.interp = 4;
matlabbatch{1}.spm.spatial.normalise.write.woptions.prefix = 'w';
spm_jobman('run', matlabbatch);

%% P5a / P5b: WM and CSF masks (probability > 0.99) in the normalised BOLD grid
masks = fullfile(work, 'masks');
if ~exist(masks, 'dir'), mkdir(masks); end
names = {'mask_WM_99', 'mask_CSF_99'};
tissues = {'wc2t1.nii', 'wc3t1.nii'};
for k = 1:2
    clear matlabbatch
    matlabbatch{1}.spm.util.imcalc.input = {fullfile(func, 'wbold.nii,1'); fullfile(anat, tissues{k})};
    matlabbatch{1}.spm.util.imcalc.output = names{k};
    matlabbatch{1}.spm.util.imcalc.outdir = {masks};
    matlabbatch{1}.spm.util.imcalc.expression = 'i2 > 0.99';
    matlabbatch{1}.spm.util.imcalc.var = struct('name', {}, 'value', {});
    matlabbatch{1}.spm.util.imcalc.options.dmtx = 0;
    matlabbatch{1}.spm.util.imcalc.options.mask = 0;
    matlabbatch{1}.spm.util.imcalc.options.interp = 0;
    matlabbatch{1}.spm.util.imcalc.options.dtype = 4;
    spm_jobman('run', matlabbatch);
end
disp('spm_preproc done');
