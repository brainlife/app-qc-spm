[![Abcdspec-compliant](https://img.shields.io/badge/ABCD_Spec-v1.1-green.svg)](https://github.com/brain-life/abcd-spec)

# SPM fMRI QC, Di & Biswal 2023

Runs the SPM12 preprocessing and quality-control protocol from the FMRI Open QC project on one functional
run and its T1w: the authors' SPM batches (segmentation, realignment, coregistration, normalisation and the
denoising GLM) and their six QC steps (Q1 to Q6), with the head-motion rule that rates the run **include** or
**exclude**.

The protocol comes from:

> Di X, Biswal BB (2023). A functional MRI pre-processing and quality control protocol based on statistical
> parametric mapping (SPM) and MATLAB. *Front. Neuroimaging* 1:1070151. https://doi.org/10.3389/fnimg.2022.1070151

Their code is at https://github.com/Brain-Connectivity-Lab/Preprocessing_and_QC (MATLAB, SPM12 r7771,
GPL-3.0). Part of the brainlife.io Apps built from the Frontiers Research Topic *Demonstrating Quality Control
(QC) Procedures in fMRI* (https://www.frontiersin.org/research-topics/33922).

## Steps

| Step | Authors' script | Here |
|---|---|---|
| P1 segmentation, P3a skull strip, P2 realignment, P3b coregistration, P4 normalisation (3 mm), P5a/b WM and CSF masks | `P1`…`P5b` | `spm_preproc.m`, SPM12 r7771 standalone |
| P5c first principal components of WM and CSF; 24 motion regressors | `P5c`, `P5d` | `qc.py confounds` |
| P5d/e denoising GLM with residuals (128 s high-pass, AR(1)) | `P5d`, `P5e` | `spm_glm.m` |
| Q1–Q6 figures and measures | `Q1a`…`Q6` | `qc.py report` |

The batch settings are the authors'; only the file paths change. Their figures come from SPM's display and
MATLAB plots; here they are drawn with matplotlib from the same images. Anatomical views use the
skull-stripped T1w and template views SPM's `avg152T1` average (the authors used `single_subj_T1`), so no image
shows a face.

## Inputs

| Input | Datatype |
|---|---|
| `t1w` | `neuro/anat/t1w` |
| `func` | `neuro/func/task` (rest or task) |

## Outputs

| Output | Datatype | Contents |
|---|---|---|
| `report` | `report/html` | `html/index.html` with the measures and the Q1–Q6 figures, `qc_verdict.json` |
| `regressors` | `neuro/regressors` | SPM realignment parameters, framewise displacement (translation, rotation), first WM and CSF components |

Both outputs carry the tag `qc-include` or `qc-exclude`, with the measures in `meta.qc`.

## Rating

Table 2 row E: a run whose maximum framewise displacement is above 1.5 mm (translations) or 1.5° (rotations)
is excluded. FD is the authors' `fd_calc`: the Euclidean norm of the volume-to-volume change, computed for
translations and for rotations separately.

The other rows of Table 2 are judged by a person from the report: A, imaging parameters that differ from the
rest of the sample (the measures table lists volumes, TR and voxel sizes; compare across the project); B and C,
anatomical and functional image quality and coverage (Q1); D, segmentation failure (Q2). The paper also
flags a functional image whose coregistration to the skull-stripped and to the raw T1w differ by more than
9 mm or 9° (Results 3.3); the App reports that distance and warns above it, but, as in the paper, it does not
exclude. The Q6 markers (three standard deviations, correlations above 0.3) are for inspection only.

## Running locally

```
echo '{"t1": "t1.nii.gz", "bold": "bold.nii.gz"}' > config.json
./main      # needs singularity: spmcentral/spm (SPM12 r7771, MATLAB Runtime) and brainlife/fsl:6.0.7.22
```

## Resources

2 cores, 16 GB, up to 6 hours.
