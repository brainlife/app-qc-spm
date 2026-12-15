#!/usr/bin/env python3
"""Quality control from Di & Biswal (2023) for one participant, around the SPM12 steps.

Di X, Biswal BB (2023). A functional MRI pre-processing and quality control protocol based on
statistical parametric mapping (SPM) and MATLAB. Front. Neuroimaging 1:1070151.
Code: https://github.com/Brain-Connectivity-Lab/Preprocessing_and_QC (MATLAB, SPM12 r7771).

  python qc.py prepare     inputs -> work/anat/t1.nii, work/func/bold.nii (SPM reads .nii)
  python qc.py confounds   P5c: first WM and CSF principal components; P5d: 24 motion
                           regressors (z-scored rp, squares, previous volume, its squares)
  python qc.py report      Q1-Q6 figures, Table 2 row E rating, report/ and regressors/

The authors' Q figures come from SPM's display (spm_check_registration) and MATLAB plots;
here they are drawn with matplotlib from the same images. Anatomical views use the
skull-stripped T1w, and template views SPM's avg152T1, so no image shows a face.
"""
import gzip
import json
import os
import shutil
import sys

import nibabel as nib
import numpy as np

WORK = os.path.abspath("work")
FD_LIMIT = 1.5          # Table 2 row E: maximum FD > 1.5 mm or 1.5 degrees excludes
COREG_LIMIT = 9.0       # Results 3.3: 9 mm or 9 degrees flags a reference problem (not an exclusion)


def fail(message):
    print("ERROR: " + message, file=sys.stderr)
    sys.exit(1)


def path(*parts):
    return os.path.join(WORK, *parts)


# ---------------------------------------------------------------- prepare

def unzip_to(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    opener = gzip.open if src.endswith(".gz") else open
    with opener(src, "rb") as f, open(dst, "wb") as g:
        shutil.copyfileobj(f, g)


def prepare():
    config = json.load(open("config.json"))
    for key in ("t1", "bold"):
        if not config.get(key) or not os.path.exists(config[key]):
            fail("config '%s' is missing or not a file" % key)
    unzip_to(config["t1"], path("anat", "t1.nii"))
    unzip_to(config["bold"], path("func", "bold.nii"))
    shutil.copy(path("func", "bold.nii"), path("func", "bold_orig.nii"))   # Q1c shows the header as acquired
    img = nib.load(path("func", "bold.nii"))
    if img.ndim != 4 or img.shape[3] < 10:
        fail("the BOLD image must be 4D with at least 10 volumes (shape %s)" % (img.shape,))


# ---------------------------------------------------------------- confounds

def rigid_params():
    return np.loadtxt(path("func", "rp_bold.txt"))


def zscore(x):
    return (x - x.mean(0)) / x.std(0, ddof=1)    # MATLAB zscore


def first_components(data, n=5):
    """MATLAB pca(X) scores for X = volumes x voxels (centred, by SVD)."""
    x = data - data.mean(0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return (u * s)[:, :n]


def tissue_components(mask_name):
    mask = nib.load(path("masks", mask_name + ".nii")).get_fdata() > 0.5
    bold = nib.load(path("func", "wbold.nii")).get_fdata(dtype=np.float32)
    ts = bold[mask].T                         # volumes x voxels
    ts = ts[:, np.isfinite(ts).all(0)]
    if ts.shape[1] < 2:
        return np.zeros((bold.shape[3], 5))   # an empty mask (the authors met one, subject 90)
    return first_components(ts)


def confounds():
    rp = zscore(rigid_params())
    prev = np.vstack([np.zeros((1, 6)), rp[:-1]])
    motion = np.hstack([rp, rp ** 2, prev, prev ** 2])
    wm, csf = tissue_components("mask_WM_99"), tissue_components("mask_CSF_99")
    np.savetxt(path("confounds.txt"), np.hstack([motion, wm[:, :1], csf[:, :1]]), fmt="%.8g")
    np.savetxt(path("pca_wm_csf.txt"), np.hstack([wm, csf]), fmt="%.8g")


# ---------------------------------------------------------------- report

def fd_calc(y):
    """The authors' fd_calc: Euclidean norm of the volume-to-volume change."""
    return np.sqrt((np.diff(y, axis=0) ** 2).sum(1))


def world_grid(step=2.0):
    xs = np.arange(-90, 91, step); ys = np.arange(-126, 91, step); zs = np.arange(-72, 109, step)
    return xs, ys, zs


def sample(img_path, coords, volume=0):
    """Values of an image at world coordinates (N x 3), trilinear."""
    from scipy.ndimage import map_coordinates
    img = nib.load(img_path)
    data = np.asanyarray(img.dataobj)
    if data.ndim == 4:
        data = data[..., volume]
    data = np.nan_to_num(np.asarray(data, dtype=np.float32))
    vox = nib.affines.apply_affine(np.linalg.inv(img.affine), coords)
    return map_coordinates(data, vox.T, order=1, cval=0.0)


def ortho_planes(img_path, centre, volume=0, step=2.0):
    xs, ys, zs = world_grid(step)
    cx, cy, cz = centre
    planes = {}
    for name, (a, b, fixed) in {"sagittal": (ys, zs, ("x", cx)), "coronal": (xs, zs, ("y", cy)),
                                 "axial": (xs, ys, ("z", cz))}.items():
        A, B = np.meshgrid(a, b, indexing="ij")
        f = np.full(A.shape, fixed[1])
        if name == "sagittal":
            coords = np.stack([f, A, B], -1)
        elif name == "coronal":
            coords = np.stack([A, f, B], -1)
        else:
            coords = np.stack([A, B, f], -1)
        planes[name] = sample(img_path, coords.reshape(-1, 3), volume).reshape(A.shape).T
    return planes


def check_figure(out, title, base, base_label, contour=None, contour_label=None, blobs=None,
                 base_volume=0, contour_volume=0, centre=(0, -18, 18)):
    """spm_check_registration + 'contour' display: base image with the edges of another on top."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    bp = ortho_planes(base, centre, base_volume)
    cp = ortho_planes(contour, centre, contour_volume) if contour else None
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.4), facecolor="black")
    for ax, name in zip(axes, ("sagittal", "coronal", "axial")):
        img = bp[name]
        lo, hi = np.percentile(img[img > 0], [1, 99]) if (img > 0).any() else (0, 1)
        ax.imshow(img, cmap="gray", origin="lower", vmin=lo, vmax=hi)
        if cp is not None and (cp[name] > 0).any():
            from scipy.ndimage import gaussian_filter
            c = gaussian_filter(cp[name], 1.0)   # edges, like spm_orthviews('contour'), without voxel noise
            levels = np.percentile(c[c > 0], [40, 75])
            ax.contour(c, levels=np.unique(levels), colors="red", linewidths=0.6, origin="lower")
        for colour, blob_path in (blobs or []):
            b = ortho_planes(blob_path, centre)[name]
            rgba = np.zeros(b.shape + (4,))
            rgba[..., {"red": 0, "green": 1, "blue": 2}[colour]] = 1
            rgba[..., 3] = np.clip(b, 0, 1) * 0.45
            ax.imshow(rgba, origin="lower")
        ax.set_axis_off()
    sub = base_label + (("  |  red lines: " + contour_label) if contour_label else "")
    fig.suptitle(title + "\n" + sub, color="white", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=90, facecolor="black")
    plt.close(fig)


def series_figures(out_q3, out_q6, rp, fd_t, fd_r):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    bold = nib.load(path("func", "bold_orig.nii")).get_fdata(dtype=np.float32)
    a = bold.reshape(-1, bold.shape[3])
    gm = a.mean()
    dt = ((a[:, :-1] - a[:, 1:]) ** 2).mean(0) / gm
    meany = a.mean(0) / gm

    def motion_panels(ax_m, ax_fd, ax_g, ax_dt):
        ax_g.plot(meany); ax_g.set_title("Global mean (raw)"); ax_g.set_xlabel("Image number")
        ax_dt.plot(dt); ax_dt.axhline(dt.mean() + 3 * dt.std(ddof=1), ls="-", lw=0.8, label="3 SD")
        ax_dt.set_title("Pairwise variance (raw)"); ax_dt.set_xlabel("Image pair"); ax_dt.legend(frameon=False)
        ax_m.plot(np.hstack([rp[:, :3], np.degrees(rp[:, 3:])])); ax_m.set_title("Rigid body motion")
        ax_m.set_xlabel("Image number")
        ax_fd.plot(fd_t, label="Translation"); ax_fd.plot(fd_r, label="Rotation")
        if max(fd_t.max(), fd_r.max()) > FD_LIMIT:
            ax_fd.axhline(FD_LIMIT, color="r", lw=0.8)
        ax_fd.set_title("Framewise displacement"); ax_fd.set_xlabel("Image pair"); ax_fd.legend(frameon=False)

    fig, ax = plt.subplots(2, 2, figsize=(11, 6))
    motion_panels(ax[0, 1], ax[1, 1], ax[0, 0], ax[1, 0])
    fig.tight_layout(); fig.savefig(out_q3, dpi=90); plt.close(fig)

    if not out_q6:
        return {}
    pcs = np.loadtxt(path("pca_wm_csf.txt"))
    wm, csf = pcs[:, 0], pcs[:, 5]
    mask = nib.load(path("glm_denoise", "mask.nii")).get_fdata() > 0
    res = np.stack([nib.load(path("glm_denoise", "Res_%04d.nii" % (i + 1))).get_fdata(dtype=np.float32)[mask]
                    for i in range(bold.shape[3])], 1)
    dtr = ((res[:, :-1] - res[:, 1:]) ** 2).mean(0)
    meanyr = res.mean(0)

    fig, ax = plt.subplots(2, 5, figsize=(20, 6))
    motion_panels(ax[0, 1], ax[1, 1], ax[0, 0], ax[1, 0])
    ax[0, 2].plot(wm, label="WM"); ax[0, 2].plot(csf, label="CSF"); ax[0, 2].set_title("WM & CSF")
    ax[0, 2].legend(frameon=False)
    ax[1, 2].plot(np.diff(wm), label="WM"); ax[1, 2].plot(np.diff(csf), label="CSF")
    ax[1, 2].set_title("d(WM) & d(CSF)"); ax[1, 2].legend(frameon=False)
    ax[0, 3].plot(meanyr); ax[0, 3].set_title("Global mean (preprocessed)")
    ax[1, 3].plot(dtr); ax[1, 3].axhline(dtr.mean() + 3 * dtr.std(ddof=1), lw=0.8)
    ax[1, 3].set_title("Pairwise variance (preprocessed)")
    corr_raw = np.corrcoef(np.column_stack([meany, rp, wm, csf, meanyr]).T)
    corr_dt = np.corrcoef(np.column_stack([dt, fd_t, fd_r, np.diff(wm), np.diff(csf), dtr]).T)
    for a_, c, labels in ((ax[0, 4], corr_raw, ["G raw", "HM 1", "HM 2", "HM 3", "HM 4", "HM 5", "HM 6", "WM", "CSF", "G final"]),
                          (ax[1, 4], corr_dt, ["V raw", "FD T", "FD R", "d(WM)", "d(CSF)", "V final"])):
        im = a_.imshow(c, vmin=-1, vmax=1, cmap="RdBu_r")
        a_.set_yticks(range(len(labels))); a_.set_yticklabels(labels); a_.set_xticks([])
        fig.colorbar(im, ax=a_)
    a_.set_title("Correlation")
    edge = np.array([[0, 1, 1, 1, 1, 0], [1, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 1],
                     [1, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 1], [0, 1, 1, 1, 1, 0]])
    ys, xs = np.nonzero((corr_dt > 0.3) * edge)
    ax[1, 4].scatter(xs, ys, c="r")
    fig.tight_layout(); fig.savefig(out_q6, dpi=80); plt.close(fig)
    big = [(["V raw", "FD T", "FD R", "d(WM)", "d(CSF)", "V final"][i], ["V raw", "FD T", "FD R", "d(WM)", "d(CSF)", "V final"][j],
            round(float(corr_dt[i, j]), 3)) for i, j in zip(ys, xs) if i < j]
    return {"pairwise_variance_raw_over_3sd": int((dt > dt.mean() + 3 * dt.std(ddof=1)).sum()),
            "pairwise_variance_preprocessed_over_3sd": int((dtr > dtr.mean() + 3 * dtr.std(ddof=1)).sum()),
            "correlations_over_0.3": big}


PAGE = """<!doctype html><meta charset="utf-8"><title>SPM fMRI QC</title>
<style>body{font:15px/1.5 system-ui,sans-serif;max-width:1100px;margin:24px auto;padding:0 16px}
img{max-width:100%%;border:1px solid #ccc}td,th{border-bottom:1px solid #ddd;padding:3px 8px;text-align:left}
.include{color:#1a7f37}.exclude{color:#cf222e}.warn{color:#9a6700}</style>
<h1>SPM fMRI quality control</h1>
<p>Protocol: Di &amp; Biswal (2023), <i>A functional MRI pre-processing and quality control protocol based on SPM and MATLAB</i>.
Automatic rating from Table 2 row E (maximum framewise displacement &gt; 1.5 mm or 1.5&deg;):
<b class="%(rating)s">%(RATING)s</b></p>%(notes)s
<h2>Measures</h2><table>%(rows)s</table>
<h2>Q1 Initial check</h2><p>Imaging parameters are in the table. Q1b: skull-stripped T1w with the MNI template
edges. Q1c: first functional volume (header as acquired) with the template edges. If an image sits far from the
template or is rotated, it needs manual reorientation (the authors fixed two upside-down runs this way).</p>
<img src="Q1b_anat_check.png"><img src="Q1c_func_check.png">
<h2>Q2 Segmentation check</h2><p>Grey (red), white (green) and CSF (blue) maps in MNI space over the template.
Brain lesions, image quality problems or segmentation failure mean exclusion (Table 2 rows B and D).</p>
<img src="Q2_segmentation_check.png">
<h2>Q3 Head motion</h2><img src="Q3_head_motion.png">
<h2>Q4 Coregistration check</h2><p>First functional volume after coregistration, with the edges of the
skull-stripped T1w.</p><img src="Q4_coregister_check.png">
<h2>Q5 Normalisation check</h2><p>First normalised functional volume with the template edges.</p>
<img src="Q5_normalization_check.png">
<h2>Q6 Time series check</h2><p>Lines mark three standard deviations; red dots mark correlations above 0.3.
The authors use these to look for problems, not as exclusion rules.</p><img src="Q6_time_series.png">
"""


def report():
    config = json.load(open("config.json"))
    out = os.path.join("report", "html")
    if os.path.exists("report"):
        shutil.rmtree("report")
    os.makedirs(out)
    rp = rigid_params()
    fd_t, fd_r = fd_calc(rp[:, :3]), fd_calc(np.degrees(rp[:, 3:]))
    coreg = dict(line.split() for line in open(path("coreg_check.txt")) if line.strip())
    coreg = {k: float(v) for k, v in coreg.items()}

    tmpl = path("avg152T1.nii")
    check_figure(os.path.join(out, "Q1b_anat_check.png"), "Q1b anatomical check", path("anat", "ss_mt1.nii"),
                 "skull-stripped T1w", tmpl, "MNI template")
    check_figure(os.path.join(out, "Q1c_func_check.png"), "Q1c functional check", path("func", "bold_orig.nii"),
                 "first functional volume", tmpl, "MNI template")
    check_figure(os.path.join(out, "Q2_segmentation_check.png"), "Q2 segmentation check", tmpl, "MNI template",
                 blobs=[("red", path("anat", "wc1t1.nii")), ("green", path("anat", "wc2t1.nii")),
                        ("blue", path("anat", "wc3t1.nii"))])
    check_figure(os.path.join(out, "Q4_coregister_check.png"), "Q4 coregistration check", path("func", "bold.nii"),
                 "first functional volume (coregistered)", path("anat", "ss_mt1.nii"), "skull-stripped T1w")
    check_figure(os.path.join(out, "Q5_normalization_check.png"), "Q5 normalisation check", path("func", "wbold.nii"),
                 "first normalised functional volume", tmpl, "MNI template")
    q6 = series_figures(os.path.join(out, "Q3_head_motion.png"), os.path.join(out, "Q6_time_series.png"), rp, fd_t, fd_r)

    hdr = nib.load(path("func", "bold_orig.nii")).header
    t1h = nib.load(path("anat", "t1.nii")).header
    metrics = {
        "num_volumes": int(hdr.get_data_shape()[3]),
        "tr_s": round(float(hdr.get_zooms()[3]), 4),
        "func_voxel_mm": [round(float(z), 3) for z in hdr.get_zooms()[:3]],
        "anat_voxel_mm": [round(float(z), 3) for z in t1h.get_zooms()[:3]],
        "max_fd_translation_mm": round(float(fd_t.max()), 4),
        "max_fd_rotation_deg": round(float(fd_r.max()), 4),
        "mean_fd_translation_mm": round(float(fd_t.mean()), 4),
        "mean_fd_rotation_deg": round(float(fd_r.mean()), 4),
        "coreg_ss_vs_raw_translation_mm": round(coreg["translation_mm"], 3),
        "coreg_ss_vs_raw_rotation_deg": round(coreg["rotation_deg"], 3),
    }
    metrics.update(q6)
    exclude, warn = [], []
    if metrics["max_fd_translation_mm"] > FD_LIMIT:
        exclude.append("maximum FD (translation) %.2f mm > %.1f mm" % (metrics["max_fd_translation_mm"], FD_LIMIT))
    if metrics["max_fd_rotation_deg"] > FD_LIMIT:
        exclude.append("maximum FD (rotation) %.2f deg > %.1f deg" % (metrics["max_fd_rotation_deg"], FD_LIMIT))
    if coreg["translation_mm"] > COREG_LIMIT or coreg["rotation_deg"] > COREG_LIMIT:
        warn.append("coregistration to the skull-stripped vs raw T1w differs by %.1f mm / %.1f deg "
                    "(> 9 mm or 9 deg): check Q4" % (coreg["translation_mm"], coreg["rotation_deg"]))
    rating = "exclude" if exclude else "include"
    verdict = {"rating": rating, "exclude_reasons": exclude, "warnings": warn, "metrics": metrics,
               "rated_from": "Table 2 row E (head motion) only; rows A-D need a person to read the report",
               "protocol": "Di & Biswal 2023 (doi:10.3389/fnimg.2022.1070151)"}
    json.dump(verdict, open(os.path.join(out, "qc_verdict.json"), "w"), indent=1)

    notes = "".join('<p class="exclude">exclude: %s</p>' % r for r in exclude) + \
        "".join('<p class="warn">check: %s</p>' % r for r in warn) + \
        "<p>Rows A-D of Table 2 (imaging parameters that differ from the rest of the sample, anatomical and " \
        "functional image quality, segmentation failure) are judged by a person from the figures below.</p>"
    rows = "".join("<tr><th>%s</th><td>%s</td></tr>" % kv for kv in metrics.items())
    open(os.path.join(out, "index.html"), "w").write(PAGE % {"rating": rating, "RATING": rating.upper(),
                                                              "notes": notes, "rows": rows})
    open(os.path.join("report", "index.html"), "w").write(
        '<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=html/index.html">'
        '<a href="html/index.html">SPM QC report</a>\n')

    os.makedirs("regressors", exist_ok=True)
    pcs = np.loadtxt(path("pca_wm_csf.txt"))
    names = ["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z", "fd_translation", "fd_rotation",
             "wm_pc1", "csf_pc1"]
    table = np.column_stack([rp, np.r_[0, fd_t], np.r_[0, fd_r], pcs[:, 0], pcs[:, 5]])
    with open(os.path.join("regressors", "regressors.tsv"), "w") as f:
        f.write("\t".join(names) + "\n")
        for row in table:
            f.write("\t".join("%.6g" % v for v in row) + "\n")
    desc = ["Translation along x (mm), SPM realign.", "Translation along y (mm), SPM realign.",
            "Translation along z (mm), SPM realign.", "Rotation about x (radians), SPM realign.",
            "Rotation about y (radians), SPM realign.", "Rotation about z (radians), SPM realign.",
            "Framewise displacement of the translations (mm); 0 for the first volume.",
            "Framewise displacement of the rotations (degrees); 0 for the first volume.",
            "First principal component of white matter (probability > 0.99) in the normalised BOLD.",
            "First principal component of CSF (probability > 0.99) in the normalised BOLD."]
    json.dump({n: {"Description": d} for n, d in zip(names, desc)},
              open(os.path.join("regressors", "regressors.json"), "w"), indent=1)

    tags = ["qc-" + rating, "spm-qc"]
    meta = {"qc": verdict}
    messages = [{"type": "success" if rating == "include" else "error",
                 "msg": "SPM QC head-motion rating: %s (visual checks Q1, Q2, Q4, Q5 still to do)" % rating.upper()}]
    messages += [{"type": "error", "msg": "exclude: " + r} for r in exclude]
    messages += [{"type": "warning", "msg": r} for r in warn]
    json.dump({"brainlife": messages, "report": {"tags": tags, "meta": meta},
               "regressors": {"tags": tags, "meta": meta}}, open("product.json", "w"), indent=1)
    print("++ rating: %s" % rating)
    if not config.get("keep_work"):
        shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    step = sys.argv[1] if len(sys.argv) > 1 else ""
    {"prepare": prepare, "confounds": confounds, "report": report}.get(step, lambda: fail("usage: qc.py prepare|confounds|report"))()
