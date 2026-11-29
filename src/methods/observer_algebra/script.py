"""OpenProblems.bio `task_spatially_variable_genes` method: Strictly Pure Raw-Counts Observer Algebra (`multiobserver`).

Enforces the Raw-Data Axiom (WE CANNOT CHANGE THE DATA, WE DO NOT KNOW WHAT IS NOISE):
  1. Drops `layers["normalized"]` completely and reads 100% unmodified raw `adata.layers["counts"]`
     across ALL genes directly via `Log1p("counts", scale_policy="isotropic", exposure="none")` declared
     in `project.toml` / `project.strict.toml` (zero row-sum removal, zero per-gene `1/std` Z-scoring,
     zero gene subsetting).
  2. Expresses physical spot coordinates `adata.obsm["spatial"]` in uniform isotropic physical distance
     units (single scalar RMS `rms_xy`, zero anisotropic whitening) with local lattice-step epistemic
     covariance `Sigma_step`, lifting spatial geometry via `multiobserver` H4 Gaussian characteristic-function
     harmonics (`build_harmonic_wavevectors` + `harmonic_mean_only`).
  3. Evaluates MacKay's (1992) exact Gaussian log marginal evidence across ALL genes (`0` gene cap) to
     select spatial harmonic order `H`, and scores every gene `g` by its exact scale-invariant H4 spatial
     variance fraction `||Q_phi^T (y_g - y_bar_g)||_2^2 / ||y_g - y_bar_g||_2^2`.
"""

from __future__ import annotations

import argparse
import math
import sys
import tomllib
from pathlib import Path
from typing import Sequence

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from multiobserver import Linear, Log1p, Observer, build_harmonic_wavevectors
from multiobserver.backend import resolve_backend
from multiobserver.core.lazy_ops import compute_row_inv_exposure
from multiobserver.harmonic.eb import fit_harmonic_eb_readout
from multiobserver.harmonic.lift import harmonic_mean_only
from multiobserver.units import LazyMatrix2D, encode_observer_matrix, resolve_views_and_units
from scipy.spatial import cKDTree

## VIASH START
par = {
    "input_data": "resources_test/task_spatially_variable_genes/mouse_brain_coronal/dataset.h5ad",
    "output": "output.h5ad",
    "layer": "counts",
    "harmonics": "auto",
    "max_harmonics": 0,
    "omega0": 0.75,
    "profile": "best",
    "device": "auto",
}
meta = {"name": "observer_algebra", "resources_dir": str(Path(__file__).resolve().parent)}
## VIASH END

RES_DIR = Path(meta.get("resources_dir", Path(__file__).resolve().parent))


def _load_project_toml(profile: str = "best") -> dict:
    fname = "project.strict.toml" if str(profile).strip().lower() == "strict" else "project.toml"
    p = RES_DIR / fname
    if not p.is_file():
        p = RES_DIR / "project.toml"
    return tomllib.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def _build_unit_from_spec(ospec: dict, default_label: str = "counts") -> Linear | Log1p:
    u = str(ospec.get("unit", "log1p")).strip().lower()
    sp_pol = str(ospec.get("scale_policy", "isotropic"))
    ep_pol = str(ospec.get("exposure", "row_sum"))
    return Log1p(default_label, scale_policy=sp_pol, exposure=ep_pol) if u == "log1p" else Linear(default_label, scale_policy=sp_pol, exposure=ep_pol)


def _override_par_from_cli(defaults: dict) -> dict:
    if len(sys.argv) <= 1:
        return defaults
    p = argparse.ArgumentParser(description="OpenProblems task_spatially_variable_genes: Pure Raw-Counts Observer Algebra")
    p.add_argument("--input_data", default=defaults["input_data"])
    p.add_argument("--output", default=defaults["output"])
    p.add_argument("--seed", type=int, default=int(defaults.get("seed") or 0))
    p.add_argument("--layer", choices=["counts"], default="counts")
    p.add_argument("--harmonics", default=str(defaults.get("harmonics", "auto")))
    p.add_argument("--max_harmonics", type=int, default=int(defaults.get("max_harmonics", 0)))
    p.add_argument("--omega0", type=float, default=float(defaults.get("omega0", 0.75)))
    p.add_argument("--profile", choices=["best", "strict"], default=str(defaults.get("profile", "best")))
    p.add_argument("--device", default=str(defaults.get("device", "auto")))
    args = p.parse_args()
    out = dict(defaults)
    out.update(
        {
            "input_data": args.input_data,
            "output": args.output,
            "layer": "counts",
            "harmonics": args.harmonics,
            "max_harmonics": args.max_harmonics,
            "omega0": args.omega0,
            "profile": args.profile,
            "device": args.device,
        }
    )
    return out


def _isotropic_spatial_frame(coords: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Express spot coordinates in isotropic scalar RMS units (zero anisotropic whitening)."""
    x = np.asarray(coords, dtype=np.float64)
    if x.ndim == 1:
        x = x[:, None]
    n_spots, d_sp = int(x.shape[0]), int(x.shape[1])
    xc = x - x.mean(axis=0, keepdims=True)
    rms_xy = float(np.sqrt(max(float(np.mean(xc * xc)), 1e-24)))
    r_iso = xc / rms_xy
    if n_spots >= 2:
        tree = cKDTree(r_iso)
        _, nn_idx = tree.query(r_iso, k=2)
        d_step = r_iso - r_iso[nn_idx[:, 1]]
        cov_step = 0.5 * (d_step.T @ d_step) / float(n_spots)
    else:
        cov_step = 1e-4 * np.eye(d_sp, dtype=np.float64)
    return r_iso, 0.5 * (cov_step + cov_step.T)


def run(cfg: dict, method_name: str) -> None:
    print(
        f">> Loading spatial AnnData ({cfg['input_data']}, strictly unmodified raw layers['counts'], "
        "dropping normalized variants)...",
        flush=True,
    )
    adata = ad.read_h5ad(cfg["input_data"])

    if "spatial" not in adata.obsm:
        raise KeyError("Expected required `obsm['spatial']` in input AnnData.")
    coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)

    if "counts" in adata.layers:
        mat = adata.layers["counts"]
    elif adata.X is not None:
        mat = adata.X
    else:
        raise KeyError("Expected raw `layers['counts']` in spatial AnnData.")

    raw_csr = mat.tocsr().astype(np.float64) if sp.issparse(mat) else sp.csr_matrix(np.asarray(mat, dtype=np.float64))
    n_spots, n_genes = int(raw_csr.shape[0]), int(raw_csr.shape[1])

    profile = str(cfg.get("profile", "best")).strip().lower()
    proj = _load_project_toml(profile)
    expr_unit = _build_unit_from_spec((proj.get("observer_specs") or {}).get("ExpressionCounts", {}), "counts")

    r_iso, cov_step = _isotropic_spatial_frame(coords)
    d_sp = int(r_iso.shape[1])
    omega0 = float(cfg.get("omega0", 0.75))
    h_spec = str(cfg.get("harmonics", "auto")).strip().lower()
    max_h_cfg = int(cfg.get("max_harmonics", (proj.get("openproblems") or {}).get("max_harmonics", 0)))
    unbounded_h = (h_spec == "auto") and (max_h_cfg <= 0)
    if h_spec == "auto":
        if unbounded_h:
            h_iter: Sequence[int] | range = range(1, 1024)
        else:
            h_iter = tuple(h for h in range(1, max_h_cfg + 1) if d_sp + 4 * h < max(4, n_spots - 2)) or (1,)
    else:
        h_iter = (max(1, int(h_spec)),)

    dev_req = None if str(cfg.get("device", "auto")) == "auto" else cfg.get("device")
    B = resolve_backend(dev_req, "float64")
    with B.context():
        _, mats_raw, u_map = resolve_views_and_units(
            B, {"ExpressionCounts": Observer(raw_csr, expr_unit)}, None, allow_lazy=True
        )
        inv_exp, _ = compute_row_inv_exposure(B, mats_raw[0], expr_unit.exposure)
        enc_mat, _ = encode_observer_matrix(B, mats_raw[0], u_map["ExpressionCounts"], inv_exposure=inv_exp)
        y_all_b = enc_mat.to_dense_backend(B) if isinstance(enc_mat, LazyMatrix2D) else enc_mat

        m_b = B.asarray(r_iso)
        c_b = B.asarray(cov_step)

        best_ev = -math.inf
        best_h = 1 if unbounded_h else int(h_iter[0])
        best_phi_np: np.ndarray | None = None
        ev_map: dict[int, float] = {}
        declines_h = 0

        for h_cand in h_iter:
            wv_np = build_harmonic_wavevectors(
                d_sp,
                h_cand,
                omega0=omega0,
                include_interactions=True,
                max_interaction_dims=d_sp,
            )
            if unbounded_h and h_cand >= 2 and (d_sp + 2 * len(wv_np) >= max(4, n_spots // 2)):
                break
            phi_m = harmonic_mean_only(B, m_b, c_b, B.asarray(wv_np))
            if unbounded_h or len(h_iter) > 1:
                _, _, _, log_ev, _, _, _ = fit_harmonic_eb_readout(
                    B, phi_m, B.zeros((int(phi_m.shape[1]), int(phi_m.shape[1]))), y_all_b
                )
            else:
                log_ev = 0.0
            ev_map[h_cand] = round(float(log_ev), 2)
            if log_ev > best_ev or best_phi_np is None:
                best_ev = log_ev
                best_h = h_cand
                best_phi_np = B.to_numpy(phi_m)
                declines_h = 0
            elif unbounded_h:
                declines_h += 1
                if declines_h >= 2:
                    break

        assert best_phi_np is not None
        print(
            f">> Selected spatial H4 order H={best_h} across ALL {n_genes} raw genes "
            f"(D_phi={best_phi_np.shape[1]}, MacKay evidence={ev_map})",
            flush=True,
        )

        dphi_np = best_phi_np - best_phi_np.mean(axis=0, keepdims=True)
        u_phi, s_phi, _ = np.linalg.svd(dphi_np, full_matrices=False)
        keep_cols = s_phi > max(1e-10, float(np.max(s_phi)) * 1e-8)
        q_b = B.asarray(u_phi[:, keep_cols])

        scores = np.zeros(n_genes, dtype=np.float64)
        chunk_g = 4096
        for g0 in range(0, n_genes, chunk_g):
            g1 = min(n_genes, g0 + chunk_g)
            yb = y_all_b[:, g0:g1]
            dy = yb - B.mean(yb, axis=0, keepdims=True)
            tot_ss = B.sum(dy * dy, axis=0)
            proj = q_b.T @ dy
            exp_ss = B.sum(proj * proj, axis=0)
            r2_b = B.where(tot_ss > 1e-15, exp_ss / B.clip(tot_ss, min_val=1e-15), 0.0)
            scores[g0:g1] = np.clip(B.to_numpy(r2_b), 0.0, 1.0)

    feature_ids = (
        adata.var["feature_id"].astype(str).to_numpy()
        if "feature_id" in adata.var.columns
        else adata.var_names.astype(str).to_numpy()
    )
    var_out = pd.DataFrame(
        {
            "feature_id": feature_ids,
            "pred_spatial_var_score": scores.astype(np.float64),
        },
        index=adata.var_names.copy(),
    )
    if "feature_name" in adata.var.columns:
        var_out["feature_name"] = adata.var["feature_name"].astype(str).to_numpy()

    output = ad.AnnData(
        var=var_out,
        uns={
            "dataset_id": str(adata.uns.get("dataset_id", "unknown")),
            "method_id": str(method_name),
            "selected_harmonics": int(best_h),
        },
    )
    print(f">> Writing spatial variability scores ({n_genes} features) -> {cfg['output']}", flush=True)
    output.write_h5ad(cfg["output"], compression="gzip")


if __name__ == "__main__":
    run(_override_par_from_cli(par), meta["name"])
