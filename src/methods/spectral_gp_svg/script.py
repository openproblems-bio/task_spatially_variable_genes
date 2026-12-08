import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.spatial.distance as sdist
from scipy.sparse.linalg import eigsh
from sklearn.neighbors import NearestNeighbors

## VIASH START
par = {
    "input_data": "resources_test/task_spatially_variable_genes/mouse_brain_coronal/dataset.h5ad",
    "output": "output.h5ad",
    "m_max": 64,
    "gene_chunk": 4096,
    "seed": 0,
}
meta = {
    "name": "spectral_gp_svg",
}
## VIASH END


def _standardize_coords(coords: np.ndarray) -> np.ndarray:
    S = np.asarray(coords, dtype=np.float64)
    if S.ndim == 1:
        S = S[:, None]
    S = S - S.mean(axis=0, keepdims=True)
    rms = np.sqrt(np.mean(np.sum(S * S, axis=1)))
    return S / max(float(rms), 1e-8)


def _nystrom_rbf_basis(
    S: np.ndarray,
    length_scale: float,
    m_max: int = 64,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Top centered orthonormal RBF spatial eigenfunctions via exact eigh (N<=400) or Nystrom Gram."""
    n = S.shape[0]
    m_landmarks = min(n, max(m_max * 4, 256))

    if n <= m_landmarks:
        D2 = sdist.cdist(S, S, metric="sqeuclidean")
        K = np.exp(-D2 / (2.0 * length_scale * length_scale))
        row_m = K.mean(axis=1, keepdims=True)
        K_c = K - row_m - row_m.T + row_m.mean()
        evals, evecs = np.linalg.eigh(K_c)
        order = np.argsort(evals)[::-1]
        evals = evals[order]
        evecs = evecs[:, order]
        keep = evals > 1e-5 * max(float(evals[0]), 1e-12)
        k_eff = max(1, min(m_max, int(np.sum(keep))))
        return evecs[:, :k_eff].astype(np.float64), np.maximum(evals[:k_eff], 1e-12).astype(np.float64)

    rng = np.random.RandomState(seed)
    lm_idx = np.sort(rng.choice(n, size=m_landmarks, replace=False))
    S_lm = S[lm_idx]
    D2_nm = sdist.cdist(S, S_lm, metric="sqeuclidean")
    K_nm = np.exp(-D2_nm / (2.0 * length_scale * length_scale))
    K_mm = K_nm[lm_idx]
    K_nm -= K_nm.mean(axis=0, keepdims=True)
    evals_m, evecs_m = np.linalg.eigh(K_mm + 1e-6 * np.eye(m_landmarks))
    pos = evals_m > 1e-6 * max(float(evals_m[-1]), 1e-12)
    inv_sqrt = evecs_m[:, pos] @ np.diag(1.0 / np.sqrt(evals_m[pos]))
    Z = K_nm @ inv_sqrt

    G = Z.T @ Z
    ev_g, vec_g = np.linalg.eigh(G)
    order = np.argsort(ev_g)[::-1]
    ev_g = ev_g[order]
    vec_g = vec_g[:, order]
    keep = ev_g > 1e-5 * max(float(ev_g[0]), 1e-12)
    k_eff = max(1, min(m_max, int(np.sum(keep))))
    evals = np.maximum(ev_g[:k_eff], 1e-12)
    U = Z @ (vec_g[:, :k_eff] / np.sqrt(evals)[None, :])
    return U.astype(np.float64), evals.astype(np.float64)


def _laplacian_basis(
    S: np.ndarray,
    k_nn: int = 12,
    m_max: int = 64,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Low-frequency smooth eigenfunctions of symmetric adaptive spatial kNN graph."""
    n = S.shape[0]
    rng = np.random.RandomState(seed)

    if n > 2500:
        m_lm = 1200
        lm_idx = np.sort(rng.choice(n, size=m_lm, replace=False))
        S_lm = S[lm_idx]
        U_lm, lam_lm = _laplacian_basis(S_lm, k_nn=k_nn, m_max=m_max, seed=seed)
        k_lift = min(k_nn, m_lm)
        nn_lift = NearestNeighbors(n_neighbors=k_lift, metric="euclidean", algorithm="kd_tree", n_jobs=1).fit(S_lm)
        d_l, idx_l = nn_lift.kneighbors(S)
        sig_l = np.maximum(np.median(d_l, axis=1, keepdims=True), 1e-6)
        w_l = np.exp(-0.5 * (d_l / sig_l) ** 2)
        w_l /= np.maximum(w_l.sum(axis=1, keepdims=True), 1e-12)
        rows = np.repeat(np.arange(n), k_lift)
        W_lift = sp.csr_matrix((w_l.ravel(), (rows, idx_l.ravel())), shape=(n, m_lm), dtype=np.float64)
        U = W_lift @ U_lm
        U = U - U.mean(axis=0, keepdims=True)
        U, _ = np.linalg.qr(U, mode="reduced")
        lam = lam_lm * (float(n) / float(m_lm))
        return U.astype(np.float64), np.maximum(lam, 1e-12).astype(np.float64)

    k_eff = min(k_nn + 1, n)
    nn = NearestNeighbors(n_neighbors=k_eff, metric="euclidean", algorithm="kd_tree", n_jobs=1).fit(S)
    dists, idxs = nn.kneighbors(S)
    d = dists[:, 1:]
    nb = idxs[:, 1:]
    sigma = np.maximum(np.median(d, axis=1, keepdims=True), 1e-6)
    w = np.exp(-0.5 * (d / sigma) ** 2)
    rows = np.repeat(np.arange(n), k_eff - 1)
    W = sp.csr_matrix((w.ravel(), (rows, nb.ravel())), shape=(n, n), dtype=np.float64)
    W = 0.5 * (W + W.T)
    deg = np.asarray(W.sum(axis=1)).ravel()
    inv_sqrt_d = 1.0 / np.sqrt(np.maximum(deg, 1e-12))
    A_norm = sp.diags(inv_sqrt_d) @ W @ sp.diags(inv_sqrt_d)
    k_eig = min(m_max + 1, n - 2)
    v0 = rng.randn(n)
    evals, evecs = eigsh(A_norm, k=k_eig, which="LA", v0=v0, tol=1e-4)
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]
    U = evecs[:, 1:]
    U = U - U.mean(axis=0, keepdims=True)
    U, _ = np.linalg.qr(U, mode="reduced")
    lam = np.maximum(evals[1:], 0.0) ** 2
    lam = lam / max(float(lam.sum()), 1e-12) * float(n)
    return U.astype(np.float64), np.maximum(lam, 1e-12).astype(np.float64)


def _gp_log_bf_batch(Y_std: np.ndarray, U: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """Exact analytic profiled GP log-Bayes-Factor across 25 SNR priors with zero underflow."""
    n, g = Y_std.shape
    lam_n = lam / max(float(np.mean(lam)), 1e-12)
    # Fast SGEMM projection in float32 followed by exact float64 log-space BMA
    C = U.astype(np.float32).T @ Y_std.astype(np.float32)
    C2 = C.astype(np.float64) ** 2
    y_norm2 = np.maximum(np.sum(Y_std.astype(np.float64) ** 2, axis=0), 1e-12)

    taus = np.geomspace(1e-3, 1e3, 25)
    log_bfs = np.empty((len(taus), g), dtype=np.float64)
    for ti, tau in enumerate(taus):
        tl = tau * lam_n
        shrink = tl / (1.0 + tl)
        log_det = float(np.sum(np.log1p(tl)))
        q = shrink @ C2
        frac_resid = np.clip(1.0 - q / y_norm2, 1e-12, 1.0)
        log_bfs[ti] = -0.5 * log_det - 0.5 * n * np.log(frac_resid)

    m_max = np.max(log_bfs, axis=0)
    bma_lbf = m_max + np.log(np.mean(np.exp(log_bfs - m_max[None, :]), axis=0))
    return np.maximum(bma_lbf, 0.0)


def _transform_chunk(X_chunk: np.ndarray, mode: str) -> np.ndarray:
    if mode == "anscombe_nb":
        Y = 2.0 * np.sqrt(np.maximum(X_chunk, 0.0) + np.float32(0.375))
    elif mode == "log1p":
        Y = np.log1p(np.maximum(X_chunk, 0.0))
    else:
        raise ValueError(mode)
    Y -= Y.mean(axis=0, keepdims=True)
    sd = np.std(Y, axis=0, keepdims=True)
    return np.where(sd > 1e-6, Y / np.where(sd > 1e-6, sd, np.float32(1.0)), np.float32(0.0)).astype(np.float32)


def score_spectral_gp_svg(
    counts: np.ndarray | sp.spmatrix,
    coords: np.ndarray,
    m_max: int = 64,
    gene_chunk: int = 4096,
    seed: int = 0,
) -> np.ndarray:
    n, g = counts.shape
    if n < 5 or g == 0:
        return np.zeros(g, dtype=np.float64)

    S = _standardize_coords(coords)
    bases = [
        _nystrom_rbf_basis(S, length_scale=sc, m_max=m_max, seed=seed)
        for sc in (0.15, 0.35, 0.75, 1.50)
    ]
    if n >= 16:
        bases.append(_laplacian_basis(S, k_nn=12, m_max=min(m_max, n - 4), seed=seed))

    X_csc = counts.tocsc() if sp.issparse(counts) else np.asarray(counts, dtype=np.float32)
    scores = np.zeros(g, dtype=np.float64)
    # Dynamically bound dense chunk to <= 64 MB regardless of N spots
    eff_chunk = min(gene_chunk, max(128, 16_000_000 // max(n, 1)))

    for start in range(0, g, eff_chunk):
        end = min(g, start + eff_chunk)
        X_blk = (
            X_csc[:, start:end].toarray().astype(np.float32)
            if sp.issparse(X_csc)
            else np.asarray(X_csc[:, start:end], dtype=np.float32)
        )
        tr_scores = []
        for tr_mode in ("anscombe_nb", "log1p"):
            Y_std = _transform_chunk(X_blk, mode=tr_mode)
            scale_lbfs = np.vstack([_gp_log_bf_batch(Y_std, U, lam) for U, lam in bases])
            mm = np.max(scale_lbfs, axis=0)
            bma = mm + np.log(np.mean(np.exp(scale_lbfs - mm[None, :]), axis=0))
            tr_scores.append(bma)
        scores[start:end] = np.mean(tr_scores, axis=0)

    return np.nan_to_num(scores, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float64)


print("Load data", flush=True)
adata = ad.read_h5ad(par["input_data"])

print("Run SpectralGP-SVG", flush=True)
scores = score_spectral_gp_svg(
    counts=adata.layers["counts"],
    coords=adata.obsm["spatial"],
    m_max=int(par["m_max"]),
    gene_chunk=int(par["gene_chunk"]),
    seed=int(par["seed"]),
)

feature_ids = (
    adata.var["feature_id"].astype(str).to_numpy()
    if "feature_id" in adata.var.columns
    else adata.var_names.astype(str).to_numpy()
)
df = pd.DataFrame(
    {
        "feature_id": feature_ids,
        "pred_spatial_var_score": scores.astype(np.float64),
    }
)
if "feature_name" in adata.var.columns:
    df["feature_name"] = adata.var["feature_name"].astype(str).to_numpy()

output = ad.AnnData(
    var=df,
    uns={
        "dataset_id": adata.uns["dataset_id"],
        "method_id": meta["name"],
    },
)

print("Write output to file", flush=True)
output.write_h5ad(par["output"], compression="gzip")
