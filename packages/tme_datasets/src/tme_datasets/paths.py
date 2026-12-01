"""Declarative, config-driven path resolution for tme_analysis data assets."""

from __future__ import annotations

from functools import lru_cache
import os
from pathlib import Path
import socket
import tomllib
from typing import Any, Mapping
from pydantic import BaseModel, ConfigDict, Field
from returns.maybe import Maybe, Nothing, Some

from .logging import get_logger

logger = get_logger("paths")

DEFAULT_CSCS_SCRATCH_DATA_DIR = Path("/ritom/scratch/cscs/lhaeuser/data-test")
DEFAULT_CSCS_SCRATCH_TMP_DIR = Path("/ritom/scratch/cscs/lhaeuser/tmp")
_CSCS_SCRATCH_PREFIXES: tuple[str, ...] = (
    "/ritom/scratch",
    "/iopsstor/scratch",
    "/capstor/scratch",
)


def is_store_path(path: Path, env: Mapping[str, str] | None = None) -> bool:
    """Return True if `path` resides on persistent CSCS `$STORE` (`/capstor/store` or `$STORE`)."""
    active_env = os.environ if env is None else env
    raw_str = str(path)
    if raw_str == "/capstor/store" or raw_str.startswith("/capstor/store/"):
        return True
    resolved_str = str(path.resolve())
    if resolved_str == "/capstor/store" or resolved_str.startswith("/capstor/store/"):
        return True
    env_store = active_env.get("STORE", "").strip()
    if not env_store:
        return False
    store_prefix = str(Path(env_store).resolve()).rstrip("/")
    return bool(store_prefix) and (
        resolved_str == store_prefix or resolved_str.startswith(f"{store_prefix}/")
    )


def is_cscs_environment(
    hostname: str | None = None,
    env: Mapping[str, str] | None = None,
) -> bool:
    """Detect whether execution is running on CSCS Alps Eiger or with downloads explicitly disabled."""
    active_env = os.environ if env is None else env
    if active_env.get("TME_DISABLE_DOWNLOADS", "").strip().lower() in {"1", "true", "yes"}:
        return True
    if active_env.get("CLUSTER_NAME", "").strip().lower() in {"eiger", "alps", "cscs"}:
        return True
    if active_env.get("SLURM_CLUSTER_NAME", "").strip().lower() in {"eiger", "alps", "cscs"}:
        return True
    env_store = active_env.get("STORE", "").strip()
    if env_store.startswith("/capstor/store"):
        return True
    env_scratch = active_env.get("SCRATCH", "").strip()
    if any(env_scratch.startswith(pfx) for pfx in _CSCS_SCRATCH_PREFIXES):
        return True
    host = (hostname if hostname is not None else socket.gethostname()).lower()
    if host.startswith("eiger") or host.startswith("nid") or "cscs" in host or "alps" in host:
        return True
    if hostname is not None or env is not None:
        return False
    return any(Path(pfx).exists() for pfx in (*_CSCS_SCRATCH_PREFIXES, "/capstor/store"))


def resolve_default_cscs_data_dir(env: Mapping[str, str] | None = None) -> Path:
    """Resolve the active runtime CSCS `$SCRATCH` data root (`TME_DATA_DIR` -> `$SCRATCH/data` -> fallback)."""
    active_env = os.environ if env is None else env
    env_data = active_env.get("TME_DATA_DIR", "").strip()
    if env_data:
        return Path(env_data)
    env_scratch = active_env.get("SCRATCH", "").strip()
    if env_scratch:
        return Path(env_scratch) / "data"
    return DEFAULT_CSCS_SCRATCH_DATA_DIR


def resolve_default_cscs_tmp_dir(env: Mapping[str, str] | None = None) -> Path:
    """Resolve the active runtime CSCS `$SCRATCH` temporary directory (`TMPDIR` -> `$SCRATCH/tmp` -> fallback)."""
    active_env = os.environ if env is None else env
    env_tmp = active_env.get("TMPDIR", "").strip()
    if env_tmp:
        return Path(env_tmp)
    env_scratch = active_env.get("SCRATCH", "").strip()
    if env_scratch:
        return Path(env_scratch) / "tmp"
    return DEFAULT_CSCS_SCRATCH_TMP_DIR


def validate_no_store_io(path: Path, env: Mapping[str, str] | None = None) -> Path:
    """Ensure runtime data/cache/output I/O never targets persistent `$STORE` directly."""
    if is_store_path(path, env=env):
        scratch_hint = resolve_default_cscs_data_dir(env=env)
        raise ValueError(
            f"Direct runtime read/write to persistent $STORE ('{path}') is strictly prohibited. "
            f"Stage required inputs to $SCRATCH ('{scratch_hint}') first."
        )
    return path


class DataPathsConfig(BaseModel):
    """Immutable data paths configuration model."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    repo_root: Path
    data_root: Path
    raw_dir: Path
    preprocessed_dir: Path
    pseudobulk_dir: Path
    manual_download_dir: Path
    dataset_papers_dir: Path
    scratch_dir: Path
    reference_h5ad: Path
    ensembl_dir: Path
    lair_dir: Path = DEFAULT_CSCS_SCRATCH_DATA_DIR / "lair"
    results_dir: Path = DEFAULT_CSCS_SCRATCH_DATA_DIR / "results"
    output_dir: Path = DEFAULT_CSCS_SCRATCH_DATA_DIR / "output"
    reports_dir: Path = DEFAULT_CSCS_SCRATCH_DATA_DIR / "reports"
    tmp_dir: Path = DEFAULT_CSCS_SCRATCH_TMP_DIR
    default_ensembl_release: int = 111
    default_species: str = "human"
    preprocessed_template: str = "{dataset_id}.h5ad"
    pseudobulk_template: str = "{dataset_id}.parquet"
    raw_dataset_template: str = "{dataset_id}"
    overrides: Mapping[str, str] = Field(default_factory=dict)



def find_repo_root(start_dir: Path | None = None) -> Path:
    """Find repository root by walking upward until config or marker file is found."""
    current = (start_dir or Path.cwd()).resolve()
    for parent in [current] + list(current.parents):
        if (parent / "config/data_paths.toml").exists():
            return parent
        if (parent / "pyproject.toml").exists() and (parent / "packages").exists():
            return parent
        if (parent / ".git").exists():
            return parent

    # Fallback to package location relative to repository root
    try:
        pkg_root = Path(__file__).resolve().parents[4]
        if (pkg_root / "config/data_paths.toml").exists():
            return pkg_root
    except IndexError:
        pass

    return current


def _build_external_data_paths_config(
    root: Path,
    base_data: Path,
    paths_sec: Mapping[str, Any],
    overrides: Mapping[str, str],
    env_lair_dir: str,
) -> DataPathsConfig:
    """Construct `DataPathsConfig` rooted at an external runtime `base_data` directory (e.g. `$SCRATCH/data`)."""
    validated_data = validate_no_store_io(base_data.resolve())
    resolved_lair = (
        validate_no_store_io(Path(env_lair_dir).resolve())
        if env_lair_dir
        else validated_data / "lair"
    )
    papers_dir = (
        validated_data / "dataset_papers"
        if is_store_path(root)
        else (root / str(paths_sec.get("dataset_papers_dir", "dataset_papers"))).resolve()
    )
    resolved_tmp = validate_no_store_io(resolve_default_cscs_tmp_dir())
    return DataPathsConfig(
        repo_root=root,
        data_root=validated_data,
        raw_dir=validated_data / "raw",
        preprocessed_dir=validated_data / "preprocessed",
        pseudobulk_dir=validated_data / "pseudobulk",
        manual_download_dir=validated_data / "manual_download",
        dataset_papers_dir=papers_dir,
        scratch_dir=validated_data / "scratch",
        reference_h5ad=validated_data / "reference.h5ad",
        ensembl_dir=validated_data / "ensembl",
        lair_dir=resolved_lair,
        results_dir=validated_data / "results",
        output_dir=validated_data / "output",
        reports_dir=validated_data / "reports",
        tmp_dir=resolved_tmp,
        default_ensembl_release=int(paths_sec.get("default_ensembl_release", 111)),
        default_species=str(paths_sec.get("default_species", "human")),
        preprocessed_template=str(paths_sec.get("preprocessed_template", "{dataset_id}.h5ad")),
        pseudobulk_template=str(paths_sec.get("pseudobulk_template", "{dataset_id}.parquet")),
        raw_dataset_template=str(paths_sec.get("raw_dataset_template", "{dataset_id}")),
        overrides=overrides,
    )


def _resolve_override_path(override_val: str, cfg: DataPathsConfig) -> Path:
    """Resolve a `[paths.overrides]` entry against `cfg.data_root` when data is external or `repo_root` is in `$STORE`."""
    override_path = Path(override_val)
    if override_path.is_absolute():
        return validate_no_store_io(override_path)
    if override_path.parts and override_path.parts[0] == "data":
        rel_under_data = Path(*override_path.parts[1:]) if len(override_path.parts) > 1 else Path(".")
        return validate_no_store_io((cfg.data_root / rel_under_data).resolve())
    if is_store_path(cfg.repo_root):
        return validate_no_store_io((cfg.data_root / override_path).resolve())
    return validate_no_store_io((cfg.repo_root / override_path).resolve())


def get_data_paths(
    repo_root: Path | None = None,
    config_path: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> DataPathsConfig:
    """Load configuration from config/data_paths.toml, with deterministic fallback.

    Args:
        repo_root: Optional root directory of the repository. If None, auto-detected.
        config_path: Optional explicit path to the TOML configuration file.
        data_dir: Optional explicit runtime data root override (`Maybe[Path]`).

    Returns:
        Immutable DataPathsConfig containing resolved directory paths.
    """
    env_data_dir = os.environ.get("TME_DATA_DIR", "").strip()
    env_cfg = os.environ.get("TME_DATA_PATHS_CONFIG", "").strip()
    env_lair_dir = os.environ.get("TME_LAIR_DIR", "").strip()
    env_scratch = os.environ.get("SCRATCH", "").strip()
    env_store = os.environ.get("STORE", "").strip()
    env_cluster = os.environ.get("CLUSTER_NAME", "").strip()
    explicit_data_str = data_dir.map(lambda p: str(p.resolve())).value_or("")
    return _get_data_paths_cached(
        repo_root,
        config_path,
        explicit_data_str,
        env_data_dir,
        env_cfg,
        env_lair_dir,
        env_scratch,
        env_store,
        env_cluster,
    )


@lru_cache(maxsize=16)
def _get_data_paths_cached(
    repo_root: Path | None,
    config_path: Path | None,
    explicit_data_str: str,
    env_data_dir: str,
    env_cfg: str,
    env_lair_dir: str,
    env_scratch: str,
    env_store: str,
    env_cluster: str,
) -> DataPathsConfig:
    _ = (env_store, env_cluster)
    default_root = find_repo_root().resolve()
    root = (repo_root or default_root).resolve()
    uses_canonical_repo = repo_root is None or root == default_root or is_store_path(root)

    # Determine configuration file location
    cfg_file = config_path
    if cfg_file is None:
        if env_cfg:
            cfg_file = Path(env_cfg)
        else:
            candidate = root / "config/data_paths.toml"
            if candidate.exists():
                cfg_file = candidate

    raw_cfg: dict[str, Any] = {}
    if cfg_file and Path(cfg_file).exists():
        try:
            with open(cfg_file, "rb") as f:
                raw_cfg = tomllib.load(f)
            logger.debug("Loaded data paths configuration from %s", cfg_file)
        except Exception as exc:
            logger.warning("Failed to parse %s: %s. Using default paths.", cfg_file, exc)

    paths_sec = raw_cfg.get("paths", {})
    overrides = dict(paths_sec.get("overrides", {}))

    if explicit_data_str:
        return _build_external_data_paths_config(
            root=root,
            base_data=Path(explicit_data_str),
            paths_sec=paths_sec,
            overrides=overrides,
            env_lair_dir=env_lair_dir,
        )

    if env_data_dir and config_path is None and uses_canonical_repo:
        return _build_external_data_paths_config(
            root=root,
            base_data=Path(env_data_dir),
            paths_sec=paths_sec,
            overrides=overrides,
            env_lair_dir=env_lair_dir,
        )

    if config_path is None and (
        is_store_path(root)
        or (
            is_cscs_environment()
            and bool(env_scratch)
            and uses_canonical_repo
            and not (root / "data").exists()
        )
    ):
        return _build_external_data_paths_config(
            root=root,
            base_data=resolve_default_cscs_data_dir(),
            paths_sec=paths_sec,
            overrides=overrides,
            env_lair_dir=env_lair_dir,
        )

    def _resolve(rel_or_abs: str) -> Path:
        p = Path(rel_or_abs)
        resolved = p if p.is_absolute() else (root / p).resolve()
        return validate_no_store_io(resolved)

    resolved_lair_cfg = (
        validate_no_store_io(Path(env_lair_dir).resolve())
        if env_lair_dir
        else _resolve(str(paths_sec.get("lair_dir", "data/lair")))
    )

    return DataPathsConfig(
        repo_root=root,
        data_root=_resolve(str(paths_sec.get("data_root", "data"))),
        raw_dir=_resolve(str(paths_sec.get("raw_dir", "data/raw"))),
        preprocessed_dir=_resolve(str(paths_sec.get("preprocessed_dir", "data/preprocessed"))),
        pseudobulk_dir=_resolve(str(paths_sec.get("pseudobulk_dir", "data/pseudobulk"))),
        manual_download_dir=_resolve(str(paths_sec.get("manual_download_dir", "data/manual_download"))),
        dataset_papers_dir=_resolve(str(paths_sec.get("dataset_papers_dir", "dataset_papers"))),
        scratch_dir=_resolve(str(paths_sec.get("scratch_dir", "scratch"))),
        reference_h5ad=_resolve(str(paths_sec.get("reference_h5ad", "data/reference.h5ad"))),
        ensembl_dir=_resolve(str(paths_sec.get("ensembl_dir", "data/ensembl"))),
        lair_dir=resolved_lair_cfg,
        results_dir=_resolve(str(paths_sec.get("results_dir", "data/results"))),
        output_dir=_resolve(str(paths_sec.get("output_dir", "data/output"))),
        reports_dir=_resolve(str(paths_sec.get("reports_dir", "data/reports"))),
        tmp_dir=_resolve(str(paths_sec.get("tmp_dir", "scratch/tmp"))),
        default_ensembl_release=int(paths_sec.get("default_ensembl_release", 111)),
        default_species=str(paths_sec.get("default_species", "human")),
        preprocessed_template=str(paths_sec.get("preprocessed_template", "{dataset_id}.h5ad")),
        pseudobulk_template=str(paths_sec.get("pseudobulk_template", "{dataset_id}.parquet")),
        raw_dataset_template=str(paths_sec.get("raw_dataset_template", "{dataset_id}")),
        overrides=overrides,
    )


def get_data_root(repo_root: Path | None = None, data_dir: Maybe[Path] = Nothing) -> Path:
    """Return the canonical base data directory."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.data_root


def get_lair_dir(repo_root: Path | None = None, data_dir: Maybe[Path] = Nothing) -> Path:
    """Return the canonical Datalair directory."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.lair_dir


def get_manual_download_dir(repo_root: Path | None = None, data_dir: Maybe[Path] = Nothing) -> Path:
    """Return the canonical local directory for manually downloaded datasets."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.manual_download_dir


def get_ensembl_dir(repo_root: Path | None = None, data_dir: Maybe[Path] = Nothing) -> Path:
    """Return the canonical local directory for Ensembl GTF files and indexes."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.ensembl_dir


def get_preprocessed_h5ad_path(
    dataset_id: str,
    repo_root: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> Path:
    """Return the canonical target path for caching a dataset as H5AD."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    filename = cfg.preprocessed_template.format(dataset_id=dataset_id)
    return cfg.preprocessed_dir / filename


def get_pseudobulk_dir(repo_root: Maybe[Path] = Nothing) -> Path:
    """Return the canonical target directory for caching empirical pseudobulk parquets."""
    match repo_root:
        case Some(root_path):
            cfg = get_data_paths(repo_root=root_path)
        case _:
            cfg = get_data_paths()
    return validate_no_store_io(cfg.pseudobulk_dir)


def get_pseudobulk_cache_path(
    dataset_id: str,
    cache_tag: Maybe[str] = Nothing,
    repo_root: Maybe[Path] = Nothing,
    cache_dir: Maybe[Path] = Nothing,
) -> Path:
    """Return the canonical target Parquet path for a dataset's cached empirical pseudobulk."""
    match repo_root:
        case Some(root_path):
            cfg = get_data_paths(repo_root=root_path)
        case _:
            cfg = get_data_paths()

    match cache_dir:
        case Some(explicit_dir):
            base_dir = validate_no_store_io(explicit_dir.resolve())
        case _:
            base_dir = validate_no_store_io(cfg.pseudobulk_dir)

    match cache_tag:
        case Some(tag) if len(tag.strip()) > 0:
            stem = f"{dataset_id}__{tag.strip()}"
        case _:
            stem = dataset_id

    filename = cfg.pseudobulk_template.format(dataset_id=stem)
    return validate_no_store_io(base_dir / filename)


def find_cached_pseudobulk(
    dataset_id: str,
    cache_tag: Maybe[str] = Nothing,
    repo_root: Maybe[Path] = Nothing,
    cache_dir: Maybe[Path] = Nothing,
) -> Maybe[Path]:
    """Locate an existing non-empty cached empirical pseudobulk Parquet file."""
    primary_target = get_pseudobulk_cache_path(
        dataset_id=dataset_id,
        cache_tag=cache_tag,
        repo_root=repo_root,
        cache_dir=cache_dir,
    )
    if primary_target.exists() and primary_target.is_file() and primary_target.stat().st_size > 0:
        return Some(primary_target)

    # If an explicit cache_dir was provided and missed, do not silently fall back elsewhere
    match cache_dir:
        case Some(_):
            return Nothing
        case _:
            pass

    match cache_tag:
        case Some(tag) if len(tag.strip()) > 0:
            stem = f"{dataset_id}__{tag.strip()}"
        case _:
            stem = dataset_id

    scratch_base = validate_no_store_io(resolve_default_cscs_data_dir())
    cluster_target = scratch_base / "pseudobulk" / f"{stem}.parquet"
    if cluster_target.exists() and cluster_target.is_file() and cluster_target.stat().st_size > 0:
        return Some(cluster_target)

    return Nothing


def get_raw_dataset_dir(
    dataset_id: str,
    repo_root: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> Path:
    """Return the canonical directory for raw files belonging to a dataset."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    if dataset_id in cfg.overrides:
        return _resolve_override_path(cfg.overrides[dataset_id], cfg)
    dirname = cfg.raw_dataset_template.format(dataset_id=dataset_id)
    return cfg.raw_dir / dirname


def get_scratch_dataset_dir(
    dataset_id: str,
    repo_root: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> Path:
    """Return the ephemeral scratch directory for a dataset."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.scratch_dir / dataset_id


def get_reference_h5ad_path(
    repo_root: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> Path:
    """Return the path to the merged cross-cohort reference H5AD."""
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)
    return cfg.reference_h5ad


def find_dataset_h5ad(
    dataset_id: str,
    repo_root: Path | None = None,
    data_dir: Maybe[Path] = Nothing,
) -> Maybe[Path]:
    """Find an existing H5AD file strictly at the canonical preprocessed or override path.

    Returns:
        Some(path) if a valid non-empty H5AD file exists at {preprocessed_dir}/{dataset_id}.h5ad
        (or configured override), else Nothing.
    """
    cfg = get_data_paths(repo_root=repo_root, data_dir=data_dir)

    # 1. Check override if defined
    if dataset_id in cfg.overrides:
        resolved = _resolve_override_path(cfg.overrides[dataset_id], cfg)
        if resolved.exists() and resolved.is_file() and resolved.stat().st_size > 0:
            return Some(resolved)
        is_local_repo_only = (
            not is_store_path(cfg.repo_root)
            and cfg.data_root == (cfg.repo_root / "data").resolve()
            and not os.environ.get("TME_DATA_DIR", "").strip()
            and not os.environ.get("SCRATCH", "").strip()
            and data_dir == Nothing
        )
        if is_local_repo_only:
            return Nothing

    # 2. Check strict preprocessed destination (supports repo_root, data_root, or direct preprocessed_dir)
    canonical_target = get_preprocessed_h5ad_path(dataset_id, repo_root=repo_root, data_dir=data_dir)
    if canonical_target.exists() and canonical_target.is_file() and canonical_target.stat().st_size > 0:
        return Some(canonical_target)

    if repo_root is not None:
        raw_base = Path(repo_root).resolve()
        if not is_store_path(raw_base):
            resolved_base = validate_no_store_io(raw_base)
            filename = cfg.preprocessed_template.format(dataset_id=dataset_id)
            alt_candidates = (
                (resolved_base / "preprocessed" / filename,)
                if resolved_base.name != "preprocessed"
                else (resolved_base / filename, resolved_base / "preprocessed" / filename)
            )
            for alt_target in alt_candidates:
                if alt_target.exists() and alt_target.is_file() and alt_target.stat().st_size > 0:
                    return Some(alt_target)

    # 3. Check cluster scratch storage directory directly if available
    scratch_base = validate_no_store_io(resolve_default_cscs_data_dir())
    for sub in ("preprocessed", "manual_download"):
        cluster_target = scratch_base / sub / f"{dataset_id}.h5ad"
        if cluster_target.exists() and cluster_target.is_file() and cluster_target.stat().st_size > 0:
            return Some(cluster_target)

    return Nothing
