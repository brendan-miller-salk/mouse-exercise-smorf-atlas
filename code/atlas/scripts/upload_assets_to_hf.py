"""Upload ASSETS_DIR to the Hugging Face dataset HF_ASSETS_REPO.

    python scripts/upload_assets_to_hf.py            # public dataset
    python scripts/upload_assets_to_hf.py --private  # needs HF_TOKEN on the Space

Paths are kept relative to ASSETS_DIR: assets/figures/X.png becomes
figures/X.png in the dataset, which is exactly where the app looks when the
local file is missing.

upload_large_folder is resumable (re-run after an interruption) and writes
bookkeeping into <folder>/.cache/huggingface/. If the project sits in a
cloud-synced folder (Box, Dropbox, iCloud, OneDrive), set ASSET_STAGE_DIR to a
local path: the assets are copied there first so the sync client doesn't
churn through thousands of lock files.

The script ends by comparing local and remote file counts. A matching count
is the completeness check; total size is not.
"""
import argparse
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import atlas_config as C  # noqa: E402

SKIP = {".DS_Store"}


def local_files(folder):
    return sorted(str(p.relative_to(folder)) for p in folder.rglob("*")
                  if p.is_file() and p.name not in SKIP and ".cache" not in p.parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--private", action="store_true")
    args = ap.parse_args()

    repo = getattr(C, "HF_ASSETS_REPO", None)
    if not repo:
        sys.exit("Set HF_ASSETS_REPO in atlas_config.py first.")
    src = ROOT / getattr(C, "ASSETS_DIR", "assets")
    if not src.is_dir():
        sys.exit(f"{src} does not exist.")

    stage = os.environ.get("ASSET_STAGE_DIR")
    folder = src
    if stage:
        folder = Path(stage).expanduser().resolve() / "atlas_assets"
        print(f"Copying {src} -> {folder}")
        shutil.copytree(src, folder, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns(".DS_Store", ".cache"))
    elif any(s in str(src) for s in ("CloudStorage", "Dropbox", "Mobile Documents", "OneDrive")):
        print("WARNING: assets are in a synced folder; consider ASSET_STAGE_DIR=/some/local/dir")

    from huggingface_hub import HfApi, create_repo
    create_repo(repo, repo_type="dataset", private=args.private, exist_ok=True)
    api = HfApi()
    if hasattr(api, "upload_large_folder"):          # huggingface_hub < 2
        api.upload_large_folder(repo_id=repo, repo_type="dataset", folder_path=str(folder),
                                ignore_patterns=["**/.DS_Store", ".DS_Store"], num_workers=8)
    else:                                             # huggingface_hub >= 2: upload_folder is the large-folder path
        api.upload_folder(repo_id=repo, repo_type="dataset", folder_path=str(folder), path_in_repo=".",
                          ignore_patterns=["**/.DS_Store", ".DS_Store", "**/.cache/**"],
                          commit_message="atlas assets")

    local = set(local_files(folder))
    remote = set(api.list_repo_files(repo_id=repo, repo_type="dataset"))
    missing = sorted(local - remote)
    print(f"\nlocal files: {len(local):,}   in dataset: {len(local & remote):,}")
    if missing:
        print(f"MISSING {len(missing)} (re-run to resume), e.g. {missing[:5]}")
        sys.exit(1)
    print(f"Complete: https://huggingface.co/datasets/{repo}")


if __name__ == "__main__":
    main()
