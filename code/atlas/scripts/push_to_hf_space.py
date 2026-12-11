"""Deploy the app to a Hugging Face Space (Docker SDK).

    hf auth login                     # once; or export HF_TOKEN=hf_...
    python scripts/push_to_hf_space.py --dry-run    # list what would ship
    python scripts/push_to_hf_space.py

What ships
  * In a git repo: tracked files plus untracked files that are not ignored
    (`git ls-files --cached --others --exclude-standard`), so nothing needs
    staging first. The WORKING-TREE content is uploaded: uncommitted edits go
    live. Deploy from a clean tree if GitHub and the Space must match.
  * Outside git: the whole folder minus IGNORE.
  * assets/ is skipped when HF_ASSETS_REPO is set (the app streams figures
    from that dataset); otherwise it ships inside the Space.

The Space needs YAML front matter in its README (sdk, app_port, ...). It is
prepended to the uploaded copy only, so your GitHub README stays clean.
Files you delete locally are not deleted on the Space; remove them in the
Space's Files tab.

The first build takes a few minutes; watch the Space's "Logs" tab. Verify a
deploy against the live Space, not this script's output.
"""
import argparse
import fnmatch
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import atlas_config as C  # noqa: E402

IGNORE = [
    "_cache/*", "_cache/**", ".git/*", ".git/**", "**/__pycache__/**", "*.pyc",
    ".streamlit/secrets.toml", ".DS_Store", "**/.DS_Store", ".cache/**",
    "build/*", "build/**", "assets/*", "assets/**",      # build inputs; assets live in HF_ASSETS_REPO
]


def _ignored(path, patterns):
    return any(fnmatch.fnmatch(path, p) for p in patterns)


def candidate_files(ignore):
    """Paths (relative to ROOT) that would ship, or None outside git."""
    try:
        out = subprocess.run(
            ["git", "-C", str(ROOT), "ls-files", "--cached", "--others", "--exclude-standard"],
            check=True, capture_output=True, text=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    files = [f for f in out.splitlines() if f.strip() and (ROOT / f).is_file()]
    return [f for f in files if not _ignored(f, ignore)]


def front_matter():
    emoji = getattr(C, "PAGE_ICON", None) or "📊"
    if len(emoji) > 2 or emoji.startswith(":"):
        emoji = "📊"
    return (
        "---\n"
        f"title: {json.dumps(getattr(C, 'HF_SPACE_TITLE', C.APP_TITLE))}\n"
        f"emoji: {emoji}\n"
        "colorFrom: blue\n"
        "colorTo: gray\n"
        "sdk: docker\n"
        "app_port: 8501\n"
        "pinned: false\n"
        f"license: {getattr(C, 'HF_SPACE_LICENSE', 'mit')}\n"
        "---\n\n"
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dry-run", action="store_true", help="list files, upload nothing")
    args = ap.parse_args()

    space = C.HF_SPACE_REPO
    ignore = list(IGNORE)
    assets = getattr(C, "ASSETS_DIR", "assets").strip("/")
    if getattr(C, "HF_ASSETS_REPO", None):
        ignore += [f"{assets}/*", f"{assets}/**"]

    files = candidate_files(ignore)
    if files is None:
        files_desc = "whole folder (not a git repo) minus ignore patterns"
        listing = sorted(str(p.relative_to(ROOT)) for p in ROOT.rglob("*")
                         if p.is_file() and not _ignored(str(p.relative_to(ROOT)), ignore))
    else:
        files_desc = f"{len(files)} files from git (tracked + untracked-not-ignored)"
        listing = sorted(files)

    print(f"Space:  https://huggingface.co/spaces/{space}")
    print(f"Ships:  {files_desc}")
    if args.dry_run:
        print("\n".join("  " + f for f in listing))
        print(f"\n{len(listing)} files. Dry run; nothing uploaded.")
        return

    from huggingface_hub import HfApi, create_repo

    create_repo(space, repo_type="space", space_sdk="docker",
                private=getattr(C, "HF_SPACE_PRIVATE", False), exist_ok=True)
    api = HfApi()
    api.upload_folder(
        repo_id=space, repo_type="space", folder_path=str(ROOT),
        allow_patterns=files, ignore_patterns=ignore,
        commit_message=f"Deploy {C.APP_TITLE}")

    readme = ROOT / "README.md"
    body = readme.read_text(encoding="utf-8") if readme.exists() else f"# {C.APP_TITLE}\n"
    if not body.startswith("---"):
        body = front_matter() + body
    api.upload_file(path_or_fileobj=body.encode("utf-8"), path_in_repo="README.md",
                    repo_id=space, repo_type="space",
                    commit_message="Space config front matter")
    print(f"\nUploaded. Build log: https://huggingface.co/spaces/{space}?logs=build")


if __name__ == "__main__":
    main()
