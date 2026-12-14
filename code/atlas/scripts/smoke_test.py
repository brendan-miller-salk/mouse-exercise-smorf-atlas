"""Headless smoke test: main page, a facet tick, and an entry page all render.

    python scripts/smoke_test.py
    SMOKE_ENTRY_ID=pan_059419 python scripts/smoke_test.py    # entry page of a chosen record

Uses Streamlit's AppTest (no browser). It checks that the app runs end to end
on the data and config in this folder; it does not check that the CSS looks right, and it
does not exercise a long-running server (each run is a fresh process). For
looks, open the app.
"""
import os
import sys
from pathlib import Path

from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import atlas_config as C  # noqa: E402

APP = str(ROOT / "app.py")


def check(at, what):
    at.run()
    if at.exception:
        raise SystemExit(f"FAIL {what}: {at.exception[0].message}")
    md = " ".join(m.value for m in at.markdown)
    return md


def main():
    # 1. Main page
    at = AppTest.from_file(APP, default_timeout=120)
    md = check(at, "main page")
    assert 'class="site-header"' in md, "page header missing"
    assert "class='showing-all'" in md or "class='filter-bar'" in md, "filter status line missing"
    n_boxes = len(at.sidebar.checkbox)
    print(f"ok  main page ({n_boxes} facet checkboxes, {len(at.sidebar.slider)} sliders)")

    # 2. Tick the first facet checkbox (preset before the run; see the guide
    #    for why widget interaction in AppTest is limited)
    if n_boxes:
        key = at.sidebar.checkbox[0].key
        at2 = AppTest.from_file(APP, default_timeout=120)
        at2.session_state[key] = True
        md = check(at2, f"facet {key}")
        assert "Active filters (1)" in md, "ticked facet did not register as an active filter"
        print(f"ok  facet tick ({key})")

    # 3. Entry page for the first record
    import pandas as pd
    cache = Path(os.environ.get("ATLAS_CACHE_DIR", ROOT / "_cache")) / "data.parquet"
    first = os.environ.get("SMOKE_ENTRY_ID") or (str(pd.read_parquet(cache)[C.ID_COLUMN].iloc[0]) if cache.exists() else None)
    if first is None:
        print("skip entry page (no _cache/data.parquet yet)")
        return
    if getattr(C, "HASH_ENTRY_IDS", False):
        import hashlib
        first = hashlib.sha1(first.encode()).hexdigest()[:10]
    at3 = AppTest.from_file(APP, default_timeout=120)
    at3.query_params[getattr(C, "ENTRY_QUERY_PARAM", "id")] = first
    md3 = check(at3, f"entry page {first}")
    assert any(b.label.startswith("← Back") for b in at3.button), "entry page did not render"
    print(f"ok  entry page ({first}, {len(at3.radio[0].options) - 1} sections: {', '.join(at3.radio[0].options[1:])})")
    if os.environ.get("SMOKE_ENTRY_ID"):
        txt = md3 + " ".join(c.value for c in at3.caption)
        print(f"    page text mentions: {[w for w in ('Plasma', 'limma', 'abundance', 'ORBL') if w in txt]}")
    print("PASS")


if __name__ == "__main__":
    main()
