"""Atlas dashboard: a generic, config-driven Streamlit app.

Replicates the layout of the Brain Microprotein Atlas
(huggingface.co/spaces/brmiller/brain-microprotein-atlas-app):

    header banner with live metric tiles
    quick-start strip: search box + preset buttons
    sidebar: checkbox facets with cross-filtered live counts, range sliders
    active-filter chip bar
    results table with column-view presets; tick a row -> entry page
    downloads (filtered CSV / FASTA + static files)
    entry page (?id=...): sticky section picker beside the record's sections

Everything dataset-specific lives in atlas_config.py; edit that, not this.
Run from the project root:  streamlit run app.py
"""
import base64
import hashlib
import html
import io
import os
import re
import struct
import zlib
from pathlib import Path
from string import Template
from types import SimpleNamespace

import numpy as np
import pandas as pd
import streamlit as st

import atlas_config as C

ROOT = Path(__file__).resolve().parent
CONFIG_FILE = ROOT / "atlas_config.py"
CACHE_DIR = Path(os.environ.get("ATLAS_CACHE_DIR", ROOT / "_cache"))

# ── Settings (everything but DATA_FILE / ID_COLUMN is optional) ──────────────
APP_TITLE = getattr(C, "APP_TITLE", "Atlas")
NOUN, NOUN_PLURAL = getattr(C, "ITEM_NOUN", ("record", "records"))
ID_COL = C.ID_COLUMN
TITLE_COL = getattr(C, "TITLE_COLUMN", None)
SUBTITLE_COL = getattr(C, "SUBTITLE_COLUMN", None)
SEQ_COL = getattr(C, "SEQUENCE_COLUMN", None)
SPLIT = getattr(C, "SPLIT", None)
COLUMNS = getattr(C, "COLUMNS", {})
FACETS = list(getattr(C, "FACETS", []))
PRESETS = list(getattr(C, "PRESETS", []))
GROUP_BY = dict(getattr(C, "GROUP_BY", {}) or {})
ENTRY_PARAM = getattr(C, "ENTRY_QUERY_PARAM", "id")
FIGURE_WIDTH = getattr(C, "ENTRY_FIGURE_WIDTH", 1130)
ASSETS_DIR = ROOT / getattr(C, "ASSETS_DIR", "assets")
HF_ASSETS_REPO = getattr(C, "HF_ASSETS_REPO", None)
SPLIT_DOT = "_split_dot"          # display-only column holding the split's status dot
ENTRY_SHOW_ALL = "All sections"   # literal on purpose: option text is widget identity

PALETTE = {"a": "#74a2b7", "b": "#ed8651", "bg": "#1a202c", "bg_alt": "#2d3748",
           "input": "#1a212d", "text": "#1f2937", "card": "#ffffff"}
PALETTE.update(getattr(C, "COLORS", {}) or {})


# =============================================================================
# PAGE CONFIG + STYLESHEET (page config must be the first Streamlit call)
# =============================================================================
st.set_page_config(
    page_title=APP_TITLE,
    page_icon=getattr(C, "PAGE_ICON", None),
    layout="wide",
    # Filters visible on arrival. Applied on first load only; the entry page
    # renders nothing in the sidebar, so none is shown there.
    initial_sidebar_state="auto",
)


def _rgb(hex_color):
    h = hex_color.lstrip("#")[:6]
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def _mix(hex_color, other, t):
    """Blend hex_color toward `other` by fraction t (0 = unchanged)."""
    a, b = _rgb(hex_color), _rgb(other)
    return "#%02x%02x%02x" % tuple(int(round(x + (y - x) * t)) for x, y in zip(a, b))


_TOKENS = {
    "A": PALETTE["a"], "B": PALETTE["b"], "BG": PALETTE["bg"], "BG2": PALETTE["bg_alt"],
    "INPUT": PALETTE["input"], "TEXT": PALETTE["text"], "CARD": PALETTE.get("card", "#ffffff"),
    "A_RGB": ",".join(map(str, _rgb(PALETTE["a"]))),
    "B_RGB": ",".join(map(str, _rgb(PALETTE["b"]))),
    "BG_RGB": ",".join(map(str, _rgb(PALETTE["bg"]))),
    "BG2_RGB": ",".join(map(str, _rgb(PALETTE["bg_alt"]))),
    "TEXT_RGB": ",".join(map(str, _rgb(PALETTE["text"]))),
    # Light theme: text-like accents mix toward black so they read on white.
    # A_TINT/B_TINT stay white-ward: used only inside the .cmd-header banner.
    "A_DARK": _mix(PALETTE["a"], "#000000", 0.35),
    "B_DARK": _mix(PALETTE["b"], "#000000", 0.30),
    "A_TINT": _mix(PALETTE["a"], "#ffffff", 0.62),
    "B_TINT": _mix(PALETTE["b"], "#ffffff", 0.50),
    "A_PALE": _mix(PALETTE["a"], "#000000", 0.30),
    "B_PALE": _mix(PALETTE["b"], "#000000", 0.30),
    "A_MUTED": _mix(PALETTE["a"], "#000000", 0.30),
    "A_LINK": _mix(PALETTE["a"], "#000000", 0.25),
    "A_DEEP": _mix(PALETTE["a"], "#ffffff", 0.80),   # pale chip background
    "A_LIGHT": _mix(PALETTE["a"], "#ffffff", 0.90),  # hover / selected background
    "LINE": PALETTE.get("line", "#d1d5db"), "LINE_DARK": PALETTE.get("line_dark", "#9ca3af"),
    "MUTED": PALETTE.get("muted", "#4b5563"),
    "BTN_HOVER": _mix(PALETTE["input"], PALETTE["a"], 0.12),
}

# Template ($TOKEN) rather than an f-string so CSS braces need no doubling.
# A stray "*/" kills every rule after it; check comment nesting first when a
# rule won't apply.
_CSS = Template("""
<style>
@import url('https://fonts.googleapis.com/css2?family=Arimo:wght@400;600;700&display=swap');
/* Typography: plain Arial, near-black text, bold labels and headers. */
html, body, .stApp, .stApp *, .stMarkdown, .stMarkdown *, label, input, button, select, textarea {
    font-family: Arial, Arimo, Helvetica, sans-serif !important;
}
pre, code, kbd, samp, .stCode *, .id-field-mono, .entry-hero-sub, [data-testid="stCode"] * {
    font-family: "Courier New", Courier, monospace !important;
}
/* Streamlit draws its icons with an icon font; the Arial rule above must not touch them. */
[data-testid="stIconMaterial"], .material-symbols-rounded, [class*="material-symbols"],
[data-testid="stExpanderToggleIcon"], [data-testid="stExpanderToggleIcon"] *,
span[translate="no"] {
    font-family: "Material Symbols Rounded", "Material Symbols Outlined" !important;
}
.stApp p, .stApp li, .stApp label, .stMarkdown p { color: $TEXT; }
section[data-testid="stSidebar"] .stCheckbox label p,
section[data-testid="stSidebar"] .stSlider label p,
section[data-testid="stSidebar"] .stSelectbox label p,
section[data-testid="stSidebar"] .stRadio label p { font-weight: 700 !important; color: $TEXT !important; }
section[data-testid="stSidebar"] .stCheckbox label p { font-weight: 600 !important; }
.streamlit-expanderHeader p, details summary p, details summary span { font-weight: 700 !important; color: $TEXT !important; }
h1, h2, h3, h4, h5, h6, .stMarkdown strong { font-weight: 700 !important; color: $TEXT !important; }
.stCaption, .stCaption p, [data-testid="stCaptionContainer"] p { color: rgba($TEXT_RGB,0.85) !important; }

/* App gradient background */
.stApp, .stApp > header, [data-testid="stHeader"] {
    background: linear-gradient(135deg, $BG 0%, $BG2 25%, $BG 50%, $BG2 75%, $BG 100%) !important;
}

/* Always reserve the scrollbar gutter: tall images toggling the scrollbar
   otherwise resize width-stretched content in an endless shake loop. */
html, body { overflow-y: scroll !important; }
[data-testid="stAppViewContainer"], [data-testid="stMain"], section.main {
    scrollbar-gutter: stable !important;
    overflow-anchor: none !important;
}
/* Fixed-width figures shrink instead of forcing a horizontal scrollbar. */
[data-testid="stImage"] img { max-width: 100% !important; height: auto !important; }

/* Main container glass */
.main .block-container {
    background: rgba($BG_RGB, 0.82) !important;
    backdrop-filter: blur(12px) !important;
    border-radius: 16px !important;
    border: 1px solid rgba($A_RGB, 0.25) !important;
    box-shadow: 0 8px 32px rgba(0,0,0,0.08) !important;
    padding: 2rem !important;
    margin-top: 1rem !important;
}

/* Sidebar gradient */
section[data-testid="stSidebar"] > div:first-child {
    background: linear-gradient(180deg,
        rgba($BG_RGB,0.96) 0%, rgba($BG2_RGB,0.96) 50%, rgba($BG_RGB,0.96) 100%) !important;
    backdrop-filter: blur(10px) !important;
    border-right: 1px solid rgba($A_RGB,0.35) !important;
}
.sidebar-title {
    font-size: 1.05rem; font-weight: 700; color: $TEXT;
    margin-bottom: 0.7rem; padding-bottom: 0.4rem;
    border-bottom: 1px solid rgba($A_RGB,0.25);
}
.sidebar-section-header {
    font-size: 0.68rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.10em;
    color: $A_DARK !important;
    border-left: 2px solid rgba($A_RGB,0.55);
    padding: 0.1rem 0 0.1rem 0.55rem; margin: 0.9rem 0 0.45rem 0; display: block;
}
.facet-sublabel {
    font-size: 0.78rem; font-weight: 600; color: rgba($TEXT_RGB,0.9);
    margin: 0.35rem 0 0.15rem 0;
}

/* Glass cards (reusable) */
.glass-card {
    background: $CARD !important;
    backdrop-filter: blur(14px) !important;
    border: 1px solid rgba(0,0,0,0.08) !important;
    border-radius: 14px !important;
    padding: 1.1rem 1.3rem !important;
    box-shadow: 0 4px 18px rgba(0,0,0,0.06) !important;
    margin-bottom: 0.6rem !important;
}
.glass-card-section {
    background: rgba($TEXT_RGB,0.03) !important;
    backdrop-filter: blur(10px) !important;
    border: 1px solid rgba($A_RGB,0.18) !important;
    border-radius: 12px !important;
    padding: 1rem 1.2rem !important;
    margin-bottom: 0.75rem !important;
}

/* Entry-page label/value grid */
.id-section-header {
    font-size: 0.95rem; font-weight: 600;
    margin-bottom: 0.6rem; padding-bottom: 0.35rem;
    border-bottom: 1px solid rgba($A_RGB,0.22);
    color: rgba($TEXT_RGB,0.92) !important;
}
.id-field-label {
    font-size: 0.72rem; text-transform: uppercase; letter-spacing: 0.06em;
    color: rgba($TEXT_RGB,0.9) !important; margin-bottom: 0.15rem;
}
.id-field-value {
    font-size: 1.05rem; font-weight: 600; color: $TEXT !important;
    margin-bottom: 0.7rem; overflow-wrap: anywhere;
}
.id-field-value.id-field-mono { font-size: 0.82rem; }
.id-field-value a {
    color: $A !important; text-decoration: none !important;
    border-bottom: 1px dotted rgba($A_RGB,0.6);
}
.id-field-value a:hover { color: $TEXT !important; }

/* Command-center header */
.cmd-header {
    background: linear-gradient(135deg, $A 0%, $B 100%);
    border-radius: 14px; padding: 1.2rem 1.6rem 1rem 1.6rem; margin-bottom: 1rem;
    box-shadow: 0 6px 24px rgba(0,0,0,0.25); position: relative; overflow: hidden;
}
.cmd-header::before {
    content: ''; position: absolute; inset: 0;
    background: radial-gradient(ellipse at 20% 50%, rgba(255,255,255,0.12) 0%, transparent 70%);
    pointer-events: none;
}
.cmd-top {
    display: flex; justify-content: space-between; align-items: baseline;
    margin-bottom: 0.8rem; position: relative; gap: 1rem;
}
.cmd-title {
    font-size: 1.45rem; font-weight: 700; color: #ffffff !important;
    margin: 0; letter-spacing: -0.01em;
}
.cmd-subtitle {
    font-size: 0.78rem; color: rgba(255,255,255,0.65) !important;
    text-align: right; line-height: 1.4;
}
.cmd-metrics { display: grid; gap: 0.55rem; position: relative; }
@media (max-width: 900px) {
    .cmd-metrics { grid-template-columns: repeat(3, 1fr) !important; }
    .cmd-top { flex-direction: column; }
    .cmd-subtitle { text-align: left; }
}
.cmd-stat {
    background: rgba(0,0,0,0.18); backdrop-filter: blur(12px);
    border: 1px solid rgba(255,255,255,0.12); border-radius: 10px;
    padding: 0.6rem 0.5rem; text-align: center;
    transition: background 0.2s, transform 0.2s, box-shadow 0.2s;
}
.cmd-stat:hover {
    background: rgba(0,0,0,0.28); transform: translateY(-2px);
    box-shadow: 0 0 14px rgba($A_RGB,0.30), 0 4px 12px rgba(0,0,0,0.3);
}
.cmd-stat .stat-label {
    font-size: 0.65rem; text-transform: uppercase; letter-spacing: 0.06em;
    color: rgba(255,255,255,0.6); margin-bottom: 0.2rem;
}
.cmd-stat .stat-val { font-size: 1.45rem; font-weight: 700; color: #ffffff; line-height: 1.1; }
.cmd-stat .stat-sub { font-size: 0.62rem; color: rgba(255,255,255,0.45); margin-top: 0.1rem; }
.cmd-stat.st-total .stat-val {
    background: linear-gradient(135deg, $A_TINT, $B_TINT);
    -webkit-background-clip: text; -webkit-text-fill-color: transparent; background-clip: text;
}
.cmd-stat.st-a { border-color: rgba($A_RGB,0.45); }
.cmd-stat.st-a .stat-val { color: $A_TINT; }
.cmd-stat.st-b { border-color: rgba($B_RGB,0.45); }
.cmd-stat.st-b .stat-val { color: $B_TINT; }
.cmd-stat.st-a:hover { box-shadow: 0 0 20px rgba($A_RGB,0.55), 0 4px 12px rgba(0,0,0,0.3) !important; }
.cmd-stat.st-b:hover { box-shadow: 0 0 20px rgba($B_RGB,0.55), 0 4px 12px rgba(0,0,0,0.3) !important; }

/* Quick-start strip (dashed sandbox around search + presets) */
div[data-testid="stVerticalBlockBorderWrapper"]:has(.hero-sandbox-marker) {
    background: linear-gradient(135deg, rgba($A_RGB,0.16), rgba($B_RGB,0.07)) !important;
    border: 1.5px dashed rgba($A_RGB,0.7) !important;
    border-radius: 14px !important;
    padding: 0.8rem 1.15rem 0.55rem !important;
    box-shadow: 0 2px 16px rgba(0,0,0,0.06) !important;
    margin-bottom: 0.8rem !important;
}
.hero-sandbox-marker {
    font-size: 0.78rem; font-weight: 700; letter-spacing: 0.05em;
    text-transform: uppercase; color: $A_MUTED; margin-bottom: 0.25rem;
}

/* Significance colours (entry-page values) */
.sig-up   { color: #2f855a !important; font-weight: 600; }
.sig-down { color: #c53030 !important; font-weight: 600; }
.sig-ns   { color: rgba($TEXT_RGB,0.9) !important; }
.sig-yes  { color: #2f855a !important; font-weight: 600; }
.sig-na   { color: rgba($TEXT_RGB,0.9) !important; }

/* Split badges */
.badge-a, .badge-b {
    display: inline-block; color: #fff !important; padding: 2px 10px;
    border-radius: 12px; font-size: 0.78rem; font-weight: 600;
}
.badge-a { background: $A; }
.badge-b { background: $B; }

/* ═══ Entry page ═══════════════════════════════════════════════════════════
   Section picker = a radio, restyled as a sticky nav. It is NOT a list of
   <a href="#sec-..."> anchors: the huggingface.co wrapper embeds the app in a
   cross-origin iframe sized to the app's full height, so the page that
   scrolls is the parent document and in-iframe fragment links cannot move
   it. Re-rendering the chosen section needs no scrolling anywhere.
   Stick the element container that follows the marker (the radio), not the
   column: a sticky box as tall as its parent has nowhere to travel. */
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"] {
    position: sticky; top: 3.5rem; z-index: 5;
    background: rgba($BG_RGB,0.95); backdrop-filter: blur(10px);
    border: 1px solid rgba($A_RGB,0.18); border-radius: 12px; padding: 0.6rem 0.5rem;
}
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"]
    [role="radiogroup"] > label {
    display: block; padding: 0.30rem 0.55rem; margin-bottom: 0.1rem;
    border-left: 2px solid transparent; border-radius: 0 6px 6px 0;
    transition: background 0.12s ease, border-color 0.12s ease;
}
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"]
    [role="radiogroup"] > label:hover {
    background: rgba($A_RGB,0.16); border-left-color: $A;
}
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"]
    [role="radiogroup"] > label:has(input:checked) {
    background: rgba($A_RGB,0.20); border-left-color: $B;
}
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"]
    [role="radiogroup"] > label p {
    font-size: 0.86rem !important; font-weight: 600 !important;
    color: rgba($TEXT_RGB,0.9) !important;
}
.entry-section { scroll-margin-top: 4.5rem; }
.entry-tail { min-height: 75vh; pointer-events: none; }

.entry-hero {
    background: rgba($TEXT_RGB,0.03); backdrop-filter: blur(14px);
    border: 1px solid rgba($A_RGB,0.25); border-left: 3px solid $B;
    border-radius: 12px; padding: 0.9rem 1.2rem 1rem 1.2rem; margin-bottom: 0.75rem;
}
.entry-hero.is-a { border-left-color: $A; }
.entry-hero-title {
    display: flex; align-items: center; gap: 0.7rem; flex-wrap: wrap; margin-bottom: 0.15rem;
}
.entry-hero-title .entry-title {
    font-size: 1.6rem; font-weight: 700; color: $TEXT !important; line-height: 1.2;
}
.entry-hero-sub {
    font-family: monospace; font-size: 0.82rem;
    color: rgba($TEXT_RGB,0.9) !important; margin-bottom: 0.8rem;
}
.entry-facts { display: flex; flex-wrap: wrap; gap: 0.4rem 2.2rem; }
.entry-facts > div { min-width: 7rem; }

/* Download buttons: accent gradient */
.stDownloadButton > button {
    background: linear-gradient(135deg, $A, $B) !important;
    color: #fff !important; border: none !important; border-radius: 10px !important;
    font-weight: 600 !important; padding: 0.55rem 1.2rem !important;
    transition: all 0.3s ease !important;
}
.stDownloadButton > button:hover {
    background: linear-gradient(135deg, $B, $A) !important;
    transform: translateY(-2px) !important;
    box-shadow: 0 6px 18px rgba($B_RGB,0.35) !important;
}
.dl-label {
    font-size: 0.8rem; font-weight: 600; color: $A_MUTED;
    text-transform: uppercase; letter-spacing: 0.05em; margin-bottom: 0.4rem;
}
.dl-tag {
    background: $A_DEEP; color: $A_DARK; font-size: 0.7rem; font-weight: 700;
    padding: 2px 6px; border-radius: 4px; letter-spacing: 0.04em;
}
.dl-name { font-size: 0.85rem; }
.dl-desc, .dl-size { font-size: 0.75rem; color: $A_MUTED; }

/* Expanders, metrics, dataframe: glass */
.streamlit-expanderHeader {
    background: rgba($TEXT_RGB,0.04) !important; backdrop-filter: blur(10px) !important;
    border: 1px solid rgba($A_RGB,0.2) !important; border-radius: 10px !important;
}
.streamlit-expanderContent {
    background: rgba($TEXT_RGB,0.02) !important; backdrop-filter: blur(10px) !important;
    border: 1px solid rgba($A_RGB,0.15) !important; border-radius: 0 0 10px 10px !important;
}
[data-testid="metric-container"] {
    background: rgba($TEXT_RGB,0.03) !important; backdrop-filter: blur(8px) !important;
    border: 1px solid rgba($A_RGB,0.18) !important; border-radius: 10px !important;
}
.stDataFrame {
    background: $CARD !important; backdrop-filter: blur(10px) !important;
    border-radius: 12px !important; border: 1px solid rgba($A_RGB,0.18) !important;
}

/* Signpost above the table: the row-select box is the grid's only in-place
   control (cell clicks do nothing), and unlabelled it reads as "select". */
.open-hint {
    display: flex; align-items: center; gap: 0.6rem;
    background: rgba($B_RGB,0.10); border: 1px solid rgba($B_RGB,0.40);
    border-radius: 10px; padding: 0.5rem 0.9rem; margin: 0.2rem 0 0.5rem 0;
    font-size: 0.88rem; color: rgba($TEXT_RGB,0.88) !important;
}
.open-hint-arrow { color: $B; font-size: 1rem; line-height: 1; }
.open-hint strong { color: $TEXT !important; }
.detail-panel {
    background: rgba($TEXT_RGB,0.03); backdrop-filter: blur(14px);
    border: 1px solid rgba($A_RGB,0.18); border-top: 1px solid rgba($A_RGB,0.35);
    border-radius: 0 0 12px 12px; padding: 1rem 1.2rem 0.8rem 1.2rem;
    margin-top: -1rem; margin-bottom: 1rem; position: relative;
}
.detail-panel::before {
    content: ''; position: absolute; top: 0; left: 5%; right: 5%; height: 1px;
    background: linear-gradient(90deg, transparent, rgba($A_RGB,0.5), transparent);
}
.detail-prompt {
    text-align: center; padding: 0.6rem 0; font-size: 0.85rem;
    color: rgba($TEXT_RGB,0.9); font-style: italic;
}

/* Inputs and buttons: $INPUT surface, $TEXT ink */
.stTextInput > div > div > input, .stNumberInput input,
input[type="number"], input[type="text"] {
    background: $INPUT !important; color: $TEXT !important;
    border: 1px solid rgba($A_RGB,0.45) !important; border-radius: 8px !important;
}
.stMultiSelect > div > div {
    background: $INPUT !important; border: 1px solid rgba($A_RGB,0.45) !important;
    border-radius: 8px !important;
}
.stButton > button {
    background: $INPUT !important; color: $TEXT !important;
    border: 1px solid rgba($A_RGB,0.45) !important; border-radius: 8px !important;
    transition: all 0.3s ease !important;
}
.stButton > button:hover {
    background: $BTN_HOVER !important; border: 1px solid $A !important;
    transform: translateY(-1px) !important; box-shadow: 0 4px 12px rgba($A_RGB,0.25) !important;
}
/* Active preset (type="primary") */
.stButton > button[kind="primary"] {
    border: 1px solid $B !important;
    box-shadow: 0 0 0 1px rgba($B_RGB,0.45), 0 4px 12px rgba($B_RGB,0.20) !important;
}

/* Transparent layout blocks */
.element-container, div[data-testid="stVerticalBlock"],
div[data-testid="stHorizontalBlock"], section[data-testid="stSidebar"] > div {
    background: transparent !important;
}

.legend-container {
    background: rgba($BG_RGB,0.75) !important; border-radius: 12px !important;
    padding: 0.9rem !important; margin-top: 0.8rem !important;
    border: 1px solid rgba($A_RGB,0.3) !important; backdrop-filter: blur(8px) !important;
}

/* Tabs */
[data-baseweb="tab-list"] {
    background: rgba($TEXT_RGB,0.04) !important; border-radius: 10px !important;
    padding: 4px !important; gap: 4px !important; border: 1px solid rgba($A_RGB,0.25) !important;
}
[data-baseweb="tab"] {
    background: transparent !important; color: rgba($TEXT_RGB,0.9) !important;
    border-radius: 8px !important; font-size: 0.92rem !important; font-weight: 600 !important;
    letter-spacing: 0.02em !important; padding: 0.5rem 1.6rem !important;
    border: 1px solid transparent !important; transition: all 0.2s ease !important;
}
[data-baseweb="tab"]:hover {
    background: rgba($A_RGB,0.15) !important; color: rgba($TEXT_RGB,0.9) !important;
    border-color: rgba($A_RGB,0.3) !important;
}
[aria-selected="true"][data-baseweb="tab"] {
    background: linear-gradient(135deg, rgba($A_RGB,0.30), rgba($B_RGB,0.20)) !important;
    color: $TEXT !important; border-color: rgba($A_RGB,0.5) !important;
    box-shadow: 0 2px 8px rgba(0,0,0,0.08) !important;
}
[data-baseweb="tab-highlight"], [data-baseweb="tab-border"] { display: none !important; }

/* Active-filter bar */
.filter-bar {
    display: flex; flex-wrap: wrap; align-items: center; gap: 0.4rem;
    background: rgba($BG2_RGB,0.7); border: 1px solid rgba($A_RGB,0.22);
    border-radius: 12px; padding: 0.55rem 0.8rem; margin: -0.3rem 0 0.55rem 0;
}
.filter-bar-title {
    font-size: 0.7rem; text-transform: uppercase; letter-spacing: 0.07em; font-weight: 700;
    color: $A_DARK; margin-right: 0.25rem;
}
.filter-bar-count { margin-left: auto; margin-right: 0; color: rgba($TEXT_RGB,0.9); }
.filter-chip {
    display: inline-flex; align-items: stretch; overflow: hidden; border-radius: 999px;
    border: 1px solid rgba($A_RGB,0.4); font-size: 0.76rem; line-height: 1.6;
}
.filter-chip-key {
    background: rgba($A_RGB,0.15); color: $A_DARK !important; padding: 0 8px; font-weight: 600;
}
.filter-chip-val {
    background: rgba($B_RGB,0.16); color: $B_DARK !important; padding: 0 9px; font-weight: 600;
}
.filter-bar-none { font-size: 0.8rem; color: rgba($TEXT_RGB,0.9); font-style: italic; }
/* ── Flat theme (simple, high contrast) ─────────────────
   Overrides everything above: solid surfaces, no gradients, no blur, no
   translucent text. Page = $BG, surfaces = $CARD, borders = $LINE,
   secondary text = $MUTED, one accent ($A) and one neutral ($B). */
.stApp, .stApp > header, [data-testid="stHeader"] { background: $BG !important; }
.main .block-container {
    background: transparent !important; border: none !important;
    box-shadow: none !important; backdrop-filter: none !important;
}
section[data-testid="stSidebar"] > div:first-child {
    background: $CARD !important; backdrop-filter: none !important;
}
section[data-testid="stSidebar"] { border-right: 1px solid $LINE !important; }
*, *::before, *::after { backdrop-filter: none !important; }
.glass-card, .glass-card-section, .entry-hero, .detail-panel,
[data-testid="metric-container"], .streamlit-expanderHeader, .streamlit-expanderContent,
[data-testid="stExpander"] details, .filter-bar, .stDataFrame,
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"],
div[data-testid="stVerticalBlockBorderWrapper"]:has(.hero-sandbox-marker) {
    background: $CARD !important; border: 1px solid $LINE !important;
    box-shadow: none !important;
}
[data-testid="stExpander"] details summary:hover { background: $A_LIGHT !important; }
.entry-hero { border-left: 4px solid $B !important; }
.entry-hero.is-a { border-left-color: $A !important; }
.detail-panel::before, .cmd-header::before { display: none !important; }
/* banner: solid accent, white type */
.cmd-header { background: $A !important; box-shadow: none !important; }
.cmd-title { color: #ffffff !important; }
.cmd-subtitle { color: rgba(255,255,255,0.88) !important; }
.cmd-stat, .cmd-stat:hover {
    background: rgba(255,255,255,0.10) !important; border: 1px solid rgba(255,255,255,0.22) !important;
    box-shadow: none !important; transform: none !important;
}
.cmd-stat .stat-label { color: rgba(255,255,255,0.85) !important; font-weight: 700 !important; }
.cmd-stat .stat-sub { color: rgba(255,255,255,0.80) !important; }
.cmd-stat .stat-val, .cmd-stat.st-a .stat-val, .cmd-stat.st-b .stat-val, .cmd-stat.st-total .stat-val {
    color: #ffffff !important; -webkit-text-fill-color: #ffffff !important; background: none !important;
}
/* text */
.stCaption, .stCaption p, [data-testid="stCaptionContainer"] p,
.id-field-label, .entry-hero-sub, .dl-desc, .dl-size, .filter-bar-count, .detail-prompt,
.facet-sublabel { color: $MUTED !important; }
.id-field-label { font-weight: 700 !important; }
[data-testid="stCaptionContainer"] { opacity: 1 !important; }   /* Streamlit dims captions to 0.6 */
.id-field-value a, a { color: $A !important; }
.hero-sandbox-marker, .dl-label, .filter-bar-title, .sidebar-section-header { color: $A !important; }
.sidebar-section-header { border-left-color: $A !important; }
/* buttons and chips */
.stButton > button {
    background: $CARD !important; color: $TEXT !important; border: 1px solid $LINE_DARK !important;
    box-shadow: none !important; font-weight: 600 !important;
}
.stButton > button:hover { background: $A_LIGHT !important; border-color: $A !important; color: $A !important; }
.stDownloadButton > button, .stDownloadButton > button:hover {
    background: $A !important; color: #ffffff !important; box-shadow: none !important; transform: none !important;
}
.open-hint { background: $A_LIGHT !important; border: 1px solid $LINE !important; color: $TEXT !important; }
.open-hint-arrow { color: $A !important; }
.filter-chip-key { background: $A_LIGHT !important; color: $A !important; }
.filter-chip-val { background: #f3f4f6 !important; color: $TEXT !important; }
.dl-tag { background: $A_LIGHT !important; color: $A !important; }
.badge-a { background: $A !important; } .badge-b { background: $B !important; }
/* ── Layout: plain header, plain sections, sentence-case labels ── */
.main .block-container { padding-top: 2.2rem !important; }
.site-header { margin: 0 0 1.1rem; padding-bottom: 1rem; border-bottom: 1px solid $LINE; }
h1.site-title { font-size: 28px !important; font-weight: 700 !important; color: $TEXT !important;
    margin: 0 0 0.35rem !important; padding: 0 !important; line-height: 1.2 !important; }
.site-subtitle { font-size: 15px; color: $MUTED !important; margin: 0 0 0.6rem !important; }
.site-counts { font-size: 15px; color: $TEXT !important; margin: 0 !important;
    display: flex; flex-wrap: wrap; gap: 0.25rem 1.6rem; }
.site-count strong { font-weight: 700; }
.search-anchor { display: none; }
.st-key-hero_search input { font-size: 17px !important; height: 50px !important; }
.st-key-hero_search [data-baseweb="input"] { border: 1px solid $LINE_DARK !important; border-radius: 8px !important; }
.table-hint { font-size: 16px; font-weight: 700; color: $TEXT !important; margin: 0.4rem 0 0.4rem !important; }
.showing-all { color: $MUTED !important; font-size: 14px; margin: 0.1rem 0 0.8rem !important; }
.id-field-label, .filter-bar-title, .dl-label, .sidebar-section-header, .hero-sandbox-marker,
.facet-sublabel, .stat-label { text-transform: none !important; letter-spacing: 0 !important; }
.filter-bar-title, .dl-label { font-size: 14px !important; }
.facet-sublabel { font-size: 13px !important; font-weight: 700 !important; color: $MUTED !important; }
/* sections */
.id-section-header { font-size: 19px !important; font-weight: 700 !important; color: $TEXT !important;
    text-transform: none !important; letter-spacing: 0 !important;
    border-bottom: 1px solid $LINE; padding-bottom: 0.4rem; margin: 1.9rem 0 0.7rem !important; }
.kv-section { margin: 0 0 0.6rem; }
.kv-grid { display: grid; gap: 0 2.2rem; }
.kv-row { display: grid; grid-template-columns: 11rem minmax(0, 1fr); gap: 0.8rem; align-items: baseline;
    padding: 0.4rem 0; border-bottom: 1px solid #eceef1; }
.id-field-label { font-size: 14px !important; font-weight: 600 !important; color: $MUTED !important; margin: 0 !important; }
.id-field-value { font-size: 15px !important; font-weight: 400 !important; color: $TEXT !important;
    overflow-wrap: anywhere; }
.id-field-value.id-field-mono { font-size: 14px !important; }
/* entry header: no card, no stripe */
.entry-hero, .entry-hero.is-a { background: transparent !important; border: none !important;
    padding: 0 !important; margin: 0 0 0.4rem !important; box-shadow: none !important; }
.entry-hero-title .entry-title { font-size: 30px !important; font-weight: 700 !important; }
.entry-hero-sub { font-size: 14px !important; color: $MUTED !important; margin: 0.2rem 0 1rem !important; }
.entry-facts { gap: 0.6rem 2.4rem !important; padding: 0.8rem 0; border-top: 1px solid $LINE;
    border-bottom: 1px solid $LINE; }
.entry-facts .id-field-label { font-size: 13px !important; }
.entry-facts .id-field-value { font-size: 16px !important; font-weight: 600 !important; }
[data-testid="stElementContainer"]:has(.entry-nav-anchor) + [data-testid="stElementContainer"] label p {
    white-space: nowrap !important; }
/* sidebar: section names bold, options regular */
section[data-testid="stSidebar"] details summary p { font-size: 15px !important; font-weight: 700 !important; }
section[data-testid="stSidebar"] .stCheckbox label p { font-size: 14px !important; font-weight: 400 !important; }
/* download buttons: white label on navy */
.stDownloadButton button p, .stDownloadButton button * { color: #ffffff !important; }
/* sequences and identifiers: real monospace (beats the Arial rule on child spans) */
.stApp pre, .stApp pre *, .stApp code, .stApp code *, .stApp .id-field-mono, .stApp .entry-hero-sub {
    font-family: ui-monospace, Menlo, Consolas, "Courier New", monospace !important;
    font-variant-ligatures: none !important; }
</style>
""")
st.markdown(_CSS.substitute(_TOKENS), unsafe_allow_html=True)


# =============================================================================
# SMALL HELPERS
# =============================================================================
def esc(x):
    return html.escape(str(x))


def is_na(v):
    """True for None / NaN / NA / blank strings. Never truth-tests arrays."""
    if v is None:
        return True
    if isinstance(v, str):
        return not v.strip()
    if isinstance(v, (list, tuple, np.ndarray)):
        return len(v) == 0
    try:
        return bool(pd.isna(v))
    except (TypeError, ValueError):
        return False


def label_of(col):
    return COLUMNS.get(col, {}).get("label", col)


def fmt_value(col, v):
    """Entry-page HTML for one value, using the column's COLUMNS metadata."""
    if is_na(v):
        return "—"
    m = COLUMNS.get(col, {})
    kind = m.get("kind", "text")
    if kind == "link":
        shown = m.get("display_text") or v
        if m.get("display_text") and "(" in m["display_text"]:   # regex, as st.column_config.LinkColumn uses it
            hit = re.search(m["display_text"], str(v))
            shown = hit.group(1) if hit else v
        return (f'<a href="{html.escape(str(v), quote=True)}" target="_blank" rel="noopener">'
                f'{esc(shown)}</a>')
    if kind == "check" or isinstance(v, (bool, np.bool_)):
        return "Yes" if bool(v) else "No"
    if isinstance(v, (list, tuple, np.ndarray)):
        text = ", ".join(map(str, v))
    elif m.get("format") and isinstance(v, (int, float, np.number)):
        try:
            text = m["format"] % v
        except (TypeError, ValueError):
            text = str(v)
    else:
        text = str(v)
    unit = m.get("unit")
    return esc(text) + (f" {esc(unit)}" if unit else "")


def _as_mask(x, index):
    """Coerce a config lambda's output to a boolean Series on `index`."""
    if isinstance(x, pd.Series):
        return x.reindex(index).fillna(False).astype(bool)
    return pd.Series(np.asarray(x, dtype=bool), index=index)


def split_mask(df):
    if not SPLIT or SPLIT["column"] not in df.columns:
        return pd.Series(False, index=df.index)
    a = SPLIT["a_value"]
    a = [str(x) for x in a] if isinstance(a, (list, tuple, set)) else [str(a)]
    return df[SPLIT["column"]].astype(str).isin(a)


def _row_is_a(row):
    return bool(SPLIT) and bool(split_mask(row.to_frame().T).iloc[0])


class _RowFormat(dict):
    """format_map helper: unknown or empty fields become ''."""
    def __missing__(self, key):
        return ""


def _fill(template, row):
    vals = {k: ("" if is_na(v) else v) for k, v in row.items()}
    return str(template).format_map(_RowFormat(vals))


# =============================================================================
# DATA LOADING (parquet disk cache keyed on file fingerprints)
# =============================================================================
def _read_table(path):
    name = path.name.lower()
    if name.endswith(".parquet"):
        return pd.read_parquet(path)
    sep = "\t" if (".tsv" in name or ".txt" in name) else ","
    return pd.read_csv(path, sep=sep, low_memory=False)   # .gz/.zip/.bz2 inferred


def _fingerprint():
    """mtime+size of every input, plus this script and the config.

    Passed INTO the cached loader as an argument, so the in-memory cache
    invalidates too. (st.cache_data only hashes a function's own code and
    args; edits to helpers it calls, or to files it reads, are invisible.)
    """
    paths = [ROOT / C.DATA_FILE] + [ROOT / p for p in getattr(C, "EXTRA_DATA_FILES", [])]
    paths += [CONFIG_FILE, Path(__file__)]
    parts = []
    for p in paths:
        if p.exists():
            s = p.stat()
            parts.append(f"{p.name}:{s.st_mtime_ns}:{s.st_size}")
    return "|".join(parts)


# cache_resource, not cache_data: cache_data unpickles a fresh copy of the
# whole frame on every rerun (~25 MB). Nothing mutates the returned frame
# (filters slice it; the table copies the page it shows), so one shared
# object is safe. Keep it that way: never assign into `df` downstream.
@st.cache_resource(show_spinner=False, max_entries=2)
def load_data(fp):
    pq, fpf = CACHE_DIR / "data.parquet", CACHE_DIR / "data.fingerprint"
    try:
        if pq.exists() and fpf.exists() and fpf.read_text() == fp:
            return pd.read_parquet(pq).copy()
    except Exception:
        pass
    df = _read_table(ROOT / C.DATA_FILE)
    prepare = getattr(C, "prepare", None)
    if prepare:
        df = prepare(df)
    df = df.reset_index(drop=True)
    df[ID_COL] = df[ID_COL].astype(str)
    # One consolidating copy: prepare()'s column assignments leave the frame in hundreds of blocks,
    # and every slice of a fragmented frame paid to reorganise it (2026-11-24 profile).
    df = df.copy()
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        df.to_parquet(pq, index=False)
        fpf.write_text(fp)
    except Exception:
        pass   # a column parquet can't store just means no disk cache
    return df


def entry_id(value):
    s = str(value)
    if getattr(C, "HASH_ENTRY_IDS", False):
        return hashlib.sha1(s.encode("utf-8")).hexdigest()[:10]
    return s


@st.cache_resource(show_spinner=False, max_entries=2)
def _entry_index(_df, fp):
    """entry id -> row label, over the UNFILTERED frame, so a shared link
    opens whatever filters the recipient has set. `_df` is excluded from the
    cache key; `fp` is what invalidates it."""
    return {entry_id(v): i for i, v in zip(_df.index, _df[ID_COL])}


# =============================================================================
# REMOTE ASSETS (local folder first, then a Hugging Face dataset)
# =============================================================================
# HF stores files on Xet: a plain .../resolve/main/<file> URL handed to the
# browser (st.image(url)) can 403. hf_hub_download fetches server-side into a
# disk cache, and the local path is what st.image gets.
# No listing of the dataset first: listing its ~50,000 files took ~10 s, on the
# first entry page after every boot (2026-11-24). A missing file is one failed
# request, and the None is cached like a path.
@st.cache_resource(show_spinner=False, max_entries=4096)
def _download_asset(rel):
    if not HF_ASSETS_REPO:
        return None
    try:
        from huggingface_hub import hf_hub_download
        return hf_hub_download(repo_id=HF_ASSETS_REPO, repo_type="dataset", filename=rel)
    except Exception:
        return None


def asset_path(rel):
    """Local path for an asset (downloading it if needed), or None."""
    if not rel:
        return None
    local = ASSETS_DIR / rel
    if local.is_file():
        return str(local)
    return _download_asset(rel)


def asset_exists(rel):
    """Local stat, else fetch (the entry page shows what exists, so it is fetched anyway)."""
    return asset_path(rel) is not None


# ── Figures with their height reserved before they load ──────────────────────
# An <img> the browser hasn't sized yet is 0px tall, so everything below it
# jumps when it arrives, seconds late on the Space where figures stream from
# the dataset. Reading the size server-side lets a fixed-height container hold
# the space.
@st.cache_data(show_spinner=False)
def _png_size(path):
    try:
        with open(path, "rb") as fh:
            head = fh.read(24)
    except OSError:
        return None
    if len(head) < 24 or head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    w, h = struct.unpack(">II", head[16:24])
    return (int(w), int(h)) if w and h else None


_MEDIABOX_RE = re.compile(
    rb"/MediaBox\s*\[\s*([\d.+-]+)\s+([\d.+-]+)\s+([\d.+-]+)\s+([\d.+-]+)\s*\]")


def _mediabox(blob):
    m = _MEDIABOX_RE.search(blob)
    if not m:
        return None
    try:
        x0, y0, x1, y1 = (float(v) for v in m.groups())
    except ValueError:
        return None
    w, h = abs(x1 - x0), abs(y1 - y0)
    return (w, h) if w and h else None


@st.cache_data(show_spinner=False)
def _pdf_size(path):
    """First-page size from /MediaBox. matplotlib hides it inside compressed
    object streams, so inflate each stream and search that too."""
    try:
        with open(path, "rb") as fh:
            data = fh.read()
    except OSError:
        return None
    if not data.startswith(b"%PDF"):
        return None
    size = _mediabox(data)
    if size:
        return size
    for m in re.finditer(rb"stream\r?\n", data):
        end = data.find(b"endstream", m.end())
        if end < 0:
            continue
        try:
            size = _mediabox(zlib.decompress(data[m.end():end]))
        except zlib.error:
            continue
        if size:
            return size
    return None


@st.cache_resource(show_spinner=False, max_entries=256)
def _fitted_png(path, width):
    """The PNG as st.image would send it (bilinear down to `width`), computed once: st.image
    re-resized the 2160 px cartoons on every view (~0.17 s each, 2026-11-24)."""
    from PIL import Image
    im = Image.open(path)
    if im.width <= width:
        with open(path, "rb") as fh:
            return fh.read()
    im = im.resize((width, int(1.0 * im.height * width / im.width)), resample=Image.BILINEAR)
    buf = io.BytesIO()
    im.save(buf, format="PNG")
    return buf.getvalue()


def image_reserved(path, width=FIGURE_WIDTH):
    size = _png_size(path) if isinstance(path, str) else None
    if not size:
        st.image(path, width=width)
        return
    height = int(round(width * size[1] / size[0])) + 8   # +8: no inner scrollbar
    with st.container(height=height, border=False):
        st.image(_fitted_png(path, width), width=width)


def pdf_reserved(path, width=FIGURE_WIDTH, fallback_height=420):
    size = _pdf_size(path) if isinstance(path, str) else None
    height = int(round(width * size[1] / size[0])) if size else fallback_height
    try:
        with open(path, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode()
    except OSError as e:
        st.warning(f"Could not display PDF: {e}")
        return
    with st.container(height=height + 8, border=False):
        st.markdown(
            f'<iframe src="data:application/pdf;base64,{b64}" width="100%" height="{height}px" '
            'style="border:none; border-radius:8px;"></iframe>',
            unsafe_allow_html=True,
        )


def show_asset(path):
    if str(path).lower().endswith(".pdf"):
        pdf_reserved(path)
    else:
        image_reserved(path)


# =============================================================================
# FILTER-STATE PERSISTENCE ACROSS THE ENTRY PAGE
# =============================================================================
# Streamlit drops the state of any widget that did not render on a rerun, and
# the entry page returns before the sidebar draws. Without a shadow copy,
# opening a record clears every filter and "Back" lands on an unfiltered
# table. The shadow is a plain (non-widget) key, so nothing culls it.
#
# Culled widgets are READ from the shadow (stored_value) and passed as their
# `value=`, never written back into session_state: assigning the key of a
# widget that also passes value= triggers Streamlit's "default value but also
# set via the Session State API" warning. Only widgets created without a
# default (search box, group-by) are restored by assignment.
#
# Not recoverable: the table's column sort (st.dataframe never reports it) and
# scroll position.
_SHADOW = "_filter_state_shadow"
_TABLE_KEYS = ("table_view", "table_sort", "table_dir", "table_page")   # validated where they render
_PERSIST_EXTRA = ("hero_search",) + _TABLE_KEYS
_RESTORE_BY_ASSIGNMENT = ("hero_search", "f_group_by") + _TABLE_KEYS


def stored_value(key, default=None):
    if key in st.session_state:
        return st.session_state[key]
    return (st.session_state.get(_SHADOW) or {}).get(key, default)


def _snapshot_filter_state():
    shadow = dict(st.session_state.get(_SHADOW) or {})
    shadow.update({k: st.session_state[k] for k in st.session_state
                   if isinstance(k, str) and (k.startswith("f_") or k in _PERSIST_EXTRA)})
    st.session_state[_SHADOW] = shadow


def _restore_filter_state():
    """Must run before the widgets instantiate (assigning a key after its
    widget exists on the same run raises). Fills culled keys only."""
    saved = st.session_state.get(_SHADOW) or {}
    valid = {"f_group_by": ["None"] + list(GROUP_BY)}
    for k in _RESTORE_BY_ASSIGNMENT:
        if k in saved and k not in st.session_state:
            if k in valid and saved[k] not in valid[k]:
                continue
            st.session_state[k] = saved[k]


# =============================================================================
# FACETS (checkbox / range / flags) — cross-filtered live counts
# =============================================================================
# A widget's identity includes its LABEL. The live count lives in the label,
# so every recount mints a "new" widget that falls back to its default; that
# default is therefore seeded from the stored value (value=stored_value(k)).
# Without it, each click elsewhere silently unticks every other facet.
def _fkey(f, value=None):
    return f"f_{f['key']}" if value is None else f"f_{f['key']}__{value}"


def _values(series, sep=None):
    s = series.dropna().astype(str)
    if sep:
        s = s.str.split(sep, regex=False).explode().str.strip()
    return s[s != ""]


@st.cache_resource(show_spinner=False, max_entries=64)
def _tokens(_df, col, sep, fp):
    """_values over the FULL frame, once: one row per (row label, value).
    Facet counts and masks then select rows by index instead of re-splitting
    the column on every rerun (the split/explode was ~40% of a rerun)."""
    return _values(_df[col], sep)


# Counting runs on boolean arrays over the FULL frame, never on sliced frames: drawing each facet
# against its own filtered copy of the 132-column table was ~2/3 of every click on the Space
# (2026-11-24). Each piece below is computed once per data fingerprint.
@st.cache_resource(show_spinner=False, max_entries=64)
def _token_codes(_df, col, sep, fp):
    """_tokens as integers: (row position of each token, value code, values, value -> code), so a
    facet's counts under a row mask are one np.bincount."""
    t = _tokens(_df, col, sep, fp)
    codes, uniques = pd.factorize(t.to_numpy(), sort=False)
    values = [str(u) for u in uniques]
    return _df.index.get_indexer(t.index), codes, values, {v: i for i, v in enumerate(values)}


@st.cache_resource(show_spinner=False, max_entries=4)
def _row_masks(_df, fp):
    """Each flags option as a boolean array (config flags are row-wise), each range column as
    floats, and the search text: SEARCH_COLUMNS lower-cased and joined by \\x1f, which no query
    contains, so a match never spans two columns."""
    out = {}
    for f in FACETS:
        if f["kind"] == "flags":
            for lab, fn in f["options"]:
                out[(f["key"], lab)] = _as_mask(fn(_df), _df.index).to_numpy(dtype=bool)
        elif f["kind"] == "range" and f.get("column") in _df.columns:
            out[(f["key"], None)] = pd.to_numeric(_df[f["column"]], errors="coerce").to_numpy(dtype=float)
    text = None
    for c in getattr(C, "SEARCH_COLUMNS", [ID_COL]):
        if c in _df.columns:
            s = _df[c].fillna("").astype(str)
            text = s if text is None else text + "\x1f" + s
    out[("_search", None)] = (text if text is not None else pd.Series("", index=_df.index)).str.lower()
    return out


@st.cache_resource(show_spinner=False, max_entries=4)
def _hidden(_df, fp):
    """Rows the config keeps out of every count (HIDDEN_ROWS), or None. They show only while a facet in
    HIDDEN_REVEALED_BY has a selection or a search is typed; entry pages reach them always."""
    fn = getattr(C, "HIDDEN_ROWS", None)
    if fn is None:
        return None
    m = _as_mask(fn(_df), _df.index).to_numpy(dtype=bool)
    return m if m.any() else None


@st.cache_resource(show_spinner=False, max_entries=4)
def _visible(_df, fp):
    """The frame without the hidden rows, sliced once (the default view, like `df` when nothing is hidden)."""
    h = _hidden(_df, fp)
    return _df if h is None else _df[~h]


@st.cache_resource(show_spinner=False, max_entries=32)
def _preset_mask(_df, label, fp):
    """An example view over the FULL frame (so "Primary in every tissue" means all runs, whatever
    the search keeps)."""
    return _as_mask(dict(PRESETS)[label](_df), _df.index).to_numpy(dtype=bool)


@st.cache_resource(show_spinner=False)
def _facet_domains(_df, fp):
    """Stable value lists / slider bounds from the FULL data. A facet renders
    its whole domain, zero counts included: a box that vanished when its count
    hit 0 could not be ticked again without clearing the filters that hid it."""
    out = {}
    for f in FACETS:
        col = f.get("column")
        if f["kind"] == "checkbox" and col in _df.columns:
            out[f["key"]] = ([str(v) for v in f["order"]] if f.get("order")
                             else _values(_df[col], f.get("sep")).value_counts().index.tolist())
        elif f["kind"] == "range" and col in _df.columns:
            v = pd.to_numeric(_df[col], errors="coerce").dropna()
            if v.empty or v.min() == v.max():
                continue
            if (v % 1 == 0).all():
                out[f["key"]] = (int(v.min()), int(v.max()))
            else:
                d = 10 ** f.get("decimals", 2)
                out[f["key"]] = (float(np.floor(v.min() * d) / d), float(np.ceil(v.max() * d) / d))
    return out


def _clamp(r, bounds):
    try:
        lo, hi = r
    except (TypeError, ValueError):
        return bounds
    cast = int if isinstance(bounds[0], int) else float
    lo, hi = cast(max(lo, bounds[0])), cast(min(hi, bounds[1]))
    return (lo, hi) if lo <= hi else bounds


def _selection(f, domains):
    kind = f["kind"]
    if kind == "checkbox":
        return [v for v in domains.get(f["key"], []) if stored_value(_fkey(f, v), False)]
    if kind == "flags":
        return [lab for lab, _fn in f["options"] if stored_value(_fkey(f, lab), False)]
    if kind == "range":
        b = domains.get(f["key"])
        if not b:
            return None
        lo, hi = _clamp(stored_value(_fkey(f), b), b)
        return None if (lo <= b[0] and hi >= b[1]) else (lo, hi)
    return None


def _in_range(v, lo, hi, keep_missing):
    with np.errstate(invalid="ignore"):
        m = (v >= lo) & (v <= hi)
    return (m | np.isnan(v)) if keep_missing else m


def _facet_mask(f, sel, df, rm, tc=None):
    """Boolean array over the FULL frame for one facet's selection; None = not filtering.
    `rm`: _row_masks(); `tc`: _token_codes() of a checkbox facet's column."""
    if not sel:
        return None
    kind = f["kind"]
    if kind == "checkbox":
        pos, codes, _values_, code_of = tc
        want = np.isin(codes, [code_of[v] for v in sel if v in code_of])
        m = np.zeros(len(df), dtype=bool)
        m[pos[want]] = True
        return m & df[f["column"]].notna().to_numpy()
    if kind == "flags":
        m = np.zeros(len(df), dtype=bool)
        for lab, _fn in f["options"]:
            if lab in sel:
                m |= rm[(f["key"], lab)]
        return m
    if kind == "range":
        return _in_range(rm[(f["key"], None)], sel[0], sel[1], f.get("keep_missing", True))
    return None


def _chip(f, sel):
    if f["kind"] == "range":
        unit = f.get("unit", "")
        return (f["label"], f"{sel[0]:g}–{sel[1]:g}{unit}")
    labels = f.get("labels", {})
    return (f["label"], ", ".join(str(labels.get(v, v)) for v in sel))


def _render_facet(f, keep, domains, rm, tc=None):
    """Draw one facet; its counts are over `keep`, the rows every OTHER filter keeps (a boolean
    array over the full frame)."""
    kind = f["kind"]
    if kind == "range":
        b = domains.get(f["key"])
        if not b:
            return
        k = _fkey(f)
        cur = _clamp(stored_value(k, b), b)
        st.slider(f["label"], min_value=b[0], max_value=b[1], value=cur,
                  step=f.get("step"), key=k, help=f.get("help"))
        lo, hi = _clamp(stored_value(k, b), b)
        n = _in_range(rm[(f["key"], None)], lo, hi, f.get("keep_missing", True)) & keep
        st.caption(f"→ {int(n.sum()):,} {NOUN_PLURAL} in range")
        return
    # Help as a caption, not on the first box: the first box must not change
    # parameters between runs (identity again).
    if f.get("help"):
        st.caption(f["help"])
    if kind == "checkbox":
        pos, codes, values, _code_of = tc
        counts = dict(zip(values, np.bincount(codes[keep[pos]], minlength=len(values))))
        labels = f.get("labels", {})
        for v in domains.get(f["key"], []):
            k = _fkey(f, v)
            st.checkbox(f"{labels.get(v, v)} ({int(counts.get(v, 0)):,})", key=k,
                        value=bool(stored_value(k, False)))
    elif kind == "flags":
        for lab, _fn in f["options"]:
            k = _fkey(f, lab)
            n = int((rm[(f["key"], lab)] & keep).sum())
            st.checkbox(f"{lab} ({n:,})", key=k, value=bool(stored_value(k, False)))


def _render_sidebar(df, search, preset, fp):
    """All filters. Returns (filtered_df, active_chips, group_by_column)."""
    st.markdown('<div class="sidebar-title">Filters</div>', unsafe_allow_html=True)

    chips = []
    rm = _row_masks(df, fp)
    base = np.ones(len(df), dtype=bool)
    if search:
        base &= rm[("_search", None)].str.contains(search.lower(), regex=False).to_numpy(dtype=bool)
        chips.append(("Search", search))
    if preset in dict(PRESETS):
        base &= _preset_mask(df, preset, fp)
        chips.append(("Quick view", preset))

    # Cross-filter engine: every facet becomes a mask BEFORE any widget draws
    # (session_state already holds this rerun's values). Each facet is then
    # drawn against narrow(skip=itself), so ticking a box updates the counts
    # in every OTHER facet, above and below it, never its own.
    domains = _facet_domains(df, fp)
    masks, usable, missing, tcodes = {}, [], [], {}
    for f in FACETS:
        if f["kind"] in ("checkbox", "range") and f.get("column") not in df.columns:
            missing.append(f.get("column"))
            continue
        usable.append(f)
        if f["kind"] == "checkbox":
            tcodes[f["key"]] = _token_codes(df, f["column"], f.get("sep"), fp)
        sel = _selection(f, domains)
        m = _facet_mask(f, sel, df, rm, tcodes.get(f["key"]))
        if m is not None:
            masks[f["key"]] = m
            chips.append(_chip(f, sel))

    # Hidden rows (HIDDEN_ROWS) act as one more mask, with no chip, until a revealing facet or a search is
    # active. A revealing facet's own counts ignore it, so its boxes count the rows that ticking would show.
    hidden = _hidden(df, fp)
    reveal = set(getattr(C, "HIDDEN_REVEALED_BY", ()))
    if hidden is not None and not search and not any(k in masks for k in reveal):
        masks["_hidden"] = ~hidden

    def narrow(skip=None):
        m = base.copy()
        for k, mk in masks.items():
            if k != skip and not (k == "_hidden" and skip in reveal):
                m &= mk
        return m

    keep = narrow()
    # Unfiltered: the shared frame itself (or its cached visible part), no copy (nothing downstream assigns
    # into it).
    if keep.all():
        filtered = df
    elif list(masks) == ["_hidden"] and base.all():
        filtered = _visible(df, fp)
    else:
        filtered = df[keep]

    sections = {}
    for f in usable:
        sections.setdefault(f.get("section", f["label"]), []).append(f)
    for name, fs in sections.items():
        with st.expander(name, expanded=False):
            for f in fs:
                if len(fs) > 1 and f["kind"] != "range":
                    st.markdown(f'<div class="facet-sublabel">{esc(f["label"])}</div>',
                                unsafe_allow_html=True)
                _render_facet(f, narrow(skip=f["key"]), domains, rm, tcodes.get(f["key"]))
    if missing:
        st.caption(f"Config: column(s) {', '.join(map(str, missing))} not in the data; "
                   "those facets are skipped.")

    group_col = None
    if GROUP_BY:
        with st.expander("Group by", expanded=False):
            choice = st.selectbox(
                "Group by", options=["None"] + list(GROUP_BY), key="f_group_by",
                help="Rows sharing this value are grouped together, with a per-group "
                     "count above the table.")
        if choice != "None" and GROUP_BY[choice] in filtered.columns:
            group_col = GROUP_BY[choice]
            chips.append(("Grouped by", choice))

    repo = getattr(C, "REPO_URL", None)
    if repo:
        st.markdown(
            f"<div style='margin-top:0.6rem; font-size:0.8rem;'><a href='{html.escape(repo, quote=True)}' "
            f"target='_blank' style='color:{_TOKENS['A_DARK']}; text-decoration:none;'>"
            "Source repository</a></div>", unsafe_allow_html=True)
    return filtered, chips, group_col


# =============================================================================
# MAIN PAGE PIECES
# =============================================================================
def _render_quick_start(df):
    st.markdown('<div class="search-anchor"></div>', unsafe_allow_html=True)
    search = st.text_input(
        f"Search {NOUN_PLURAL}", key="hero_search",
        placeholder=getattr(C, "SEARCH_PLACEHOLDER", f"Search {NOUN_PLURAL}…"),
        label_visibility="collapsed")
    preset = None
    if PRESETS:
        preset = st.pills("Example views", [label for label, _fn in PRESETS], selection_mode="single",
                          key="quick_preset", label_visibility="collapsed")
    return (search or "").strip(), preset


def _fmt_metric(v):
    if isinstance(v, (int, np.integer)):
        return f"{int(v):,}"
    if isinstance(v, (float, np.floating)):
        return "—" if np.isnan(v) else f"{v:,.2f}"
    return esc(v)


def _render_header(slot, filtered):
    counts = []
    for m in getattr(C, "METRICS", []):
        try:
            val = m["value"](filtered)
        except Exception:
            val = "—"
        counts.append(f'<span class="site-count"><strong>{_fmt_metric(val)}</strong> {esc(m["label"])}</span>')
    subtitle = " ".join(esc(x) for x in getattr(C, "SUBTITLE_LINES", []))
    slot.markdown(
        f'<div class="site-header"><h1 class="site-title">{esc(APP_TITLE)}</h1>'
        f'<p class="site-subtitle">{subtitle}</p>'
        f'<p class="site-counts">{"".join(counts)}</p></div>',
        unsafe_allow_html=True)


def _render_active_filter_bar(chips, shown, total):
    if chips:
        chip_html = "".join(
            f"<span class='filter-chip'><span class='filter-chip-key'>{esc(k)}</span>"
            f"<span class='filter-chip-val'>{esc(v)}</span></span>" for k, v in chips)
        st.markdown(
            f"<div class='filter-bar'><span class='filter-bar-title'>Active filters ({len(chips)})</span>"
            f"{chip_html}<span class='filter-bar-title filter-bar-count'>"
            f"{shown:,} of {total:,} shown</span></div>", unsafe_allow_html=True)
    else:
        st.markdown(f"<p class='showing-all'>Showing all {total:,} {esc(NOUN_PLURAL)}.</p>",
                    unsafe_allow_html=True)
    cap = getattr(C, "BASELINE_CAPTION", None)
    if cap:
        st.caption(cap.format(total=total, noun=NOUN, noun_plural=NOUN_PLURAL))


# Sorting returns row labels and touches only the key columns: sort_values on the frame copied all
# 132 columns on every click (2026-11-24). Only the page on screen is materialised.
def _grouped(filtered, idx, group_col):
    if group_col:
        idx = filtered[group_col].loc[idx].sort_values(kind="mergesort", na_position="last").index
    return idx


def _default_order(filtered, group_col=None):
    """Row labels of `filtered` in DEFAULT_SORT order, then stably grouped."""
    sort = [(c, a) for c, a in getattr(C, "DEFAULT_SORT", []) if c in filtered.columns]
    idx = filtered.index
    if sort:
        keys = [c for c, _ in sort]
        idx = filtered[keys].sort_values(keys, ascending=[a for _, a in sort], na_position="last",
                                         kind="mergesort").index
    return _grouped(filtered, idx, group_col)


def _sorted_by(filtered, col, descending, group_col=None):
    """Row labels sorted on one column across ALL filtered rows; ties keep the default order and
    blanks go last either way."""
    idx = _default_order(filtered)
    s = filtered[col].loc[idx]
    if pd.api.types.is_bool_dtype(s) or pd.api.types.is_numeric_dtype(s):
        key = s.astype(float)
        blank = key.isna().to_numpy()
    else:
        key = s.fillna("").astype(str).str.lower()
        blank = (key == "").to_numpy()
    idx = key[~blank].sort_values(ascending=not descending, kind="mergesort").index.append(key.index[blank])
    return _grouped(filtered, idx, group_col)


def _column_config():
    cc = st.column_config
    cfg = {}
    if SPLIT and SPLIT.get("table_column", True):
        cfg[SPLIT_DOT] = cc.TextColumn(
            SPLIT.get("column_label", "Class"), width="small",
            help=f'{SPLIT.get("a_dot", "🔵")} {SPLIT["a_label"]}  ·  '
                 f'{SPLIT.get("b_dot", "🟠")} {SPLIT["b_label"]}')
    for col, m in COLUMNS.items():
        label, help_, kind = m.get("label", col), m.get("description"), m.get("kind", "text")
        if kind == "number":
            cfg[col] = cc.NumberColumn(label, help=help_, format=m.get("format"))
        elif kind == "link":
            cfg[col] = cc.LinkColumn(label, help=help_, display_text=m.get("display_text"))
        elif kind == "check":
            cfg[col] = cc.CheckboxColumn(label, help=help_)
        else:
            cfg[col] = cc.TextColumn(label, help=help_, max_chars=m.get("max_chars"),
                                     pinned=bool(m.get("pinned")) or None)
    return cfg


TABLE_PAGE_ROWS = int(getattr(C, "TABLE_PAGE_ROWS", 1000) or 0)   # 0: one page, every row
_SORT_DEFAULT = "__default__"
_TABLE_DIRS = ["Descending", "Ascending"]


@st.fragment
def _render_results_table(filtered, group_col):
    """Fragment: switching the column view, the sort or the page reruns only this block.

    Only one page goes to the browser: all 27,088 rows were 1.6-4.4 MB on the wire per
    row-changing click (2026-11-24). Sort by therefore sorts server-side across every page."""
    views = getattr(C, "COLUMN_VIEWS", None) or {"All columns": None}
    names = list(views)
    if st.session_state.get("table_view") not in names:
        st.session_state["table_view"] = names[0]
    choice = st.segmented_control(
        "Column view", options=names, key="table_view",
        help="Switch between curated column sets instead of scrolling sideways. "
             "Pinned identity columns appear in every view.") or names[0]

    has_dot = bool(SPLIT) and SPLIT.get("table_column", True)
    hide = set(getattr(C, "TABLE_HIDE", []) or [])
    pinned = [c for c in getattr(C, "PINNED_COLUMNS", []) if c in filtered.columns and c not in hide]
    cols = views.get(choice)
    if cols is None:
        # TABLE_ALL_EXCLUDE: columns only their own views show (e.g. wide per-tissue blocks)
        skip = hide | set(getattr(C, "TABLE_ALL_EXCLUDE", []) or [])
        rest = [c for c in filtered.columns if c not in pinned and c not in skip and not str(c).startswith("_")]
    else:
        rest = [c for c in cols if c in filtered.columns and c not in pinned and c not in hide]
    data_cols = pinned + rest
    order = ([SPLIT_DOT] if has_dot else []) + data_cols

    with st.expander("Explain the columns", expanded=False):
        # columns sharing one description (a per-tissue block) get one line
        groups = {}
        for c in order:
            d = COLUMNS.get(c, {}).get("description")
            if d:
                groups.setdefault(d, []).append(c)
        lines = [f"- **{label_of(cs[0]) if len(cs) == 1 else label_of(cs[0]) + ' … ' + label_of(cs[-1])}** — {d}"
                 for d, cs in groups.items()]
        st.markdown("\n".join(lines) or "No column descriptions for this view.")

    # As in the brain microprotein atlas: one scrollable table; the tick box at the start of a
    # row opens that entry in place (st.dataframe links always open a new tab).
    hint = getattr(C, "TABLE_HINT", None)
    if hint:
        st.markdown(f"<p class='table-hint'>{esc(hint)}</p>", unsafe_allow_html=True)

    n = len(filtered)
    per = TABLE_PAGE_ROWS if TABLE_PAGE_ROWS > 0 else max(n, 1)
    pages = max(1, -(-n // per))
    sort_opts = [_SORT_DEFAULT] + data_cols
    # Keys are assigned before their widgets exist (no value=/index=), so a stale value is reset here.
    if st.session_state.get("table_sort") not in sort_opts:
        st.session_state["table_sort"] = _SORT_DEFAULT
    if st.session_state.get("table_dir") not in _TABLE_DIRS:
        st.session_state["table_dir"] = _TABLE_DIRS[0]
    c1, c2, c3 = st.columns([3, 2, 3], vertical_alignment="bottom")
    sort_col = c1.selectbox(
        "Sort by", sort_opts, key="table_sort",
        format_func=lambda c: "Default order" if c == _SORT_DEFAULT else label_of(c),
        help="Sorts every row the filters keep, across all pages. Clicking a column header sorts "
             "only the rows on screen.")
    direction = c2.radio("Direction", _TABLE_DIRS, key="table_dir", horizontal=True,
                         disabled=sort_col == _SORT_DEFAULT)
    # New rows or a new sort start again at page 1.
    sig = (n, filtered[ID_COL].iat[0] if n else "", filtered[ID_COL].iat[-1] if n else "",
           sort_col, direction, group_col)
    page = st.session_state.get("table_page")
    if st.session_state.get("_table_sig") != sig or not isinstance(page, int) or not 1 <= page <= pages:
        st.session_state["_table_sig"] = sig
        st.session_state["table_page"] = 1
    page = 1
    if pages > 1:
        page = c3.selectbox("Rows", list(range(1, pages + 1)), key="table_page",
                            format_func=lambda p: f"{(p - 1) * per + 1:,}–{min(p * per, n):,} of {n:,}")

    idx = (_default_order(filtered, group_col) if sort_col == _SORT_DEFAULT
           else _sorted_by(filtered, sort_col, direction == "Descending", group_col))
    labels = idx[(page - 1) * per:page * per]
    # Only the columns on screen go to the browser (all ~70 were ~34 MB per page load), and long
    # text (sequences) is cut to what the column shows; the full values stay in downloads/entries.
    shown = filtered.loc[labels, data_cols].copy()
    if has_dot:
        shown.insert(0, SPLIT_DOT, np.where(
            split_mask(filtered.loc[labels]), f'{SPLIT.get("a_dot", "🔵")} {SPLIT["a_label"]}',
            f'{SPLIT.get("b_dot", "🟠")} {SPLIT["b_label"]}'))
    for c, nch in (getattr(C, "TABLE_TRIM", {}) or {}).items():
        if c in shown.columns:
            shown[c] = [v if len(v) <= nch else v[:nch] + "…" for v in shown[c].astype(str)]
    if pages > 1:
        st.caption(f"{per:,} rows per page. A column header sorts only the rows on screen; "
                   f"Sort by sorts all {n:,}.")
    sel = st.dataframe(shown, width="stretch", hide_index=True, height=560,
                       on_select="rerun", selection_mode="single-row",
                       # Nonce-suffixed: returning from an entry bumps it, so the table comes
                       # back without the stale selection (which would reopen that entry).
                       key=f"results_table_{st.session_state.get('_table_nonce', 0)}",
                       column_order=order, column_config=_column_config())
    # Fragment reruns skip main(), whose snapshot would miss a view, sort or page set here.
    _snapshot_filter_state()
    rows = sel.selection.rows if sel else []
    if rows:
        st.query_params[ENTRY_PARAM] = entry_id(filtered.at[labels[int(rows[0])], ID_COL])
        st.rerun(scope="app")   # a fragment's own rerun never reaches main()'s router


def to_fasta(df):
    if not SEQ_COL or SEQ_COL not in df.columns:
        return ""
    header_fn = getattr(C, "fasta_header", None)
    lines = []
    for _, r in df.iterrows():
        seq = r.get(SEQ_COL)
        if is_na(seq):
            continue
        if header_fn:
            head = header_fn(r)
        else:
            parts = [str(r[ID_COL])] + ([str(r[TITLE_COL])] if TITLE_COL and not is_na(r.get(TITLE_COL)) else [])
            head = "|".join(parts)
        seq = str(seq).strip()
        lines.append(">" + head)
        lines += [seq[i:i + 60] for i in range(0, len(seq), 60)]
    return "\n".join(lines) + ("\n" if lines else "")


# cache_resource for the byte caches below: cache_data would hand back a fresh
# copy of every file (MBs each) on every rerun.
@st.cache_resource(show_spinner=False)
def _read_bytes(path_str, fp):
    p = Path(path_str)
    return p.read_bytes() if p.is_file() else None


def _fmt_size(p):
    if not p.is_file():
        return ""
    n = float(p.stat().st_size)
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024:
            return f"{n:.0f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


# `_view` is a zero-argument callable that builds the sorted frame: a cache hit never calls it, so
# a ready download costs no full-table sort or copy per rerun.
@st.cache_resource(show_spinner=False, max_entries=6)
def _export_csv(view_key, fp, _view):
    """CSV of the current view; cached per distinct filtered result (0.5 s and ~24 MB each)."""
    v = _view()
    return v[[c for c in v.columns if not str(c).startswith("_")]].to_csv(index=False)


@st.cache_resource(show_spinner=False, max_entries=6)
def _export_fasta(view_key, fp, _view):
    return to_fasta(_view())


def _prepare_downloads(view_key):
    st.session_state["_dl_ready"] = view_key


def _render_downloads(filtered, group_col, fp):
    slug = re.sub(r"[^a-z0-9]+", "_", APP_TITLE.lower()).strip("_") or "atlas"
    view_key = hashlib.sha1(("\n".join(filtered[ID_COL].astype(str)) + f"\n#{group_col}").encode()).hexdigest()

    def view():   # rows in the table's default order
        return filtered.loc[_default_order(filtered, group_col)]

    with st.expander("Downloads", expanded=False):
        st.markdown('<div class="dl-label">Current view</div>', unsafe_allow_html=True)
        c1, c2, _ = st.columns([2, 2, 3])
        # Built on request, not on every rerun: an expander's body runs even
        # while collapsed, so building here cost ~1 s of server time per click
        # on the Space. The files stay ready until the filtered rows change.
        if st.session_state.get("_dl_ready") != view_key:
            c1.button(f"Prepare current view — {len(filtered):,} rows", key="dl_prepare",
                      on_click=_prepare_downloads, args=(view_key,),
                      use_container_width=True,
                      help="Builds the CSV table" + (" and FASTA sequences" if SEQ_COL else "")
                           + " of the rows the filters keep.")
        else:
            c1.download_button(
                f"Table (.csv) — {len(filtered):,} rows", data=_export_csv(view_key, fp, view),
                file_name=f"{slug}_filtered_{len(filtered)}.csv", mime="text/csv",
                use_container_width=True, key="dl_csv", on_click="ignore")
            if SEQ_COL:
                fasta = _export_fasta(view_key, fp, view)
                n = fasta.count(">")
                c2.download_button(
                    f"Sequences (.fasta) — {n:,} entries", data=fasta,
                    file_name=f"{slug}_filtered_{n}.fasta", mime="text/plain",
                    use_container_width=True, disabled=n == 0, key="dl_fasta",
                    on_click="ignore")

        static = getattr(C, "STATIC_DOWNLOADS", [])
        if not static:
            return
        st.divider()
        st.markdown('<div class="dl-label">Full dataset</div>', unsafe_allow_html=True)
        for i, item in enumerate(static):
            path = ROOT / item["path"] if item.get("path") else None
            name = item.get("name") or (path.name if path else item.get("url", ""))
            t, nm, sz, btn = st.columns([1, 5, 1, 1])
            t.markdown(f'<span class="dl-tag">{esc(item.get("tag", "FILE"))}</span>',
                       unsafe_allow_html=True)
            nm.markdown(f'<span class="dl-name">{esc(name)}</span>  \n'
                        f'<span class="dl-desc">{esc(item.get("description", ""))}</span>',
                        unsafe_allow_html=True)
            if path is not None:
                sz.markdown(f'<span class="dl-size">{_fmt_size(path)}</span>', unsafe_allow_html=True)
                data = _read_bytes(str(path), fp)
                btn.download_button("Download", data=data or b"", file_name=path.name,
                                    mime=item.get("mime", "application/octet-stream"),
                                    use_container_width=True, disabled=data is None,
                                    key=f"dl_static_{i}", on_click="ignore")
            else:
                btn.link_button("Open", item["url"], use_container_width=True)


# =============================================================================
# ENTRY PAGE
# =============================================================================
def kv_section(title, fields, ncols=2):
    """One section: a heading, then label/value rows in `ncols` columns.
    fields: (label_html, value_html[, css_class])."""
    cells = "".join(
        f'<div class="kv-row"><div class="id-field-label">{f[0]}</div>'
        f'<div class="id-field-value{(" " + f[2]) if len(f) > 2 and f[2] else ""}">{f[1]}</div></div>'
        for f in fields)
    st.markdown(
        f'<div class="kv-section"><div class="id-section-header">{title}</div>'
        f'<div class="kv-grid" style="grid-template-columns: repeat({ncols}, minmax(0, 1fr));">'
        f'{cells}</div></div>', unsafe_allow_html=True)


def section_header(title):
    st.markdown(f'<div class="id-section-header">{esc(title)}</div>', unsafe_allow_html=True)


def plot(fig, height=None):
    """Render a plotly figure with the light theme: transparent on the card,
    text in PALETTE["text"], faint black gridlines."""
    text_rgb = ",".join(map(str, _rgb(PALETTE["text"])))
    fig.update_layout(
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family="Arial, Arimo, Helvetica, sans-serif", color=f"rgba({text_rgb},0.85)"),
        margin=dict(l=50, r=20, t=30, b=40), colorway=[PALETTE["a"], PALETTE["b"]])
    fig.update_xaxes(gridcolor="rgba(0,0,0,0.08)", zerolinecolor="rgba(0,0,0,0.2)",
                     tickfont=dict(color=PALETTE.get("muted", "#4b5563")))
    fig.update_yaxes(gridcolor="rgba(0,0,0,0.08)", zerolinecolor="rgba(0,0,0,0.2)",
                     tickfont=dict(color=PALETTE.get("muted", "#4b5563")))
    if height:
        fig.update_layout(height=height)
    st.plotly_chart(fig, use_container_width=True, config={"displaylogo": False})


UI = SimpleNamespace(st=st, kv_section=kv_section, fmt=fmt_value, label=label_of,
                     header=section_header, plot=plot, image=image_reserved, pdf=pdf_reserved,
                     asset=asset_path, colors=PALETTE, is_na=is_na)


def _field_cells(cols, row):
    cells = []
    for c in cols:
        v = row.get(c)
        m = COLUMNS.get(c, {})
        cls = ["id-field-mono"] if m.get("mono") else []
        if m.get("value_class") and not is_na(v):
            try:
                extra = m["value_class"](v, row)
            except Exception:
                extra = None
            if extra:
                cls.append(extra)
        cells.append((esc(label_of(c)), fmt_value(c, v), " ".join(cls)))
    return cells


def _figure_items(s, row):
    out = []
    for item in s.get("figures", []):
        item = {"path": item} if isinstance(item, str) else item
        rel = _fill(item["path"], row)
        if asset_exists(rel):
            out.append((rel, _fill(item.get("caption", ""), row)))
    return out


def _available(s, row):
    if s.get("available"):
        try:
            return bool(s["available"](row))
        except Exception:
            return False
    kind = s["kind"]
    if kind == "fields":
        return s.get("always", False) or any(not is_na(row.get(c)) for c in s["fields"])
    if kind == "figure":
        return bool(_figure_items(s, row))
    if kind == "sequence":
        return bool(SEQ_COL) and not is_na(row.get(SEQ_COL))
    return True


def _sec_hero(s, row, eid):
    title = row.get(TITLE_COL) if TITLE_COL else None
    title = row[ID_COL] if is_na(title) else title
    sub = row.get(SUBTITLE_COL) if SUBTITLE_COL else None
    sub = row[ID_COL] if is_na(sub) else sub
    is_a = _row_is_a(row)
    badge = ""
    if SPLIT:
        badge = (f'<span class="badge-a">{esc(SPLIT["a_label"])}</span>' if is_a
                 else f'<span class="badge-b">{esc(SPLIT["b_label"])}</span>')
    facts = "".join(f'<div><div class="id-field-label">{lab}</div>'
                    f'<div class="id-field-value{(" " + cls) if cls else ""}">{val}</div></div>'
                    for lab, val, cls in _field_cells(s.get("facts", []), row))
    st.markdown(
        f'<div class="entry-hero{" is-a" if is_a else ""}"><div class="entry-hero-title">'
        f'<span class="entry-title">{esc(title)}</span>{badge}</div>'
        f'<div class="entry-hero-sub">{esc(sub)}</div>'
        f'<div class="entry-facts">{facts}</div></div>', unsafe_allow_html=True)


def _sec_figure(s, row, eid):
    for rel, caption in _figure_items(s, row):
        section_header(s.get("figure_title", s["title"]))
        if caption:
            st.caption(caption)
        path = asset_path(rel)
        if path:
            show_asset(path)
        else:
            st.warning(f"Could not fetch {rel}.")


def _sec_sequence(s, row, eid):
    seq = str(row[SEQ_COL]).strip()
    section_header(s["title"])
    st.caption(f"{len(seq):,} {s.get('unit', 'residues')}.")
    st.code("\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)), language=None)
    st.download_button("Download FASTA", data=to_fasta(row.to_frame().T),
                       file_name=f"{re.sub(r'[^A-Za-z0-9_.-]+', '_', eid)}.fasta",
                       mime="text/plain", key=f"dl_entry_fasta_{eid}")


def _render_section(s, row, eid):
    kind = s["kind"]
    if kind == "hero":
        _sec_hero(s, row, eid)
    elif kind == "fields":
        kv_section(esc(s["title"]), _field_cells(s["fields"], row), s.get("ncols", 2))
    elif kind == "figure":
        _sec_figure(s, row, eid)
    elif kind == "sequence":
        _sec_sequence(s, row, eid)
    elif kind == "custom":
        s["render"](row, UI)


def _back_to_results():
    st.session_state["_table_nonce"] = st.session_state.get("_table_nonce", 0) + 1
    st.query_params.clear()


def render_entry_page(df, key, fp):
    """Full-page record: sticky section picker (left) beside the sections."""
    label = _entry_index(df, fp).get(str(key))
    if label is None:
        st.warning(f"No {NOUN} matches `{key}`. The link may be stale.")
        if st.button("← Back to results", key="entry_back_missing"):
            _back_to_results()
            st.rerun()
        return
    row = df.loc[label]

    if st.button("← Back to results", key="entry_back"):
        _back_to_results()
        st.rerun()

    # Nav and body are built from the same filtered list, so a section hidden
    # for lack of data never leaves a dead option behind.
    sections = [s for s in getattr(C, "ENTRY_SECTIONS", []) if _available(s, row)]
    nav_col, body_col = st.columns([1, 4], gap="medium")
    with nav_col:
        # Marker only: the CSS sticks and styles the element right after it.
        st.markdown('<div class="entry-nav-anchor"></div>', unsafe_allow_html=True)
        chosen = st.radio("Section", options=[ENTRY_SHOW_ALL] + [s["title"] for s in sections],
                          key=f"entry_nav_{key}", label_visibility="collapsed")
    with body_col:
        show_all = chosen == ENTRY_SHOW_ALL
        for s in sections:
            if not show_all and s["title"] != chosen:
                continue
            st.markdown(f'<div class="entry-section" id="sec-{esc(s["key"])}"></div>',
                        unsafe_allow_html=True)
            _render_section(s, row, str(key))
        if show_all:
            st.markdown('<div class="entry-tail"></div>', unsafe_allow_html=True)


# =============================================================================
# MAIN
# =============================================================================
def main():
    header_slot = st.empty()   # filled after the filters run, with live counts
    fp = _fingerprint()
    with st.spinner(f"Loading {NOUN_PLURAL}…"):
        try:
            df = load_data(fp)
        except Exception as e:
            st.error(f"Could not load {C.DATA_FILE}: {e}")
            return
    if df.empty:
        st.error("The data file has no rows.")
        return
    if df[ID_COL].duplicated().any():
        st.warning(f"{int(df[ID_COL].duplicated().sum()):,} duplicate values in {ID_COL}; "
                   "entry links resolve to the first match.")

    # Route: ?id=<entry> takes over the page before the sidebar or table draw.
    key = st.query_params.get(ENTRY_PARAM)
    if key:
        render_entry_page(df, key, fp)
        return

    _restore_filter_state()   # before the search box and group-by instantiate
    search, preset = _render_quick_start(df)
    with st.sidebar:
        filtered, chips, group_col = _render_sidebar(df, search, preset, fp)
    _snapshot_filter_state()  # every filter widget has rendered by now

    _render_header(header_slot, filtered)
    _render_active_filter_bar(chips, len(filtered), len(_visible(df, fp)))
    if group_col:
        counts = filtered[group_col].value_counts()
        st.caption(f"Grouped by {label_of(group_col)}: "
                   + " · ".join(f"{k}: {v:,}" for k, v in counts.items()))
    _render_results_table(filtered, group_col)
    _render_downloads(filtered, group_col, fp)
    about = getattr(C, "ABOUT_MARKDOWN", None)
    if about:
        with st.expander("About this atlas and how to cite it", expanded=False):
            st.markdown(about() if callable(about) else about)


if __name__ == "__main__":
    main()
