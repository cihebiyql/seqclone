"""Verification tests for web & site/ static showcase metadata, JSON-LD, robots.txt, sitemap.xml, llms.txt, and FastAPI routes."""

from __future__ import annotations

import json
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from seqclone._version import __version__
from seqclone.server import app as server_app_mod
from seqclone.server.app import create_app

ROOT = Path(__file__).resolve().parents[1]
WEB_DIR = ROOT / "web"
PUBLIC_DIR = WEB_DIR / "public"
SITE_DIR = ROOT / "site"
LOCAL_STATIC_UI_DIR = ROOT / "src" / "seqclone" / "static_ui"
SITE_BASE = "https://cihebiyql.github.io/seqclone/"
REPO_URL = "https://github.com/cihebiyql/seqclone"

_FORBIDDEN_LEAK_RE = re.compile(
    r"(?:C:\\Users\\|D:\\work\\|/Users/|/home/|name=\"seqclone-token\"|ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9]{20,})",
    re.IGNORECASE,
)

_EXTERNAL_CDN_RE = re.compile(
    r"(?:fonts\.googleapis\.com|fonts\.gstatic\.com|cdn\.jsdelivr\.net|unpkg\.com|cdnjs\.cloudflare\.com|cdn\.tailwindcss\.com)",
    re.IGNORECASE,
)


def _read_png_info(path: Path) -> tuple[int, int, set[str]]:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid PNG signature: {path}"
    pos = 8
    chunks: set[str] = set()
    width = height = 0
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8].decode("ascii", errors="replace")
        chunks.add(ctype)
        if ctype == "IHDR":
            width, height = struct.unpack(">II", data[pos + 8 : pos + 16])
        pos += 12 + length
    return width, height, chunks


def _extract_json_ld(html_text: str) -> dict:
    m = re.search(
        r'<script\s+type="application/ld\+json">\s*(\{.*?\})\s*</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m is not None, "Missing JSON-LD script block"
    return json.loads(m.group(1))


def test_web_index_html_metadata_and_json_ld() -> None:
    html_text = (WEB_DIR / "index.html").read_text(encoding="utf-8")
    assert not _FORBIDDEN_LEAK_RE.search(html_text)
    assert "<title>" in html_text and "SeqClone" in html_text
    assert 'name="description"' in html_text
    assert 'name="robots"' in html_text
    assert f'rel="canonical" href="{SITE_BASE}"' in html_text
    for prop in ("og:type", "og:site_name", "og:title", "og:description", "og:url", "og:image"):
        assert f'property="{prop}"' in html_text
    assert f'property="og:url" content="{SITE_BASE}"' in html_text
    assert f'property="og:image" content="{SITE_BASE}og-card.png"' in html_text
    for name in ("twitter:card", "twitter:title", "twitter:description", "twitter:image"):
        assert f'name="{name}"' in html_text
    assert f'name="twitter:image" content="{SITE_BASE}og-card.png"' in html_text

    payload = _extract_json_ld(html_text)
    assert payload["@context"] == "https://schema.org"
    graph = payload["@graph"]
    by_type = {node["@type"]: node for node in graph}
    assert {"WebSite", "SoftwareApplication", "SoftwareSourceCode"} <= set(by_type)

    site_node = by_type["WebSite"]
    app_node = by_type["SoftwareApplication"]
    src_node = by_type["SoftwareSourceCode"]
    assert site_node["url"] == SITE_BASE
    assert app_node["name"] == "SeqClone"
    assert app_node["softwareVersion"] == __version__
    assert app_node["license"] == "https://opensource.org/licenses/MIT"
    assert app_node["url"] == SITE_BASE
    assert app_node["image"] == f"{SITE_BASE}og-card.png"
    assert "aggregateRating" not in app_node
    assert src_node["codeRepository"] == REPO_URL
    assert src_node["version"] == __version__


def test_site_static_showcase_metadata_json_ld_and_assets() -> None:
    assert (SITE_DIR / ".nojekyll").is_file()
    html_text = (SITE_DIR / "index.html").read_text(encoding="utf-8")
    assert not _FORBIDDEN_LEAK_RE.search(html_text)
    assert not _EXTERNAL_CDN_RE.search(html_text), "Static showcase must have zero external CDN references"
    assert "border-left:" not in html_text, "Decorative border-left rules violate scientific-web-ui uniform hairline framing"

    assert "<title>" in html_text and "SeqClone" in html_text
    assert 'name="description"' in html_text
    assert 'name="robots" content="index, follow"' in html_text
    assert f'rel="canonical" href="{SITE_BASE}"' in html_text
    assert f'property="og:url" content="{SITE_BASE}"' in html_text
    assert f'property="og:image" content="{SITE_BASE}og-card.png"' in html_text
    assert 'property="og:image:width" content="1280"' in html_text
    assert 'property="og:image:height" content="640"' in html_text
    assert 'name="twitter:card" content="summary_large_image"' in html_text
    assert f'name="twitter:image" content="{SITE_BASE}og-card.png"' in html_text

    # 4-suite ecosystem cross-links + PyPI collision notice
    for suite_slug in ("figmol", "seqclone", "figdock", "assaylink"):
        assert f"https://cihebiyql.github.io/{suite_slug}/" in html_text
        assert f"https://github.com/cihebiyql/{suite_slug}" in html_text
    assert "bramantebio/seqclone" in html_text

    # BibTeX title & author verbatim alignment with CITATION.cff
    cff_text = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    title_m = re.search(r'^title:\s*"([^"]+)"', cff_text, flags=re.MULTILINE)
    assert title_m is not None
    assert title_m.group(1) in html_text
    assert "Yu, Qiule" in html_text

    # JSON-LD @graph (WebSite + SoftwareApplication + SoftwareSourceCode, zero fabricated ratings)
    payload = _extract_json_ld(html_text)
    assert payload["@context"] == "https://schema.org"
    by_type = {node["@type"]: node for node in payload["@graph"]}
    assert set(by_type) == {"WebSite", "SoftwareApplication", "SoftwareSourceCode"}
    assert by_type["WebSite"]["url"] == SITE_BASE
    assert by_type["SoftwareApplication"]["url"] == SITE_BASE
    assert by_type["SoftwareApplication"]["image"] == f"{SITE_BASE}og-card.png"
    assert by_type["SoftwareApplication"]["softwareVersion"] == __version__
    assert "aggregateRating" not in by_type["SoftwareApplication"]
    assert "review" not in by_type["SoftwareApplication"]
    assert by_type["SoftwareSourceCode"]["codeRepository"] == REPO_URL
    assert by_type["SoftwareSourceCode"]["version"] == __version__

    # Verify site/og-card.png dimensions and stripped metadata chunks (IHDR/IDAT/IEND only)
    og_w, og_h, og_chunks = _read_png_info(SITE_DIR / "og-card.png")
    assert (og_w, og_h) == (1280, 640)
    assert og_chunks == {"IHDR", "IDAT", "IEND"}

    # Verify all 5 synced Studio captures exist with zero text/EXIF metadata chunks
    expected_captures = (
        "studio-msa-espript.png",
        "studio-antibody-humanization.png",
        "studio-batch-cloning.png",
        "studio-sanger-qc.png",
        "studio-plate-order.png",
    )
    for fname in expected_captures:
        cap_path = SITE_DIR / "assets" / fname
        assert cap_path.is_file(), f"Missing site asset: {cap_path}"
        assert f"assets/{fname}" in html_text
        w, h, chunks = _read_png_info(cap_path)
        assert (w, h) == (1440, 900)
        assert chunks <= {"IHDR", "PLTE", "tRNS", "IDAT", "IEND"}


def test_robots_sitemap_and_llms_files_valid_and_synced() -> None:
    expected_sitemap = f"Sitemap: {SITE_BASE}sitemap.xml"

    for robots_path, require_api_disallow in (
        (PUBLIC_DIR / "robots.txt", True),
        (SITE_DIR / "robots.txt", False),
    ):
        robots = robots_path.read_text(encoding="utf-8")
        assert "User-agent: *" in robots
        assert "Allow: /" in robots
        if require_api_disallow:
            assert "Disallow: /api/" in robots
        assert expected_sitemap in robots
        assert not _FORBIDDEN_LEAK_RE.search(robots)

    ns = {"sm": "http://www.sitemaps.org/schemas/sitemap/0.9"}
    for sitemap_path in (PUBLIC_DIR / "sitemap.xml", SITE_DIR / "sitemap.xml"):
        sitemap_text = sitemap_path.read_text(encoding="utf-8")
        assert not _FORBIDDEN_LEAK_RE.search(sitemap_text)
        root_el = ET.fromstring(sitemap_text)
        assert root_el.tag.endswith("urlset")
        locs = [el.text for el in root_el.findall("sm:url/sm:loc", ns) if el.text]
        assert SITE_BASE in locs
        assert f"{SITE_BASE}llms.txt" in locs
        assert all(loc.startswith(SITE_BASE) for loc in locs)

    root_llms_bytes = (ROOT / "llms.txt").read_bytes()
    web_llms_bytes = (PUBLIC_DIR / "llms.txt").read_bytes()
    site_llms_bytes = (SITE_DIR / "llms.txt").read_bytes()
    assert root_llms_bytes == web_llms_bytes, "web/public/llms.txt must stay byte-synchronized with root llms.txt"
    assert root_llms_bytes == site_llms_bytes, "site/llms.txt must stay byte-synchronized with root llms.txt"
    if (LOCAL_STATIC_UI_DIR / "llms.txt").is_file():
        assert root_llms_bytes == (LOCAL_STATIC_UI_DIR / "llms.txt").read_bytes()
    assert not _FORBIDDEN_LEAK_RE.search(root_llms_bytes.decode("utf-8"))


def test_http_routes_for_robots_sitemap_llms_and_index(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # Always verify route behavior with this worktree's static_ui (or a synthetic copy in Python-only CI jobs)
    if (LOCAL_STATIC_UI_DIR / "index.html").is_file():
        target_dir = LOCAL_STATIC_UI_DIR
    else:
        target_dir = tmp_path / "static_ui"
        target_dir.mkdir(parents=True)
        (target_dir / "index.html").write_text((WEB_DIR / "index.html").read_text(encoding="utf-8"), encoding="utf-8")
        for fname in ("robots.txt", "sitemap.xml", "llms.txt"):
            (target_dir / fname).write_text((PUBLIC_DIR / fname).read_text(encoding="utf-8"), encoding="utf-8")
    monkeypatch.setattr(server_app_mod, "STATIC_UI_DIR", target_dir)

    client = TestClient(create_app(session_token="seo-route-test-token"))

    r_idx = client.get("/")
    assert r_idx.status_code == 200
    assert "application/ld+json" in r_idx.text
    assert 'name="seqclone-token"' in r_idx.text

    r_robots = client.get("/robots.txt")
    assert r_robots.status_code == 200
    assert r_robots.headers["content-type"].startswith("text/plain")
    assert "Disallow: /api/" in r_robots.text
    assert f"Sitemap: {SITE_BASE}sitemap.xml" in r_robots.text

    r_sitemap = client.get("/sitemap.xml")
    assert r_sitemap.status_code == 200
    assert r_sitemap.headers["content-type"].startswith("application/xml")
    ET.fromstring(r_sitemap.text)

    r_llms = client.get("/llms.txt")
    assert r_llms.status_code == 200
    assert r_llms.headers["content-type"].startswith("text/plain")
    assert "# SeqClone" in r_llms.text

    # Unbuilt static_ui fallback returns 503 cleanly without leaking host paths
    empty_dir = tmp_path / "empty_static_ui"
    empty_dir.mkdir(parents=True)
    monkeypatch.setattr(server_app_mod, "STATIC_UI_DIR", empty_dir)
    client_empty = TestClient(create_app(session_token="seo-empty-test-token"))
    for path in ("/robots.txt", "/sitemap.xml", "/llms.txt"):
        resp = client_empty.get(path)
        assert resp.status_code == 503
        assert not _FORBIDDEN_LEAK_RE.search(resp.text)
