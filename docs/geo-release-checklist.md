# SeqClone GEO, Google Search & GitHub Pages Release Discoverability Checklist

This checklist records the verified Phase A pre-launch state of `cihebiyql/seqclone` and the static GitHub Pages showcase + SEO/GEO assets prepared locally on this branch. **No external push, GitHub setting change, tag, or PyPI upload has been performed in Phase A.**

---

## 1. Pre-Release Baseline Audit (`v0.2.0` Preparation)

| Item | Verified Status | Notes & Action Needed in Release Publish |
| :--- | :--- | :--- |
| **GitHub Visibility** | `PUBLIC` (`https://github.com/cihebiyql/seqclone`) | Indexable by GitHub Search, Google, and AI crawlers. |
| **Default Branch** | `main` (`8449e2d`) | Merge `v0.2.0` prep branch into `main` after independent review passes. |
| **License** | `MIT` (`LICENSE`, SPDX recognized by GitHub) | Zero GPL/AGPL/non-commercial dependencies enforced by CI gate. |
| **GitHub Releases** | Prepared for `v0.2.0` (`https://github.com/cihebiyql/seqclone/releases/tag/v0.2.0`) | `.github/workflows/release.yml` triggers GitHub Release creation on `v*` tags attaching `.whl`, `.tar.gz`, and `SHA256SUMS.txt` (zero PyPI upload). |
| **PyPI (`seqclone`)** | **Name collision** (`bramantebio/seqclone` v0.1.0) | `https://pypi.org/project/seqclone/` belongs to an unrelated third-party project. Do **not** run or document `pip install seqclone` for `cihebiyql/seqclone`. |
| **Static Interactive Showcase (`homepageUrl`)** | Prepared in `site/` for `https://cihebiyql.github.io/seqclone/` (and linked on `https://bio.xueguo.us/`) | Static showcase only (no hosted cloud compute backend; full computation runs locally on `127.0.0.1:8766`). |
| **Custom Social Preview (OG Image)** | Prepared as `site/og-card.png` (`1280×640`, RGB PNG, `IHDR`/`IDAT`/`IEND` only) | Upload `site/og-card.png` in *GitHub Repository Settings → General → Social preview* during Phase C. |
| **GitHub Description** | Outdated on remote (still mentions `5-tool MCP server`) | Apply the 216-char description below in Phase C. |
| **GitHub Topics** | 9 topics set on remote | Expand to the 18 focused bioinformatics/cloning/MCP topics below in Phase C. |

---

## 2. Verified Metadata Strings & Exact Character Counts (`len()` via Python)

All character counts below were measured directly with Python `len()` on HTML-unescaped attribute values:

| Target | Exact Length | Value |
| :--- | :---: | :--- |
| `site/index.html` `<title>` | **61 chars** | `SeqClone — Local-First MSA, ESPript & Batch Cloning Workbench` |
| `web/index.html` `<title>` | **58 chars** | `SeqClone — Local-First MSA, ESPript & Batch Cloning Studio` |
| `site/index.html` & `web/index.html` `<meta name="description">` | **159 chars** | `Open-source MIT local-first workbench for 10k Canvas MSA, ESPript SVG, IMGT antibody humanization, SantaLucia primers, 96/384 cloning, Sanger QC & 8 MCP tools.` |
| `site/index.html` & `web/index.html` `og:description` | **175 chars** | `Open-source (MIT, zero GPL) local-first workbench for ESPript MSA SVG, IMGT antibody numbering & humanization, 96/384 Golden Gate/Gibson cloning, Sanger .ab1 QC & 8 MCP tools.` |
| `site/index.html` & `web/index.html` `twitter:description` | **161 chars** | `Open-source MIT local-first workbench: 10k Canvas MSA, ESPript SVG, IMGT antibody humanization, SantaLucia primers, 96/384 cloning, Sanger .ab1 QC & 8 MCP tools.` |
| GitHub Repository Description (limit: 350) | **216 chars** | `Open-source local-first sequence workbench: 10k-seq Canvas MSA, ESPript vector SVG, IMGT antibody numbering & humanization, 96/384 batch cloning, clean-room MIT SantaLucia primers, Sanger .ab1 QC & 8-tool MCP server.` |

### Recommended GitHub Repository Topics (18)
```text
antibody-numbering
antibody-humanization
bioinformatics
codon-optimization
espript
gibson-assembly
golden-gate
imgt
local-first
mcp-server
molecular-cloning
multiple-sequence-alignment
phylogenetics
primer-design
protein-design
python
sanger-sequencing
vhh
```

### Recommended GitHub Repository Settings (Phase C)
- **Homepage URL**: `https://cihebiyql.github.io/seqclone/`
- **Social Preview**: Upload `site/og-card.png` (`1280×640`) in *Settings → General → Social preview*.
- **GitHub Pages Source**: Deploy `site/` static directory to `https://cihebiyql.github.io/seqclone/` (zero Jekyll processing via `site/.nojekyll`).

---

## 3. Local Technical SEO, GEO & Static Showcase Assets Prepared in Repo

| Asset | Purpose | Serving Location |
| :--- | :--- | :--- |
| `site/index.html` | Zero-CDN editorial static interactive showcase (`scientific-web-ui` light/dark theme, 4-suite cross-links + unified `bio.xueguo.us` portal link, 5 interactive Studio tabs with Lightbox, 14 CLI + 8 MCP reference, `v0.2.0` GitHub Release wheel install, PyPI collision alert, BibTeX aligned with `CITATION.cff`, same-origin OG/Twitter + Schema.org `@graph` `WebSite` + `SoftwareApplication` + `SoftwareSourceCode`) | `https://cihebiyql.github.io/seqclone/` |
| `site/og-card.png` | `1280×640` headless-Chromium editorial social card, Pillow-optimized RGB PNG stripped to `IHDR`/`IDAT`/`IEND` only | `https://cihebiyql.github.io/seqclone/og-card.png` |
| `site/assets/studio-*.png` | 5 synced `1440×900` verified local Studio captures (zero text/EXIF metadata chunks) | `https://cihebiyql.github.io/seqclone/assets/studio-*.png` |
| `site/robots.txt` & `site/sitemap.xml` | Same-origin crawler rules (`Sitemap: https://cihebiyql.github.io/seqclone/sitemap.xml`) and Sitemap 0.9 XML (`/` + `/llms.txt`) | `https://cihebiyql.github.io/seqclone/{robots.txt,sitemap.xml}` |
| `site/.nojekyll` | Disables GitHub Pages Jekyll preprocessing | `site/.nojekyll` |
| `llms.txt`, `web/public/llms.txt`, `site/llms.txt` | Byte-synchronized (`9,715` bytes) machine-readable AI/LLM summary of modules, 4-suite + portal links, 14 CLI commands, 8 MCP tools, local HTTP routes, and license/privacy boundaries | Repo root, `GET /llms.txt` (local Studio), and `https://cihebiyql.github.io/seqclone/llms.txt` |
| `web/index.html`, `web/public/robots.txt`, `web/public/sitemap.xml` | Synchronized canonical (`https://cihebiyql.github.io/seqclone/`), OG/Twitter, JSON-LD `@graph`, and sitemap pointers for bundled local Studio | `GET /`, `GET /robots.txt`, `GET /sitemap.xml` |
| `README.md` | Bilingual positioning, GitHub Pages showcase link, 4-suite ecosystem cross-links, PowerShell 5.1-safe `main` source install, explicit `bramantebio/seqclone` PyPI collision warning, CLI/MCP tables | GitHub repository landing page |
| `tests/test_web_seo_routes.py` | Automated verification of `web/` + `site/` metadata, JSON-LD `@graph`, PNG dimensions/chunks, `llms.txt` byte sync, and FastAPI static routes | `pytest tests/test_web_seo_routes.py` |

---

## 4. Distribution, Release & PyPI Collision Checklist

- [ ] **Resolve PyPI package naming** before publishing to PyPI (because `seqclone` on PyPI is owned by `bramantebio/seqclone`):
  - Option A: Choose a non-colliding PyPI distribution name (e.g., `seqclone-studio` or `seqclone-workbench`) while keeping the `seqclone` CLI entry point, and update `README.md` / `llms.txt` / `site/index.html` only *after* publication.
  - Option B: Distribute prebuilt Python wheels (`dist/*.whl`, bundling `src/seqclone/static_ui/`) directly as GitHub Release assets via `.github/workflows/release.yml` (note: `release.yml` publishes to GitHub Releases only, never PyPI).
- [x] **Synchronize version metadata** for `v0.2.0` (`pyproject.toml`, `src/seqclone/_version.py`, `web/package.json`, `web/package-lock.json`, `CITATION.cff`, `CHANGELOG.md`, `site/index.html`, `web/index.html`, `llms.txt`).
- [ ] **Merge to `main`**, publish GitHub Release `v0.2.0`, and deploy `site/` to GitHub Pages (`https://cihebiyql.github.io/seqclone/`) after independent review passes.

---

## 5. Post-Publish External Verification (Phase C — Not Executed in Phase A)

The following checks require pushing to GitHub and enabling GitHub Pages and are intentionally deferred until Phase C:

- [ ] Confirm `https://cihebiyql.github.io/seqclone/`, `og-card.png`, `llms.txt`, `robots.txt`, and `sitemap.xml` return HTTP 200 over HTTPS.
- [ ] Confirm all `README.md` screenshots and 4-suite cross-links render cleanly on `https://github.com/cihebiyql/seqclone` in both light and dark GitHub themes.
- [ ] Run Google Rich Results Test and Schema.org Validator against `https://cihebiyql.github.io/seqclone/`.
- [ ] Verify Open Graph / Twitter Card preview renders `og-card.png` (`1280×640`) cleanly after deployment.
- [ ] Submit `https://cihebiyql.github.io/seqclone/sitemap.xml` in Google Search Console.
- [ ] Verify cross-platform Studio launch and wheel install on Linux and macOS (Phase A verification ran on Windows 11).
