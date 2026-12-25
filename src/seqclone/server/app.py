"""Local-only FastAPI server hosting SeqClone static UI & per-session isolated SeqCloneEngine pool.

Security & concurrency:
  - Strict 127.0.0.1 + TrustedHostMiddleware + strict same-origin CORS + constant-time `X-SeqClone-Token` header.
  - Per-tab `X-SeqClone-Session` engine isolation with RLock (eliminates cross-tab MSA / 96-well plate contamination!).
  - Request body size limit (25 MB) + HTML-escaped session token injection.
"""

from __future__ import annotations

import html
import secrets
import threading
from collections import OrderedDict
from pathlib import Path
from typing import Any, Literal

from fastapi import FastAPI, File, Header, HTTPException, Request, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.trustedhost import TrustedHostMiddleware
from fastapi.responses import HTMLResponse, JSONResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from seqclone._version import __version__
from seqclone.engine import SeqCloneEngine

MAX_UPLOAD_BYTES = 50 * 1024 * 1024
MAX_JSON_BODY_BYTES = 25 * 1024 * 1024
STATIC_UI_DIR = Path(__file__).resolve().parent.parent / "static_ui"


class _SessionEnginePool:
    """Thread-safe LRU session pool isolating state between concurrent browser tabs / API clients."""

    def __init__(self, default_engine: SeqCloneEngine | None = None, max_sessions: int = 32) -> None:
        self._lock = threading.RLock()
        self._max_sessions = max_sessions
        self._pool: OrderedDict[str, SeqCloneEngine] = OrderedDict()
        if default_engine is not None:
            self._pool["default"] = default_engine

    def get(self, session_id: str | None) -> SeqCloneEngine:
        key = (session_id or "default").strip()[:64] or "default"
        with self._lock:
            if key in self._pool:
                self._pool.move_to_end(key)
                return self._pool[key]
            eng = SeqCloneEngine()
            self._pool[key] = eng
            while len(self._pool) > self._max_sessions:
                self._pool.popitem(last=False)
            return eng


class MsaAnalyzeRequest(BaseModel):
    text: str = Field(max_length=20_000_000)
    fmt: str = "auto"
    secondary_structure: str | None = None
    plddt_track: list[float] | None = None
    esmc_entropy_track: list[float] | None = None
    mpnn_recovery_track: list[float] | None = None
    max_preview_sequences: int = 2000


class MsaBenchmarkRequest(BaseModel):
    num_sequences: int = 10000
    length: int = 120


class EspriptRequest(BaseModel):
    title: str = "SeqClone Alignment"
    block_width: int = 60
    max_sequences: int = 24
    show_plm_tracks: bool = True


class AntibodyRequest(BaseModel):
    sequence: str = Field(max_length=20_000)
    scheme: Literal["imgt", "chothia", "kabat"] = "imgt"


class PhyloRequest(BaseModel):
    msa_text: str | None = None
    max_taxa: int = Field(default=60, ge=2, le=200)
    method: Literal["nj", "upgma"] = "nj"


class PrimerEvalRequest(BaseModel):
    sequence: str = Field(max_length=2000)
    oligo_conc_nm: float = 250.0
    na_conc_mm: float = 50.0
    mg_conc_mm: float = 1.5
    dntp_conc_mm: float = 0.2


class PrimerDesignRequest(BaseModel):
    insert_dna: str = Field(max_length=100_000)
    target_tm: float = 60.0
    fwd_overhang: str = ""
    rev_overhang: str = ""
    na_conc_mm: float = 50.0
    mg_conc_mm: float = 1.5
    dntp_conc_mm: float = 0.2


class BatchCloneRequest(BaseModel):
    fasta_text: str = Field(max_length=5_000_000)
    host: str = "e_coli"
    vector_id: str = "pET28a_gg"
    assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai"
    fusion_tag: str = "c_his6"
    target_tm: float = 60.0
    max_constructs: int = 384


class PlateOrderRequest(BaseModel):
    plate_format: Literal[96, 384] = 96
    fill_order: Literal["row", "col"] = "row"
    vendor: Literal["twist", "idt"] = "twist"
    plate_name: str = "Plate_01"
    strict: bool = True
    constructs: list[dict[str, Any]] | None = None
    vector_name: str | None = None


class VendorCheckRequest(BaseModel):
    vendor: Literal["twist", "idt"] = "twist"
    constructs: list[dict[str, str]]
    oauth_token: str | None = None
    dry_run: bool = True


class FigmolLinkRequest(BaseModel):
    chain: str = "A"
    residue_seq: int
    structure_path: str | None = None


def create_app(engine: SeqCloneEngine | None = None, session_token: str | None = None) -> FastAPI:
    pool = _SessionEnginePool(default_engine=engine)
    token = session_token or secrets.token_urlsafe(24)

    app = FastAPI(title="SeqClone Local Server", version=__version__, docs_url=None, redoc_url=None, openapi_url=None)
    app.state.pool = pool
    app.state.session_token = token

    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost", "testserver"])
    app.add_middleware(
        CORSMiddleware,
        allow_origins=[],
        allow_credentials=False,
        allow_methods=["GET", "POST"],
        allow_headers=["Content-Type", "X-SeqClone-Token", "X-SeqClone-Session"],
    )

    def _token_matches(supplied: str) -> bool:
        return secrets.compare_digest(supplied.encode("utf-8"), token.encode("utf-8"))

    @app.middleware("http")
    async def enforce_local_session_token_and_size(request: Request, call_next):
        path = request.url.path
        if request.method != "OPTIONS" and path.startswith("/api/") and path != "/api/health":
            # Strictly header-only token verification (no query-string token leakage)
            supplied = request.headers.get("x-seqclone-token") or ""
            if not _token_matches(supplied):
                return JSONResponse(status_code=403, content={"detail": "Invalid or missing local session token."})
            cl = request.headers.get("content-length")
            limit = MAX_UPLOAD_BYTES if path == "/api/cloning/import-dna" else MAX_JSON_BODY_BYTES
            if cl and cl.isdigit() and int(cl) > limit:
                return JSONResponse(status_code=413, content={"detail": "Request body exceeds local size cap."})
        return await call_next(request)

    def _verify(x_seqclone_token: str | None) -> None:
        if not _token_matches(x_seqclone_token or ""):
            raise HTTPException(status_code=403, detail="Invalid or missing local session token.")

    @app.get("/api/health")
    def health() -> dict[str, Any]:
        return {"ok": True, "version": __version__}

    @app.get("/api/catalog")
    def catalog(
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        return pool.get(x_seqclone_session).catalog_info()

    @app.get("/api/sample/{sample_name}")
    def get_sample(
        sample_name: str,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> PlainTextResponse:
        _verify(x_seqclone_token)
        try:
            return PlainTextResponse(pool.get(x_seqclone_session).load_sample_text(sample_name), media_type="text/plain; charset=utf-8")
        except Exception as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc

    @app.post("/api/msa/analyze")
    def msa_analyze(
        req: MsaAnalyzeRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).run_msa(
                text=req.text,
                fmt=req.fmt,
                secondary_structure=req.secondary_structure,
                plddt_track=req.plddt_track,
                esmc_entropy_track=req.esmc_entropy_track,
                mpnn_recovery_track=req.mpnn_recovery_track,
                max_preview_sequences=req.max_preview_sequences,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/msa/benchmark")
    def msa_benchmark(
        req: MsaBenchmarkRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        return pool.get(x_seqclone_session).run_benchmark_msa(
            num_sequences=max(10, min(req.num_sequences, 20000)),
            length=max(20, min(req.length, 600)),
        )

    @app.post("/api/msa/espript-svg")
    def msa_espript_svg(
        req: EspriptRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            svg = pool.get(x_seqclone_session).render_espript(
                title=req.title,
                block_width=req.block_width,
                max_sequences=req.max_sequences,
                show_plm_tracks=req.show_plm_tracks,
            )
            return {"svg": svg}
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/msa/figmol-link")
    def msa_figmol_link(
        req: FigmolLinkRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        return pool.get(x_seqclone_session).figmol_link(
            chain=req.chain, residue_seq=req.residue_seq, structure_path=req.structure_path
        )

    @app.post("/api/antibody/number")
    def antibody_number(
        req: AntibodyRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        return pool.get(x_seqclone_session).number_antibody(sequence=req.sequence, scheme=req.scheme)

    @app.post("/api/phylo/tree")
    def phylo_tree(
        req: PhyloRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).build_tree(
                msa_text=req.msa_text, max_taxa=req.max_taxa, method=req.method
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/cloning/primer-eval")
    def primer_eval(
        req: PrimerEvalRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).evaluate_primer(
                seq=req.sequence,
                oligo_conc_nm=req.oligo_conc_nm,
                na_conc_mm=req.na_conc_mm,
                mg_conc_mm=req.mg_conc_mm,
                dntp_conc_mm=req.dntp_conc_mm,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/cloning/primers")
    def design_primers(
        req: PrimerDesignRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).design_primers(
                insert_dna=req.insert_dna,
                target_tm=req.target_tm,
                fwd_overhang=req.fwd_overhang,
                rev_overhang=req.rev_overhang,
                na_conc_mm=req.na_conc_mm,
                mg_conc_mm=req.mg_conc_mm,
                dntp_conc_mm=req.dntp_conc_mm,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/cloning/batch")
    def batch_clone(
        req: BatchCloneRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).run_batch_cloning(
                fasta_text=req.fasta_text,
                host=req.host,
                vector_id=req.vector_id,
                assembly_method=req.assembly_method,
                fusion_tag=req.fusion_tag,
                target_tm=req.target_tm,
                max_constructs=req.max_constructs,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/cloning/import-dna")
    async def import_snapgene_dna(
        file: UploadFile = File(...),
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        raw = await file.read(MAX_UPLOAD_BYTES + 1)
        if len(raw) > MAX_UPLOAD_BYTES:
            raise HTTPException(status_code=413, detail="Uploaded .dna file exceeds 50 MB limit.")
        try:
            return pool.get(x_seqclone_session).import_snapgene(raw)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/order/plate")
    def order_plate(
        req: PlateOrderRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).build_order_plate(
                plate_format=req.plate_format,
                fill_order=req.fill_order,
                vendor=req.vendor,
                plate_name=req.plate_name,
                strict=req.strict,
                constructs_override=req.constructs,
                vector_name_override=req.vector_name,
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    @app.post("/api/order/vendor-check")
    def order_vendor_check(
        req: VendorCheckRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            return pool.get(x_seqclone_session).check_vendor_complexity(
                vendor=req.vendor,
                constructs=req.constructs,
                oauth_token=req.oauth_token,
                dry_run=req.dry_run,
            )
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc

    assets_dir = STATIC_UI_DIR / "assets"
    if assets_dir.exists():
        app.mount("/assets", StaticFiles(directory=str(assets_dir)), name="assets")

    @app.get("/", response_class=HTMLResponse)
    def index() -> HTMLResponse:
        index_file = STATIC_UI_DIR / "index.html"
        if not index_file.exists():
            return HTMLResponse(
                "<html><body><h2>SeqClone frontend not built yet.</h2><p>Run <code>npm run build</code> inside <code>web/</code>.</p></body></html>",
                status_code=503,
            )
        raw_html = index_file.read_text(encoding="utf-8")
        safe_tok = html.escape(token, quote=True)
        meta = f'<meta name="seqclone-token" content="{safe_tok}" />'
        return HTMLResponse(raw_html.replace("</head>", f"  {meta}\n  </head>", 1))

    return app
