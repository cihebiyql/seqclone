"""Local-only FastAPI server hosting SeqClone static UI & per-session serialized SeqCloneEngine pool.

Security & concurrency:
  - Strict 127.0.0.1 + TrustedHostMiddleware + strict same-origin CORS + constant-time `X-SeqClone-Token` header.
  - Per-tab `X-SeqClone-Session` engine isolation with dedicated per-session RLock held across entire operations.
  - Streaming ASGI request-body byte cap (25 MB JSON / 50 MB .dna upload) covering chunked requests without Content-Length!
  - Strict finite numeric Pydantic bounds + sanitized client errors + HTML-escaped session token injection.
"""

from __future__ import annotations

import html
import re
import secrets
import threading
from collections import OrderedDict
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Literal

from fastapi import FastAPI, File, Header, HTTPException, Request, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.trustedhost import TrustedHostMiddleware
from fastapi.responses import HTMLResponse, JSONResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, ConfigDict, Field

from seqclone._version import __version__
from seqclone.engine import SeqCloneEngine

MAX_UPLOAD_BYTES = 50 * 1024 * 1024
MAX_AB1_UPLOAD_BYTES = 20 * 1024 * 1024
MAX_JSON_BODY_BYTES = 25 * 1024 * 1024
STATIC_UI_DIR = Path(__file__).resolve().parent.parent / "static_ui"

_HOST_PATH_RE = re.compile(r"(?:[A-Za-z]:\\[^\s'\"]+|/(?:Users|home|var|etc|tmp|opt|root)/[^\s'\"]+)")


def _safe_client_error(exc: Exception) -> str:
    """Return an actionable validation error without leaking absolute host filesystem paths."""
    msg = str(exc).strip() or "Invalid request."
    return _HOST_PATH_RE.sub("<local-path>", msg)[:400]


class _BodyTooLargeError(Exception):
    pass


class _SessionEnginePool:
    """Thread-safe LRU session pool isolating and serializing mutable engine state per browser tab.

    Tracks per-session in-flight reference counts so LRU eviction NEVER evicts an active session!
    """

    def __init__(self, default_engine: SeqCloneEngine | None = None, max_sessions: int = 64) -> None:
        self._pool_lock = threading.RLock()
        self._max_sessions = max(1, max_sessions)
        # Map session_key -> [engine, session_rlock, active_inflight_count]
        self._pool: OrderedDict[str, list[Any]] = OrderedDict()
        if default_engine is not None:
            self._pool["default"] = [default_engine, threading.RLock(), 0]

    def _evict_idle_locked(self) -> None:
        if len(self._pool) <= self._max_sessions:
            return
        for k in list(self._pool.keys()):
            if len(self._pool) <= self._max_sessions:
                break
            if self._pool[k][2] == 0:
                del self._pool[k]

    def _entry(self, session_id: str | None) -> list[Any]:
        key = (session_id or "default").strip()[:64] or "default"
        with self._pool_lock:
            if key in self._pool:
                self._pool.move_to_end(key)
                return self._pool[key]
            entry: list[Any] = [SeqCloneEngine(), threading.RLock(), 0]
            self._pool[key] = entry
            self._evict_idle_locked()
            return entry

    def get(self, session_id: str | None) -> SeqCloneEngine:
        return self._entry(session_id)[0]

    @contextmanager
    def acquire(self, session_id: str | None) -> Iterator[SeqCloneEngine]:
        key = (session_id or "default").strip()[:64] or "default"
        with self._pool_lock:
            if key in self._pool:
                self._pool.move_to_end(key)
                entry = self._pool[key]
            else:
                entry = [SeqCloneEngine(), threading.RLock(), 0]
                self._pool[key] = entry
                self._evict_idle_locked()
            entry[2] += 1
        eng: SeqCloneEngine = entry[0]
        sess_lock: threading.RLock = entry[1]
        try:
            with sess_lock:
                yield eng
        finally:
            with self._pool_lock:
                entry[2] = max(0, entry[2] - 1)
                self._evict_idle_locked()


class _StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)


class MsaAnalyzeRequest(_StrictModel):
    text: str = Field(max_length=20_000_000)
    fmt: str = Field(default="auto", max_length=24)
    secondary_structure: str | None = Field(default=None, max_length=200_000)
    plddt_track: list[float] | None = None
    esmc_entropy_track: list[float] | None = None
    mpnn_recovery_track: list[float] | None = None
    similarity_threshold: float = Field(default=0.70, gt=0.0, le=1.0)
    max_preview_sequences: int = Field(default=2000, ge=1, le=20_000)


class MsaBenchmarkRequest(_StrictModel):
    num_sequences: int = Field(default=10000, ge=10, le=20_000)
    length: int = Field(default=120, ge=20, le=600)


class EspriptRequest(_StrictModel):
    title: str = Field(default="SeqClone Alignment", max_length=160)
    block_width: int = Field(default=60, ge=10, le=200)
    max_sequences: int = Field(default=24, ge=1, le=200)
    show_plm_tracks: bool = True
    msa_text: str | None = Field(default=None, max_length=20_000_000)
    secondary_structure: str | None = Field(default=None, max_length=200_000)
    similarity_threshold: float | None = Field(default=None, gt=0.0, le=1.0)


class AntibodyRequest(_StrictModel):
    sequence: str = Field(max_length=20_000)
    scheme: Literal["imgt", "chothia", "kabat"] = "imgt"


class HumanizeRequest(_StrictModel):
    sequence: str = Field(max_length=20_000)
    name: str = Field(default="Query_Ab", max_length=64)
    target_germline: str | None = Field(default=None, max_length=32)
    preserve_vhh_hallmarks: bool = True


class PhyloRequest(_StrictModel):
    msa_text: str | None = Field(default=None, max_length=20_000_000)
    max_taxa: int = Field(default=60, ge=2, le=200)
    method: Literal["nj", "upgma"] = "nj"
    wetlab_text: str | None = Field(default=None, max_length=10_000_000)
    plate_map: dict[str, Any] | None = None
    bootstrap_replicates: int = Field(default=0, ge=0, le=200)
    bootstrap_seed: int = Field(default=42, ge=0, le=1_000_000)


class FigmolAnnotationsRequest(_StrictModel):
    chain: str = Field(default="H", max_length=8)
    auth_seq_offset: int = Field(default=0, ge=-10_000, le=100_000)
    construct_id: str = Field(default="SeqClone_Query", max_length=64)
    structure_path: str | None = Field(default=None, max_length=512)
    sequence: str | None = Field(default=None, max_length=20_000)
    include_msa: bool = True
    include_humanization: bool = True


class WetlabOverlayRequest(_StrictModel):
    text: str = Field(max_length=10_000_000)
    sequence_ids: list[str] | None = Field(default=None, max_length=10_000)
    plate_map: dict[str, Any] | None = None


class MultiPartItem(_StrictModel):
    name: str = Field(min_length=1, max_length=64)
    role: Literal["promoter", "signal_peptide", "coding", "linker", "fc_tag", "terminator"] = "coding"
    seq_type: Literal["dna", "protein"] = "protein"
    sequence: str = Field(min_length=1, max_length=50_000)


class MultiPartAssemblyRequest(_StrictModel):
    parts: list[MultiPartItem] = Field(min_length=3, max_length=6)
    method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai"
    host: str = Field(default="human_hek293", max_length=32)
    assembly_name: str = Field(default="Bispecific_Construct", max_length=64)
    gibson_overlap_bp: int = Field(default=24, ge=18, le=40)
    target_tm: float = Field(default=60.0, ge=20.0, le=95.0)
    vector_overhang_5: str | None = Field(default=None, max_length=8)
    vector_overhang_3: str | None = Field(default=None, max_length=8)


class PrimerEvalRequest(_StrictModel):
    sequence: str = Field(max_length=2000)
    oligo_conc_nm: float = Field(default=250.0, gt=0.0, le=1_000_000.0)
    na_conc_mm: float = Field(default=50.0, gt=0.0, le=5000.0)
    mg_conc_mm: float = Field(default=1.5, ge=0.0, le=500.0)
    dntp_conc_mm: float = Field(default=0.2, ge=0.0, le=500.0)


class PrimerDesignRequest(_StrictModel):
    insert_dna: str = Field(max_length=100_000)
    target_tm: float = Field(default=60.0, ge=20.0, le=95.0)
    fwd_overhang: str = Field(default="", max_length=200)
    rev_overhang: str = Field(default="", max_length=200)
    na_conc_mm: float = Field(default=50.0, gt=0.0, le=5000.0)
    mg_conc_mm: float = Field(default=1.5, ge=0.0, le=500.0)
    dntp_conc_mm: float = Field(default=0.2, ge=0.0, le=500.0)


class BatchCloneRequest(_StrictModel):
    fasta_text: str = Field(max_length=5_000_000)
    host: str = Field(default="auto", max_length=32)
    vector_id: str = Field(default="pET28a_gg", max_length=32)
    assembly_method: Literal["golden_gate_bsai", "golden_gate_bsmbi", "gibson"] = "golden_gate_bsai"
    fusion_tag: str = Field(default="c_his6", max_length=32)
    target_tm: float = Field(default=60.0, ge=20.0, le=95.0)
    max_constructs: int = Field(default=384, ge=1, le=384)


class PlateOrderRequest(_StrictModel):
    plate_format: Literal[96, 384] = 96
    fill_order: Literal["row", "col"] = "row"
    vendor: Literal["twist", "idt"] = "twist"
    plate_name: str = Field(default="Plate_01", max_length=64)
    strict: bool = True
    constructs: list[dict[str, Any]] | None = None
    vector_name: str | None = Field(default=None, max_length=120)


class VendorCheckRequest(_StrictModel):
    vendor: Literal["twist", "idt"] = "twist"
    constructs: list[dict[str, str]] = Field(max_length=384)
    oauth_token: str | None = Field(default=None, max_length=4096)
    dry_run: bool = True


class SangerReadItem(_StrictModel):
    read_id: str = Field(min_length=1, max_length=128)
    well: str | None = Field(default=None, max_length=16)
    construct_id: str | None = Field(default=None, max_length=128)
    sequence: str = Field(max_length=5000)
    phred: list[int] | None = Field(default=None, max_length=5000)
    mean_phred_q: float | None = Field(default=None, ge=0.0, le=93.0)
    source_format: str | None = Field(default=None, max_length=32)


class ExpectedConstructItem(_StrictModel):
    construct_id: str | None = Field(default=None, max_length=128)
    id: str | None = Field(default=None, max_length=128)
    well: str | None = Field(default=None, max_length=16)
    cds_dna: str | None = Field(default=None, max_length=15000)
    reference_dna: str | None = Field(default=None, max_length=15000)
    sequence: str | None = Field(default=None, max_length=15000)


class SangerVerifyRequest(_StrictModel):
    reads_text: str | None = Field(default=None, max_length=5_000_000)
    reads: list[SangerReadItem] | None = Field(default=None, max_length=1536)
    expected_constructs: list[ExpectedConstructItem] | None = Field(default=None, max_length=768)
    expected_text: str | None = Field(default=None, max_length=5_000_000)
    plate_format: Literal[96, 384] = 96
    plate_name: str = Field(default="Sanger_QC_Plate", max_length=64)
    q_cutoff: int = Field(default=20, ge=0, le=60)


class FigmolLinkRequest(_StrictModel):
    chain: str = Field(default="A", max_length=8)
    residue_seq: int = Field(ge=1, le=1_000_000)
    structure_path: str | None = Field(default=None, max_length=512)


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
            supplied = request.headers.get("x-seqclone-token") or ""
            if not _token_matches(supplied):
                return JSONResponse(status_code=403, content={"detail": "Invalid or missing local session token."})
            if path == "/api/cloning/import-dna":
                limit = MAX_UPLOAD_BYTES
            elif path == "/api/cloning/parse-ab1":
                limit = MAX_AB1_UPLOAD_BYTES
            else:
                limit = MAX_JSON_BODY_BYTES
            cl = request.headers.get("content-length")
            if cl and cl.isdigit() and int(cl) > limit:
                return JSONResponse(status_code=413, content={"detail": "Request body exceeds local size cap."})

            # Streaming receive guard: catches Transfer-Encoding: chunked bodies without Content-Length!
            orig_receive = request._receive
            seen_bytes = 0

            async def _bounded_receive():
                nonlocal seen_bytes
                msg = await orig_receive()
                if msg.get("type") == "http.request":
                    seen_bytes += len(msg.get("body", b""))
                    if seen_bytes > limit:
                        raise _BodyTooLargeError()
                return msg

            request._receive = _bounded_receive
            try:
                return await call_next(request)
            except _BodyTooLargeError:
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
        with pool.acquire(x_seqclone_session) as eng:
            return eng.catalog_info()

    @app.get("/api/sample/{sample_name}")
    def get_sample(
        sample_name: str,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> PlainTextResponse:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return PlainTextResponse(eng.load_sample_text(sample_name), media_type="text/plain; charset=utf-8")
        except Exception as exc:
            raise HTTPException(status_code=404, detail=_safe_client_error(exc)) from exc

    @app.post("/api/msa/analyze")
    def msa_analyze(
        req: MsaAnalyzeRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.run_msa(
                    text=req.text,
                    fmt=req.fmt,
                    secondary_structure=req.secondary_structure,
                    plddt_track=req.plddt_track,
                    esmc_entropy_track=req.esmc_entropy_track,
                    mpnn_recovery_track=req.mpnn_recovery_track,
                    similarity_threshold=req.similarity_threshold,
                    max_preview_sequences=req.max_preview_sequences,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/msa/benchmark")
    def msa_benchmark(
        req: MsaBenchmarkRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        with pool.acquire(x_seqclone_session) as eng:
            return eng.run_benchmark_msa(num_sequences=req.num_sequences, length=req.length)

    @app.post("/api/msa/espript-svg")
    def msa_espript_svg(
        req: EspriptRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                svg = eng.render_espript(
                    title=req.title,
                    block_width=req.block_width,
                    max_sequences=req.max_sequences,
                    show_plm_tracks=req.show_plm_tracks,
                    msa_text=req.msa_text,
                    secondary_structure=req.secondary_structure,
                    similarity_threshold=req.similarity_threshold,
                )
                return {"svg": svg}
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/msa/figmol-link")
    def msa_figmol_link(
        req: FigmolLinkRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        with pool.acquire(x_seqclone_session) as eng:
            return eng.figmol_link(
                chain=req.chain, residue_seq=req.residue_seq, structure_path=req.structure_path
            )

    @app.post("/api/antibody/number")
    def antibody_number(
        req: AntibodyRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.number_antibody(sequence=req.sequence, scheme=req.scheme)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/antibody/humanize")
    def antibody_humanize(
        req: HumanizeRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.humanize_antibody(
                    sequence=req.sequence,
                    name=req.name,
                    target_germline=req.target_germline,
                    preserve_vhh_hallmarks=req.preserve_vhh_hallmarks,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/phylo/tree")
    def phylo_tree(
        req: PhyloRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                wl_by_taxon: dict[str, dict[str, Any]] | None = None
                if req.wetlab_text and req.wetlab_text.strip():
                    from seqclone.science.msa import parse_msa_text

                    src = req.msa_text or eng.last_msa_text
                    sids = [r["id"] for r in parse_msa_text(src)["records"]] if src else []
                    wl_res = eng.ingest_wetlab_overlay(req.wetlab_text, sequence_ids=sids, plate_map=req.plate_map)
                    wl_by_taxon = wl_res["by_sequence_id"]
                return eng.build_tree(
                    msa_text=req.msa_text,
                    max_taxa=req.max_taxa,
                    method=req.method,
                    wetlab_by_taxon=wl_by_taxon,
                    bootstrap_replicates=req.bootstrap_replicates,
                    bootstrap_seed=req.bootstrap_seed,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/bridge/figmol-annotations")
    def bridge_figmol_annotations(
        req: FigmolAnnotationsRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.export_figmol_annotations(
                    chain=req.chain,
                    auth_seq_offset=req.auth_seq_offset,
                    construct_id=req.construct_id,
                    structure_path=req.structure_path,
                    sequence=req.sequence,
                    include_msa=req.include_msa,
                    include_humanization=req.include_humanization,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/msa/wetlab-overlay")
    def msa_wetlab_overlay(
        req: WetlabOverlayRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.ingest_wetlab_overlay(
                    text=req.text, sequence_ids=req.sequence_ids, plate_map=req.plate_map
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/cloning/multipart")
    def cloning_multipart(
        req: MultiPartAssemblyRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.run_multipart_assembly(
                    parts=[p.model_dump() for p in req.parts],
                    method=req.method,
                    host=req.host,
                    assembly_name=req.assembly_name,
                    gibson_overlap_bp=req.gibson_overlap_bp,
                    target_tm=req.target_tm,
                    vector_overhang_5=req.vector_overhang_5,
                    vector_overhang_3=req.vector_overhang_3,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/cloning/primer-eval")
    def primer_eval(
        req: PrimerEvalRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.evaluate_primer(
                    seq=req.sequence,
                    oligo_conc_nm=req.oligo_conc_nm,
                    na_conc_mm=req.na_conc_mm,
                    mg_conc_mm=req.mg_conc_mm,
                    dntp_conc_mm=req.dntp_conc_mm,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/cloning/primers")
    def design_primers(
        req: PrimerDesignRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.design_primers(
                    insert_dna=req.insert_dna,
                    target_tm=req.target_tm,
                    fwd_overhang=req.fwd_overhang,
                    rev_overhang=req.rev_overhang,
                    na_conc_mm=req.na_conc_mm,
                    mg_conc_mm=req.mg_conc_mm,
                    dntp_conc_mm=req.dntp_conc_mm,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/cloning/batch")
    def batch_clone(
        req: BatchCloneRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.run_batch_cloning(
                    fasta_text=req.fasta_text,
                    host=req.host,
                    vector_id=req.vector_id,
                    assembly_method=req.assembly_method,
                    fusion_tag=req.fusion_tag,
                    target_tm=req.target_tm,
                    max_constructs=req.max_constructs,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.get("/api/cloning/sanger-demo")
    def cloning_sanger_demo(
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        with pool.acquire(x_seqclone_session) as eng:
            return eng.get_sanger_demo_fixture()

    @app.post("/api/cloning/parse-ab1")
    async def cloning_parse_ab1(
        file: UploadFile = File(...),
        q_cutoff: int = 20,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        if q_cutoff < 0 or q_cutoff > 60:
            raise HTTPException(status_code=400, detail="q_cutoff must be between 0 and 60.")
        raw = await file.read(MAX_AB1_UPLOAD_BYTES + 1)
        if len(raw) > MAX_AB1_UPLOAD_BYTES:
            raise HTTPException(status_code=413, detail="Uploaded .ab1 chromatogram exceeds 20 MB limit.")
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.parse_ab1(raw, filename_hint=file.filename or "sample.ab1", q_cutoff=q_cutoff)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/cloning/verify-sanger")
    def cloning_verify_sanger(
        req: SangerVerifyRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.verify_sanger_clones(
                    reads_text=req.reads_text,
                    reads=[r.model_dump() for r in req.reads] if req.reads else None,
                    expected_constructs=[c.model_dump(exclude_none=True) for c in req.expected_constructs]
                    if req.expected_constructs
                    else None,
                    expected_text=req.expected_text,
                    plate_format=req.plate_format,
                    plate_name=req.plate_name,
                    q_cutoff=req.q_cutoff,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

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
            with pool.acquire(x_seqclone_session) as eng:
                return eng.import_snapgene(raw)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/order/plate")
    def order_plate(
        req: PlateOrderRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.build_order_plate(
                    plate_format=req.plate_format,
                    fill_order=req.fill_order,
                    vendor=req.vendor,
                    plate_name=req.plate_name,
                    strict=req.strict,
                    constructs_override=req.constructs,
                    vector_name_override=req.vector_name,
                )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    @app.post("/api/order/vendor-check")
    def order_vendor_check(
        req: VendorCheckRequest,
        x_seqclone_token: str | None = Header(default=None),
        x_seqclone_session: str | None = Header(default=None),
    ) -> dict[str, Any]:
        _verify(x_seqclone_token)
        try:
            with pool.acquire(x_seqclone_session) as eng:
                return eng.check_vendor_complexity(
                    vendor=req.vendor,
                    constructs=req.constructs,
                    oauth_token=req.oauth_token,
                    dry_run=req.dry_run,
                )
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=_safe_client_error(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=400, detail=_safe_client_error(exc)) from exc

    assets_dir = STATIC_UI_DIR / "assets"
    if assets_dir.exists():
        app.mount("/assets", StaticFiles(directory=str(assets_dir)), name="assets")

    def _serve_static_text(filename: str, media_type: str) -> PlainTextResponse:
        target = STATIC_UI_DIR / filename
        if not target.is_file():
            return PlainTextResponse(
                f"SeqClone frontend asset '{filename}' not built yet. Run `npm run build` inside `web/`.\n",
                status_code=503,
                media_type="text/plain; charset=utf-8",
            )
        return PlainTextResponse(target.read_text(encoding="utf-8"), media_type=media_type)

    @app.get("/robots.txt", response_class=PlainTextResponse)
    def robots_txt() -> PlainTextResponse:
        return _serve_static_text("robots.txt", "text/plain; charset=utf-8")

    @app.get("/sitemap.xml", response_class=PlainTextResponse)
    def sitemap_xml() -> PlainTextResponse:
        return _serve_static_text("sitemap.xml", "application/xml; charset=utf-8")

    @app.get("/llms.txt", response_class=PlainTextResponse)
    def llms_txt() -> PlainTextResponse:
        return _serve_static_text("llms.txt", "text/plain; charset=utf-8")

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
