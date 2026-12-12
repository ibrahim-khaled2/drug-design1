import hashlib
import json
import logging
import re
import secrets
import sqlite3
import time
from contextlib import asynccontextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal
from urllib.parse import unquote

from fastapi import Depends, FastAPI, HTTPException, Query, Request, Response
from fastapi.exceptions import RequestValidationError
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field
from slowapi import Limiter, _rate_limit_exceeded_handler
from slowapi.errors import RateLimitExceeded
from slowapi.middleware import SlowAPIMiddleware
from slowapi.util import get_remote_address

from app.config import settings
from app.db import ensure_compound_columns
from app.core.security import DUMMY_PASSWORD_HASH, get_password_hash, verify_password
from app.services.evidence_confidence import (
    CONFIDENCE_CONFIG,
    calculate_bulk_evidence_confidence,
    calculate_confidence_distribution,
)
from app.services.chemistry import (
    RDKIT_AVAILABLE,
    is_valid_smiles,
    molecular_descriptors,
    rank_similar_compounds,
)
from app.services.target_reporting import build_target_report

ROOT = Path(__file__).resolve().parents[1]
DB_PATH = ROOT / "data" / "dti.db"
APP_VERSION = "1.0.0"
_EMAIL_PATTERN = re.compile(r"^[^@\s]+@[^@\s]+\.[^@\s]+$")
logger = logging.getLogger("dti")
logger.setLevel(getattr(logging, settings.LOG_LEVEL.upper(), logging.INFO))
logger.propagate = False


class JsonLogFormatter(logging.Formatter):
    def format(self, record):
        payload = {
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "level": record.levelname,
            "logger": record.name,
            "message": record.getMessage(),
        }
        for field in ("method", "path", "status_code", "duration_ms", "error_type"):
            if hasattr(record, field):
                payload[field] = getattr(record, field)
        return json.dumps(payload, ensure_ascii=True)


if not logger.handlers:
    log_handler = logging.StreamHandler()
    log_handler.setFormatter(JsonLogFormatter())
    logger.addHandler(log_handler)


def rate_limit_key(request: Request) -> str:
    if settings.TRUST_PROXY_HEADERS:
        forwarded_address = request.headers.get("x-real-ip")
        if forwarded_address:
            return forwarded_address
    return get_remote_address(request)


limiter = Limiter(
    key_func=rate_limit_key,
    default_limits=[settings.RATE_LIMIT_DEFAULT],
    enabled=settings.RATE_LIMIT_ENABLED,
)


class ClosingSQLiteConnection(sqlite3.Connection):
    def __exit__(self, exc_type, exc_value, traceback):
        try:
            return super().__exit__(exc_type, exc_value, traceback)
        finally:
            self.close()


def db():
    connection = sqlite3.connect(
        DB_PATH,
        timeout=30,
        factory=ClosingSQLiteConnection,
    )
    connection.row_factory = sqlite3.Row
    connection.execute("PRAGMA foreign_keys = ON")
    return connection


@asynccontextmanager
async def lifespan(_app: FastAPI):
    connection = db()
    try:
        connection.executescript((ROOT / "schema.sql").read_text(encoding="utf-8"))
        ensure_compound_columns(connection)
    finally:
        connection.close()
    yield


app = FastAPI(
    title="Drug Design API",
    description="Drug-target interaction data and exploratory model status",
    version=APP_VERSION,
    debug=settings.DEBUG,
    docs_url="/docs" if settings.API_DOCS_ENABLED else None,
    redoc_url="/redoc" if settings.API_DOCS_ENABLED else None,
    openapi_url="/openapi.json" if settings.API_DOCS_ENABLED else None,
    lifespan=lifespan,
)
app.state.limiter = limiter
app.add_exception_handler(RateLimitExceeded, _rate_limit_exceeded_handler)
app.add_middleware(SlowAPIMiddleware)

cors_origins = [origin.strip() for origin in settings.CORS_ORIGINS.split(",") if origin.strip()]
if "*" in cors_origins:
    raise ValueError("CORS_ORIGINS must list explicit origins when session cookies are enabled.")
app.add_middleware(
    CORSMiddleware,
    allow_origins=cors_origins,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


@app.middleware("http")
async def structured_request_logging(request: Request, call_next):
    started_at = time.monotonic()
    try:
        response = await call_next(request)
    except Exception as exc:
        logger.error(
            "request_failed",
            extra={
                "method": request.method,
                "path": request.url.path,
                "error_type": type(exc).__name__,
            },
        )
        raise
    logger.info(
        "request_completed",
        extra={
            "method": request.method,
            "path": request.url.path,
            "status_code": response.status_code,
            "duration_ms": round((time.monotonic() - started_at) * 1000, 2),
        },
    )
    return response


class PredictRequest(BaseModel):
    input_type: str = Field(min_length=1, max_length=16)
    value: str = Field(min_length=1, max_length=65536)
    top_n: int = Field(default=20, ge=1, le=100)
    min_confidence: Literal["high", "medium", "low"] | None = None
    exclude_single_measurement: bool = False
    ranking: Literal["experimental", "predicted"] = "experimental"
    candidate_pool: int = Field(default=200, ge=1, le=500)


class BatchRequest(BaseModel):
    compounds: list[str] = Field(min_length=1, max_length=100)
    protein: str | None = Field(default=None, max_length=32)
    top_n: int = Field(default=20, ge=1, le=100)
    min_confidence: Literal["high", "medium", "low"] | None = None
    exclude_single_measurement: bool = False


class BaselinePredictRequest(BaseModel):
    dataset: Literal["davis", "kiba", "bindingdb_kd"]
    target_sequence: str = Field(min_length=20, max_length=10000)
    smiles: list[str] = Field(min_length=1, max_length=50)


class AdmetRequest(BaseModel):
    smiles: str = Field(min_length=1, max_length=4096)


class RegisterRequest(BaseModel):
    email: str = Field(min_length=3, max_length=320)
    password: str = Field(min_length=12, max_length=128)


class LoginRequest(BaseModel):
    email: str = Field(min_length=3, max_length=320)
    password: str = Field(min_length=1, max_length=128)


def evidence_uncertainty(connection, compound_id: int, protein_id: int | None, affinity: float | None):
    where = "compound_id = ?"
    arguments = [compound_id]
    if protein_id is not None:
        where += " AND protein_id = ?"
        arguments.append(protein_id)
    rows = connection.execute(
        f"""
        SELECT pchembl_value
        FROM activities
        WHERE {where} AND pchembl_value IS NOT NULL
        """,
        arguments,
    ).fetchall()
    values = [row[0] for row in rows if row[0] is not None]
    support = len(values)
    spread = max(values) - min(values) if len(values) > 1 else 0.0
    if support >= 5 and spread <= 1.5:
        level = "High"
    elif support >= 2:
        level = "Medium"
    else:
        level = "Low"
    mean = sum(values) / len(values) if values else affinity
    return {
        "level": level,
        "supporting_records": support,
        "measurement_spread": round(spread, 3),
        "mean_pchembl": round(mean, 3) if mean is not None else None,
    }


def _confidence_filter(payload_value, query_value):
    return query_value if isinstance(query_value, str) else payload_value


def _meets_confidence(confidence, minimum):
    if not minimum:
        return True
    order = {"low": 0, "medium": 1, "high": 2}
    return confidence is not None and order[confidence["level"]] >= order[minimum]


def _exclude_single_filter(payload_value, query_value):
    return bool(payload_value or query_value)


def _passes_confidence_filters(confidence, minimum, exclude_single_measurement):
    if not _meets_confidence(confidence, minimum):
        return False
    if exclude_single_measurement and (
        confidence is None or confidence["single_measurement"]
    ):
        return False
    return True


def error_payload(error: str, detail):
    return JSONResponse(
        status_code=detail if isinstance(detail, int) else 500,
        content={"error": error, "detail": "Internal server error" if error == "internal_error" else detail},
    )


@app.exception_handler(HTTPException)
async def http_error_handler(_request, exc):
    detail = exc.detail
    if isinstance(detail, dict):
        detail_error = detail.get("error", "http_error")
        detail_message = detail.get("detail", "Request failed.")
    else:
        detail_error = "not_found" if exc.status_code == 404 else "http_error"
        detail_message = detail
    return JSONResponse(
        status_code=exc.status_code,
        content={"error": detail_error, "detail": detail_message},
    )


@app.exception_handler(RequestValidationError)
async def validation_error_handler(request: Request, exc):
    errors = exc.errors()
    if request.url.path in {"/api/auth/register", "/api/auth/login"}:
        errors = [
            {key: value for key, value in error.items() if key != "input"}
            for error in errors
        ]
    return JSONResponse(
        status_code=422,
        content={"error": "validation_error", "detail": errors},
    )


def _normalize_email(email: str) -> str:
    normalized = email.strip().lower()
    if not _EMAIL_PATTERN.fullmatch(normalized):
        raise HTTPException(422, {"error": "validation_error", "detail": "Enter a valid email address."})
    return normalized


def _create_session(connection, user_id: int) -> tuple[str, int]:
    now = int(time.time())
    expires_at = now + settings.SESSION_TTL_HOURS * 60 * 60
    token = secrets.token_urlsafe(32)
    connection.execute("DELETE FROM sessions WHERE expires_at <= ?", (now,))
    connection.execute(
        "INSERT INTO sessions (user_id, token_hash, expires_at, created_at) VALUES (?, ?, ?, ?)",
        (
            user_id,
            hashlib.sha256(token.encode("utf-8")).hexdigest(),
            expires_at,
            datetime.now(timezone.utc).isoformat(),
        ),
    )
    return token, expires_at


def _set_session_cookie(response: Response, token: str, expires_at: int):
    response.set_cookie(
        key=settings.SESSION_COOKIE_NAME,
        value=token,
        max_age=max(0, expires_at - int(time.time())),
        httponly=True,
        secure=settings.SESSION_COOKIE_SECURE,
        samesite="lax",
        path="/",
    )


def get_current_user(request: Request):
    token = request.cookies.get(settings.SESSION_COOKIE_NAME)
    if not token:
        raise HTTPException(401, {"error": "unauthorized", "detail": "Authentication required."})

    connection = db()
    try:
        row = connection.execute(
            """
            SELECT users.id, users.email
            FROM sessions
            JOIN users ON users.id = sessions.user_id
            WHERE sessions.token_hash = ? AND sessions.expires_at > ?
            """,
            (
                hashlib.sha256(token.encode("utf-8")).hexdigest(),
                int(time.time()),
            ),
        ).fetchone()
    finally:
        connection.close()

    if row is None:
        raise HTTPException(401, {"error": "unauthorized", "detail": "Session is invalid or expired."})
    return {"id": row["id"], "email": row["email"]}


@app.get("/health")
def health():
    return {"status": "ok", "layer": "data", "version": app.version}


@app.get("/api/health")
def api_health():
    return {
        "status": "ok",
        "app_version": app.version,
        "evidence_confidence_formula_version": CONFIDENCE_CONFIG["formula_version"],
    }


@app.post("/api/auth/register", status_code=201)
@limiter.limit(settings.RATE_LIMIT_AUTH)
def register(payload: RegisterRequest, request: Request, response: Response):
    email = _normalize_email(payload.email)
    password_hash = get_password_hash(payload.password)
    connection = db()
    try:
        cursor = connection.execute(
            "INSERT OR IGNORE INTO users (email, password_hash, created_at) VALUES (?, ?, ?)",
            (email, password_hash, datetime.now(timezone.utc).isoformat()),
        )
        if cursor.rowcount == 0:
            connection.rollback()
            raise HTTPException(409, {"error": "conflict", "detail": "An account with this email already exists."})
        user_id = cursor.lastrowid
        token, expires_at = _create_session(connection, user_id)
        connection.commit()
    finally:
        connection.close()

    _set_session_cookie(response, token, expires_at)
    return {"id": user_id, "email": email}


@app.post("/api/auth/login")
@limiter.limit(settings.RATE_LIMIT_AUTH)
def login(payload: LoginRequest, request: Request, response: Response):
    email = _normalize_email(payload.email)
    connection = db()
    try:
        user = connection.execute(
            "SELECT id, email, password_hash FROM users WHERE email = ?",
            (email,),
        ).fetchone()
        if user is None:
            verify_password(payload.password, DUMMY_PASSWORD_HASH)
            raise HTTPException(401, {"error": "unauthorized", "detail": "Invalid email or password."})
        if not verify_password(payload.password, user["password_hash"]):
            raise HTTPException(401, {"error": "unauthorized", "detail": "Invalid email or password."})
        token, expires_at = _create_session(connection, user["id"])
        connection.commit()
    finally:
        connection.close()

    _set_session_cookie(response, token, expires_at)
    return {"id": user["id"], "email": user["email"]}


@app.post("/api/auth/logout")
def logout(request: Request, response: Response):
    token = request.cookies.get(settings.SESSION_COOKIE_NAME)
    if token:
        connection = db()
        try:
            connection.execute(
                "DELETE FROM sessions WHERE token_hash = ?",
                (hashlib.sha256(token.encode("utf-8")).hexdigest(),),
            )
            connection.commit()
        finally:
            connection.close()

    response.delete_cookie(
        key=settings.SESSION_COOKIE_NAME,
        httponly=True,
        secure=settings.SESSION_COOKIE_SECURE,
        samesite="lax",
        path="/",
    )
    return {"status": "ok"}


@app.get("/api/account/me")
def account_me(user=Depends(get_current_user)):
    return user


@app.get("/api/stats")
def stats():
    with db() as connection:
        return {
            "proteins": connection.execute("SELECT COUNT(*) FROM proteins").fetchone()[0],
            "compounds": connection.execute("SELECT COUNT(*) FROM compounds").fetchone()[0],
            "activities": connection.execute("SELECT COUNT(*) FROM activities").fetchone()[0],
            "activities_with_pchembl": connection.execute(
                "SELECT COUNT(*) FROM activities WHERE pchembl_value IS NOT NULL"
            ).fetchone()[0],
            "assay_types": [
                row[0] for row in connection.execute(
                    "SELECT DISTINCT assay_type FROM activities WHERE assay_type IS NOT NULL ORDER BY assay_type"
                )
            ],
            "standard_types": [
                row[0] for row in connection.execute(
                    "SELECT DISTINCT standard_type FROM activities WHERE standard_type IS NOT NULL ORDER BY standard_type"
                )
            ],
        }


@app.get("/api/proteins")
def proteins(q: str | None = None, limit: int = Query(25, ge=1, le=100), offset: int = Query(0, ge=0)):
    arguments = []
    where = ""
    if q:
        like = f"%{q.strip()}%"
        where = "WHERE chembl_id LIKE ? OR name LIKE ? OR pdb_id LIKE ? OR uniprot_id LIKE ?"
        arguments = [like, like, like, like]
    with db() as connection:
        total = connection.execute(f"SELECT COUNT(*) FROM proteins {where}", arguments).fetchone()[0]
        rows = connection.execute(
            f"""
            SELECT p.*, COALESCE(a.activity_count, 0) AS activity_count
            FROM proteins p LEFT JOIN (
                SELECT protein_id, COUNT(*) AS activity_count FROM activities GROUP BY protein_id
            ) a ON a.protein_id = p.id
            {where}
            ORDER BY activity_count DESC, p.name
            LIMIT ? OFFSET ?
            """,
            arguments + [limit, offset],
        ).fetchall()
    return {
        "total": total,
        "limit": limit,
        "offset": offset,
        "items": [
            {key: row[key] for key in (
                "chembl_id", "name", "organism", "target_type", "uniprot_id", "pdb_id"
            )} | {"fasta": None, "activity_count": row["activity_count"]}
            for row in rows
        ],
    }


@app.get("/api/proteins/{chembl_id}")
def protein_detail(chembl_id: str):
    with db() as connection:
        protein = connection.execute(
            "SELECT * FROM proteins WHERE chembl_id = ?", (unquote(chembl_id).upper(),)
        ).fetchone()
        if not protein:
            raise HTTPException(404, "Protein not found")
        count = connection.execute(
            "SELECT COUNT(*) FROM activities WHERE protein_id = ?", (protein["id"],)
        ).fetchone()[0]
    return {key: protein[key] for key in protein.keys()} | {"activity_count": count}


@app.get("/api/proteins/{chembl_id}/top-ligands")
def top_ligands(chembl_id: str, limit: int = Query(20, ge=1, le=100)):
    with db() as connection:
        protein = connection.execute(
            "SELECT * FROM proteins WHERE chembl_id = ?", (chembl_id.upper(),)
        ).fetchone()
        if not protein:
            raise HTTPException(404, "Protein not found")
        rows = connection.execute(
            """
            SELECT c.id AS compound_id, c.chembl_id, c.name, c.smiles,
                   MAX(a.pchembl_value) AS pchembl_value,
                   a.standard_type, a.standard_value, a.standard_units, a.assay_chembl_id
            FROM activities a JOIN compounds c ON c.id = a.compound_id
            WHERE a.protein_id = ? AND a.pchembl_value IS NOT NULL
            GROUP BY c.id
            ORDER BY pchembl_value DESC
            LIMIT ?
            """,
            (protein["id"], limit),
        ).fetchall()
        confidences = calculate_bulk_evidence_confidence(
            connection,
            [(row["compound_id"], protein["id"]) for row in rows],
        )
    return [
        {
            "chembl_id": row["chembl_id"],
            "name": row["name"],
            "smiles": row["smiles"],
            "pchembl_value": row["pchembl_value"],
            "standard_type": row["standard_type"],
            "standard_value": row["standard_value"],
            "standard_units": row["standard_units"],
            "assay_chembl_id": row["assay_chembl_id"],
            "pdb": protein["pdb_id"],
            "evidence_confidence": confidences[(row["compound_id"], protein["id"])],
        }
        for row in rows
    ]


@app.get("/api/report/target/{target_id}")
def target_report(target_id: str, lang: Literal["en", "ar"] = "en"):
    with db() as connection:
        report = build_target_report(
            connection,
            target_id,
            lang=lang,
            chembl_version=settings.chembl_version,
            chembl_download_date=settings.chembl_download_date,
        )
    if report is None:
        raise HTTPException(404, "Protein not found")
    return report


@app.get("/api/compounds")
def compounds(q: str | None = None, limit: int = Query(25, ge=1, le=100), offset: int = Query(0, ge=0)):
    arguments = []
    where = ""
    if q:
        like = f"%{q.strip()}%"
        where = "WHERE chembl_id LIKE ? OR name LIKE ? OR smiles LIKE ? OR iupac_name LIKE ?"
        arguments = [like, like, like, like]
    with db() as connection:
        total = connection.execute(f"SELECT COUNT(*) FROM compounds {where}", arguments).fetchone()[0]
        rows = connection.execute(
            f"""
            SELECT c.*, COALESCE(a.activity_count, 0) AS activity_count
            FROM compounds c LEFT JOIN (
                SELECT compound_id, COUNT(*) AS activity_count FROM activities GROUP BY compound_id
            ) a ON a.compound_id = c.id
            {where}
            ORDER BY c.chembl_id
            LIMIT ? OFFSET ?
            """,
            arguments + [limit, offset],
        ).fetchall()
    return {
        "total": total,
        "limit": limit,
        "offset": offset,
        "items": [
            {key: row[key] for key in row.keys()} | {"lipinski": None, "tpsa": None}
            for row in rows
        ],
    }


from functools import lru_cache


@lru_cache(maxsize=2048)
def _structure_svg(smiles: str, width: int, height: int) -> str | None:
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.drawOptions().clearBackground = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


@app.get("/api/compounds/{chembl_id}/structure.svg")
def compound_structure(chembl_id: str, w: int = Query(160, ge=60, le=600), h: int = Query(120, ge=60, le=600)):
    with db() as connection:
        row = connection.execute(
            "SELECT smiles FROM compounds WHERE chembl_id = ?", (chembl_id.upper(),)
        ).fetchone()
    if not row or not row["smiles"]:
        raise HTTPException(404, "Compound structure not found")
    svg = _structure_svg(row["smiles"], w, h)
    if svg is None:
        raise HTTPException(404, "Compound structure not found")
    return Response(content=svg, media_type="image/svg+xml", headers={"Cache-Control": "public, max-age=86400"})


@app.get("/api/compounds/{chembl_id}")
def compound_detail(chembl_id: str):
    with db() as connection:
        compound = connection.execute(
            "SELECT * FROM compounds WHERE chembl_id = ?", (chembl_id.upper(),)
        ).fetchone()
        if not compound:
            raise HTTPException(404, "Compound not found")
        count = connection.execute(
            "SELECT COUNT(*) FROM activities WHERE compound_id = ?", (compound["id"],)
        ).fetchone()[0]
        descriptor_values = molecular_descriptors(compound["smiles"])
        lipinski = descriptor_values["lipinski"]
        if compound["ro5_violations"] is not None:
            lipinski = {
                "passes": compound["ro5_violations"] == 0,
                "violations": compound["ro5_violations"],
                "source": "ChEMBL stored properties",
            }
    return {key: compound[key] for key in compound.keys()} | descriptor_values | {
        "activity_count": count,
        "lipinski": lipinski,
    }


@app.get("/api/activities")
def activities(
    compound: str | None = None,
    protein: str | None = None,
    standard_type: str | None = None,
    q: str | None = None,
    min_pchembl: float | None = None,
    limit: int = Query(25, ge=1, le=100),
    offset: int = Query(0, ge=0),
):
    clauses = []
    arguments = []
    if compound:
        clauses.append("c.chembl_id = ?")
        arguments.append(compound.upper())
    if protein:
        clauses.append("p.chembl_id = ?")
        arguments.append(protein.upper())
    if standard_type:
        clauses.append("a.standard_type = ?")
        arguments.append(standard_type)
    if min_pchembl is not None:
        clauses.append("a.pchembl_value >= ?")
        arguments.append(min_pchembl)
    if q and q.strip():
        like = f"%{q.strip()}%"
        clauses.append(
            "("
            "COALESCE(c.name, '') LIKE ? OR c.chembl_id LIKE ? OR "
            "COALESCE(p.name, '') LIKE ? OR p.chembl_id LIKE ? OR "
            "COALESCE(a.assay_chembl_id, '') LIKE ? OR "
            "COALESCE(a.assay_description, '') LIKE ?"
            ")"
        )
        arguments.extend([like, like, like, like, like, like])
    where = f"WHERE {' AND '.join(clauses)}" if clauses else ""
    with db() as connection:
        total = connection.execute(
            f"""
            SELECT COUNT(*) FROM activities a
            JOIN compounds c ON c.id = a.compound_id
            JOIN proteins p ON p.id = a.protein_id {where}
            """,
            arguments,
        ).fetchone()[0]
        rows = connection.execute(
            f"""
            SELECT a.*, c.chembl_id AS compound_chembl_id, c.name AS compound_name,
                   c.smiles, p.chembl_id AS protein_chembl_id, p.name AS protein_name, p.pdb_id
            FROM activities a
            JOIN compounds c ON c.id = a.compound_id
            JOIN proteins p ON p.id = a.protein_id
            {where}
            ORDER BY a.pchembl_value DESC NULLS LAST, a.id
            LIMIT ? OFFSET ?
            """,
            arguments + [limit, offset],
        ).fetchall()
        confidences = calculate_bulk_evidence_confidence(
            connection,
            [(row["compound_id"], row["protein_id"]) for row in rows],
        )
    return {
        "total": total,
        "limit": limit,
        "offset": offset,
        "items": [
            dict(row) | {
                "evidence_confidence": confidences[(row["compound_id"], row["protein_id"])]
            }
            for row in rows
        ],
    }


def _served_model_predictions(sequence: str | None, smiles_values: list[str], dataset: str = "davis"):
    """Score candidate SMILES against the served DTI regressor.

    Returns the service payload, or None with a reason when the model cannot be
    applied, so the caller can fall back to experimental ranking and say why.
    """
    if not model_status()["available"]:
        return None, "The served model did not pass its cold-protein gate, so predicted ranking is unavailable."
    if not sequence or not sequence.strip():
        return None, "This target has no stored sequence, which the model needs as input."
    if not smiles_values:
        return None, "No candidate compound has a stored SMILES string."
    try:
        from app.services.dti_baseline import predict as baseline_predict

        return baseline_predict(dataset, sequence, smiles_values), None
    except Exception as error:  # pragma: no cover - depends on local model files
        logger.warning(
            "served model prediction failed: %s",
            error,
            extra={"error_type": type(error).__name__},
        )
        return None, f"The served model could not be loaded or applied: {error}"


@app.post("/api/predict")
def predict(
    payload: PredictRequest,
    min_confidence: Literal["high", "medium", "low"] | None = None,
    exclude_single_measurement: bool = False,
):
    value = payload.value.strip()
    input_type = payload.input_type.lower()
    if input_type not in {"pdb", "protein", "fasta"}:
        raise HTTPException(
            422,
            {"error": "validation_error", "detail": "input_type must be fasta, pdb, or protein."},
        )
    confidence_filter = _confidence_filter(payload.min_confidence, min_confidence)
    exclude_single = _exclude_single_filter(
        payload.exclude_single_measurement, exclude_single_measurement
    )
    needs_confidence_filter = bool(confidence_filter or exclude_single)
    wants_prediction = payload.ranking == "predicted"
    needs_full_scan = needs_confidence_filter or wants_prediction
    protein = None
    protein_id = None
    pdb = None
    with db() as connection:
        if input_type == "pdb":
            protein = connection.execute(
                "SELECT * FROM proteins WHERE pdb_id = ?", (value.upper(),)
            ).fetchone()
        elif input_type == "protein":
            protein = connection.execute(
                "SELECT * FROM proteins WHERE pdb_id = ? OR chembl_id = ?",
                (value.upper(), value.upper()),
            ).fetchone()
        elif input_type == "fasta":
            sequence = "".join(
                line.strip().upper()
                for line in value.splitlines()
                if line.strip() and not line.strip().startswith(">")
            )
            if not sequence:
                raise HTTPException(
                    422,
                    {"error": "validation_error", "detail": "FASTA sequence is empty."},
                )
            allowed_residues = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*-")
            if not set(sequence) <= allowed_residues:
                raise HTTPException(
                    422,
                    {"error": "validation_error", "detail": "FASTA contains unsupported characters."},
                )
            for candidate in connection.execute(
                "SELECT * FROM proteins WHERE fasta IS NOT NULL"
            ).fetchall():
                candidate_sequence = "".join(
                    line.strip().upper()
                    for line in (candidate["fasta"] or "").splitlines()
                    if line.strip() and not line.strip().startswith(">")
                )
                if candidate_sequence and (
                    sequence in candidate_sequence or candidate_sequence in sequence
                ):
                    protein = candidate
                    break
        if protein is None:
            raise HTTPException(
                404,
                {
                    "error": "target_not_found",
                    "detail": "No stored protein matches the supplied target.",
                },
            )

        protein_id = protein["id"]
        pdb = protein["pdb_id"]
        limit_clause = "" if needs_full_scan else " LIMIT ?"
        arguments = (
            (protein["id"],)
            if needs_full_scan
            else (protein["id"], payload.top_n)
        )
        rows = connection.execute(
            f"""
            SELECT c.id AS compound_id, c.chembl_id, c.name, c.smiles, MAX(a.pchembl_value) AS affinity
            FROM activities a JOIN compounds c ON c.id = a.compound_id
            WHERE a.protein_id = ? AND a.pchembl_value IS NOT NULL
            GROUP BY c.id ORDER BY affinity DESC{limit_clause}
            """,
            arguments,
        ).fetchall()
        confidences = (
            calculate_bulk_evidence_confidence(
                connection,
                [(row["compound_id"], protein_id) for row in rows],
            )
            if protein_id is not None
            else {}
        )
        if needs_confidence_filter:
            rows = [
                row for row in rows
                if _passes_confidence_filters(
                    confidences[(row["compound_id"], protein_id)],
                    confidence_filter,
                    exclude_single,
                )
            ]
        rows = rows[:payload.candidate_pool if wants_prediction else payload.top_n]
        evidence_rows = [
            {
                "row": row,
                "evidence_confidence": confidences.get((row["compound_id"], protein_id)),
                "uncertainty": evidence_uncertainty(
                    connection,
                    row["compound_id"],
                    protein_id,
                    row["affinity"],
                ),
            }
            for row in rows
        ]

    model_output = None
    fallback_reason = None
    if wants_prediction:
        model_output, fallback_reason = _served_model_predictions(
            protein["fasta"],
            [item["row"]["smiles"] or "" for item in evidence_rows if item["row"]["smiles"]],
        )
    scored_by_smiles = {}
    if model_output:
        scored_by_smiles = {row["input"]: row for row in model_output["results"]}

    results = []
    for item in evidence_rows:
        smiles = item["row"]["smiles"] or ""
        scored = scored_by_smiles.get(smiles)
        results.append(
            {
                "name": item["row"]["name"] or "Unknown",
                "chembl_id": item["row"]["chembl_id"],
                "smiles": smiles,
                "predicted_affinity": item["row"]["affinity"] or 0,
                "dl_probability": None,
                "ml_probability": None,
                "prediction_source": "ChEMBL pChEMBL ranking",
                "vina_score": None,
                "pdb": pdb,
                "uncertainty": item["uncertainty"],
                "evidence_confidence": item["evidence_confidence"],
                "evidence_label": "Experimental",
                "model_affinity": (scored or {}).get("prediction"),
                "model_affinity_scale": (model_output or {}).get("affinity_scale"),
                "model_confidence": (scored or {}).get("confidence"),
                "model_uncertainty": (scored or {}).get("uncertainty"),
                "model_applicability_domain": (scored or {}).get("applicability_domain"),
            }
        )

    applied = "experimental"
    if model_output:
        applied = "predicted"
        # Candidates the model declined to score (outside its applicability
        # domain) keep their experimental order below every scored candidate.
        results.sort(
            key=lambda result: (
                result["model_affinity"] is not None,
                result["model_affinity"] if result["model_affinity"] is not None else 0.0,
            ),
            reverse=True,
        )
        for result in results:
            if result["model_affinity"] is not None:
                result["prediction_source"] = (
                    f"{model_output['dataset']} RandomForest predicted {model_output['affinity_scale']}"
                )
        scored_count = sum(1 for result in results if result["model_affinity"] is not None)
        if not scored_count:
            applied = "experimental"
            fallback_reason = (
                "No candidate fell inside the model's applicability domain, "
                "so the experimental order was kept."
            )

    return {
        "results": results[:payload.top_n],
        "ranking": {
            "requested": payload.ranking,
            "applied": applied,
            "reason": fallback_reason,
            "candidates_considered": len(evidence_rows),
            "candidates_scored": sum(
                1 for result in results if result["model_affinity"] is not None
            ),
        },
        "model": model_status(),
    }


@app.post("/api/batch-predict")
def batch_predict(
    payload: BatchRequest,
    min_confidence: Literal["high", "medium", "low"] | None = None,
    exclude_single_measurement: bool = False,
):
    confidence_filter = _confidence_filter(payload.min_confidence, min_confidence)
    exclude_single = _exclude_single_filter(
        payload.exclude_single_measurement, exclude_single_measurement
    )
    with db() as connection:
        protein = None
        if payload.protein:
            protein = connection.execute(
                "SELECT * FROM proteins WHERE pdb_id = ? OR chembl_id = ?",
                (payload.protein.upper(), payload.protein.upper()),
            ).fetchone()
        if (confidence_filter or exclude_single) and not protein:
            raise HTTPException(
                422,
                {
                    "error": "validation_error",
                    "detail": "A known target is required to filter by evidence confidence.",
                },
            )
        resolved = []
        unresolved = []
        for raw in payload.compounds[: payload.top_n]:
            token = raw.strip()
            if not token:
                continue
            compound = connection.execute(
                "SELECT * FROM compounds WHERE chembl_id = ? OR name = ? OR smiles = ?",
                (token.upper(), token, token),
            ).fetchone()
            if not compound:
                unresolved.append(token)
                continue
            affinity = None
            if protein:
                affinity = connection.execute(
                    "SELECT MAX(pchembl_value) FROM activities WHERE compound_id = ? AND protein_id = ?",
                    (compound["id"], protein["id"]),
                ).fetchone()[0]
            resolved.append({
                "name": compound["name"] or "Unknown",
                "chembl_id": compound["chembl_id"],
                "smiles": compound["smiles"] or "",
                "predicted_affinity": affinity if affinity is not None else 0,
                "protein_affinity": affinity,
                "vina_score": None,
                "pdb": protein["pdb_id"] if protein else None,
                "evidence_type": "ChEMBL activity lookup",
                "_compound_id": compound["id"],
            })
        confidences = (
            calculate_bulk_evidence_confidence(
                connection,
                [(item["_compound_id"], protein["id"]) for item in resolved],
            )
            if protein
            else {}
        )
        filtered = []
        for item in resolved:
            confidence = (
                confidences[(item["_compound_id"], protein["id"])]
                if protein
                else None
            )
            if not _passes_confidence_filters(
                confidence, confidence_filter, exclude_single
            ):
                continue
            filtered.append(
                {key: value for key, value in item.items() if key != "_compound_id"}
                | {"evidence_confidence": confidence}
            )
    return {
        "results": filtered,
        "unresolved": unresolved,
        "count": len(filtered),
        "model": model_status(),
        "caveat": "Historical ChEMBL evidence lookup; see screening results for model outputs.",
    }


def read_metric(path: Path):
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None


def tox21_runtime_available():
    if not settings.ENABLE_TOX21 or not RDKIT_AVAILABLE:
        return False
    metrics = read_metric(ROOT / "models" / "tox21_metrics.json")
    if not metrics or metrics.get("macro_roc_auc", 0) <= 0.5:
        return False
    if not (ROOT / "models" / "tox21_model.pt").exists():
        return False
    try:
        import torch
    except (ImportError, OSError):
        return False
    return torch is not None


@app.get("/api/baseline/status")
def baseline_model_status():
    from app.services.dti_baseline import baseline_status

    return baseline_status()


@app.post("/api/baseline/predict")
def baseline_predict(payload: BaselinePredictRequest):
    from app.services.dti_baseline import predict

    try:
        return predict(payload.dataset, payload.target_sequence, payload.smiles)
    except FileNotFoundError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@app.get("/api/model/status")
def model_status():
    dl = read_metric(ROOT / "models" / "dti_metrics.json")
    ml = read_metric(ROOT / "models" / "dti_benchmark_metrics.json")
    served = read_metric(ROOT / "models" / "baseline" / "served_metrics.json")
    tox21 = (
        read_metric(ROOT / "models" / "tox21_metrics.json")
        if settings.ENABLE_TOX21
        else None
    )
    rdkit_available = RDKIT_AVAILABLE
    tox21_available = tox21_runtime_available()
    split_metrics = (served or {}).get("test_metrics", {})
    cold_protein_ci = split_metrics.get("cold_protein", {}).get("concordance_index")
    per_drug_ci = (served or {}).get("training", {}).get("cold_protein_per_drug_ci")
    margin = (
        float(cold_protein_ci) - float(per_drug_ci)
        if cold_protein_ci is not None and per_drug_ci is not None
        else None
    )
    served_available = bool(
        cold_protein_ci is not None and per_drug_ci is not None
        and float(cold_protein_ci) > 0.5 and float(cold_protein_ci) > float(per_drug_ci)
    )
    return {
        "available": served_available,
        "type": "Davis RandomForest DTI regressor" if served_available else "pChEMBL ranking fallback",
        "reason": None if served_available else "Trained model is missing or did not exceed chance on cold-protein validation.",
        "cold_protein_ci": cold_protein_ci,
        "per_drug_ci": per_drug_ci,
        "margin": margin,
        "served_model_metrics": served,
        "dual_gru_metrics": dl,
        "metrics": dl,
        "metrics_caveat": "Not prospective or clinical validation.",
        "ml_baseline": {
            "available": bool(ml),
            "type": "Hashed character n-gram logistic regression" if ml else None,
            "metrics": ml,
            "deployment_ready": bool(ml and ml.get("deployment_ready")),
            "reason": "Cold-protein benchmark is not deployment-ready.",
        },
        "chemistry_tools": {
            "rdkit_available": rdkit_available,
            "reason": None if rdkit_available else "RDKit could not load its native extension in this Python environment",
        },
        "docking": {"available": False, "reason": "No molecular docking executable is configured"},
        "admet": {
            "enabled": settings.ENABLE_TOX21,
            "available": tox21_available,
            "type": "Tox21 assay classifier" if tox21_available else None,
            "metrics": tox21,
            "scope": (
                "12 specific in-vitro assay endpoints; not a complete ADMET profile"
                if settings.ENABLE_TOX21
                else None
            ),
        },
    }


@app.get("/api/evidence")
def evidence():
    with db() as connection:
        proteins = connection.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
        compounds = connection.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        activities = connection.execute("SELECT COUNT(*) FROM activities").fetchone()[0]
        pchembl = connection.execute(
            "SELECT COUNT(*) FROM activities WHERE pchembl_value IS NOT NULL"
        ).fetchone()[0]
        missing_smiles = connection.execute(
            "SELECT COUNT(*) FROM compounds WHERE smiles IS NULL OR smiles = ''"
        ).fetchone()[0]
        missing_fasta = connection.execute(
            "SELECT COUNT(*) FROM proteins WHERE fasta IS NULL OR fasta = ''"
        ).fetchone()[0]
        organism_count = connection.execute(
            "SELECT COUNT(DISTINCT organism) FROM proteins WHERE organism IS NOT NULL"
        ).fetchone()[0]
        year_row = connection.execute(
            "SELECT MIN(document_year), MAX(document_year) FROM activities WHERE document_year IS NOT NULL"
        ).fetchone()
        assay_rows = connection.execute(
            """
            SELECT COALESCE(standard_type, 'Unknown') AS type, COUNT(*) AS count
            FROM activities GROUP BY COALESCE(standard_type, 'Unknown')
            ORDER BY count DESC LIMIT 12
            """
        ).fetchall()
        confidence_distribution = calculate_confidence_distribution(connection)
    return {
        "dataset": {
            "proteins": proteins,
            "compounds": compounds,
            "activities": activities,
            "activities_with_pchembl": pchembl,
            "pchembl_coverage": round(pchembl / activities, 4) if activities else 0,
            "missing_smiles": missing_smiles,
            "missing_fasta": missing_fasta,
            "year_range": [year_row[0], year_row[1]] if year_row and year_row[0] is not None else None,
            "organism_coverage": organism_count,
            "release": settings.chembl_version or "Not available (not recorded)",
            "download_date": (
                settings.chembl_download_date or "Not available (not recorded)"
            ),
            "assay_types": [{"type": row["type"], "count": row["count"]} for row in assay_rows],
        },
        "model_card": model_status(),
        "evidence_confidence": {
            "config": CONFIDENCE_CONFIG,
            "distribution": confidence_distribution,
        },
        "limitations": [
            "Historical pChEMBL activity values describe recorded assay results.",
            "Unrecorded compound-target pairs are provisional negatives and are not confirmed inactive.",
        ],
    }


@app.get("/api/evidence-confidence")
def evidence_confidence(compound_id: str, target_id: str):
    with db() as connection:
        def find_entity(table, identifier):
            if identifier.isdecimal():
                row = connection.execute(
                    f"SELECT * FROM {table} WHERE id = ?", (int(identifier),)
                ).fetchone()
                if row:
                    return row
            return connection.execute(
                f"SELECT * FROM {table} WHERE chembl_id = ?",
                (identifier.upper(),),
            ).fetchone()

        compound = find_entity("compounds", compound_id)
        target = find_entity("proteins", target_id)
        if not compound:
            raise HTTPException(404, "Compound not found")
        if not target:
            raise HTTPException(404, "Target not found")
        confidence = calculate_bulk_evidence_confidence(
            connection, [(compound["id"], target["id"])]
        )[(compound["id"], target["id"])]
    return {
        "compound_id": compound["id"],
        "compound_chembl_id": compound["chembl_id"],
        "target_id": target["id"],
        "target_chembl_id": target["chembl_id"],
        **confidence,
    }


@app.get("/api/quality")
def quality_profile():
    with db() as connection:
        compounds = connection.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        missing_smiles = connection.execute(
            "SELECT COUNT(*) FROM compounds WHERE smiles IS NULL OR smiles = ''"
        ).fetchone()[0]
        activities = connection.execute("SELECT COUNT(*) FROM activities").fetchone()[0]
        pchembl = connection.execute(
            "SELECT COUNT(*) FROM activities WHERE pchembl_value IS NOT NULL"
        ).fetchone()[0]
        duplicate_measurements = connection.execute(
            """
            SELECT COUNT(*) FROM (
                SELECT compound_id, protein_id, COUNT(*) AS n
                FROM activities
                WHERE pchembl_value IS NOT NULL
                GROUP BY compound_id, protein_id
                HAVING n > 1
            )
            """
        ).fetchone()[0]
        assay_types = connection.execute(
            """
            SELECT COALESCE(standard_type, 'Unknown') AS type, COUNT(*) AS count
            FROM activities GROUP BY COALESCE(standard_type, 'Unknown')
            ORDER BY count DESC LIMIT 20
            """
        ).fetchall()
        year_rows = connection.execute(
            """
            SELECT COALESCE(document_year, 0) AS year, COUNT(*) AS count
            FROM activities
            WHERE document_year IS NOT NULL
            GROUP BY document_year
            ORDER BY document_year DESC
            LIMIT 20
            """
        ).fetchall()
    return {
        "compound_count": compounds,
        "missing_smiles": missing_smiles,
        "missing_smiles_percent": round(missing_smiles / compounds * 100, 2) if compounds else 0,
        "activity_count": activities,
        "pchembl_count": pchembl,
        "pchembl_percent": round(pchembl / activities * 100, 2) if activities else 0,
        "pairs_with_repeat_measurements": duplicate_measurements,
        "assay_types": [{"type": row["type"], "count": row["count"]} for row in assay_types],
        "year_distribution": [{"year": row["year"], "count": row["count"]} for row in year_rows],
    }


@app.get("/api/similar/{chembl_id}")
def similar_compounds(chembl_id: str, limit: int = Query(10, ge=1, le=50)):
    with db() as connection:
        target = connection.execute(
            "SELECT chembl_id, smiles FROM compounds WHERE chembl_id = ?",
            (chembl_id.upper(),),
        ).fetchone()
        if not target:
            raise HTTPException(404, "Compound not found")
        candidates = connection.execute(
            """
            SELECT chembl_id, name, smiles
            FROM compounds
            WHERE smiles IS NOT NULL AND smiles != '' AND chembl_id != ?
            ORDER BY chembl_id
            """,
            (chembl_id.upper(),),
        ).fetchall()
    return rank_similar_compounds(target["smiles"], candidates, limit)


@app.get("/api/compare")
def evidence_comparison(compound: str | None = None, protein: str | None = None):
    if not compound or not protein:
        raise HTTPException(422, {"error": "validation_error", "detail": "compound and protein are required."})
    with db() as connection:
        row = connection.execute(
            """
            SELECT c.chembl_id AS compound_chembl_id, c.name AS compound_name,
                   c.smiles, p.chembl_id AS protein_chembl_id, p.name AS protein_name,
                   p.pdb_id, COUNT(a.id) AS record_count,
                   AVG(a.pchembl_value) AS mean_pchembl,
                   MAX(a.pchembl_value) AS max_pchembl,
                   MIN(a.pchembl_value) AS min_pchembl
            FROM compounds c
            JOIN activities a ON a.compound_id = c.id
            JOIN proteins p ON p.id = a.protein_id
            WHERE c.chembl_id = ? AND p.chembl_id = ?
            GROUP BY c.id, p.id
            """,
            (compound.upper(), protein.upper()),
        ).fetchone()
    if not row:
        raise HTTPException(404, "No experimental pair found")
    records = dict(row)
    spread = (records["max_pchembl"] or 0) - (records["min_pchembl"] or 0)
    level = "High" if records["record_count"] >= 5 and spread <= 1.5 else "Medium" if records["record_count"] >= 2 else "Low"
    records.update({
        "mean_pchembl": round(records["mean_pchembl"], 3) if records["mean_pchembl"] is not None else None,
        "max_pchembl": round(records["max_pchembl"], 3) if records["max_pchembl"] is not None else None,
        "min_pchembl": round(records["min_pchembl"], 3) if records["min_pchembl"] is not None else None,
        "measurement_spread": round(spread, 3),
        "evidence_level": level,
        "experimental": True,
        "ml": None,
        "dl": None,
        "docking": None,
    })
    return records


@app.post("/api/admet")
def admet(payload: AdmetRequest):
    if not settings.ENABLE_TOX21:
        raise HTTPException(
            404,
            {"error": "feature_disabled", "detail": "This feature is not enabled."},
        )
    valid_smiles = is_valid_smiles(payload.smiles.strip())
    if valid_smiles is None:
        raise HTTPException(
            503,
            {"error": "unavailable", "detail": "RDKit is required to validate SMILES input."},
        )
    if not valid_smiles:
        raise HTTPException(
            422,
            {"error": "validation_error", "detail": "Invalid SMILES string."},
        )
    if not tox21_runtime_available():
        raise HTTPException(
            503,
            {"error": "unavailable", "detail": "Tox21 model or runtime dependencies are unavailable."},
        )
    try:
        import run as legacy_runtime
        result = legacy_runtime.tox21_response(payload.smiles.strip())
    except (ImportError, OSError, RuntimeError) as exc:
        raise HTTPException(
            503,
            {"error": "unavailable", "detail": f"Unable to run Tox21 inference: {exc}"},
        ) from exc
    if not result.get("available"):
        raise HTTPException(
            503,
            {"error": "unavailable", "detail": "Tox21 model is unavailable."},
        )
    return result


@app.get("/api/features")
def feature_flags():
    return {
        "ENABLE_TOX21": settings.ENABLE_TOX21,
        "TOX21_AVAILABLE": tox21_runtime_available(),
    }
