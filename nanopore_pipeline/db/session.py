"""
Database handle — owns the single SQLAlchemy engine for one database URL.

Previously DatabaseManager, AlignmentWrapper and PathogenicityClassifier each
took a `db_url` string and each built their OWN engine + connection pool
against the same SQLite file (three pools, one file). This class is created
once and injected into all three, so they share one engine.

Sessions stay short-lived and per-operation. `expire_on_commit=False` is
required: several methods return ORM objects after closing their session and
callers still read attributes off the detached instance.
"""

from __future__ import annotations

from sqlalchemy import create_engine
from sqlalchemy.orm import Session, sessionmaker

from config import settings
from nanopore_pipeline.models.database import Base
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("db.session")


class Database:
    """Single engine + session factory for one database URL."""

    def __init__(self, url: str = settings.DATABASE_URL, create_schema: bool = True):
        self.url = url
        self._engine = create_engine(url, echo=False, future=True)
        if create_schema:
            Base.metadata.create_all(self._engine)
        self._session_factory = sessionmaker(bind=self._engine, expire_on_commit=False)
        logger.info("Database engine ready (url=%s)", url)

    @classmethod
    def resolve(cls, db: "Database | str | None") -> "Database":
        """Accept an existing handle, a URL string, or None (default URL)."""
        if isinstance(db, Database):
            return db
        return cls(db or settings.DATABASE_URL)

    def session(self) -> Session:
        """A new short-lived session. Caller is responsible for closing it."""
        return self._session_factory()

    @property
    def engine(self):
        return self._engine
