"""Client HTTP utilisé par le dashboard Streamlit Wilson.

Le dashboard ne construit plus le pipeline et n'appelle plus l'orchestration
métier directement : cette responsabilité appartient à FastAPI.
"""
from __future__ import annotations

from dataclasses import dataclass
import os
from typing import Iterator

import requests

from wilson_llm.domain import EvidenceItem
from wilson_llm.generation.citations import CitationValidationResult
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult
from wilson_llm.serving.api_contracts import deserialize_analysis_result


class WilsonAPIError(RuntimeError):
    """Erreur de communication ou erreur fonctionnelle renvoyée par l'API."""


@dataclass(frozen=True)
class BackendInfo:
    provider_name: str
    model_name: str


class WilsonAPIClient:
    def __init__(self, base_url: str | None = None, timeout: int = 120) -> None:
        self.base_url = (base_url or os.getenv("WILSON_API_BASE_URL", "http://127.0.0.1:8000")).rstrip("/")
        self.timeout = timeout

    def _raise_for_status(self, response: requests.Response) -> None:
        if response.ok:
            return
        try:
            detail = response.json().get("detail", response.text)
        except ValueError:
            detail = response.text
        raise WilsonAPIError(f"API {response.status_code} : {detail}")

    def health(self) -> bool:
        try:
            response = requests.get(f"{self.base_url}/health", timeout=10)
            return response.ok
        except requests.RequestException:
            return False

    def info(self) -> BackendInfo:
        try:
            response = requests.get(f"{self.base_url}/info", timeout=self.timeout)
        except requests.RequestException as exc:
            raise WilsonAPIError(f"API Wilson inaccessible : {exc}") from exc
        self._raise_for_status(response)
        payload = response.json()
        return BackendInfo(payload["provider_name"], payload["model_name"])

    def list_variants(self) -> list[dict]:
        try:
            response = requests.get(f"{self.base_url}/variants", timeout=self.timeout)
        except requests.RequestException as exc:
            raise WilsonAPIError(f"Impossible de charger les variants : {exc}") from exc
        self._raise_for_status(response)
        return response.json()

    def resolve_variant(self, query: str) -> VariantAnalysisResult:
        try:
            response = requests.post(
                f"{self.base_url}/resolve",
                json={"query": query},
                timeout=self.timeout,
            )
        except requests.RequestException as exc:
            raise WilsonAPIError(f"Résolution impossible : {exc}") from exc
        self._raise_for_status(response)
        return deserialize_analysis_result(response.json())

    def fetch_literature(self, query: str) -> list[EvidenceItem]:
        try:
            response = requests.post(
                f"{self.base_url}/literature",
                json={"query": query},
                timeout=self.timeout,
            )
        except requests.RequestException as exc:
            raise WilsonAPIError(f"Récupération PubMed impossible : {exc}") from exc
        self._raise_for_status(response)
        return [EvidenceItem.model_validate(item) for item in response.json()]

    def validate_citations(
        self,
        text: str,
        evidence_items: list[EvidenceItem],
    ) -> CitationValidationResult:
        try:
            response = requests.post(
                f"{self.base_url}/citations/validate",
                json={
                    "text": text,
                    "evidence_items": [item.model_dump(mode="json") for item in evidence_items],
                },
                timeout=self.timeout,
            )
        except requests.RequestException as exc:
            raise WilsonAPIError(f"Validation des citations impossible : {exc}") from exc
        self._raise_for_status(response)
        payload = response.json()
        return CitationValidationResult(
            cited_ids=payload.get("cited_ids", []),
            unknown_ids=payload.get("unknown_ids", []),
            evidence_was_available=payload.get("evidence_was_available", False),
        )

    def _stream(self, path: str, payload: dict) -> Iterator[str]:
        try:
            response = requests.post(
                f"{self.base_url}{path}",
                json=payload,
                timeout=None,
                stream=True,
            )
        except requests.RequestException as exc:
            raise WilsonAPIError(f"Flux LLM impossible : {exc}") from exc
        self._raise_for_status(response)
        for chunk in response.iter_content(chunk_size=None, decode_unicode=True):
            if chunk:
                yield chunk

    def stream_synthesis(self, query: str) -> Iterator[str]:
        return self._stream("/synthesis/stream", {"query": query})

    def stream_answer(
        self,
        query: str,
        question: str,
        extra_evidence_items: list[EvidenceItem] | None = None,
    ) -> Iterator[str]:
        return self._stream(
            "/answer/stream",
            {
                "query": query,
                "question": question,
                "extra_evidence_items": [
                    item.model_dump(mode="json") for item in (extra_evidence_items or [])
                ],
            },
        )
