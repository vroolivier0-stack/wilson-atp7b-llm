"""Domaines UniProt : point d'accès de secours et traduction de la topologie."""
from __future__ import annotations

import io
import json
import urllib.error

import pytest

import wilson_llm.ingestion.uniprot_domains as domains
from wilson_llm.evidence.portrait_structure import _topology_side

_PAYLOAD = {"features": [{"type": "TOPO_DOM", "begin": "995", "end": "1322", "description": "Cytoplasmic"}]}


class _Response(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_fallback_endpoint_used_when_features_endpoint_fails(monkeypatch):
    called = []

    def fake_urlopen(request, timeout=30):
        called.append(request.full_url)
        if "/features/" in request.full_url:
            raise urllib.error.HTTPError(request.full_url, 503, "Service Temporarily Unavailable", {}, None)
        return _Response(json.dumps(_PAYLOAD).encode())

    monkeypatch.setattr(domains, "urlopen", fake_urlopen)
    features = domains.fetch_uniprot_domains("P35670")

    assert len(features) == 1
    assert len(called) == 2
    assert "/proteins/P35670" in called[1]


def test_clear_error_when_every_endpoint_fails(monkeypatch):
    def fake_urlopen(request, timeout=30):
        raise urllib.error.URLError("réseau indisponible")

    monkeypatch.setattr(domains, "urlopen", fake_urlopen)
    with pytest.raises(domains.UniprotDomainFetchError):
        domains.fetch_uniprot_domains("P35670")


def test_build_feature_annotations_keeps_only_functional_types():
    raw = [
        {"type": "TOPO_DOM", "begin": "995", "end": "1322", "description": "Cytoplasmic"},
        {"type": "VARIANT", "begin": "1069", "end": "1069", "description": "in WD"},
    ]
    annotations = domains.build_feature_annotations(raw)
    assert [(a.feature_type, a.begin, a.end) for a in annotations] == [("TOPO_DOM", 995, 1322)]


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("Cytoplasmic", "cytoplasmique"),
        ("Lumenal", "luminal"),
        ("Extracellular", "extracellulaire"),
    ],
)
def test_topology_side_is_translated_explicitly(name, expected):
    assert expected in _topology_side(name)
