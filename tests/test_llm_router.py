"""Offline unit tests for hardened common/llm_router.py and configs/models.toml (zero live API calls)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from common.io_utils import project_root
from common.llm_router import (
    AmbiguousBillingError,
    BudgetExceededError,
    LLMHTTPError,
    LLMRouter,
    MissingUsageError,
    PolicyExcludedError,
    ResponseParseError,
    UnsupportedCapabilityError,
    extract_json_object,
    load_models_config,
)


def _mock_response(
    *,
    content: str = '{"ok": true}',
    model: str = "qwen4-max",
    prompt_tokens: int = 50,
    completion_tokens: int = 20,
    reasoning_tokens: int = 0,
    include_usage: bool = True,
    search_results: list[dict[str, Any]] | None = None,
) -> tuple[dict[str, Any], int, dict[str, str]]:
    resp: dict[str, Any] = {
        "id": "req-test-001",
        "model": model,
        "choices": [
            {
                "index": 0,
                "finish_reason": "stop",
                "message": {"role": "assistant", "content": content},
            }
        ],
    }
    if include_usage:
        usage: dict[str, Any] = {
            "prompt_tokens": prompt_tokens,
            "completion_tokens": completion_tokens,
            "total_tokens": prompt_tokens + completion_tokens,
        }
        if reasoning_tokens:
            usage["completion_tokens_details"] = {"reasoning_tokens": reasoning_tokens}
        resp["usage"] = usage
    if search_results is not None:
        resp["search_info"] = {"search_results": search_results}
    return resp, 200, {"x-request-id": "hdr-req-001"}


def _make_router(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> LLMRouter:
    monkeypatch.setenv("SCNET_API_KEY", "dummy-scnet-key")
    monkeypatch.setenv("BAILIAN_API_KEY", "dummy-bailian-key")
    return LLMRouter(runtime_root=tmp_path / "ext_runtime")


def test_models_toml_symmetric_six_and_sandbox_isolation() -> None:
    cfg = load_models_config()
    models = cfg["models"]

    formal = {k: v for k, v in models.items() if v.get("include_in_formal_benchmark")}
    assert set(formal.keys()) == {
        "qwen4_max",
        "qwen38_flash",
        "deepseek_v4_pro",
        "deepseek_v41_flash",
        "glm_54",
        "glm_flash",
    }

    # Verify exact 3 families x 2 tiers symmetry
    pairs = {(v["family"], v["tier"]) for v in formal.values()}
    assert pairs == {
        ("Qwen", "flagship"),
        ("Qwen", "lightweight"),
        ("DeepSeek", "flagship"),
        ("DeepSeek", "lightweight"),
        ("GLM", "flagship"),
        ("GLM", "lightweight"),
    }

    # SCNet-Max must be sandbox-only and excluded from formal benchmark
    assert models["scnet_max"]["role"] == "dev_sandbox"
    assert models["scnet_max"]["include_in_formal_benchmark"] is False
    assert models["kimi_k31_pro"]["include_in_formal_benchmark"] is False
    assert models["glm_54"]["native_search_policy"] == "FORBIDDEN_UNSUPPORTED"

    # No hardcoded capability booleans allowed in models.toml
    for m in models.values():
        assert "supports_json_mode" not in m
        assert "supports_native_search" not in m


def test_external_path_guard_rejects_inside_project_root(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("BAILIAN_API_KEY", "dummy")
    with pytest.raises(ValueError, match="must not reside inside"):
        LLMRouter(runtime_root=project_root() / "illegal_runtime")


def test_extract_json_strips_think_and_fences() -> None:
    raw = '<think>internal chain of thought</think>\n```json\n{"pdb": "5NI9", "chains": ["A", "B"]}\n```'
    assert extract_json_object(raw) == {"pdb": "5NI9", "chains": ["A", "B"]}


def test_ledger_written_before_json_parse_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)

    def fake_post(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        return _mock_response(content="not valid json at all", prompt_tokens=120, completion_tokens=45)

    monkeypatch.setattr(router, "_post_chat", fake_post)

    with pytest.raises(ResponseParseError) as exc_info:
        router.chat(
            profile="qwen4_max",
            messages=[{"role": "user", "content": "hi"}],
            expect_json=True,
            use_cache=False,
        )

    assert exc_info.value.usage["total_tokens"] == 165
    assert Path(exc_info.value.raw_response_path).is_file()
    assert router.get_profile_used_tokens("qwen4_max") == 165

    lines = router.ledger_path.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    rec = json.loads(lines[0])
    assert rec["status"] == "PARSE_ERROR"
    assert rec["total_tokens"] == 165
    assert rec["response_model_id"] == "qwen4-max"


def test_pre_reservation_budget_circuit_breaker(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    # Seed ledger near 800,000 cap
    router._append_ledger(
        {
            "timestamp": "2026-12-08T00:00:00Z",
            "status": "OK",
            "profile": "qwen4_max",
            "total_tokens": 795000,
            "cached": False,
        }
    )

    called = False

    def should_not_call(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        nonlocal called
        called = True
        return _mock_response()

    monkeypatch.setattr(router, "_post_chat", should_not_call)

    with pytest.raises(BudgetExceededError):
        router.chat(
            profile="qwen4_max",
            messages=[{"role": "user", "content": "test"}],
            reserve_tokens=8192,
            use_cache=False,
        )
    assert called is False


def test_error_class_retry_and_no_retry_on_401(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    attempts = {"count": 0}

    def fake_401(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        attempts["count"] += 1
        raise LLMHTTPError(401, "https://example.invalid", "Unauthorized")

    monkeypatch.setattr(router, "_post_chat", fake_401)
    with pytest.raises(LLMHTTPError):
        router.chat(profile="qwen4_max", messages=[{"role": "user", "content": "x"}], retries=2, use_cache=False)
    assert attempts["count"] == 1

    # Now test 429 transient retry succeeds on 2nd attempt
    attempts["count"] = 0
    monkeypatch.setattr("time.sleep", lambda _: None)

    def fake_429_then_ok(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        attempts["count"] += 1
        if attempts["count"] == 1:
            raise LLMHTTPError(429, "https://example.invalid", "Rate limit")
        return _mock_response()

    monkeypatch.setattr(router, "_post_chat", fake_429_then_ok)
    res = router.chat(profile="qwen38_flash", messages=[{"role": "user", "content": "x"}], retries=2, use_cache=False)
    assert attempts["count"] == 2
    assert res["usage"]["total_tokens"] == 70


def test_timeout_marks_ambiguous_billing_without_retry(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    attempts = {"count": 0}

    def fake_timeout(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        attempts["count"] += 1
        raise TimeoutError("read operation timed out")

    monkeypatch.setattr(router, "_post_chat", fake_timeout)
    with pytest.raises(AmbiguousBillingError):
        router.chat(
            profile="deepseek_v4_pro",
            messages=[{"role": "user", "content": "x"}],
            reserve_tokens=4096,
            retries=3,
            use_cache=False,
        )
    assert attempts["count"] == 1
    assert router.get_profile_used_tokens("deepseek_v4_pro") == 4096
    rec = json.loads(router.ledger_path.read_text(encoding="utf-8").splitlines()[0])
    assert rec["status"] == "AMBIGUOUS_BILLING"


def test_response_format_fallback_once_and_search_never_silently_dropped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    router = _make_router(tmp_path, monkeypatch)

    # glm_54 forbids native search even before network
    with pytest.raises(UnsupportedCapabilityError):
        router.chat(
            profile="glm_54",
            messages=[{"role": "user", "content": "search"}],
            enable_search=True,
            use_cache=False,
        )

    # response_format 400 triggers exactly one fallback without response_format
    seen_payloads: list[dict[str, Any]] = []

    def fake_rf_400(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        payload = dict(kwargs["payload"])
        seen_payloads.append(payload)
        if "response_format" in payload:
            raise LLMHTTPError(400, "https://example.invalid", "response_format json_object is not supported")
        return _mock_response(content='{"fallback": true}')

    monkeypatch.setattr(router, "_post_chat", fake_rf_400)
    res = router.chat(
        profile="scnet_max",
        messages=[{"role": "user", "content": "json"}],
        expect_json=True,
        use_cache=False,
    )
    assert len(seen_payloads) == 2
    assert "response_format" in seen_payloads[0]
    assert "response_format" not in seen_payloads[1]
    assert res["json_mode_fallback"] is True
    assert res["parsed_json"] == {"fallback": True}

    # Provider rejecting enable_search must raise UnsupportedCapabilityError, never silently succeed
    def fake_search_400(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        raise LLMHTTPError(400, "https://example.invalid", "Unknown parameter: enable_search")

    monkeypatch.setattr(router, "_post_chat", fake_search_400)
    with pytest.raises(UnsupportedCapabilityError):
        router.chat(
            profile="scnet_max",
            messages=[{"role": "user", "content": "search"}],
            enable_search=True,
            allow_probe_search=True,
            use_cache=False,
        )


def test_missing_usage_raises_after_logging(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    monkeypatch.setattr(router, "_post_chat", lambda **kw: _mock_response(include_usage=False))

    with pytest.raises(MissingUsageError):
        router.chat(profile="glm_flash", messages=[{"role": "user", "content": "hi"}], use_cache=False)

    rec = json.loads(router.ledger_path.read_text(encoding="utf-8").splitlines()[0])
    assert rec["status"] == "MISSING_USAGE"
    assert rec["usage_missing"] is True


def test_cache_key_isolates_replicates(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    calls = {"n": 0}

    def fake_ok(**kwargs: Any) -> tuple[dict[str, Any], int, dict[str, str]]:
        calls["n"] += 1
        return _mock_response(content=f'{{"run": {calls["n"]}}}')

    monkeypatch.setattr(router, "_post_chat", fake_ok)

    r1 = router.chat(
        profile="qwen4_max",
        messages=[{"role": "user", "content": "same"}],
        expect_json=True,
        mode="mode_b",
        case_id="5NI9",
        replicate_id=1,
        use_cache=True,
    )
    r1_cached = router.chat(
        profile="qwen4_max",
        messages=[{"role": "user", "content": "same"}],
        expect_json=True,
        mode="mode_b",
        case_id="5NI9",
        replicate_id=1,
        use_cache=True,
    )
    r2 = router.chat(
        profile="qwen4_max",
        messages=[{"role": "user", "content": "same"}],
        expect_json=True,
        mode="mode_b",
        case_id="5NI9",
        replicate_id=2,
        use_cache=True,
    )
    assert calls["n"] == 2
    assert r1["cached"] is False
    assert r1_cached["cached"] is True
    assert r2["cached"] is False
    assert r2["parsed_json"] == {"run": 2}


def test_excluded_policy_blocks_profile(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    router = _make_router(tmp_path, monkeypatch)
    router.save_capabilities_snapshot(
        {"schema_version": "1.0", "profiles": {"glm_flash": {"policy_status": "EXCLUDED_POLICY"}}}
    )
    with pytest.raises(PolicyExcludedError):
        router.chat(profile="glm_flash", messages=[{"role": "user", "content": "hi"}], use_cache=False)
