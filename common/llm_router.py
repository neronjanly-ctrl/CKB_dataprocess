"""Unified zero-dependency OpenAI-compatible LLM router for SCNet & Alibaba Bailian.

Hardening & Encapsulation Contract (CKB_DataProcess_LLM v0.3):
1. API keys are read ONLY from environment variables or an external secrets.env outside CKB_DataProcess.
   Keys are NEVER written to TOML, source, cache, logs, or stdout.
2. All caches, raw HTTP responses, capability snapshots, and token ledgers are stored outside
   CKB_DataProcess under `<runtime_root>/llm_benchmark/` (validated by `ensure_external_path`).
3. Ledger-first, parse-second: raw response and token usage are persisted BEFORE JSON parsing so
   parsing exceptions never lose token accounting.
4. Error-class retry: retry ONLY HTTP 429 and transient 5xx; fail fast on 400/401/403/404;
   mark network timeouts as `AMBIGUOUS_BILLING` without blind retries.
5. Pre-reservation circuit breaker: enforce `used_tokens + reserve_tokens < token_budget_cap` and
   independent `search_budget_calls` cap; NEVER auto-switch profiles on exhaustion.
6. Explicit capability verification: never silently drop `enable_search=True` and report success;
   return/raise `UNSUPPORTED` when native search is unavailable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import socket
import time
import tomllib
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from .io_utils import (
    compact_ts,
    default_external_runtime_root,
    ensure_external_path,
    project_root,
    read_json,
    to_host_path,
    utc_now,
    write_json,
)

_THINK_TAG_RE = re.compile(r"<think>.*?</think>", re.DOTALL | re.IGNORECASE)
_CODE_FENCE_RE = re.compile(r"```(?:json)?\s*(\{.*?\})\s*```", re.DOTALL | re.IGNORECASE)

_RESPONSE_FORMAT_ERR_HINTS = (
    "response_format",
    "json_object",
    "structured output",
    "unsupported format",
)
_SEARCH_UNSUPPORTED_HINTS = (
    "enable_search",
    "web search",
    "search is not supported",
    "not support search",
    "unsupported parameter",
    "unknown parameter",
)


class LLMRouterError(RuntimeError):
    """Base exception for hardened LLMRouter failures."""


class BudgetExceededError(LLMRouterError):
    """Raised when token or search budget pre-check triggers the circuit breaker."""


class UnsupportedCapabilityError(LLMRouterError):
    """Raised when a requested capability (e.g. enable_search) is unsupported or forbidden."""


class PolicyExcludedError(LLMRouterError):
    """Raised when a profile is marked EXCLUDED_POLICY in the capability snapshot."""


class LLMHTTPError(LLMRouterError):
    """Raised on non-retryable or exhausted HTTP errors."""

    def __init__(self, status_code: int, url: str, body: str) -> None:
        self.status_code = status_code
        self.url = url
        self.body = body
        super().__init__(f"HTTP {status_code} from {url}: {body[:600]}")


class AmbiguousBillingError(LLMRouterError):
    """Raised on network timeout where upstream billing state is uncertain."""


class MissingUsageError(LLMRouterError):
    """Raised when upstream response omits token usage and billing cannot be verified."""


class LedgerWriteError(LLMRouterError):
    """Raised when appending to the local usage ledger fails (hard stop)."""


class ResponseParseError(LLMRouterError):
    """Raised when expect_json=True fails to parse JSON AFTER usage has been logged."""

    def __init__(self, message: str, *, raw_response_path: str, usage: dict[str, int]) -> None:
        self.raw_response_path = raw_response_path
        self.usage = usage
        super().__init__(message)


def _default_isolated_secrets_candidates() -> list[Path]:
    candidates: list[Path] = []
    env_path = os.environ.get("CKB_SECRETS_FILE", "").strip()
    if env_path:
        candidates.append(to_host_path(env_path))
    wsl_isolated = Path.home() / ".ckb_runtime" / "secrets.env"
    candidates.append(wsl_isolated)
    return candidates


def load_external_env(env_file: Path | None = None) -> Path | None:
    """Load KEY=VALUE pairs from an external secrets.env without overriding existing env vars."""
    target: Path | None = None
    if env_file is not None:
        target = ensure_external_path(env_file, "secrets_env_file")
        if not target.is_file():
            raise FileNotFoundError(f"Specified external secrets file not found: {target}")
    else:
        for cand in _default_isolated_secrets_candidates():
            try:
                resolved = ensure_external_path(cand, "secrets_env_file")
            except ValueError:
                continue
            if resolved.is_file():
                target = resolved
                break

    if target is None:
        return None

    for raw_line in target.read_text(encoding="utf-8-sig").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        if line.startswith("export "):
            line = line[len("export ") :].strip()
        key, val = line.split("=", 1)
        key = key.strip()
        val = val.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = val
    return target


def load_models_config(config_path: Path | None = None) -> dict[str, Any]:
    target = config_path or (project_root() / "configs" / "models.toml")
    with target.open("rb") as fh:
        return tomllib.load(fh)


def extract_json_object(text: str) -> dict[str, Any]:
    """Parse JSON object from model output, stripping <think> blocks and markdown code fences."""
    cleaned = _THINK_TAG_RE.sub("", text).strip()
    try:
        obj = json.loads(cleaned)
        if isinstance(obj, dict):
            return obj
    except json.JSONDecodeError:
        pass

    fence_match = _CODE_FENCE_RE.search(cleaned)
    if fence_match:
        try:
            obj = json.loads(fence_match.group(1))
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            pass

    start = cleaned.find("{")
    end = cleaned.rfind("}")
    if start != -1 and end > start:
        try:
            obj = json.loads(cleaned[start : end + 1])
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            pass

    raise ValueError(f"Unable to parse JSON object from response: {cleaned[:300]!r}")


def _extract_usage_fields(raw_resp: dict[str, Any]) -> tuple[dict[str, int], bool]:
    usage = raw_resp.get("usage")
    if not isinstance(usage, dict) or not usage:
        return {
            "prompt_tokens": 0,
            "completion_tokens": 0,
            "reasoning_tokens": 0,
            "total_tokens": 0,
        }, True

    prompt_tokens = int(usage.get("prompt_tokens") or 0)
    completion_tokens = int(usage.get("completion_tokens") or 0)
    comp_details = usage.get("completion_tokens_details")
    reasoning_tokens = 0
    if isinstance(comp_details, dict) and comp_details.get("reasoning_tokens") is not None:
        reasoning_tokens = int(comp_details.get("reasoning_tokens") or 0)
    elif usage.get("reasoning_tokens") is not None:
        reasoning_tokens = int(usage.get("reasoning_tokens") or 0)

    total_tokens = int(usage.get("total_tokens") or (prompt_tokens + completion_tokens))
    usage_missing = total_tokens <= 0 and prompt_tokens <= 0 and completion_tokens <= 0
    return {
        "prompt_tokens": prompt_tokens,
        "completion_tokens": completion_tokens,
        "reasoning_tokens": reasoning_tokens,
        "total_tokens": total_tokens,
    }, usage_missing


def _extract_search_metadata(
    raw_resp: dict[str, Any],
    *,
    search_requested: bool,
    prompt_tokens: int = 0,
    estimated_input_tokens: int = 0,
) -> dict[str, Any]:
    if not search_requested:
        return {
            "search_requested": False,
            "search_triggered": False,
            "search_source_count": 0,
            "search_calls": 0,
            "search_trigger_evidence": "NOT_REQUESTED",
            "billing_verified": "NOT_APPLICABLE",
        }

    sources: list[Any] = []
    # Bailian / DashScope search_info formats
    search_info = raw_resp.get("search_info")
    if isinstance(search_info, dict):
        sr = search_info.get("search_results")
        if isinstance(sr, list):
            sources.extend(sr)

    choices = raw_resp.get("choices") or []
    if choices and isinstance(choices[0], dict):
        msg = choices[0].get("message") or {}
        for key in ("annotations", "citations", "search_results"):
            val = msg.get(key)
            if isinstance(val, list):
                sources.extend(val)
        extra_si = msg.get("search_info")
        if isinstance(extra_si, dict) and isinstance(extra_si.get("search_results"), list):
            sources.extend(extra_si["search_results"])

    for key in ("citations", "web_search", "search_results"):
        val = raw_resp.get(key)
        if isinstance(val, list):
            sources.extend(val)

    usage = raw_resp.get("usage") or {}
    plugins = usage.get("plugins") if isinstance(usage, dict) else None
    plugin_search_calls = 0
    if isinstance(plugins, dict):
        ws = plugins.get("web_search") or plugins.get("search")
        if isinstance(ws, dict):
            plugin_search_calls = int(ws.get("count") or ws.get("calls") or 0)

    explicit_triggered = bool(sources) or plugin_search_calls > 0 or bool(search_info)
    # Bailian OpenAI-compatible responses often inject ~1000-2000 prompt tokens of search snippets
    # without returning a top-level search_info object.
    prompt_expansion = prompt_tokens >= max(300, estimated_input_tokens + 250)
    triggered = explicit_triggered or prompt_expansion
    if explicit_triggered:
        evidence = "EXPLICIT_SEARCH_META"
    elif prompt_expansion:
        evidence = f"PROMPT_CONTEXT_INJECTION (prompt_tokens={prompt_tokens})"
    else:
        evidence = "NO_SEARCH_EVIDENCE"

    search_calls = plugin_search_calls if plugin_search_calls > 0 else (1 if triggered else 0)
    return {
        "search_requested": True,
        "search_triggered": triggered,
        "search_source_count": len(sources),
        "search_calls": search_calls,
        "search_trigger_evidence": evidence,
        "billing_verified": "PENDING_CONSOLE_CHECK",
    }


def _is_timeout_exception(exc: BaseException) -> bool:
    if isinstance(exc, (TimeoutError, socket.timeout)):
        return True
    if isinstance(exc, urllib.error.URLError):
        reason = getattr(exc, "reason", None)
        if isinstance(reason, (TimeoutError, socket.timeout)):
            return True
        if "timed out" in str(reason).lower():
            return True
    return "timed out" in str(exc).lower()


class LLMRouter:
    """Unified router with external disk cache, raw response archive, ledger-first accounting,
    and pre-reservation token/search budget circuit breakers."""

    def __init__(
        self,
        *,
        models_config_path: Path | None = None,
        runtime_root: Path | None = None,
        secrets_file: Path | None = None,
    ) -> None:
        self.loaded_secrets_file = load_external_env(secrets_file)
        self.cfg = load_models_config(models_config_path)
        self.providers: dict[str, dict[str, Any]] = self.cfg.get("providers", {})
        self.models: dict[str, dict[str, Any]] = self.cfg.get("models", {})

        ext_root = ensure_external_path(
            runtime_root if runtime_root is not None else default_external_runtime_root(),
            "llm_runtime_root",
        )
        self.runtime_root = ext_root
        self.benchmark_root = ext_root / "llm_benchmark"
        self.cache_dir = self.benchmark_root / "cache"
        self.raw_responses_dir = self.benchmark_root / "raw_responses"
        self.ledger_path = self.benchmark_root / "llm_usage_ledger.jsonl"
        self.capabilities_path = self.benchmark_root / "capabilities_snapshot.json"
        self.probes_dir = self.benchmark_root / "probes"

        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.raw_responses_dir.mkdir(parents=True, exist_ok=True)
        self.ledger_path.parent.mkdir(parents=True, exist_ok=True)
        self.probes_dir.mkdir(parents=True, exist_ok=True)

        self._consecutive_auth_errors: dict[str, int] = {}

    def formal_benchmark_profiles(self) -> list[str]:
        return [
            name
            for name, cfg in self.models.items()
            if bool(cfg.get("include_in_formal_benchmark", False))
        ]

    def load_capabilities_snapshot(self) -> dict[str, Any]:
        if not self.capabilities_path.is_file():
            return {"schema_version": "1.0", "updated_at": None, "profiles": {}}
        return read_json(self.capabilities_path)

    def save_capabilities_snapshot(self, snapshot: dict[str, Any]) -> None:
        snapshot["updated_at"] = utc_now()
        write_json(self.capabilities_path, snapshot)

    def _iter_ledger_records(self) -> list[dict[str, Any]]:
        if not self.ledger_path.is_file():
            return []
        records: list[dict[str, Any]] = []
        for line in self.ledger_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
                if isinstance(rec, dict):
                    records.append(rec)
            except json.JSONDecodeError:
                continue
        return records

    def get_profile_used_tokens(self, profile: str) -> int:
        total = 0
        for rec in self._iter_ledger_records():
            if rec.get("profile") != profile or rec.get("cached"):
                continue
            if rec.get("status") == "AMBIGUOUS_BILLING":
                total += int(rec.get("reserved_tokens") or 0)
            else:
                total += int(rec.get("total_tokens") or 0)
        return total

    def get_profile_search_calls(self, profile: str) -> int:
        total = 0
        for rec in self._iter_ledger_records():
            if rec.get("profile") != profile or rec.get("cached"):
                continue
            if rec.get("search_requested"):
                calls = int(rec.get("search_calls") or 0)
                if calls > 0:
                    total += calls
                elif rec.get("status") in {"OK", "PARSE_ERROR", "AMBIGUOUS_BILLING"}:
                    total += 1
        return total

    def summarize_ledger(self) -> dict[str, Any]:
        summary: dict[str, dict[str, Any]] = {}
        for prof, m_cfg in self.models.items():
            summary[prof] = {
                "provider": m_cfg.get("provider"),
                "model_id": m_cfg.get("model_id"),
                "role": m_cfg.get("role"),
                "include_in_formal_benchmark": bool(m_cfg.get("include_in_formal_benchmark", False)),
                "token_budget_cap": int(m_cfg.get("token_budget_cap", 800000)),
                "warning_threshold_tokens": int(m_cfg.get("warning_threshold_tokens", 600000)),
                "search_budget_calls": int(m_cfg.get("search_budget_calls", 0)),
                "calls": 0,
                "prompt_tokens": 0,
                "completion_tokens": 0,
                "reasoning_tokens": 0,
                "total_tokens": 0,
                "ambiguous_reserved_tokens": 0,
                "search_calls": 0,
                "parse_errors": 0,
                "ambiguous_billing_events": 0,
            }

        for rec in self._iter_ledger_records():
            prof = str(rec.get("profile") or "unknown")
            if rec.get("cached"):
                continue
            row = summary.setdefault(
                prof,
                {
                    "provider": rec.get("provider"),
                    "model_id": rec.get("requested_model_id") or rec.get("model_id"),
                    "role": "unknown",
                    "include_in_formal_benchmark": False,
                    "token_budget_cap": 0,
                    "warning_threshold_tokens": 0,
                    "search_budget_calls": 0,
                    "calls": 0,
                    "prompt_tokens": 0,
                    "completion_tokens": 0,
                    "reasoning_tokens": 0,
                    "total_tokens": 0,
                    "ambiguous_reserved_tokens": 0,
                    "search_calls": 0,
                    "parse_errors": 0,
                    "ambiguous_billing_events": 0,
                },
            )
            row["calls"] += 1
            row["prompt_tokens"] += int(rec.get("prompt_tokens") or 0)
            row["completion_tokens"] += int(rec.get("completion_tokens") or 0)
            row["reasoning_tokens"] += int(rec.get("reasoning_tokens") or 0)
            row["total_tokens"] += int(rec.get("total_tokens") or 0)
            if rec.get("status") == "AMBIGUOUS_BILLING":
                row["ambiguous_billing_events"] += 1
                row["ambiguous_reserved_tokens"] += int(rec.get("reserved_tokens") or 0)
            if rec.get("status") == "PARSE_ERROR":
                row["parse_errors"] += 1
            if rec.get("search_requested"):
                row["search_calls"] += int(rec.get("search_calls") or 0)

        for row in summary.values():
            effective_used = row["total_tokens"] + row["ambiguous_reserved_tokens"]
            row["effective_used_tokens"] = effective_used
            row["remaining_tokens"] = max(0, row["token_budget_cap"] - effective_used)
        return {
            "ledger_path": str(self.ledger_path.resolve()),
            "generated_at": utc_now(),
            "profiles": summary,
        }

    def _append_ledger(self, record: dict[str, Any]) -> None:
        line = json.dumps(record, ensure_ascii=False) + "\n"
        try:
            with self.ledger_path.open("a", encoding="utf-8", newline="\n") as fh:
                fh.write(line)
                fh.flush()
                os.fsync(fh.fileno())
        except Exception as exc:
            raise LedgerWriteError(
                f"Failed to append usage ledger at {self.ledger_path}: {exc}"
            ) from exc

    def _post_chat(
        self,
        *,
        url: str,
        api_key: str,
        payload: dict[str, Any],
        timeout: int,
    ) -> tuple[dict[str, Any], int, dict[str, str]]:
        req = urllib.request.Request(
            url,
            data=json.dumps(payload, ensure_ascii=False).encode("utf-8"),
            headers={
                "Content-Type": "application/json",
                "Authorization": f"Bearer {api_key}",
                "User-Agent": "CKB-DataProcess/1.0",
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status_code = int(getattr(resp, "status", 200) or 200)
                headers = {k.lower(): v for k, v in resp.headers.items()}
                body_text = resp.read().decode("utf-8", errors="replace")
                return json.loads(body_text), status_code, headers
        except urllib.error.HTTPError as exc:
            err_body = exc.read().decode("utf-8", errors="replace")
            raise LLMHTTPError(int(exc.code), url, err_body) from exc

    def _check_policy_and_capabilities(
        self,
        *,
        profile: str,
        m_cfg: dict[str, Any],
        enable_search: bool,
        allow_probe_search: bool,
    ) -> dict[str, Any]:
        snap = self.load_capabilities_snapshot()
        prof_cap = (snap.get("profiles") or {}).get(profile) or {}

        if prof_cap.get("policy_status") == "EXCLUDED_POLICY":
            raise PolicyExcludedError(
                f"Profile {profile!r} is marked EXCLUDED_POLICY in {self.capabilities_path}."
            )

        if self._consecutive_auth_errors.get(profile, 0) >= 2:
            raise LLMRouterError(
                f"Hard stop: profile {profile!r} hit repeated auth/not-found errors (401/403/404)."
            )

        search_policy = str(m_cfg.get("native_search_policy") or "PROBE_ONLY").upper()
        if enable_search:
            if search_policy == "FORBIDDEN_UNSUPPORTED":
                raise UnsupportedCapabilityError(
                    f"UNSUPPORTED: native enable_search is forbidden for profile {profile!r}."
                )
            if not allow_probe_search:
                ns_status = str(
                    (prof_cap.get("native_search") or {}).get("status") or "UNVERIFIED"
                ).upper()
                if ns_status != "PASS":
                    raise UnsupportedCapabilityError(
                        f"UNSUPPORTED: profile {profile!r} native_search status is {ns_status!r} "
                        f"(must be PASS in capabilities_snapshot.json before formal search runs)."
                    )
        return prof_cap

    def chat(
        self,
        *,
        profile: str,
        messages: list[dict[str, str]],
        temperature: float = 0.0,
        max_tokens: int | None = None,
        expect_json: bool = False,
        enable_search: bool = False,
        use_cache: bool = True,
        cache_tag: str = "default",
        mode: str = "general",
        prompt_version: str = "v0",
        schema_version: str = "v0",
        case_id: str = "",
        evidence_hash: str = "",
        replicate_id: int = 1,
        extra_body: dict[str, Any] | None = None,
        reserve_tokens: int | None = None,
        retries: int = 2,
        allow_probe_search: bool = False,
        allow_missing_usage: bool = False,
    ) -> dict[str, Any]:
        if profile not in self.models:
            raise KeyError(f"Unknown model profile {profile!r}. Available: {sorted(self.models)}")

        m_cfg = self.models[profile]
        p_name = str(m_cfg["provider"])
        p_cfg = self.providers[p_name]
        model_id = str(m_cfg["model_id"])
        base_url = str(p_cfg["base_url"]).rstrip("/")
        api_key_env = str(p_cfg["api_key_env"])
        timeout = int(m_cfg.get("timeout_seconds", 90))
        budget_cap = int(m_cfg.get("token_budget_cap", 800000))
        warning_threshold = int(m_cfg.get("warning_threshold_tokens", int(budget_cap * 0.75)))
        default_max_out = int(m_cfg.get("max_output_tokens", 4096))
        effective_max_tokens = max_tokens if max_tokens is not None else default_max_out
        default_reserve = int(m_cfg.get("reserve_tokens", 8192))
        effective_reserve = (
            reserve_tokens if reserve_tokens is not None else max(default_reserve, effective_max_tokens)
        )
        search_budget_calls = int(m_cfg.get("search_budget_calls", 0))

        prof_cap = self._check_policy_and_capabilities(
            profile=profile,
            m_cfg=m_cfg,
            enable_search=enable_search,
            allow_probe_search=allow_probe_search,
        )

        cache_fingerprint = {
            "profile": profile,
            "model_id": model_id,
            "mode": mode,
            "prompt_version": prompt_version,
            "schema_version": schema_version,
            "case_id": case_id,
            "evidence_hash": evidence_hash,
            "messages": messages,
            "temperature": temperature,
            "max_tokens": effective_max_tokens,
            "expect_json": expect_json,
            "enable_search": enable_search,
            "extra_body": extra_body or {},
            "replicate_id": replicate_id,
            "cache_tag": cache_tag,
        }
        cache_key = hashlib.sha256(
            json.dumps(cache_fingerprint, sort_keys=True, ensure_ascii=False).encode("utf-8")
        ).hexdigest()
        cache_file = self.cache_dir / f"{profile}_{mode}_r{replicate_id}_{cache_key[:20]}.json"

        if use_cache and cache_file.is_file():
            cached_obj = read_json(cache_file)
            cached_obj["cached"] = True
            return cached_obj

        # Pre-reservation budget check (NEVER auto-switch models)
        used_tokens = self.get_profile_used_tokens(profile)
        if used_tokens + effective_reserve >= budget_cap:
            raise BudgetExceededError(
                f"Token budget circuit breaker triggered for {profile!r}: "
                f"used={used_tokens} + reserve={effective_reserve} >= cap={budget_cap}"
            )
        budget_warning = (used_tokens + effective_reserve) >= warning_threshold

        if enable_search and not allow_probe_search:
            used_search_calls = self.get_profile_search_calls(profile)
            if search_budget_calls <= 0 or (used_search_calls + 1) > search_budget_calls:
                raise BudgetExceededError(
                    f"Search call budget circuit breaker triggered for {profile!r}: "
                    f"used={used_search_calls} + 1 > cap={search_budget_calls}"
                )

        api_key = os.environ.get(api_key_env, "").strip()
        if not api_key:
            raise OSError(
                f"Missing API key env var {api_key_env!r} required for profile {profile!r}."
            )

        payload: dict[str, Any] = {
            "model": model_id,
            "messages": messages,
            "temperature": temperature,
            "max_tokens": effective_max_tokens,
        }
        if extra_body:
            payload.update(extra_body)

        # Only send response_format=json_object when capability is not known unsupported
        json_cap_status = str(
            (prof_cap.get("json_mode") or {}).get("status") or "UNVERIFIED"
        ).upper()
        if expect_json and json_cap_status not in {"UNSUPPORTED", "UNSUPPORTED_FALLBACK_TEXT"}:
            payload["response_format"] = {"type": "json_object"}
        if enable_search:
            payload["enable_search"] = True
            if p_name == "bailian" and "search_options" not in payload:
                payload["search_options"] = {"enable_source": True, "forced_search": True}

        url = f"{base_url}/chat/completions"
        t0 = time.monotonic()
        raw_resp: dict[str, Any] | None = None
        http_status: int | None = None
        resp_headers: dict[str, str] = {}
        json_mode_fallback = False
        last_exc: Exception | None = None

        attempt = 0
        max_attempts = retries + 1
        while attempt < max_attempts:
            attempt += 1
            try:
                raw_resp, http_status, resp_headers = self._post_chat(
                    url=url, api_key=api_key, payload=payload, timeout=timeout
                )
                self._consecutive_auth_errors[profile] = 0
                break
            except LLMHTTPError as exc:
                last_exc = exc
                low_body = exc.body.lower()
                # Exact detection of response_format unsupported -> single controlled fallback
                if (
                    exc.status_code == 400
                    and "response_format" in payload
                    and any(h in low_body for h in _RESPONSE_FORMAT_ERR_HINTS)
                ):
                    payload.pop("response_format", None)
                    json_mode_fallback = True
                    attempt -= 1  # Does not consume retry budget; single fallback
                    continue

                # If Bailian rejects search_options specifically (not enable_search), drop search_options only
                if (
                    exc.status_code == 400
                    and "search_options" in payload
                    and "search_options" in low_body
                    and "enable_search" not in low_body
                ):
                    payload.pop("search_options", None)
                    attempt -= 1
                    continue

                # Explicit UNSUPPORTED for native enable_search (never silently disable!)
                if (
                    exc.status_code in (400, 422)
                    and enable_search
                    and any(h in low_body for h in _SEARCH_UNSUPPORTED_HINTS)
                ):
                    raise UnsupportedCapabilityError(
                        f"UNSUPPORTED: provider rejected enable_search for {profile!r}: {exc.body[:300]}"
                    ) from exc

                # Immediate fail on 400 / 401 / 403 / 404 / 422
                if exc.status_code in (401, 403, 404):
                    self._consecutive_auth_errors[profile] = (
                        self._consecutive_auth_errors.get(profile, 0) + 1
                    )
                    raise
                if exc.status_code in (400, 422):
                    raise

                # Retry ONLY 429 and transient 5xx
                if exc.status_code == 429 or 500 <= exc.status_code < 600:
                    if attempt < max_attempts:
                        time.sleep(2.0 * attempt)
                        continue
                raise
            except Exception as exc:
                last_exc = exc
                if _is_timeout_exception(exc):
                    latency_ms = round((time.monotonic() - t0) * 1000, 1)
                    self._append_ledger(
                        {
                            "timestamp": utc_now(),
                            "status": "AMBIGUOUS_BILLING",
                            "profile": profile,
                            "provider": p_name,
                            "requested_model_id": model_id,
                            "response_model_id": None,
                            "mode": mode,
                            "case_id": case_id,
                            "replicate_id": replicate_id,
                            "cache_tag": cache_tag,
                            "prompt_tokens": 0,
                            "completion_tokens": 0,
                            "reasoning_tokens": 0,
                            "total_tokens": 0,
                            "reserved_tokens": effective_reserve,
                            "search_requested": enable_search,
                            "search_triggered": False,
                            "search_source_count": 0,
                            "search_calls": 1 if enable_search else 0,
                            "billing_verified": "AMBIGUOUS_TIMEOUT",
                            "latency_ms": latency_ms,
                            "http_status": None,
                            "request_id": None,
                            "error": str(exc)[:300],
                            "cached": False,
                        }
                    )
                    raise AmbiguousBillingError(
                        f"Request timed out for {profile!r} after {timeout}s; logged as AMBIGUOUS_BILLING "
                        f"(not blindly retried to avoid double billing): {exc}"
                    ) from exc
                raise

        if raw_resp is None:
            assert last_exc is not None
            raise last_exc

        latency_ms = round((time.monotonic() - t0) * 1000, 1)
        ts_now = utc_now()
        response_model_id = str(raw_resp.get("model") or "") or None
        request_id = str(raw_resp.get("id") or resp_headers.get("x-request-id") or "") or None

        usage, usage_missing = _extract_usage_fields(raw_resp)
        est_input_tokens = max(
            1, sum(len(str(m.get("content") or "")) for m in messages) // 3 + 32
        )
        search_meta = _extract_search_metadata(
            raw_resp,
            search_requested=enable_search,
            prompt_tokens=usage["prompt_tokens"],
            estimated_input_tokens=est_input_tokens,
        )

        # 1. Persist raw HTTP response BEFORE parsing
        raw_filename = f"{compact_ts()}_{profile}_{cache_key[:12]}.json"
        raw_path = self.raw_responses_dir / raw_filename
        write_json(
            raw_path,
            {
                "timestamp": ts_now,
                "profile": profile,
                "provider": p_name,
                "requested_model_id": model_id,
                "response_model_id": response_model_id,
                "http_status": http_status,
                "request_id": request_id,
                "mode": mode,
                "case_id": case_id,
                "replicate_id": replicate_id,
                "cache_tag": cache_tag,
                "search_meta": search_meta,
                "raw_response": raw_resp,
            },
        )

        # 2. Extract raw message strings safely
        choice0 = (raw_resp.get("choices") or [{}])[0]
        msg = choice0.get("message") or {}
        content = str(msg.get("content") or "")
        reasoning = msg.get("reasoning_content")
        finish_reason = choice0.get("finish_reason")

        # 3. Parse JSON ONLY after preparing ledger entry; ALWAYS log ledger first!
        parse_error_msg: str | None = None
        parsed_json: dict[str, Any] | None = None

        ledger_record = {
            "timestamp": ts_now,
            "status": "MISSING_USAGE" if usage_missing else "OK",
            "profile": profile,
            "provider": p_name,
            "requested_model_id": model_id,
            "response_model_id": response_model_id,
            "mode": mode,
            "case_id": case_id,
            "prompt_version": prompt_version,
            "schema_version": schema_version,
            "replicate_id": replicate_id,
            "cache_tag": cache_tag,
            "prompt_tokens": usage["prompt_tokens"],
            "completion_tokens": usage["completion_tokens"],
            "reasoning_tokens": usage["reasoning_tokens"],
            "total_tokens": usage["total_tokens"],
            "usage_missing": usage_missing,
            "json_mode_fallback": json_mode_fallback,
            "finish_reason": finish_reason,
            "latency_ms": latency_ms,
            "http_status": http_status,
            "request_id": request_id,
            "raw_response_file": str(raw_path.resolve()),
            "cached": False,
            **search_meta,
        }

        if expect_json:
            try:
                parsed_json = extract_json_object(content)
            except Exception as exc:
                if not content.strip() and finish_reason == "length" and usage["reasoning_tokens"] > 0:
                    parse_error_msg = (
                        f"Output truncated in reasoning_content (finish_reason=length, "
                        f"reasoning_tokens={usage['reasoning_tokens']}, max_tokens={effective_max_tokens}); "
                        f"increase max_tokens."
                    )
                else:
                    parse_error_msg = str(exc)
                if not usage_missing:
                    ledger_record["status"] = "PARSE_ERROR"
                ledger_record["parse_error"] = parse_error_msg[:300]

        # Mandatory ledger-first write BEFORE raising any parse or missing-usage error
        self._append_ledger(ledger_record)

        if usage_missing and not allow_missing_usage:
            raise MissingUsageError(
                f"Upstream response for {profile!r} omitted token usage (raw archived at {raw_path})."
            )

        if parse_error_msg is not None:
            raise ResponseParseError(
                f"JSON parse failed for {profile!r} after logging {usage['total_tokens']} tokens "
                f"(raw={raw_path}): {parse_error_msg}",
                raw_response_path=str(raw_path.resolve()),
                usage=usage,
            )

        result = {
            "timestamp": ts_now,
            "profile": profile,
            "provider": p_name,
            "requested_model_id": model_id,
            "response_model_id": response_model_id,
            "model_id": model_id,
            "mode": mode,
            "case_id": case_id,
            "prompt_version": prompt_version,
            "schema_version": schema_version,
            "replicate_id": replicate_id,
            "http_status": http_status,
            "request_id": request_id,
            "finish_reason": finish_reason,
            "enable_search": enable_search,
            "search_meta": search_meta,
            "json_mode_fallback": json_mode_fallback,
            "budget_warning": budget_warning,
            "latency_ms": latency_ms,
            "usage": usage,
            "content": content,
            "reasoning_content": reasoning,
            "parsed_json": parsed_json,
            "raw_response_file": str(raw_path.resolve()),
            "cached": False,
            "cache_file": str(cache_file.resolve()),
        }
        if use_cache:
            write_json(cache_file, result)
        return result


def _run_capability_probe(args: argparse.Namespace) -> int:
    router = LLMRouter(
        models_config_path=args.models_config,
        runtime_root=args.runtime_root,
        secrets_file=args.secrets_file,
    )
    default_profiles = [
        p
        for p, cfg in router.models.items()
        if cfg.get("role") in {"dev_sandbox", "formal_benchmark"}
    ]
    profiles = args.profiles or default_profiles
    snapshot = router.load_capabilities_snapshot()
    prof_map: dict[str, Any] = snapshot.setdefault("profiles", {})
    report: list[dict[str, Any]] = []

    for prof in profiles:
        m_cfg = router.models[prof]
        prev = prof_map.get(prof) or {}
        entry: dict[str, Any] = {
            **prev,
            "profile": prof,
            "provider": m_cfg.get("provider"),
            "requested_model_id": m_cfg.get("model_id"),
            "role": m_cfg.get("role"),
            "include_in_formal_benchmark": bool(m_cfg.get("include_in_formal_benchmark", False)),
            "verified_at": utc_now(),
        }

        # 1. Plain text connectivity + response_model_id probe
        if not args.only_checks or "plain" in args.only_checks:
            try:
                plain_res = router.chat(
                    profile=prof,
                    messages=[
                        {"role": "user", "content": "Reply with exactly one word: READY"}
                    ],
                    temperature=0.0,
                    max_tokens=256,
                    expect_json=False,
                    enable_search=False,
                    use_cache=False,
                    mode="probe_plain",
                    cache_tag="day1_probe_plain",
                    retries=1,
                )
                entry["plain_text"] = {
                    "status": "PASS",
                    "response_model_id": plain_res["response_model_id"],
                    "finish_reason": plain_res["finish_reason"],
                    "latency_ms": plain_res["latency_ms"],
                    "usage": plain_res["usage"],
                    "has_reasoning_content": bool(plain_res["reasoning_content"]),
                    "preview": plain_res["content"][:80],
                }
            except Exception as exc:
                entry["plain_text"] = {"status": "FAIL", "error": str(exc)[:400]}

        # 2. JSON mode probe (generous max_tokens for thinking models)
        if not args.only_checks or "json" in args.only_checks:
            try:
                json_res = router.chat(
                    profile=prof,
                    messages=[
                        {
                            "role": "system",
                            "content": "You are a structural biology assistant. Return valid JSON only.",
                        },
                        {
                            "role": "user",
                            "content": 'Return JSON: {"status":"ok","pdb_example":"3BRH","is_heterodimer":false}',
                        },
                    ],
                    temperature=0.0,
                    max_tokens=1024,
                    expect_json=True,
                    enable_search=False,
                    use_cache=False,
                    mode="probe_json",
                    cache_tag="day1_probe_json",
                    retries=1,
                )
                entry["json_mode"] = {
                    "status": "UNSUPPORTED_FALLBACK_TEXT"
                    if json_res["json_mode_fallback"]
                    else "PASS",
                    "json_mode_fallback": json_res["json_mode_fallback"],
                    "response_model_id": json_res["response_model_id"],
                    "finish_reason": json_res["finish_reason"],
                    "latency_ms": json_res["latency_ms"],
                    "usage": json_res["usage"],
                    "parsed_json": json_res["parsed_json"],
                }
            except Exception as exc:
                entry["json_mode"] = {"status": "FAIL", "error": str(exc)[:400]}

        # 3. Native enable_search probe (respect FORBIDDEN_UNSUPPORTED strictly!)
        if not args.only_checks or "search" in args.only_checks:
            search_policy = str(m_cfg.get("native_search_policy") or "PROBE_ONLY").upper()
            if search_policy == "FORBIDDEN_UNSUPPORTED":
                entry["native_search"] = {
                    "status": "UNSUPPORTED",
                    "note": "Per official docs & v0.3 spec, enable_search is not supported and must not be sent.",
                }
            elif args.test_search:
                try:
                    sres = router.chat(
                        profile=prof,
                        messages=[
                            {
                                "role": "user",
                                "content": "Briefly state the HLA-DRB1 allele in RCSB PDB 5NI9 in one short sentence.",
                            }
                        ],
                        temperature=0.0,
                        max_tokens=1024,
                        expect_json=False,
                        enable_search=True,
                        use_cache=False,
                        mode="probe_search",
                        cache_tag="day1_probe_search",
                        retries=0,
                        allow_probe_search=True,
                    )
                    smeta = dict(sres["search_meta"])
                    prompt_toks = int(sres["usage"].get("prompt_tokens") or 0)
                    # Detect either explicit search_info metadata OR >300 prompt_token search-context injection
                    prompt_injected = prompt_toks >= 300
                    if smeta.get("search_triggered"):
                        status = "PASS"
                        trigger_evidence = "EXPLICIT_SEARCH_META"
                    elif prompt_injected:
                        status = "PASS"
                        trigger_evidence = f"PROMPT_CONTEXT_INJECTION (prompt_tokens={prompt_toks})"
                        smeta["search_triggered"] = True
                        smeta["search_calls"] = max(1, int(smeta.get("search_calls") or 0))
                    else:
                        status = "UNSUPPORTED_OR_NOT_TRIGGERED"
                        trigger_evidence = f"NO_SEARCH_INJECTION (prompt_tokens={prompt_toks})"
                    entry["native_search"] = {
                        "status": status,
                        "trigger_evidence": trigger_evidence,
                        "response_model_id": sres["response_model_id"],
                        "finish_reason": sres["finish_reason"],
                        "latency_ms": sres["latency_ms"],
                        "usage": sres["usage"],
                        "search_meta": smeta,
                        "preview": sres["content"][:180],
                    }
                except UnsupportedCapabilityError as exc:
                    entry["native_search"] = {"status": "UNSUPPORTED", "error": str(exc)[:300]}
                except Exception as exc:
                    entry["native_search"] = {"status": "FAIL", "error": str(exc)[:400]}
            elif "native_search" not in entry:
                entry["native_search"] = {"status": "UNVERIFIED"}

        prof_map[prof] = entry
        report.append(entry)

    router.save_capabilities_snapshot(snapshot)
    out = {
        "capabilities_snapshot_path": str(router.capabilities_path.resolve()),
        "ledger_path": str(router.ledger_path.resolve()),
        "results": report,
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))
    all_plain_ok = all(r["plain_text"]["status"] == "PASS" for r in report)
    return 0 if all_plain_ok else 2


def _run_scnet_vs_deepseek_probe(args: argparse.Namespace) -> int:
    """Day 1 internal engineering probe: compare SCNet-Max vs Bailian deepseek-v4.1-flash on 2 dev cases."""
    router = LLMRouter(
        models_config_path=args.models_config,
        runtime_root=args.runtime_root,
        secrets_file=args.secrets_file,
    )
    samples = [
        {
            "case_id": "probe_5NI9",
            "pdb_id": "5NI9",
            "prompt": (
                "Given RCSB PDB 5NI9 (target UniProt P01911 HLA-DRB1) with split files "
                "A_AminoAcids.pdb (HLA-DRA), B_AminoAcids.pdb (HLA-DRB1), C_AminoAcids.pdb (13-mer antigenic peptide), "
                "return JSON with keys: receptor_chains (list), peptide_chains (list), "
                "needs_heterodimer_groove (bool), rationale (one short sentence)."
            ),
        },
        {
            "case_id": "probe_3BRH",
            "pdb_id": "3BRH",
            "prompt": (
                "Given RCSB PDB 3BRH (target UniProt Q9Y2R2 PTPN22/LYP catalytic domain) containing "
                "catalytic active-site mutations D195A/C227S, a bound Lck phosphopeptide chain, and PO4 ion near the P-loop, "
                "return JSON with keys: structure_state (string), keep_po4_as_drug_ligand (bool), "
                "active_site_mutant_warning (bool), rationale (one short sentence)."
            ),
        },
    ]

    comparison: list[dict[str, Any]] = []
    for sample in samples:
        row: dict[str, Any] = {"case_id": sample["case_id"], "pdb_id": sample["pdb_id"], "runs": {}}
        for prof in ("scnet_max", "deepseek_v41_flash"):
            try:
                res = router.chat(
                    profile=prof,
                    messages=[
                        {
                            "role": "system",
                            "content": "You are a structural biology curator. Output concise valid JSON only.",
                        },
                        {"role": "user", "content": sample["prompt"]},
                    ],
                    temperature=0.0,
                    max_tokens=1024,
                    expect_json=True,
                    enable_search=False,
                    use_cache=False,
                    mode="day1_behavior_probe",
                    case_id=sample["case_id"],
                    cache_tag="day1_scnet_vs_deepseek",
                    retries=1,
                )
                row["runs"][prof] = {
                    "status": "PASS",
                    "requested_model_id": res["requested_model_id"],
                    "response_model_id": res["response_model_id"],
                    "latency_ms": res["latency_ms"],
                    "usage": res["usage"],
                    "has_reasoning_content": bool(res["reasoning_content"]),
                    "json_mode_fallback": res["json_mode_fallback"],
                    "parsed_json": res["parsed_json"],
                    "raw_response_file": res["raw_response_file"],
                }
            except Exception as exc:
                row["runs"][prof] = {"status": "FAIL", "error": str(exc)[:400]}
        comparison.append(row)

    out_path = router.probes_dir / "scnet_max_vs_deepseek_v41_flash.json"
    archive = {
        "created_at": utc_now(),
        "note": "Internal engineering behavior probe only (v0.3 Section 4.1). Not included in formal 6-model benchmark statistics.",
        "comparisons": comparison,
    }
    write_json(out_path, archive)
    print(json.dumps({"archive_path": str(out_path.resolve()), **archive}, ensure_ascii=False, indent=2))
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m common.llm_router")
    ap.add_argument("--models-config", type=Path, default=None)
    ap.add_argument("--runtime-root", type=Path, default=None)
    ap.add_argument("--secrets-file", type=Path, default=None)

    sub = ap.add_subparsers(dest="cmd", required=True)

    p_probe = sub.add_parser("probe", help="Run minimal capability probes and save capabilities_snapshot.json")
    p_probe.add_argument("--profiles", nargs="*", default=None)
    p_probe.add_argument(
        "--only-checks",
        nargs="*",
        choices=("plain", "json", "search"),
        default=None,
        help="Optionally run only a subset of probe checks to conserve token quota",
    )
    p_probe.add_argument(
        "--test-search",
        action="store_true",
        help="Also probe native enable_search on profiles where search is not FORBIDDEN_UNSUPPORTED",
    )

    sub.add_parser(
        "probe-scnet-vs-deepseek",
        help="Day 1 internal probe comparing SCNet-Max vs Bailian deepseek-v4.1-flash on 2 dev samples",
    )

    sub.add_parser("ledger-summary", help="Summarize token and search usage from external ledger")

    args = ap.parse_args(argv)
    if args.cmd == "probe":
        return _run_capability_probe(args)
    if args.cmd == "probe-scnet-vs-deepseek":
        return _run_scnet_vs_deepseek_probe(args)
    if args.cmd == "ledger-summary":
        router = LLMRouter(
            models_config_path=args.models_config,
            runtime_root=args.runtime_root,
            secrets_file=args.secrets_file,
        )
        print(json.dumps(router.summarize_ledger(), ensure_ascii=False, indent=2))
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
