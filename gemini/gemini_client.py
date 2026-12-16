"""Minimal Gemini API client for the LSP project.

The API key is read from the GEMINI_API_KEY environment variable and is never
printed or written to disk. Every exchange (prompt, model, response, usage) is
saved under gemini/logs/ so the conversation is reproducible and auditable.

Usage:
    python gemini/gemini_client.py PROMPT_FILE [--model gemini-3.8-flash] [--tag name]
"""
import argparse
import datetime as dt
import json
import os
import pathlib
import sys
import time
import urllib.error
import urllib.request

API = "https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent"
# Streaming keeps bytes flowing; long silent responses get cut by the egress proxy.
API_STREAM = "https://generativelanguage.googleapis.com/v1beta/models/{model}:streamGenerateContent?alt=sse"
HERE = pathlib.Path(__file__).resolve().parent
DEFAULT_MODEL = "gemini-3.8-flash"  # free tier: Pro models and google_search grounding are blocked


def ask(prompt: str, model: str = DEFAULT_MODEL, temperature: float = 1.0,
        search: bool = False, retries: int = 4) -> dict:
    key = os.environ.get("GEMINI_API_KEY")
    if not key:
        raise RuntimeError("GEMINI_API_KEY is not set")
    body = {"contents": [{"role": "user", "parts": [{"text": prompt}]}],
            "generationConfig": {"temperature": temperature}}
    if search:
        body["tools"] = [{"google_search": {}}]
    req = urllib.request.Request(API_STREAM.format(model=model), data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "x-goog-api-key": key})
    for i in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                parts, last = [], {}
                for line in r:
                    line = line.decode().strip()
                    if not line.startswith("data:"):
                        continue
                    chunk = json.loads(line[5:])
                    last = chunk
                    for c in chunk.get("candidates", []):
                        parts += c.get("content", {}).get("parts", [])
                last.setdefault("candidates", [{}])[0]["content"] = {"parts": parts}
                return last
        except (ConnectionError, OSError) as e:
            if not isinstance(e, urllib.error.HTTPError) and i < retries - 1:
                time.sleep(20)
                continue
            if not isinstance(e, urllib.error.HTTPError):
                raise
            msg = e.read().decode(errors="replace")
            if e.code in (429, 500, 503) and i < retries - 1:
                time.sleep(30 * (i + 1))
                continue
            raise RuntimeError(f"HTTP {e.code}: {msg[:500]}") from None
        except urllib.error.HTTPError as e:
            msg = e.read().decode(errors="replace")
            if e.code in (429, 500, 503) and i < retries - 1:
                time.sleep(30 * (i + 1))
                continue
            raise RuntimeError(f"HTTP {e.code}: {msg[:500]}") from None
    raise RuntimeError("unreachable")


def text_of(resp: dict) -> str:
    return "".join(p.get("text", "") for p in resp["candidates"][0]["content"]["parts"]
                   if not p.get("thought"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prompt_file")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--temperature", type=float, default=1.0)
    a = ap.parse_args()
    prompt = pathlib.Path(a.prompt_file).read_text()
    # Allow {{include:path}} to splice shared briefing files into prompts.
    while "{{include:" in prompt:
        s = prompt.index("{{include:"); e = prompt.index("}}", s)
        prompt = prompt[:s] + (HERE / prompt[s + 10:e]).read_text() + prompt[e + 2:]
    resp = ask(prompt, a.model, a.temperature)
    out = text_of(resp)
    tag = a.tag or pathlib.Path(a.prompt_file).stem
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    log = {"utc": stamp, "model": a.model, "modelVersion": resp.get("modelVersion"),
           "temperature": a.temperature, "usage": resp.get("usageMetadata"),
           "prompt": prompt, "response": out}
    (HERE / "logs" / f"{stamp}_{tag}.json").write_text(json.dumps(log, ensure_ascii=False, indent=1))
    (HERE / "logs" / f"{tag}.md").write_text(out)
    print(out)


if __name__ == "__main__":
    sys.exit(main())
