#!/usr/bin/env python3
"""Upload an MNP-Flex bed file to the Epignostix research platform (user API v1).

The token comes from the environment (EPX_API_TOKEN) and the base URL from
EPX_API_URL or --api, so neither appears in `ps` or in the Nextflow .command.*
files. Standard library only.

Three steps, as in the vendor client: open an upload session, add the table as a
sequencing sample, then start the workflow on it.

Runs only when --mnpFlexUpload is set.
"""
import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

CHUNK = 8 * 1024 * 1024
TIMEOUT = 120


class NoRedirect(urllib.request.HTTPRedirectHandler):
    """A resumable upload answers 308 with a Range header and no Location; keep
    urllib from treating any 3xx as a redirect and re-sending the body."""

    def redirect_request(self, *args):
        return None


STORAGE = urllib.request.build_opener(NoRedirect)


def die(msg, code=1):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(code)


def api_call(url, token, body=None, method=None, headers=None, retries=4):
    data = json.dumps(body).encode() if body is not None else None
    hdr = {"Authorization": f"Bearer {token}"}
    if data is not None:
        hdr["Content-Type"] = "application/json"
    hdr.update(headers or {})
    req = urllib.request.Request(url, data=data, headers=hdr, method=method)
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                raw = r.read().decode()
                return r.status, json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            detail = e.read().decode()[:400]
            wait = e.headers.get("Retry-After")
            # the platform throttles uploads, run starts and result reads; it says
            # how long to wait, and the vendor client waits rather than failing
            if e.code in (429, 503) and wait and wait.isdigit() and attempt < retries - 1:
                print(f"  rate limited, waiting {wait}s", file=sys.stderr)
                time.sleep(int(wait) + 1)
                continue
            die(f"{method or 'GET'} {url} -> HTTP {e.code}: {detail}")
        except urllib.error.URLError as e:
            die(f"cannot reach {url}: {e.reason}")
    die(f"{method or 'GET'} {url} kept being refused")


def send_chunks(url, content, granularity):
    """PUT the table to the resumable upload URL. The URL carries its own
    credential, so the API token is never sent there."""
    total = len(content)
    chunk = max(granularity, CHUNK // granularity * granularity)
    offset = failures = 0
    while True:
        end = min(offset + chunk, total)
        hdr = {"Content-Range": f"bytes {offset}-{end - 1}/{total}"} if total else {}
        req = urllib.request.Request(url, data=content[offset:end], headers=hdr, method="PUT")
        try:
            with STORAGE.open(req, timeout=TIMEOUT) as r:
                if r.status in (200, 201):
                    return
                code, rng = r.status, r.headers.get("Range", "")
        except urllib.error.HTTPError as e:
            code, rng = e.code, e.headers.get("Range", "")
            if code in (200, 201):
                return
        except urllib.error.URLError:
            code, rng = 0, ""
        if code == 308:
            m = re.match(r"bytes=0-(\d+)", rng)
            offset, failures = (int(m.group(1)) + 1 if m else 0), 0
            continue
        if 400 <= code < 500 and code != 429:
            die(f"upload refused by storage: HTTP {code}")
        failures += 1
        if failures > 6:
            die(f"upload failed after {failures} attempts (last status {code})")
        time.sleep(2 ** failures)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bed", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--api", default=os.environ.get("EPX_API_URL", ""),
                   help="base URL of the user API; default $EPX_API_URL")
    p.add_argument("--workflow-id", type=int, required=True)
    p.add_argument("--technology", required=True)
    p.add_argument("--target-coverage", required=True)
    p.add_argument("--extraction-type", required=True)
    p.add_argument("--sex", required=True)
    p.add_argument("--localisation")
    p.add_argument("--diagnosis")
    p.add_argument("--comment")
    p.add_argument("--group-id", type=int, help="group the run is charged to")
    p.add_argument("--parameter", action="append", default=[], metavar="KEY=VALUE",
                   help="run parameter; repeatable")
    p.add_argument("--out", default="mnpflex_upload.json")
    a = p.parse_args()

    token = os.environ.get("EPX_API_TOKEN")
    if not token:
        die("EPX_API_TOKEN must be set in the environment (profile page, tab 'API tokens')")
    if not a.api:
        die("no API base URL: set EPX_API_URL or pass --api (help page 'Using the API')")
    if not os.path.isfile(a.bed):
        die(f"bed file not found: {a.bed}")

    base = a.api.rstrip("/")
    if base.endswith("/v1"):
        base = base[:-3]

    params = {}
    for item in a.parameter:
        if "=" not in item:
            die(f"--parameter needs KEY=VALUE, got {item!r}")
        k, v = item.split("=", 1)
        params[k.strip()] = v.strip()

    name = os.path.basename(a.bed)
    with open(a.bed, "rb") as fh:
        content = fh.read()

    _, upload = api_call(f"{base}/v1/uploads", token, method="POST",
                         body={"kind": "sequencing_table", "size": len(content), "filename": name})
    try:
        send_chunks(upload["upload_url"], content, int(upload["chunk_granularity"]))
    except SystemExit:
        try:  # best effort; the session expires on its own after a day
            api_call(f"{base}/v1/uploads/{upload['upload_id']}", token, method="DELETE", retries=1)
        except SystemExit:
            pass
        raise

    details = {
        "upload_id": upload["upload_id"],
        "sample_identifier": a.sample,
        "technology": a.technology,
        "target_coverage": a.target_coverage,
        "extraction_type": a.extraction_type,
        "sex": a.sex,
        "localisation": a.localisation,
        "diagnosis": a.diagnosis,
        "comment": a.comment,
    }
    status, sample = api_call(f"{base}/v1/samples/sequencing", token, method="POST",
                              body={k: v for k, v in details.items() if v is not None})
    sample_id = sample.get("sample_id") or sample.get("id")
    print(f"uploaded {a.bed} as sample {a.sample} "
          f"(id={sample_id}, format={sample.get('format')}, HTTP {status})")
    for w in sample.get("warnings") or []:
        print(f"  warning: {w}", file=sys.stderr)

    run = {}
    if sample_id:
        body = {"workflow_definition_id": a.workflow_id, "sample_id": sample_id,
                "sample_type": "sequencing", "parameters": params}
        if a.group_id:
            body["group_id"] = a.group_id
        _, run = api_call(f"{base}/v1/analysis-runs", token, method="POST", body=body)
        print(f"workflow {run.get('workflow')} run {run.get('id')} ({run.get('status')})")

    with open(a.out, "w") as fh:
        json.dump({"sample": sample, "run": run}, fh, indent=2)


if __name__ == "__main__":
    main()
