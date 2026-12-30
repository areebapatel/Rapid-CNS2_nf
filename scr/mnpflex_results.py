#!/usr/bin/env python3
"""Fetch MNP-Flex results for a started run (Epignostix user API v1).

The token comes from EPX_API_TOKEN and the base URL from EPX_API_URL or --api,
as for the upload. Exits 0 with a message if the run is not finished, so it can
be re-run. Standard library only.
"""
import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request

FINAL = ("completed", "failed", "cancelled")
TIMEOUT = 120


def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def call(url, token, raw=False):
    req = urllib.request.Request(url, headers={"Authorization": f"Bearer {token}"})
    while True:
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                body = r.read()
                if raw:
                    return r.status, body
                return r.status, (json.loads(body.decode()) if body.strip() else {})
        except urllib.error.HTTPError as e:
            wait = e.headers.get("Retry-After")
            if e.code in (429, 503) and wait and wait.isdigit() and int(wait) <= 600:
                print(f"  rate limited, waiting {wait}s", file=sys.stderr)
                time.sleep(int(wait) + 1)
                continue
            return e.code, e.read()[:300]
        except urllib.error.URLError as e:
            die(f"cannot reach {url}: {e.reason}")


def save(url, token, path):
    status, blob = call(url, token, raw=True)
    if status != 200:
        print(f"  {os.path.basename(path)}: HTTP {status} (skipped)")
        return False
    with open(path, "wb") as fh:
        fh.write(blob)
    print(f"  {os.path.basename(path)}: {len(blob)/1024:.0f} KB")
    return True


def safe(name):
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in str(name))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run-id", type=int, required=True, help="analysis run id")
    p.add_argument("--api", default=os.environ.get("EPX_API_URL", ""))
    p.add_argument("--outdir", default=".")
    p.add_argument("--prefix", default="mnpflex")
    p.add_argument("--wait", type=int, default=0, help="seconds to poll for the run to finish")
    a = p.parse_args()

    token = os.environ.get("EPX_API_TOKEN")
    if not token:
        die("EPX_API_TOKEN must be set")
    if not a.api:
        die("no API base URL: set EPX_API_URL or pass --api")
    base = a.api.rstrip("/")
    if base.endswith("/v1"):
        base = base[:-3]

    waited, run = 0, {}
    while True:
        status, run = call(f"{base}/v1/analysis-runs/{a.run_id}", token)
        if status != 200:
            die(f"run {a.run_id}: HTTP {status}")
        if run.get("status") in FINAL or waited >= a.wait:
            break
        time.sleep(15)
        waited += 15

    if run.get("status") != "completed":
        tasks = ", ".join(sorted({str(t.get("status")) for t in run.get("tasks", [])})) or "unknown"
        print(f"run {a.run_id} is {run.get('status')} (tasks: {tasks}) - nothing to fetch")
        return

    status, results = call(f"{base}/v1/analysis-runs/{a.run_id}/results", token)
    if status != 200:
        die(f"results for run {a.run_id}: HTTP {status}")

    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, f"{a.prefix}_results.json"), "w") as fh:
        json.dump(results, fh, indent=2)

    for f in (results.get("report") or {}).get("files", []):
        save(f["url"], token, os.path.join(a.outdir, f"{a.prefix}_{safe(f['name'])}"))

    calls = {}
    for section in results.get("sections", []):
        for item in section.get("items", []):
            payload = item.get("payload") or {}
            if payload.get("kind") == "status-call":
                calls[item.get("label") or item.get("output")] = payload.get("value")
            if item.get("state") != "ready":
                continue
            for f in item.get("files", []):
                save(f["url"], token,
                     os.path.join(a.outdir, f"{a.prefix}_{safe(item['output'])}_{safe(f['name'])}"))

    # compact table for the report: top classes, the QC verdict and every call
    out = os.path.join(a.outdir, f"{a.prefix}_mnpflex_predictions.tsv")
    with open(out, "w") as fh:
        # header keys stay 'classifier' and 'qc': make_report.R greps for them
        fh.write(f"# classifier\t{run.get('workflow','')} {run.get('workflow_version','')}\n")
        qc = results.get("qc_fail")
        fh.write(f"# qc\t{'failed' if qc else 'passed' if qc is not None else ''}\n")
        for k, v in calls.items():
            fh.write(f"# {k}\t{v}\n")
        fh.write("methylation_class\tscore\n")
        for s in ((results.get("classification") or {}).get("top_scores") or []):
            fh.write(f"{s.get('name','')}\t{float(s.get('score', 0)):.4f}\n")
    print(f"  predictions table -> {out}")


if __name__ == "__main__":
    main()
