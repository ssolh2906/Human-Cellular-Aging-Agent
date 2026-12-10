#ST
"""Outside services the pipeline calls: DGIdb (validation stage) and the Claude API (every agent stage).
Skipped when offline or without a key. Neither costs anything: one DGIdb gene, and a model lookup, not a prompt."""

import os
import re

import pandas as pd
import pytest
import requests

from conftest import ROOT

pytestmark = pytest.mark.network


def test_dgidb_lookup(tmp_path, run_in):
    """query_dgidb.py for EGFR, which has many approved drugs. Cache in tmp, not analysis_results."""
    url = os.environ.get("DGIDB_API_URL", "https://dgidb.org/api/graphql")
    try:
        requests.post(url, json={"query": "{ __typename }"}, timeout=15)
    except requests.RequestException as e:
        pytest.skip(f"DGIdb not reachable ({type(e).__name__}); the validation stage would report it")
    run_in("main", ROOT / "src/07_validation/query_dgidb.py",
           args=["--genes", "EGFR", "--output", tmp_path, "--cache", tmp_path / "cache.json"])
    egfr = pd.read_csv(tmp_path / "dgidb_summary.csv").set_index("gene").loc["EGFR"]
    assert egfr["n_interactions"] > 0 and egfr["n_approved_drugs"] > 0, egfr


def test_claude_api_key():
    """The key in .env works and the agent's model id exists (a model lookup, no tokens used)."""
    from dotenv import load_dotenv

    load_dotenv(ROOT / ".env")
    if not os.environ.get("ANTHROPIC_API_KEY"):
        pytest.skip("ANTHROPIC_API_KEY not set (.env)")
    import anthropic

    model = re.search(r'^MODEL\s*=\s*"([^"]+)"', (ROOT / "src/agent/loop.py").read_text(), re.M).group(1)
    try:
        info = anthropic.Anthropic().models.retrieve(model)
    except anthropic.APIConnectionError:
        pytest.skip("Claude API not reachable (offline?)")
    assert info.id, info   # a bad key or an unknown model id raises above
