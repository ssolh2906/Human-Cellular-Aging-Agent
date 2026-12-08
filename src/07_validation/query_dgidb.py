# HH
"""Step 5b: look up candidate TFs in DGIdb (drug-gene interactions) and cache the raw responses.

Needs internet the first time. Afterwards --cache is reused and nothing is requested again
unless --refresh is given, so the stage can be re-run offline.

Run from the project root, after prioritize_candidates.py:
  python src/07_validation/query_dgidb.py \
      --genes-file analysis_results/validation_<stamp>/candidate_genes.txt \
      --output analysis_results/validation_<stamp>

Writes to --output:
  dgidb_interactions.csv   one row per (gene, drug) interaction; empty with a header if a gene has none
  dgidb_gene_categories.csv  one row per (gene, DGIdb category), e.g. "TRANSCRIPTION FACTOR BINDING"
  dgidb_summary.csv        one row per gene: n interactions, n approved drugs, categories, druggability note
and, by default to analysis_results/validation_cache/dgidb_cache.json, the raw GraphQL responses.

API (verified 2026-12-08 against DGIdb's own client, dgipy 0.2.1): POST https://dgidb.org/api/graphql,
Relay-style `genes(names: [...], first: N, after: cursor) { nodes { ... } pageInfo { hasNextPage endCursor } }`.
Interaction and category field names are taken from dgipy's get_interactions_by_gene.graphql and
get_gene_categories.graphql. Override the endpoint with --api-url or DGIDB_API_URL if DGIdb moves it.

Most transcription factors have no direct small-molecule drugs: an empty result is the expected answer for a
TF, not a failed query. The script says so per gene instead of leaving a blank.
"""

import argparse
import json
import os
import time
from pathlib import Path

import pandas as pd
import requests

DEFAULT_API_URL = os.environ.get("DGIDB_API_URL", "https://dgidb.org/api/graphql")
DEFAULT_CACHE = Path("analysis_results/validation_cache/dgidb_cache.json")
PAGE_SIZE = 500

INTERACTIONS_QUERY = """
query getInteractionsByGene($names: [String!], $first: Int, $after: String) {
  genes(names: $names, first: $first, after: $after) {
    nodes {
      name
      longName
      conceptId
      interactions {
        interactionScore
        interactionTypes { type directionality }
        drug { name conceptId approved immunotherapy antiNeoplastic }
        interactionClaims { source { sourceDbName } publications { pmid } }
      }
    }
    pageInfo { hasNextPage endCursor }
  }
}
"""

CATEGORIES_QUERY = """
query getGeneCategories($names: [String!], $first: Int, $after: String) {
  genes(names: $names, first: $first, after: $after) {
    nodes {
      name
      conceptId
      longName
      geneCategoriesWithSources { name sourceNames }
    }
    pageInfo { hasNextPage endCursor }
  }
}
"""


def post(api_url, query, variables, timeout=60, retries=3):
    """One GraphQL POST, with retries. Raises on a transport error or a GraphQL `errors` field."""
    last = None
    for attempt in range(retries):
        try:
            response = requests.post(api_url, json={"query": query, "variables": variables},
                                     headers={"dgidb-client-name": "human-cellular-aging-agent",
                                              "Content-Type": "application/json"},
                                     timeout=timeout)
            response.raise_for_status()
            payload = response.json()
            if payload.get("errors"):
                raise RuntimeError(f"DGIdb GraphQL errors: {payload['errors']}")
            return payload["data"]
        except Exception as error:   # noqa: BLE001 - retry any transport-level failure
            last = error
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"DGIdb request failed after {retries} attempts: {last}")


def fetch_nodes(api_url, query, genes):
    """All `genes.nodes` for one query, following Relay pagination."""
    nodes, cursor = [], None
    while True:
        data = post(api_url, query, {"names": genes, "first": PAGE_SIZE, "after": cursor})
        page = data["genes"]
        nodes.extend(page["nodes"])
        info = page.get("pageInfo") or {}
        if not info.get("hasNextPage"):
            return nodes
        cursor = info.get("endCursor")
        if not cursor:
            return nodes


def load_cache(path):
    if path.is_file():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            print(f"[cache] {path} is not valid JSON; ignoring it")
    return {}


def get_responses(genes, api_url, cache_path, refresh=False):
    """Cached raw responses, keyed by gene symbol. Only genes missing from the cache are requested."""
    cache = {} if refresh else load_cache(cache_path)
    missing = [g for g in genes if g not in cache]
    if missing:
        print(f"[dgidb] querying {len(missing)} gene(s): {', '.join(missing)}")
        interactions = {n["name"].upper(): n for n in fetch_nodes(api_url, INTERACTIONS_QUERY, missing)}
        categories = {n["name"].upper(): n for n in fetch_nodes(api_url, CATEGORIES_QUERY, missing)}
        stamp = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        for gene in missing:
            key = gene.upper()
            cache[gene] = {"gene": gene, "queried_at": stamp, "api_url": api_url,
                           "found": key in interactions or key in categories,
                           "interactions_node": interactions.get(key),
                           "categories_node": categories.get(key)}
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")
        print(f"[cache] wrote {cache_path} ({len(cache)} gene(s))")
    else:
        print(f"[cache] all {len(genes)} gene(s) already in {cache_path}; no request made")
    return {g: cache[g] for g in genes}


def interaction_rows(entry):
    node = entry.get("interactions_node") or {}
    for item in node.get("interactions") or []:
        drug = item.get("drug") or {}
        claims = item.get("interactionClaims") or []
        pmids = sorted({str(p["pmid"]) for c in claims for p in (c.get("publications") or []) if p.get("pmid")})
        yield {
            "gene": entry["gene"],
            "drug": drug.get("name"),
            "drug_concept_id": drug.get("conceptId"),
            "approved": drug.get("approved"),
            "anti_neoplastic": drug.get("antiNeoplastic"),
            "immunotherapy": drug.get("immunotherapy"),
            "interaction_types": ";".join(sorted({t["type"] for t in (item.get("interactionTypes") or [])
                                                  if t.get("type")})),
            "directionality": ";".join(sorted({t["directionality"] for t in (item.get("interactionTypes") or [])
                                               if t.get("directionality")})),
            "interaction_score": item.get("interactionScore"),
            "sources": ";".join(sorted({(c.get("source") or {}).get("sourceDbName") for c in claims
                                        if (c.get("source") or {}).get("sourceDbName")})),
            "n_publications": len(pmids),
            "pmids": ";".join(pmids),
        }


def category_rows(entry):
    node = entry.get("categories_node") or {}
    for item in node.get("geneCategoriesWithSources") or []:
        yield {"gene": entry["gene"], "category": item.get("name"),
               "sources": ";".join(item.get("sourceNames") or [])}


def druggability_note(found, n_interactions, n_approved):
    if not found:
        return ("not found in DGIdb; no drug-gene interaction recorded. For a TF this is expected, "
                "so plan a genetic perturbation (CRISPRi/CRISPRa or RNAi) rather than a small molecule.")
    if n_interactions == 0:
        return ("in DGIdb, no drug-gene interaction recorded. Typical for a transcription factor: "
                "use a genetic perturbation, or target an upstream kinase/receptor instead.")
    if n_approved == 0:
        return (f"{n_interactions} interaction(s), none with an approved drug. Tool compounds only; "
                "confirm selectivity before using one as the primary perturbation.")
    return (f"{n_interactions} interaction(s), {n_approved} with an approved drug. Check that the drug's "
            "direction (inhibitor vs activator) matches the predicted mode, and that it is not approved "
            "for an unrelated target class.")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genes-file", type=Path, help="one gene symbol per line (candidate_genes.txt)")
    parser.add_argument("--genes", nargs="*", default=[], help="gene symbols, instead of --genes-file")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--api-url", default=DEFAULT_API_URL)
    parser.add_argument("--refresh", action="store_true", help="ignore the cache and query every gene again")
    args = parser.parse_args()

    genes = list(args.genes)
    if args.genes_file:
        genes += [line.strip() for line in args.genes_file.read_text(encoding="utf-8").splitlines()
                  if line.strip()]
    genes = list(dict.fromkeys(genes))
    if not genes:
        raise SystemExit("no genes given; pass --genes-file or --genes")
    args.output.mkdir(parents=True, exist_ok=True)

    responses = get_responses(genes, args.api_url, args.cache, args.refresh)

    interactions = pd.DataFrame([row for entry in responses.values() for row in interaction_rows(entry)],
                                columns=["gene", "drug", "drug_concept_id", "approved", "anti_neoplastic",
                                         "immunotherapy", "interaction_types", "directionality",
                                         "interaction_score", "sources", "n_publications", "pmids"])
    categories = pd.DataFrame([row for entry in responses.values() for row in category_rows(entry)],
                              columns=["gene", "category", "sources"])
    interactions.sort_values(["gene", "approved", "interaction_score"], ascending=[True, False, False],
                             na_position="last").to_csv(args.output / "dgidb_interactions.csv", index=False)
    categories.to_csv(args.output / "dgidb_gene_categories.csv", index=False)

    summary = []
    for gene, entry in responses.items():
        mine = interactions[interactions["gene"] == gene]
        n_approved = int(mine["approved"].fillna(False).astype(bool).sum())
        summary.append({
            "gene": gene,
            "found_in_dgidb": bool(entry.get("found")),
            "n_interactions": len(mine),
            "n_approved_drugs": n_approved,
            "approved_drugs": ";".join(sorted(mine.loc[mine["approved"].fillna(False).astype(bool), "drug"]
                                              .dropna().unique())),
            "top_drugs": ";".join(mine["drug"].dropna().head(5)),
            "dgidb_categories": ";".join(sorted(categories.loc[categories["gene"] == gene, "category"]
                                                .dropna().unique())),
            "druggability_note": druggability_note(bool(entry.get("found")), len(mine), n_approved),
            "queried_at": entry.get("queried_at"),
        })
    frame = pd.DataFrame(summary)
    frame.to_csv(args.output / "dgidb_summary.csv", index=False)

    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(frame[["gene", "found_in_dgidb", "n_interactions", "n_approved_drugs", "approved_drugs",
                     "dgidb_categories"]].to_string(index=False))
    print(f"[done] {args.output / 'dgidb_summary.csv'}, dgidb_interactions.csv, dgidb_gene_categories.csv")


if __name__ == "__main__":
    main()
