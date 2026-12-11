#ST
"""Picks one cell type's rows from the GRN stage's hub_tfs.csv. Shared by run_celloracle.py and run_scgpt.py,
which run in different envs, so this uses pandas only."""


def select_hubs(hubs, tag):
    """(cell type name for the output tables, that cell type's hub rows) for a GRN file tag.
    Single-tissue tags are the label with `_` for spaces (smooth_muscle_cells). Multi-tissue runs prefix the tissue
    (heart_endocardial_cells) and add a `tissue` column, because the same label can occur in two tissues; hubs are
    matched on tissue + label. The name is always the tag with spaces ("heart endocardial cells"), so the outputs of
    two tissues never merge into one cell type downstream (figures._qualify builds the same name)."""
    name = tag.replace("_", " ")
    label, tissue = name, None
    if "tissue" in hubs.columns:
        for t in hubs["tissue"].dropna().astype(str).str.strip().unique():
            if tag.startswith(f"{t}_"):
                tissue, label = t, tag[len(t) + 1:].replace("_", " ")
                break
    rows = hubs[hubs["cell_types"].astype(str).str.strip() == label]
    if tissue is not None:
        rows = rows[rows["tissue"].astype(str).str.strip() == tissue]
    return name, rows.drop_duplicates("TF")
