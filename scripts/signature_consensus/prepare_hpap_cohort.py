"""Read Fasolino's primary HPAP controls and published, separate PP labels."""

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_islet_extension import read_counts
from prepare_lung import column


HPAP = {
    "fasolino.h5ad": (
        "https://datasets.cellxgene.cziscience.com/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad",
        "602ead14aeb3059e825c0cef0dbaadd4dceeddbfb46a3b23d449189b629ba44b",
    )
}

LABELS = {
    "acinar": "Acinar cells",
    "acinar_minor_mhcclassII": "Acinar cells",
    "alpha": "Alpha cells",
    "beta_major": "Beta cells",
    "beta_minor": "Beta cells",
    "delta": "Delta cells",
    "duct_acinar_related": "Ductal cells",
    "duct_major": "Ductal cells",
    "endothelial": "Endothelial cells",
    "epsilon": "Epsilon cells",
    "hybrid": "OTHER",
    "immune_stellates": "OTHER",
    "pp": "Gamma (PP) cells",
    "stellates": "Pancreatic stellate cells",
}


def hpap(source):
    with h5py.File(source / "fasolino.h5ad") as data:
        obs = data["obs"]
        ages = pd.Series(column(obs, "development_stage")).str.extract(
            r"^(\d+)-year-old stage$", expand=False
        ).astype(int).to_numpy()
        eligible = (
            obs["is_primary_data"][:]
            & (column(obs, "disease") == "normal")
            & (column(obs, "disease_state") == "Control")
            & (ages >= 18)
        )
        rows = np.flatnonzero(eligible)
        donors = column(obs, "donor_id")[rows]
        labels = column(obs, "cell_label")[rows]
        cells = pd.DataFrame(
            {"donor": donors, "source_cell_type": labels},
            index=column(obs, obs.attrs["_index"])[rows],
        )
        cells["cell_type"] = cells.source_cell_type.map(LABELS)
        if not np.array_equal(labels == "pp", column(obs, "cell_type")[rows] == "PP cell"):
            raise ValueError("Author PP calls differ from the deposited PP ontology labels")
        raw = data["raw"]
        matrix = read_counts(raw["X"], rows)
        genes = list(column(raw["var"], "feature_name"))

    # Eight repeated gene symbols in this release correspond to distinct feature IDs.
    index, unique_genes = pd.factorize(pd.Index(genes), sort=False)
    remap = sparse.csr_matrix(
        (np.ones(len(genes), dtype=np.int32), (np.arange(len(genes)), index)),
        shape=(len(genes), len(unique_genes)),
    )
    counts = (matrix @ remap).tocsr()
    info = dict(
        study="hpap-fasolino",
        accession="GSE148073",
        paper="https://doi.org/10.1038/s42255-022-00531-x",
        collection="https://cellxgene.cziscience.com/collections/51544e44-293b-4c2b-8c26-560678423380",
        source_expression_field="/raw/X",
        source_label_field="obs/cell_label",
        merged_duplicate_symbol_columns=len(genes) - len(unique_genes),
        selection="All primary cells from donors aged at least 18 marked both normal and Control. Retains hybrid and immune_stellates as background. AAB and T1D donors excluded.",
        donor_age_years=dict(zip(donors, map(int, ages[rows]))),
        donor_pp_counts=cells.source_cell_type.eq("pp").groupby(cells.donor).sum().to_dict(),
        role="training reference",
    )
    return counts, list(unique_genes), cells, info
