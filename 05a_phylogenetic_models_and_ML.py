"""ModelFinder and original-data ML trees for four alignments."""

from concurrent.futures import ThreadPoolExecutor
import json
import re

from config import DATASETS, PHYLOGENY_DIR, SEED, TABLE_DIR, run_iqtree, write_tsv


def fit_model(dataset):
    prefix = PHYLOGENY_DIR / dataset / "model"

    arguments = [
        "-s", str(DATASETS[dataset]), "-st", "AA",
        "-m", "MFP", "-mset", "JTT,WAG,LG",
        "-mrate", "E,G4", "-mfreq", "FU,F", "-merit", "BIC",
        "-seed", str(SEED), "-nt", "2", "-o", "Opossum",
    ]
    run_iqtree(arguments, prefix)

    report = prefix.with_suffix(".iqtree").read_text()
    selected_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", report).group(1)
    gamma_match = re.search(r"Gamma shape alpha:\s*([0-9.Ee+-]+)", report)

    # In the candidate table: Model, LogL, AIC, sign, weight, AICc, sign, weight, BIC.
    candidates = []

    for line in report.splitlines():
        values = line.split()

        if values and re.fullmatch(r"(JTT|WAG|LG)(\+F)?(\+G4)?", values[0]):
            candidates.append({
                "Dataset": dataset,
                "Model": values[0],
                "Log_likelihood": float(values[1]),
                "AIC": float(values[2]),
                "AICc": float(values[5]),
                "BIC": float(values[8]),
            })

    return {
        "dataset": dataset,
        "selected_model": selected_model,
        "gamma_shape": float(gamma_match.group(1)) if gamma_match else None,
        "aic_model": min(candidates, key=lambda row: row["AIC"])["Model"],
        "candidates": candidates,
    }


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        fitted_models = list(pool.map(fit_model, DATASETS))

    candidate_rows = [row for model in fitted_models for row in model["candidates"]]
    selected_rows = [{
        "Dataset": model["dataset"],
        "BIC_model": model["selected_model"],
        "AIC_model": model["aic_model"],
        "Gamma_shape": model["gamma_shape"],
    } for model in fitted_models]

    write_tsv(candidate_rows, "model_selection_all.tsv")
    write_tsv(selected_rows, "selected_models.tsv")
    (TABLE_DIR / "fitted_models.json").write_text(json.dumps(fitted_models, indent=2))
