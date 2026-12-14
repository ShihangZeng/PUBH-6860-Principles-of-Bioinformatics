"""Conventional ML bootstrap: ten independent batches of 100 trees per dataset."""

from concurrent.futures import ThreadPoolExecutor
import json

from config import (
    DATASETS, PHYLOGENY_DIR, SEED, TABLE_DIR, TREE_DIR, WORKERS, run_iqtree,
)


def bootstrap_batch(job):
    dataset, dataset_index, batch_index, model = job
    prefix = PHYLOGENY_DIR / dataset / f"bootstrap_batch_{batch_index + 1:02}"
    batch_seed = SEED + 1000 * dataset_index + batch_index

    arguments = [
        "-s", str(DATASETS[dataset]), "-st", "AA", "-m", model,
        "--bonly", "100",
        "-ninit", "20", "-ntop", "5", "-nstop", "10",
        "-seed", str(batch_seed), "-nt", "1", "-quiet",
    ]
    run_iqtree(arguments, prefix)


if __name__ == "__main__":
    fitted_models = json.loads((TABLE_DIR / "fitted_models.json").read_text())
    models = {model["dataset"]: model["selected_model"] for model in fitted_models}

    jobs = [
        (dataset, dataset_index, batch_index, models[dataset])
        for dataset_index, dataset in enumerate(DATASETS)
        for batch_index in range(10)
    ]

    # Dataset and batch indices are zero-based in the seed formula.
    manifest = [{
        "dataset": dataset,
        "batch": batch_index + 1,
        "replicates": 100,
        "seed": SEED + 1000 * dataset_index + batch_index,
        "model": model,
    } for dataset, dataset_index, batch_index, model in jobs]
    (TABLE_DIR / "bootstrap_batch_seeds.json").write_text(json.dumps(manifest, indent=2))

    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        list(pool.map(bootstrap_batch, jobs))

    for dataset in DATASETS:
        batch_files = [
            PHYLOGENY_DIR / dataset / f"bootstrap_batch_{batch_index + 1:02}.boottrees"
            for batch_index in range(10)
        ]
        trees = "".join(path.read_text().rstrip() + "\n" for path in batch_files)
        (TREE_DIR / f"{dataset}_ML_bootstrap_1000.trees").write_text(trees)
