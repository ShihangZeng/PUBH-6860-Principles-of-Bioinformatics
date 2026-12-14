"""Optional: repeat the search-settings comparison used before ML bootstrapping."""

from concurrent.futures import ThreadPoolExecutor
import csv
import random

from config import DATASETS, PHYLOGENY_DIR, SEED, TABLE_DIR, run_iqtree


def read_fasta(path):
    records = {}

    for line in path.read_text().splitlines():
        if line.startswith(">"):
            label = line[1:]
            records[label] = ""
        else:
            records[label] += line.strip()

    return records


def compare_searches(job):
    dataset, resample, model, search, options = job
    prefix = PHYLOGENY_DIR / "search_validation" / f"{dataset}_{search}"

    arguments = [
        "-s", str(resample), "-m", model,
        "-seed", str(SEED), "-nt", "2", "-quiet", *options,
    ]
    run_iqtree(arguments, prefix)


if __name__ == "__main__":
    output_dir = PHYLOGENY_DIR / "search_validation"
    output_dir.mkdir(parents=True, exist_ok=True)

    with (TABLE_DIR / "selected_models.tsv").open() as source:
        models = {row["Dataset"]: row["BIC_model"] for row in csv.DictReader(source, delimiter="\t")}

    settings = {
        "default": [],
        "nstop10": ["-nstop", "10"],
        "compact": ["-nstop", "10", "-ninit", "20", "-ntop", "5"],
    }
    jobs = []

    for dataset_index, (dataset, alignment) in enumerate(DATASETS.items()):
        records = read_fasta(alignment)
        length = len(next(iter(records.values())))

        rng = random.Random(SEED + dataset_index)
        columns = [rng.randrange(length) for _ in range(length)]

        resample = output_dir / f"{dataset}_resample.fasta"
        resample.write_text("".join(
            f">{label}\n" + "".join(sequence[column] for column in columns) + "\n"
            for label, sequence in records.items()
        ))

        for search, options in settings.items():
            jobs.append((dataset, resample, models[dataset], search, options))

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(compare_searches, jobs))
