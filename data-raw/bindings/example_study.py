# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Makes up the study that the Python package's examples and the wrappers' tests run on.

12 subjects on one of two diets, three visits each; 30 genera, their lineages
and a tree. All of it is invented. Run once, with the Python package installed:

    python data-raw/bindings/example_study.py

It writes ``python/mieco/example.moxi`` (``mieco.example()``) and the same as
text in ``galaxy/test-data/`` (``counts.tsv``, ``metadata.tsv``, ``tree.nwk``,
``taxonomy.tsv``, ``study.biom``).
"""

import math
import os
import random
import shutil
from pathlib import Path

os.environ["SOURCE_DATE_EPOCH"] = "1766707200"  # 2025-12-26

import pandas as pd

import mieco

ROOT = Path(__file__).resolve().parents[2]
LINEAGES = """
Bacteroidota Bacteroidia Bacteroidales Bacteroidaceae Bacteroides
Bacteroidota Bacteroidia Bacteroidales Bacteroidaceae Phocaeicola
Bacteroidota Bacteroidia Bacteroidales Prevotellaceae Prevotella
Bacteroidota Bacteroidia Bacteroidales Rikenellaceae Alistipes
Bacteroidota Bacteroidia Bacteroidales Tannerellaceae Parabacteroides
Bacteroidota Bacteroidia Bacteroidales Odoribacteraceae Odoribacter
Firmicutes Clostridia Oscillospirales Ruminococcaceae Faecalibacterium
Firmicutes Clostridia Oscillospirales Ruminococcaceae Ruminococcus
Firmicutes Clostridia Oscillospirales Ruminococcaceae Subdoligranulum
Firmicutes Clostridia Oscillospirales Oscillospiraceae Oscillibacter
Firmicutes Clostridia Lachnospirales Lachnospiraceae Blautia
Firmicutes Clostridia Lachnospirales Lachnospiraceae Roseburia
Firmicutes Clostridia Lachnospirales Lachnospiraceae Coprococcus
Firmicutes Clostridia Lachnospirales Lachnospiraceae Dorea
Firmicutes Clostridia Lachnospirales Lachnospiraceae Anaerostipes
Firmicutes Clostridia Lachnospirales Lachnospiraceae Lachnospira
Firmicutes Clostridia Christensenellales Christensenellaceae Christensenella
Firmicutes Bacilli Lactobacillales Streptococcaceae Streptococcus
Firmicutes Bacilli Lactobacillales Lactobacillaceae Lactobacillus
Firmicutes Bacilli Lactobacillales Enterococcaceae Enterococcus
Firmicutes Negativicutes Veillonellales Veillonellaceae Veillonella
Firmicutes Negativicutes Veillonellales Veillonellaceae Dialister
Actinobacteriota Actinobacteria Bifidobacteriales Bifidobacteriaceae Bifidobacterium
Actinobacteriota Coriobacteriia Coriobacteriales Coriobacteriaceae Collinsella
Actinobacteriota Coriobacteriia Coriobacteriales Eggerthellaceae Eggerthella
Proteobacteria Gammaproteobacteria Enterobacterales Enterobacteriaceae Escherichia
Proteobacteria Gammaproteobacteria Enterobacterales Enterobacteriaceae Klebsiella
Proteobacteria Gammaproteobacteria Burkholderiales Sutterellaceae Sutterella
Proteobacteria Gammaproteobacteria Pasteurellales Pasteurellaceae Haemophilus
Verrucomicrobiota Verrucomicrobiae Verrucomicrobiales Akkermansiaceae Akkermansia
"""
RANKS = ["Phylum", "Class", "Order", "Family", "Genus"]


def main():
    draw = random.Random(2026)
    lineages = [line.split() for line in LINEAGES.split("\n") if line]
    genera = [x[-1] for x in lineages]

    # What each genus has on average, with many rare ones.
    level = {g: max(2.5, math.exp(draw.gauss(2.2, 1.6))) for g in genera}
    level |= {"Bacteroides": 260, "Faecalibacterium": 170, "Blautia": 110, "Bifidobacterium": 90, "Prevotella": 70}
    fibre = {"Bifidobacterium": 1.4, "Faecalibacterium": 0.9, "Roseburia": 1.2, "Escherichia": -1.5, "Prevotella": 1.0, "Eggerthella": -1.0}

    rows, counts = [], []
    for s in range(12):
        diet = ("control", "fibre")[s % 2]
        own = {g: draw.gauss(0, 0.6) for g in genera}
        age = draw.randint(22, 64)
        for visit, day in enumerate((0, 7, 14)):
            ph = round(draw.gauss(6.9 - 0.15 * visit * (diet == "fibre"), 0.25), 2)
            load = round(math.exp(draw.gauss(24.5, 0.4)), -8)
            run = ("run1", "run2")[(s // 2 + visit) % 2]
            depth = draw.uniform(0.7, 1.5)
            row = []
            for g in genera:
                mean = level[g] * depth * math.exp(own[g] + draw.gauss(0, 0.45))
                mean *= math.exp(fibre.get(g, 0) * visit / 2 * (diet == "fibre"))
                mean *= math.exp({"Klebsiella": -1.2, "Haemophilus": -0.9}.get(g, 0) * (ph - 6.9) + 0.35 * (run == "run2") * (g in genera[10:16]))
                # A Poisson draw, by its normal limit where that is close.
                if mean > 60:
                    row.append(max(0, round(draw.gauss(mean, math.sqrt(mean)))))
                else:
                    k, p, stop = 0, 1.0, math.exp(-mean)
                    while (p := p * draw.random()) > stop:
                        k += 1
                    row.append(k)
            counts.append(row)
            rows.append(
                dict(
                    diet=diet, subject=f"P{s + 1:02d}", day=day, visit=("first", "second", "third")[visit], site=("clinic A", "clinic B", "clinic C")[s // 4],
                    run=run, age=age, ph=ph, load=load, dna=round(load / 1e10 * draw.uniform(0.6, 1.4), 3), blank=False,
                    source=("river", "soil", None)[visit],
                )
            )  # fmt: skip
    for k in sorted(range(36), key=lambda k: rows[k]["dna"])[:6]:
        rows[k]["blank"] = True
    names = [f"{r['subject']}d{r['day']:02d}" for r in rows]

    # A tree by the lineages, with branches of any length.
    def clade(members, rank):
        if len(members) == 1:
            return f"{members[0][-1]}:{draw.uniform(0.02, 0.12):.3f}"
        groups = {}
        for m in members:
            groups.setdefault(m[rank], []).append(m)
        if len(groups) == 1:
            return clade(members, rank + 1)
        parts = [clade(g, min(rank + 1, 4)) for g in groups.values()]
        while len(parts) > 2:  # two at a time, so that the tree has no polytomies
            i = draw.randrange(len(parts) - 1)
            parts[i : i + 2] = [f"({parts[i]},{parts[i + 1]}):{draw.uniform(0.01, 0.05):.3f}"]
        return f"({','.join(parts)}):{draw.uniform(0.03, 0.15):.3f}"

    tree = clade(lineages, 0).rsplit(":", 1)[0] + ";"

    x = pd.DataFrame(counts, index=names, columns=genera)
    data = pd.DataFrame(rows, index=names)
    taxonomy = pd.DataFrame(lineages, index=genera, columns=RANKS)
    study = mieco.Dataset(x, data=data, taxonomy=taxonomy, tree=tree, keys={"subject": "subject", "time": "day"})
    study.save(ROOT / "python/mieco/example.moxi")

    out = ROOT / "galaxy/test-data"
    out.mkdir(parents=True, exist_ok=True)

    def table(frame, name, first):
        frame.rename_axis(first).to_csv(out / name, sep="\t", lineterminator="\n", na_rep="")

    table(x.T, "counts.tsv", "feature")
    table(data.assign(blank=data["blank"].map({True: "TRUE", False: "FALSE"}), load=data["load"].astype(int)), "metadata.tsv", "sample")
    table(taxonomy, "taxonomy.tsv", "feature")
    (out / "tree.nwk").write_text(tree + "\n", encoding="utf-8", newline="\n")
    study.save(out / "study.biom")
    for name in ("counts.tsv", "metadata.tsv"):  # the recipe's test
        shutil.copy(out / name, ROOT / "conda/mieco" / name)
    print(study)


if __name__ == "__main__":
    main()
