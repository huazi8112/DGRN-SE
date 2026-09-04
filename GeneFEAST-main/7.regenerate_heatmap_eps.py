"""Regenerate heatmap EPS for one GO term without rerunning GeneFEAST."""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path

import pandas as pd
import yaml
from matplotlib import pyplot

BASE = Path(__file__).resolve().parent
GENEFEAST_ROOT = BASE / "GeneFEAST-main"
sys.path.insert(0, str(GENEFEAST_ROOT))

from genefeast import gf_base as gfb
from genefeast import gf_classes as gfc


def load_setup(setup_path: Path) -> dict:
    with setup_path.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_term_genes(fea_path: Path, term_id: str) -> list[str]:
    with fea_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            if row[1] == term_id:
                return row[-1].split("/")
    raise ValueError(f"Term {term_id!r} not found in {fea_path}")


def patch_eps_only_save() -> None:
    def save_eps_only(self, base_path: str) -> None:
        pyplot.savefig(
            base_path + ".eps",
            format="eps",
            bbox_inches="tight",
            facecolor="white",
        )

    gfc.heatmapDrawer._heatmapDrawer__save_heatmap_figure = save_eps_only


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Regenerate heatmap EPS for a single GO term."
    )
    parser.add_argument("--term", default="GO:0000122", help="GO term ID")
    parser.add_argument(
        "--setup",
        default="hESC_k1_setup.yml",
        help="GeneFEAST setup YAML",
    )
    parser.add_argument(
        "--output",
        default="hESC_k1_output",
        help="Existing GeneFEAST output directory",
    )
    parser.add_argument(
        "--png-too",
        action="store_true",
        help="Also overwrite PNG heatmaps",
    )
    args = parser.parse_args()

    setup = load_setup(BASE / args.setup)
    fea_cfg = setup["FEAs"][0]
    exp_id = fea_cfg["id"]
    fea_file = BASE / fea_cfg["fea_file"]
    goi_file = BASE / fea_cfg["goi_file"]
    output_dir = str(BASE / args.output)

    rel_images_dir, abs_images_dir = gfb.generate_images_dirs(exp_id, output_dir)
    os.makedirs(abs_images_dir, exist_ok=True)

    term_genes = parse_term_genes(fea_file, args.term)
    exp_term_genes_dict = {args.term: term_genes}
    term_genes_dict = {"term": term_genes}

    gene_index = setup.get("GENE_INDEX", 0)
    qd_index = setup.get("QD_INDEX", 1)
    status, message, gene_qd_dict = gfb.make_gene_qd_dict(
        str(goi_file),
        exp_id,
        exp_term_genes_dict,
        gene_index,
        qd_index,
    )
    if status > 0:
        raise RuntimeError(message)

    all_gene_qd = pd.DataFrame.from_records(
        [(exp, gene, value) for (exp, gene), value in gene_qd_dict.items()],
        columns=["FEA", "Gene", "QD"],
    ).set_index(["FEA", "Gene"]).sort_index()

    if not args.png_too:
        patch_eps_only_save()

    drawer = gfc.heatmapDrawerUser(
        name=args.term,
        terms=["term"],
        quant_data_type=setup.get("QUANT_DATA_TYPE", "log2 FC"),
        all_gene_qd=all_gene_qd,
        exp_ids=[exp_id],
        term_genes_dict=term_genes_dict,
        ylabel1="Term",
        ylabel2="",
        extra_annotations_dict={},
        num_extra_annotations=0,
        new_h=300,
        heatmap_width_min=setup.get("HEATMAP_WIDTH_MIN", 10),
        heatmap_height_min=setup.get("HEATMAP_HEIGHT_MIN", 6.5),
        heatmap_min=setup.get("HEATMAP_MIN", -4),
        heatmap_max=setup.get("HEATMAP_MAX", 4),
        abs_images_dir=abs_images_dir,
        rel_images_dir=rel_images_dir,
    )
    drawer.drawHeatmap(condense_heatmap=False, trim_labels=True)

    stem = args.term.replace(":", "").replace(" ", "")
    for panel in ("A", "B", "C"):
        eps_path = Path(abs_images_dir) / f"{stem}__{panel}_heatmap_.eps"
        print(f"Saved: {eps_path}")


if __name__ == "__main__":
    main()
