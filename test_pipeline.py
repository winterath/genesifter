import gzip
from pathlib import Path

from rare_variant_pipeline import score, stream_clinvar


def test_stream_filters_gene_assembly_and_uncertain(tmp_path: Path):
    content = "Assembly\tGeneSymbol\tClinicalSignificance\tVariationID\nGRCh38\tPAH\tUncertain_significance\t1\nGRCh38\tPAH\tPathogenic\t2\nGRCh37\tPAH\tUncertain_significance\t3\nGRCh38\tCFTR\tUncertain_significance\t4\n"
    source = tmp_path / "summary.txt.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(content)
    rows = list(stream_clinvar(str(source), "PAH", "GRCh38"))
    assert [r["VariationID"] for r in rows] == ["1"]


def test_score_rewards_convergent_evidence():
    result = score({"gnomad_af": 0.000001, "sift_prediction": "deleterious", "polyphen_prediction": "probably_damaging", "phyloP100way": 3, "vep_consequence": "missense_variant"})
    assert result["priority_score"] == 9
    assert result["priority_tier"] == "high"
