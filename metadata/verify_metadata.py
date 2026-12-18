"""Verify the metadata release using only the Python standard library."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import re

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "tables"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def unique(path, key):
    result = {}
    for row in read(path):
        assert row[key] and row[key] not in result, (path.name, key)
        result[row[key]] = row
    return result


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable checks.")
    for entry in (HERE / "SHA256SUMS").read_text().splitlines():
        digest, name = entry.split("  ", 1)
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    sources = unique(HERE / "01_source_meta.tsv", "source_id")
    pubs = unique(HERE / "02_publication_meta.tsv", "publication_id")
    cohorts = unique(HERE / "03_cohort_meta.tsv", "cohort_id")
    samples = unique(HERE / "04_sample_meta.tsv", "sample_id")
    comparisons = unique(HERE / "06_comparison_meta.tsv", "comparison_id")
    reference = unique(TABLES / "Table_S7_technical_readiness.tsv", "unit_id")
    assert [len(x) for x in (sources, pubs, cohorts, samples, comparisons)] == [3, 51, 706, 29290, 1919]
    assert {c["source_id"] for c in cohorts.values()} == set(sources)
    assert {c["publication_id"] for c in cohorts.values() if c["publication_id"]} == set(pubs)
    registered = Counter()
    for key, sample in samples.items():
        assert re.fullmatch(r"S[0-9a-f]{16}", key)
        cid = sample["cohort_id"]
        registered[cid] += 1
        geo = sources[cohorts[cid]["source_id"]]["source_type"] == "geo"
        gsm = sample["geo_sample_accession"]
        assert (geo and re.fullmatch("GSM[0-9]+", gsm)) or (not geo and not gsm)
    differences = unique(HERE / "cohort_size_differences.tsv", "cohort_id")
    assert len(differences) == 25
    for cid, cohort in cohorts.items():
        assert registered[cid] == int(cohort["n_sample_records"])
        assert (cid in differences) == (registered[cid] != int(cohort["sample_size_total"]))
        if cid in differences:
            assert all(cohort[k] == v for k, v in differences[cid].items())
    allowed = {"Sample_organism_ch1", "Sample_molecule_ch1", "Sample_platform_id",
               "Material Type", "Technology Type", "Characteristics[organism]",
               "Array Design REF", "sample_type"}
    seen, attributed = set(), set()
    for item in read(HERE / "05_sample_attribute.tsv"):
        assert item["attribute_id"] not in seen and item["attribute_name"] in allowed
        assert item["sample_id"] in samples
        seen.add(item["attribute_id"])
        attributed.add(item["sample_id"])
    assert (len(seen), len(attributed)) == (66472, 28389)
    assert {x["unit_id"] for x in comparisons.values()} == set(reference)
    membership = defaultdict(Counter)
    pairs, mapped = set(), set()
    for row in read(HERE / "07_comparison_sample_map.tsv"):
        cmp_id, sid = row["comparison_id"], row["sample_id"]
        assert (cmp_id, sid) not in pairs and row["included_flag"] == "TRUE"
        assert samples[sid]["cohort_id"] == comparisons[cmp_id]["cohort_id"]
        pairs.add((cmp_id, sid))
        mapped.add(sid)
        membership[cmp_id][row["group_label"]] += 1
    assert (len(pairs), len(mapped)) == (89083, 28689)
    for cmp_id, row in comparisons.items():
        target = reference[row["unit_id"]]
        for field in ("cohort_id", "group_a_label", "group_b_label", "n_group_a", "n_group_b"):
            assert row[field] == target[field], (cmp_id, field)
        assert membership[cmp_id] == Counter({row["group_a_label"]: int(row["n_group_a"]),
                                              row["group_b_label"]: int(row["n_group_b"])})
    for row in read(TABLES / "Table_1_resource_coverage.tsv"):
        if row["source"] == "Total":
            ids = set(cohorts)
        else:
            ids = {c for c, v in cohorts.items() if sources[v["source_id"]]["source_name"] == row["source"]}
        assert len(ids) == int(row["datasets"])
        assert sum(registered[c] for c in ids) == int(row["samples"])
        assert sum(c["cohort_id"] in ids for c in comparisons.values()) == int(row["comparison_units"])
    print("Verified metadata, Table 1, S7 and both groups of all 1,919 comparisons.")


if __name__ == "__main__":
    main()
