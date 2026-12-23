"""Checks the file of runs that the planner and the engine read."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import make_dataset  # noqa: E402

from wallaby import datasets  # noqa: E402

RUNS = [
    {"run": "SRR3", "study": "P2", "title": "tumour", "hiv_context": "hiv_related_tumour", "fastq_bytes": [2_000_000_000, 2_100_000_000],
     "read_count": 20_000_000, "base_count": 6_000_000_000, "biosample": "S3"},
    {"run": "SRR1", "study": "P1", "title": "cell line", "hiv_context": "integration_sites_reported", "fastq_bytes": [9_000_000_000, 9_000_000_000],
     "read_count": 90_000_000, "base_count": 27_000_000_000, "biosample": "S1"},
    {"run": "SRR2", "study": "P1", "title": "cell line, small", "hiv_context": "integration_sites_reported", "fastq_bytes": [1_000_000_000, 1_000_000_000],
     "read_count": 10_000_000, "base_count": 3_000_000_000, "biosample": "S2"},
    {"run": "SRR1b", "study": "P1", "title": "same sample again", "hiv_context": "integration_sites_reported", "fastq_bytes": [1_000, 1_000],
     "read_count": 10, "base_count": 3000, "biosample": "S1"},
]


def test_the_surest_come_first_then_the_smallest_and_a_sample_counts_once():
    order = [run["run"] for run in make_dataset.choose(RUNS)]
    assert order == ["SRR2", "SRR1", "SRR3"]  # integration sites first, the small cell line before the large; SRR1b is a replicate of SRR1


def test_pairs_are_counted_whether_the_archive_counts_pairs_or_reads():
    assert make_dataset.pairs_of({"read_count": 10_000_000, "base_count": 3_000_000_000}) == 10_000_000  # 300 bases a spot: pairs
    assert make_dataset.pairs_of({"read_count": 20_000_000, "base_count": 2_000_000_000}) == 10_000_000  # 100 bases a spot: single reads


def test_the_file_it_writes_is_a_dataset(tmp_path):
    path = tmp_path / "hiv.toml"
    make_dataset.write(make_dataset.choose(RUNS), path, "hiv_test")
    dataset = datasets.from_toml(path)
    assert dataset.name == "hiv_test" and not dataset.donor_circular and dataset.library == "dna"
    assert [each.name for each in dataset.samples] == ["SRR2", "SRR1", "SRR3"]
    first = dataset.samples[0]
    assert (first.accession, first.bytes, first.pairs, first.study) == ("SRR2", 2_000_000_000, 10_000_000, "P1")
    assert "cell line, small" in first.note


def test_a_dataset_file_in_the_datasets_folder_is_listed_and_loads(tmp_path, monkeypatch):
    from wallaby import datasets as module
    (tmp_path / "datasets").mkdir()
    make_dataset.write(make_dataset.choose(RUNS), tmp_path / "datasets" / "hiv_test.toml", "hiv_test")
    monkeypatch.setattr(module, "ROOT", tmp_path)
    assert "hiv_test" in module.names()
    assert module.load("hiv_test").name == "hiv_test"


def test_a_screen_dataset_names_the_library_and_its_manifest(tmp_path):
    make_dataset.write(make_dataset.choose(RUNS), tmp_path / "screen.toml", "screen",
                       {"donor": "data/ref_genomes/screen/donors.fa", "annotation": "data/ref_genomes/screen/donors.gff",
                        "manifest": "data/ref_genomes/screen/donors.json", "about": "to be screened"})
    text = (tmp_path / "screen.toml").read_text()
    assert 'donor_manifest = "data/ref_genomes/screen/donors.json"' in text and "donor_circular" not in text
    dataset = datasets.from_toml(tmp_path / "screen.toml")  # the manifest does not exist in the temporary folder's root, so it is only named


def test_a_dataset_names_its_donor_and_recipient_for_the_page_and_describes_files_it_already_has(tmp_path):
    path = tmp_path / "d.toml"
    path.write_text('donor = "a.fa"\nrecipient = "b.fa"\ndonor_title = "viruses"\nrecipient_title = "human"\n'
                    '[[samples]]\nname = "s"\nfastq = ["x_1.fastq.gz", "x_2.fastq.gz"]\nstudy = "P"\nnote = "n"\npairs = 5\n')
    dataset = datasets.from_toml(path)
    assert (dataset.donor_title, dataset.recipient_title) == ("viruses", "human")
    sample = dataset.samples[0]
    assert (sample.study, sample.note, sample.pairs, len(sample.fastq)) == ("P", "n", 5, 2)
