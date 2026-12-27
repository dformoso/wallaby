"""Where a run's genomes and samples come from.

A dataset can be given as a folder from the old pipeline (workflows/inputs/srrs/hpv16_rnaseq and its
inputs.json), as a TOML file, or as the folder the simulator writes. All three become a Dataset.
"""
import gzip
import json
import re
import tomllib
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OLD_BASE = ROOT / "workflows" / "scripts"  # the old inputs.json paths are relative to this folder
MATE = re.compile(r"^(?P<name>.+?)[_.]R?(?P<mate>[12])(?:_001)?\.f(?:ast)?q(?:\.gz)?$")


@dataclass(frozen=True)
class Sample:
    name: str
    accession: str = ""  # a run to download, such as SRR5090597
    fastq: tuple = ()  # the two mates' files, or one tar.gz that holds them
    bytes: int = 0  # size of the reads as they are downloaded, when known: it plans the disk and the order of downloads
    pairs: int = 0  # read pairs, when known
    study: str = ""  # the project it belongs to
    note: str = ""  # what the sample is
    modality: str = "bulk"  # bulk, clonal, hifi, ont
    wga: bool = False  # True when MDA/PTA/MALBAC whole-genome amplification was used
    tissue_context: str = ""  # mucosal, intracellular, oral, inflamed, etc.


@dataclass(frozen=True)
class Dataset:
    name: str
    donor: Path
    recipient: Path
    samples: tuple
    donor_annotation: Path | None = None
    recipient_annotation: Path | None = None
    truth: Path | None = None  # set for simulated data
    donor_circular: object = False  # True when the two ends of every donor sequence are joined, as in papillomaviruses; or the names of the circular ones
    donor_labels: object = None  # {sequence name: what to call it}, such as {"NC_001526.4": "HPV16"}; the page says "HPV16" and not the accession
    donor_kinds: object = None  # {sequence name: "virus", "transposon" ...}, which groups the rows of a screen of many donors
    donor_info: object = None  # {sequence name: {fact: value}}, what is known of each donor sequence, for the library page
    library: str = "dna"  # "rna" when the reads come from transcripts: a join then shows where a transcript passes between genomes
    donor_title: str = ""  # what the page calls the donor, such as "viruses and transposons"; the file's name when empty
    recipient_title: str = ""  # and the recipient, such as "human (hg38)"
    recipient_repeats: Path | None = None  # optional UCSC RepeatMasker TE BED.gz for non-reference filtering
    cohort_target: int = 0  # optional multi-batch cohort target (e.g. 5000) shown on the site
    dataset_title: str = ""  # optional display name shown on the site instead of internal `name`
    donor_seed: int = 0  # optional explicit gate/aligner k-mer seed (e.g. 25 for screen_v5)
    cohort_plan: Path | None = None  # optional master cohort plan JSON listing all planned samples in order


def open_text(path):
    """A text file opened for reading, unzipped if it ends in .gz, and without a byte order mark."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace")
    return open(path, encoding="utf-8-sig", errors="replace")


def read_text(path):
    """The whole of a text file as a string, unzipped if it ends in .gz, without a byte order mark."""
    with open_text(path) as file:
        return file.read()


def circular_sequences(annotation):
    """Names of the sequences that a GFF file says are circular, as a tuple (empty when none, or when there is no file)."""
    if not annotation or not Path(annotation).exists():
        return ()
    found = []
    with open_text(annotation) as file:
        for line in file:
            columns = line.split("\t")
            if not line.startswith("#") and len(columns) > 8 and "Is_circular=true" in columns[8] and columns[0] not in found:
                found.append(columns[0])
    return tuple(found)


def is_circular(annotation):
    """Whether a GFF file says any of its sequences is circular."""
    return bool(circular_sequences(annotation))


def circular_names(setting, names):
    """The names, among `names`, of the sequences a dataset's `donor_circular` makes circular: all of them for True, none for
    False, and those listed for a list."""
    if setting is True:
        return tuple(names)
    if not setting:
        return ()
    return tuple(each for each in names if each in set(setting))


def read_manifest(path):
    """A donor's list of sequences, as JSON [{name, label, kind, circular}]: returns (labels, kinds, circular names)."""
    entries = json.loads(read_text(path))
    return ({each["name"]: each.get("label") or each["name"] for each in entries},
            {each["name"]: each.get("kind", "donor") for each in entries},
            tuple(each["name"] for each in entries if each.get("circular")))


def read_info(path):
    """{name: {fact: value}} from a donor manifest: whatever else each entry says besides its name, label, kind and shape."""
    return {each["name"]: dict(each.get("info") or {}) for each in json.loads(read_text(path))}


def read_labels(fasta):
    """{name: label} from the header lines of a FASTA file: the name is the first word, the label the rest, without ", complete genome"."""
    labels = {}
    with open_text(fasta) as file:
        for line in file:
            if line.startswith(">"):
                name, _, rest = line[1:].strip().partition(" ")
                labels[name] = rest.replace(", complete genome", "").replace(", complete sequence", "").strip() or name
    return labels


def genome_name(path):
    """"hpv16" for data/ref_genomes/hpv/hpv16.fa."""
    return Path(path).name.removesuffix(".gz").rsplit(".", 1)[0]


def pair_up(files):
    """Samples from loose FASTQ files named like name_R1.fastq.gz and name_R2.fastq.gz."""
    mates = {}
    for path in sorted(map(Path, files)):
        found = MATE.match(path.name)
        if found:
            mates.setdefault(found["name"], {})[found["mate"]] = path
    return tuple(Sample(name, fastq=(both["1"], both["2"])) for name, both in mates.items() if len(both) == 2)


def from_old_folder(folder):
    """Dataset from a folder of the old pipeline: inputs.json plus srr_list.txt, or a list of tar.gz files."""
    folder = Path(folder)
    inputs = {key.split(".", 1)[1]: value for key, value in json.loads(read_text(folder / "inputs.json")).items()}

    def path(value):
        return (OLD_BASE / value.replace("\\", "/")).resolve()

    samples = ()
    if "srr_list" in inputs:
        accessions = dict.fromkeys(line.strip() for line in read_text(path(inputs["srr_list"])).splitlines() if line.strip())
        samples = tuple(Sample(each, accession=each) for each in accessions)
    elif "fastqs" in inputs:
        samples = tuple(Sample(path(each).name.removesuffix(".tar.gz"), fastq=(path(each),)) for each in inputs["fastqs"])
    gff = path(inputs["donor_ref_genome_gff"]) if "donor_ref_genome_gff" in inputs else None
    gff = gff if gff and gff.exists() and gff.stat().st_size else None
    return Dataset(folder.name, path(inputs["donor_ref_genome"]), path(inputs["recipient_ref_genome"]), samples,
                   donor_annotation=gff, donor_circular=circular_sequences(gff) or False,
                   library="rna" if "rnaseq" in folder.name else "dna")


def from_toml(file):
    file = Path(file)
    values = tomllib.loads(read_text(file))

    def path(value):
        return (ROOT / value.replace("\\", "/")).resolve() if value else None

    samples = [Sample(each, accession=each) for each in values.get("srrs", [])]
    samples += [Sample(each["name"], fastq=tuple(path(name) for name in each["fastq"]), bytes=int(each.get("bytes", 0)),
                       pairs=int(each.get("pairs", 0)), study=each.get("study", ""), note=each.get("note", ""),
                       modality=each.get("modality", "bulk"), wga=bool(each.get("wga", False)),
                       tissue_context=each.get("tissue_context", ""))
                for each in values.get("samples", [])]  # files that are already here: said what they are, they are never deleted
    samples += [Sample(each.get("name") or each["accession"], accession=each["accession"], bytes=int(each.get("bytes", 0)),
                       pairs=int(each.get("pairs", 0)), study=each.get("study", ""), note=each.get("note", ""),
                       modality=each.get("modality", "bulk"), wga=bool(each.get("wga", False)),
                       tissue_context=each.get("tissue_context", ""))
                for each in values.get("runs", [])]  # in the order given, which is the order of the downloads
    names = [each.name for each in samples]
    if len(set(names)) != len(names):
        raise ValueError(f"{file.name} lists a sample name more than once: "
                         f"{sorted({name for name in names if names.count(name) > 1})}")
    donor_annotation = path(values.get("donor_annotation"))
    labels, kinds, listed, info = {}, {}, (), {}
    if values.get("donor_manifest"):
        labels, kinds, listed = read_manifest(path(values["donor_manifest"]))
        info = read_info(path(values["donor_manifest"]))
    circular = values.get("donor_circular", listed or circular_sequences(donor_annotation) or False)
    return Dataset(values.get("name", file.stem), path(values["donor"]), path(values["recipient"]), tuple(samples),
                   donor_annotation, path(values.get("recipient_annotation")),
                   donor_circular=tuple(circular) if isinstance(circular, list) else circular,
                   donor_labels={**labels, **values.get("labels", {})} or None, donor_kinds=kinds or None,
                   donor_info=info or None, library=values.get("library", "dna"), donor_title=values.get("donor_title", ""),
                   recipient_title=values.get("recipient_title", ""),
                   recipient_repeats=path(values.get("recipient_repeats")),
                   cohort_target=int(values.get("cohort_target", 0) or 0),
                   dataset_title=values.get("dataset_title", ""),
                   donor_seed=int(values.get("donor_seed", 0) or 0),
                   cohort_plan=path(values.get("cohort_plan")))


def from_simulation(folder):
    """Dataset from a folder written by `wallaby simulate`."""
    folder = Path(folder).resolve()
    annotation = folder / "recipient.gtf"
    donor_annotation = folder / "donor.gff"
    donor_annotation = donor_annotation if donor_annotation.exists() else None
    return Dataset(folder.name, folder / "donor.fa", folder / "recipient.fa", pair_up(folder.glob("sample_*.fastq.gz")),
                   donor_annotation, annotation if annotation.exists() else None, truth=folder / "truth.json",
                   donor_circular=circular_sequences(donor_annotation) or False)


def load(spec):
    """Dataset for a name, a folder or a TOML file."""
    candidates = [Path(spec), ROOT / spec, ROOT / "datasets" / f"{spec}.toml",
                  ROOT / "workflows" / "inputs" / "srrs" / str(spec), ROOT / "workflows" / "inputs" / "fastqs" / str(spec)]
    for each in candidates:
        if each.is_file() and each.suffix == ".toml":
            return from_toml(each)
        if each.is_dir() and (each / "truth.json").exists():
            return from_simulation(each)
        if each.is_dir() and (each / "inputs.json").exists():
            return from_old_folder(each)
    raise FileNotFoundError(f"No dataset called {spec}. Tried: " + ", ".join(str(each) for each in candidates))


def names():
    """Datasets by name: those of the old pipeline, and the TOML files in datasets/."""
    base = ROOT / "workflows" / "inputs"
    old = {each.name for kind in ("srrs", "fastqs") for each in (base / kind).glob("*") if each.is_dir()}
    return sorted(old | {each.stem for each in (ROOT / "datasets").glob("*.toml")})
