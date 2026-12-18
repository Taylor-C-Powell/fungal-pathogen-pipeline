# fungal-pathogen-pipeline

Fungal pathogens such as *Candida auris* and *Aspergillus fumigatus* are spreading and gaining antifungal resistance, but turning raw sequencing reads into usable answers still takes a pile of one-off scripts. This pipeline takes paired-end Illumina reads from fungal isolates, listed in a simple samplesheet. It produces read quality reports, cleaned and trimmed reads, sorted alignments to a reference genome with mapping stats, per-isolate variant calls from GATK HaplotypeCaller, and a per-isolate report flagging known antifungal resistance changes in the drug target genes *ERG11* and *FKS1*.

Built with [Nextflow](https://www.nextflow.io/) (DSL2), using nf-core style modules and pinned containers.

## Setup

The pipeline runs on Linux, macOS, or Windows through WSL 2 with an Ubuntu distribution. The commands below are for Ubuntu, including Ubuntu on WSL.

1. **Java 17 or newer**, which Nextflow runs on:

   ```bash
   sudo apt update
   sudo apt install -y openjdk-17-jre-headless
   java -version
   ```

2. **Nextflow 24.04 or newer.** CI tests every change on 24.10.0 and on the current stable release.

   ```bash
   curl -s https://get.nextflow.io | bash
   chmod +x nextflow
   sudo mv nextflow /usr/local/bin/
   nextflow -version
   ```

   To run on the exact version CI pins, put `NXF_VER=24.10.0` in front of any `nextflow run` command and Nextflow fetches that version for you.

3. **Docker**, running, with your user allowed to use it without `sudo`:

   ```bash
   sudo usermod -aG docker "$USER"
   newgrp docker            # or log out and back in
   docker run --rm hello-world
   ```

   Singularity, Apptainer or Conda work instead of Docker; see [Running anywhere](#running-anywhere).

4. **curl, unzip and Python 3**, used by the download scripts (`fetch_reference.sh` unpacks NCBI's zip) and the unit tests:

   ```bash
   sudo apt install -y curl unzip python3
   ```

### Docker on WSL

If image pulls fail with `docker-credential-desktop.exe: exec format error`, Docker in WSL is reading a Docker Desktop config that points at a Windows credential helper. Either turn on Docker Desktop's WSL integration for your distribution (Settings, Resources, WSL integration), or move the config aside, since the pipeline's images are public and need no login:

```bash
mv ~/.docker/config.json ~/.docker/config.json.bak
```

## Quickstart

```bash
git clone https://github.com/Taylor-C-Powell/fungal-pathogen-pipeline.git
cd fungal-pathogen-pipeline

# Fetch 25,000 read pairs from one public C. auris isolate (SRR30838323)
bash scripts/fetch_test_data.sh

# Fetch the C. auris B8441 reference genome and annotation (GCA_002759435.3) from NCBI
bash scripts/fetch_reference.sh

# Run the test
nextflow run . -profile test,docker

# Run the resistance report's own tests (standard library only)
python3 -m unittest discover -s tests
```

Run it on your own data:

```bash
nextflow run . -profile docker \
  --input samplesheet.csv \
  --fasta reference.fna \
  --gff reference.gff \
  --outdir results
```

Without `--fasta`, the pipeline stops after trimming. Without `--gff` it calls and filters variants but does not flag resistance changes, since it needs the annotation to find the target genes.

Variants are called as haploid (`--sample-ploidy 1`), which fits *C. auris*, *C. glabrata* and *A. fumigatus*. For a diploid species such as *C. albicans*, change `ext.args` for `GATK4_HAPLOTYPECALLER` in `conf/modules.config`.

## Input

A CSV with one row per isolate. `fastq_2` can be left empty for single-end reads. Relative paths are read from the samplesheet's own folder.

```csv
sample,fastq_1,fastq_2
isolate_01,/data/isolate_01_R1.fastq.gz,/data/isolate_01_R2.fastq.gz
```

## Output

```
results/
├── fastqc/raw/          FastQC reports on the raw reads
├── fastp/               trimmed reads plus fastp HTML and JSON reports
├── fastqc/trimmed/      FastQC reports on the trimmed reads
├── minimap2/            sorted BAM and BAI per isolate (minimap2 -x sr, samtools sort)
├── samtools/            samtools flagstat and stats reports per isolate
├── reference/           reference FASTA index (.fai) and GATK sequence dictionary (.dict)
├── markduplicates/      duplicate-marked BAM, BAI and GATK MarkDuplicates metrics per isolate
├── variants/            GATK HaplotypeCaller VCF (bgzipped) and index per isolate, haploid calls
├── variants_filtered/   the same calls with low-confidence ones marked by GATK VariantFiltration
├── resistance/          per-isolate resistance report (Markdown) and the variants behind it (TSV)
└── pipeline_info/       run report, timeline, trace and software versions
```

## Antifungal resistance flagging

After variant calling, the pipeline marks low-confidence calls and then reads the two antifungal drug target genes in *Candida auris*:

| Gene | Locus tag in GCA_002759435.3 | Protein | Drug class |
|---|---|---|---|
| *ERG11* | `B9J08_03698` | sterol 14-alpha-demethylase | azoles |
| *FKS1* | `B9J08_02922` | 1,3-beta-D-glucan synthase | echinocandins |

For every call inside those genes it works out the amino acid change and checks it against [`assets/resistance_mutations.tsv`](assets/resistance_mutations.tsv), a catalogue of changes published in *C. auris*. Each entry carries a confidence: `confirmed` where the change was introduced into, or corrected in, a *C. auris* background and moved the MIC, `reported` where it is seen in resistant isolates but has not been tested on its own, and `low` where it turns up in susceptible isolates too. Sources are cited per row, chiefly [Rybak et al. 2021](https://doi.org/10.1128/Spectrum.01585-21) for *ERG11*, and [Hou et al. 2018](https://doi.org/10.1128/AAC.01811-18) and the CDC benchmark set of [Misas et al. 2025](https://doi.org/10.1128/spectrum.03147-24) for *FKS1*.

Each isolate gets `results/resistance/<sample>.resistance.md`, which either lists the changes found or says plainly that none were found, plus two TSVs: the catalogued hits, and every coding change in the two genes.

Before it reads any variant, the step checks each catalogued position against the reference protein, so a gene or a numbering that does not match the published work is caught rather than quietly mis-reported. `--check_catalog` turns that check into a hard failure; the `test` profile sets it.

**These are research flags, not a susceptibility result.** A flag says a sequence change matches something published; it does not say an isolate is resistant, and the absence of a flag does not say it is susceptible, since resistance also arises through efflux, copy number and genes this step does not read. Phenotypic antifungal susceptibility testing remains the reference method.

Two details worth knowing:

- The NCBI annotation of B8441 does not use the names *ERG11* and *FKS1*, so genes are found by locus tag (`--resistance_targets`), falling back to the product name. In `GCA_002759435.3` they are `B9J08_03698` and `B9J08_02922`; the Candida Genome Database numbers the same two genes `B9J08_001448` and `B9J08_000964`, from a different annotation of the same strain, so read the tags off the GFF in hand with `bash scripts/show_target_genes.sh`.
- *C. auris* sits in the CUG-Ser1 clade, where `CTG` codes for serine rather than leucine, so translation uses NCBI table 12 by default (`--transl_table`). A CDS feature's own `transl_table` attribute in the GFF overrides that, and any result that turns on a `CTG` codon says so in the report.

Skip the whole step with `--skip_resistance`.

The report script is plain Python with no third-party dependencies, and [`tests/test_resistance_report.py`](tests/test_resistance_report.py) checks it against a synthetic reference with planted mutations:

```bash
python3 -m unittest discover -s tests -v
```

## Running anywhere

The workflow code stays the same; only the profile changes.

| Profile | What it does |
|---|---|
| `docker`, `singularity`, `apptainer` | Run each step in its pinned container |
| `conda` | Build each step's environment from Bioconda |
| `slurm` | Submit each step as a SLURM job (`--slurm_queue <name>`) |
| `google` | Run on Google Cloud Batch (`--gcp_project <id>`, `-w gs://bucket/work`) |
| `test` | Small end-to-end run on one *C. auris* isolate |

Profiles combine, for example `-profile slurm,singularity`.

If a run stops partway, add `-resume` and Nextflow reuses every step that already finished:

```bash
nextflow run . -profile test,docker -resume
```

## Roadmap

- [x] Read QC and trimming (FastQC, fastp)
- [x] Alignment to a reference genome (minimap2, samtools)
- [x] Variant calling (GATK MarkDuplicates, HaplotypeCaller)
- [x] Variant filtering and resistance flagging in *ERG11* and *FKS1*
- [ ] Efflux pump genes (*CDR1*, *MDR1*) and copy number
- [ ] Multi-isolate summary dashboard

## License

MIT
