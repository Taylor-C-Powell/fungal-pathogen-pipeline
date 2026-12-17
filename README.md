# fungal-pathogen-pipeline

Fungal pathogens such as *Candida auris* and *Aspergillus fumigatus* are spreading and gaining antifungal resistance, but turning raw sequencing reads into usable answers still takes a pile of one-off scripts. This pipeline takes paired-end Illumina reads from fungal isolates, listed in a simple samplesheet. It produces read quality reports, cleaned and trimmed reads, sorted alignments to a reference genome with mapping stats, and per-isolate variant calls from GATK HaplotypeCaller today, with resistance gene detection coming next.

Built with [Nextflow](https://www.nextflow.io/) (DSL2), using nf-core style modules and pinned containers.

## Quickstart

Requires Nextflow 24.04 or newer and Docker (or Singularity, Apptainer or Conda).

```bash
git clone https://github.com/Taylor-C-Powell/fungal-pathogen-pipeline.git
cd fungal-pathogen-pipeline

# Fetch 25,000 read pairs from one public C. auris isolate (SRR30838323)
bash scripts/fetch_test_data.sh

# Fetch the C. auris B8441 reference genome (GCA_002759435.3) from NCBI
bash scripts/fetch_reference.sh

# Run the test
nextflow run . -profile test,docker
```

Run it on your own data:

```bash
nextflow run . -profile docker --input samplesheet.csv --fasta reference.fna --outdir results
```

Without `--fasta`, the pipeline stops after trimming.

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
└── pipeline_info/       run report, timeline, trace and software versions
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
- [ ] Antifungal resistance gene and mutation detection
- [ ] Summary dashboard

## License

MIT
