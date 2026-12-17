#!/usr/bin/env python3
"""
Flag known antifungal resistance changes in one isolate's variant calls.

The pipeline calls variants genome-wide. This step looks only at the two drug
target genes, works out the amino acid change each call makes, and checks those
changes against a catalogue of changes published in Candida auris.

Why it translates the genes itself rather than calling SnpEff: the two target
genes are known, the reference GFF carries their CDS coordinates and translation
table, and keeping it to the standard library means the step has no database
build to go stale and can be unit tested without a container.

What it does not do: it does not interpret an isolate's susceptibility. A flag
here is a research observation, to be read next to phenotypic testing.

Usage:
    resistance_report.py --vcf sample.vcf.gz --fasta ref.fna --gff ref.gff \\
        --catalog resistance_mutations.tsv --sample SRR123 [--prefix SRR123]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

# NCBI translation table 1 (standard) and table 12 (alternative yeast nuclear,
# where CTG is serine). Candida auris sits in the CUG-Ser1 clade, so table 12 is
# the default, but the GFF's own transl_table attribute wins when it has one.
_BASES = "TCAG"
_AA_TABLE_1 = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)
CODONS = [a + b + c for a in _BASES for b in _BASES for c in _BASES]
TRANSLATION_TABLES = {
    1: dict(zip(CODONS, _AA_TABLE_1)),
    # Table 12 differs from table 1 at exactly one codon: CTG, Leu -> Ser.
    12: dict(zip(CODONS, _AA_TABLE_1)) | {"CTG": "S"},
}

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Default gene targets as NAME=LOCUS_TAG. The NCBI annotation of C. auris B8441
# (GCA_002759435.3) does not use the names ERG11 and FKS1, so the genes are found
# by locus tag, and by product name as a fallback. Note that the Candida Genome
# Database numbers the same two genes B9J08_001448 and B9J08_000964, from a
# different annotation of B8441, so tags have to be read off the GFF in hand.
DEFAULT_TARGETS = "ERG11=B9J08_03698,FKS1=B9J08_02922"
PRODUCT_PATTERNS = {
    "ERG11": re.compile(r"(sterol\s+14|lanosterol\s+14|14-?alpha-?demethylase|erg11|cyp51)", re.I),
    "FKS1":  re.compile(r"(1,3-?beta-?d?-?glucan\s+synthase|glucan\s+synthase|fks1)", re.I),
}

DISCLAIMER = (
    "These are research flags from sequence alone. They are not a susceptibility "
    "result and carry no clinical interpretation. Phenotypic antifungal "
    "susceptibility testing remains the reference method."
)


# ---------------------------------------------------------------- input files

def smart_open(path):
    """Open a plain or gzipped text file."""
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def read_fasta(path):
    """Read a FASTA into {seq_id: sequence}. The ID is the first word of the header."""
    seqs, seq_id, chunks = {}, None, []
    with smart_open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if seq_id is not None:
                    seqs[seq_id] = "".join(chunks)
                seq_id = line[1:].split()[0]
                chunks = []
            elif seq_id is not None:
                chunks.append(line.strip())
    if seq_id is not None:
        seqs[seq_id] = "".join(chunks)
    return seqs


def parse_attributes(field):
    """Parse a GFF3 attributes column into a dict."""
    attrs = {}
    for part in field.rstrip(";").split(";"):
        if "=" in part:
            key, _, value = part.partition("=")
            attrs[key.strip()] = value.strip()
    return attrs


def find_target_genes(gff_path, targets):
    """
    Pull the CDS of each target gene out of the GFF.

    targets maps a gene name to a locus tag. A gene is matched on its locus tag
    first; if the GFF has no such tag, its product name is tried instead, so the
    step still works on an annotation that labels the gene differently.

    Returns {gene_name: {seqid, strand, transl_table, locus_tag, cds: [(start, end)]}}.
    """
    by_tag = {tag.upper(): name for name, tag in targets.items()}
    # Collected per (gene_name, parent) so two genes sharing a product word stay apart
    found = defaultdict(lambda: {"cds": [], "transl_table": None, "locus_tag": None})

    with smart_open(gff_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            attrs = parse_attributes(cols[8])
            tag = (attrs.get("locus_tag") or "").upper()
            name = by_tag.get(tag)
            if name is None:
                product = attrs.get("product", "")
                gene_attr = attrs.get("gene", "")
                for candidate, pattern in PRODUCT_PATTERNS.items():
                    if candidate in targets and (pattern.search(product) or pattern.search(gene_attr)):
                        name = candidate
                        break
            if name is None:
                continue

            entry = found[name]
            entry["seqid"] = cols[0]
            entry["strand"] = cols[6]
            entry["cds"].append((int(cols[3]), int(cols[4])))
            entry["locus_tag"] = entry["locus_tag"] or attrs.get("locus_tag")
            if attrs.get("transl_table"):
                entry["transl_table"] = int(attrs["transl_table"])

    for entry in found.values():
        entry["cds"].sort()
    return dict(found)


def coding_positions(gene):
    """Genomic positions (1-based) of the gene's CDS, in translation order."""
    positions = []
    for start, end in gene["cds"]:
        positions.extend(range(start, end + 1))
    if gene["strand"] == "-":
        positions.reverse()
    return positions


def coding_sequence(gene, contig_seq):
    """The gene's CDS as a plus-strand-oriented coding sequence."""
    pieces = [contig_seq[start - 1:end] for start, end in gene["cds"]]
    seq = "".join(pieces)
    if gene["strand"] == "-":
        seq = seq.translate(COMPLEMENT)[::-1]
    return seq.upper()


def translate(seq, table):
    """Translate a coding sequence, stopping at the first stop codon."""
    codes = TRANSLATION_TABLES[table]
    residues = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa = codes.get(seq[i:i + 3], "X")
        if aa == "*":
            break
        residues.append(aa)
    return "".join(residues)


# -------------------------------------------------------------------- the VCF

def read_vcf(path, pass_only=True):
    """Yield variant records from a VCF as dicts, splitting multi-allelic ALTs."""
    with smart_open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom, pos, _, ref, alts, qual, filt = cols[0], int(cols[1]), cols[2], cols[3], cols[4], cols[5], cols[6]
            if alts in (".", ""):
                continue
            passed = filt in (".", "PASS", "")
            if pass_only and not passed:
                continue
            for alt in alts.split(","):
                if alt.startswith("<") or alt == "*":
                    continue
                yield {
                    "chrom": chrom, "pos": pos, "ref": ref.upper(), "alt": alt.upper(),
                    "qual": qual, "filter": filt or ".", "passed": passed,
                    "info": cols[7], "format": cols[8] if len(cols) > 8 else "",
                    "sample": cols[9] if len(cols) > 9 else "",
                }


def genotype_depth(record):
    """Read DP out of the sample column, falling back to INFO, else '.'."""
    keys = record["format"].split(":") if record["format"] else []
    values = record["sample"].split(":") if record["sample"] else []
    if "DP" in keys and len(values) == len(keys):
        return values[keys.index("DP")]
    match = re.search(r"(?:^|;)DP=([0-9]+)", record["info"])
    return match.group(1) if match else "."


# -------------------------------------------------------- protein consequence

def protein_change(gene, cds_seq, cds_index, record, table):
    """
    Work out the amino acid change one variant makes.

    Returns (aa_pos, ref_aa, alt_aa, kind, codon_note). aa_pos is 1-based.
    Substitutions are resolved to a residue. Indels are located but not
    translated, because an indel's downstream effect needs the whole haplotype
    and this step reads one variant at a time.
    """
    ref, alt = record["ref"], record["alt"]
    minus = gene["strand"] == "-"

    if len(ref) != 1 or len(alt) != 1:
        kind = "frameshift" if (len(alt) - len(ref)) % 3 else "inframe_indel"
        return (cds_index // 3) + 1, "", "", kind, ""

    # Single-nucleotide change: rebuild just its codon
    base = alt.translate(COMPLEMENT) if minus else alt
    expected = cds_seq[cds_index]
    ref_base = ref.translate(COMPLEMENT) if minus else ref
    if expected != ref_base:
        return (cds_index // 3) + 1, "", "", "ref_mismatch", (
            f"reference base {expected} at CDS position {cds_index + 1} "
            f"does not match the VCF REF {ref}"
        )

    codon_start = cds_index - (cds_index % 3)
    ref_codon = cds_seq[codon_start:codon_start + 3]
    if len(ref_codon) < 3:
        return (cds_index // 3) + 1, "", "", "incomplete_codon", ""
    alt_codon = ref_codon[:cds_index % 3] + base + ref_codon[cds_index % 3 + 1:]

    codes = TRANSLATION_TABLES[table]
    ref_aa = codes.get(ref_codon, "X")
    alt_aa = codes.get(alt_codon, "X")
    if ref_aa == alt_aa:
        kind = "synonymous"
    elif alt_aa == "*":
        kind = "stop_gained"
    elif ref_aa == "*":
        kind = "stop_lost"
    else:
        kind = "missense"

    # CTG is the one codon where tables 1 and 12 disagree, so say so rather than
    # let the choice of table pass unseen.
    note = ""
    if "CTG" in (ref_codon, alt_codon):
        other = 1 if table == 12 else 12
        other_aa = TRANSLATION_TABLES[other].get(alt_codon, "X")
        if other_aa != alt_aa:
            note = (
                f"CTG codon: read as {alt_aa} under translation table {table}, "
                f"would be {other_aa} under table {other}"
            )
    return (codon_start // 3) + 1, ref_aa, alt_aa, kind, note


# ------------------------------------------------------------------ catalogue

def read_catalog(path):
    """Read the resistance catalogue into {(gene, pos, ref_aa, alt_aa): row}."""
    catalog = {}
    with open(path) as handle:
        rows = (line for line in handle if not line.startswith("#"))
        for row in csv.DictReader(rows, delimiter="\t"):
            key = (row["gene"].upper(), int(row["position"]), row["ref_aa"].upper(), row["alt_aa"].upper())
            catalog[key] = row
    return catalog


# -------------------------------------------------------------------- reports

def write_target_variants(path, rows):
    header = [
        "sample", "gene", "locus_tag", "chrom", "pos", "ref", "alt", "qual",
        "filter", "depth", "aa_pos", "aa_ref", "aa_alt", "change", "effect",
        "known_resistance", "drug_class", "confidence", "note", "source",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_markdown(path, sample, genes, hits, target_rows, warnings, table_used, catalog_checked, mismatches):
    flagged = [r for r in hits if r["confidence"] in ("confirmed", "reported")]
    weak = [r for r in hits if r["confidence"] == "low"]

    lines = [
        f"# Antifungal resistance flags: {sample}",
        "",
        f"> {DISCLAIMER}",
        "",
        "## Summary",
        "",
    ]
    if flagged:
        plural = "change" if len(flagged) == 1 else "changes"
        lines.append(f"**{len(flagged)} known resistance {plural} found.**")
        lines.append("")
        lines.append("| Gene | Change | Drug class | Confidence | Depth |")
        lines.append("| --- | --- | --- | --- | --- |")
        for row in flagged:
            lines.append(
                f"| {row['gene']} | {row['change']} | {row['drug_class']} | "
                f"{row['confidence']} | {row['depth']} |"
            )
    else:
        lines.append("**No known resistance change found in ERG11 or FKS1.**")
        lines.append("")
        lines.append(
            "The catalogued changes were looked for and none were seen. That is not "
            "the same as the isolate being susceptible: resistance also arises through "
            "efflux, copy number and genes this step does not read."
        )
    lines.append("")

    if weak:
        lines.append("### Weak evidence")
        lines.append("")
        lines.append(
            "Seen in both resistant and susceptible isolates in the source study, so "
            "little can be read into them on their own."
        )
        lines.append("")
        for row in weak:
            lines.append(f"- {row['gene']} {row['change']}: {row['note']}")
        lines.append("")

    lines.append("## Genes read")
    lines.append("")
    lines.append("| Gene | Locus tag | Contig | Strand | CDS length (bp) | Protein length (aa) |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for name, info in sorted(genes.items()):
        lines.append(
            f"| {name} | {info['locus_tag'] or 'n/a'} | {info['seqid']} | "
            f"{info['strand']} | {info['cds_len']} | {info['protein_len']} |"
        )
    lines.append("")
    lines.append(f"Translation table used: {table_used}.")
    lines.append("")
    if catalog_checked:
        if mismatches:
            lines.append(
                f"**{len(mismatches)} catalogued residue(s) do not match the reference protein.** "
                f"Treat every flag in the affected gene as unreliable until the numbering is sorted out. "
                f"See the warnings below."
            )
        else:
            lines.append(
                f"Every one of the {catalog_checked} catalogued positions in these genes carries "
                f"its published reference residue in this assembly, so the numbering lines up."
            )
        lines.append("")

    other = [r for r in target_rows if r["known_resistance"] == "no" and r["effect"] != "synonymous"]
    if other:
        lines.append(f"## Other coding changes in these genes ({len(other)})")
        lines.append("")
        lines.append(
            "Not in the catalogue. Listed because a change in a drug target gene is "
            "worth a look, not because it means anything on its own."
        )
        lines.append("")
        lines.append("| Gene | Position | Change | Effect | Depth | Note |")
        lines.append("| --- | --- | --- | --- | --- | --- |")
        for row in other:
            change = row["change"] or f"{row['ref']}>{row['alt']}"
            lines.append(
                f"| {row['gene']} | {row['chrom']}:{row['pos']} | {change} | "
                f"{row['effect']} | {row['depth']} | {row['note']} |"
            )
        lines.append("")

    if warnings:
        lines.append("## Warnings")
        lines.append("")
        for warning in warnings:
            lines.append(f"- {warning}")
        lines.append("")

    Path(path).write_text("\n".join(lines) + "\n")


# ----------------------------------------------------------------------- main

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vcf", required=True, help="variant calls for one isolate (VCF or VCF.gz)")
    parser.add_argument("--fasta", required=True, help="reference genome FASTA")
    parser.add_argument("--gff", required=True, help="reference GFF3 annotation")
    parser.add_argument("--catalog", required=True, help="resistance mutation catalogue (TSV)")
    parser.add_argument("--sample", required=True, help="isolate name used in the report")
    parser.add_argument("--prefix", help="output file prefix (defaults to the sample name)")
    parser.add_argument("--targets", default=DEFAULT_TARGETS,
                        help=f"target genes as NAME=LOCUS_TAG, comma separated (default: {DEFAULT_TARGETS})")
    parser.add_argument("--transl-table", type=int, default=12, choices=sorted(TRANSLATION_TABLES),
                        help="NCBI translation table to fall back on when the GFF gives none (default: 12)")
    parser.add_argument("--all-calls", action="store_true",
                        help="read filtered-out calls as well as PASS calls")
    parser.add_argument("--check-catalog", action="store_true",
                        help="exit non-zero if a catalogued reference residue does not match "
                             "the reference protein, rather than only warning")
    args = parser.parse_args(argv)

    prefix = args.prefix or args.sample
    targets = {}
    for item in args.targets.split(","):
        if not item.strip():
            continue
        name, _, tag = item.partition("=")
        targets[name.strip().upper()] = tag.strip()

    warnings = []
    genes = find_target_genes(args.gff, targets)
    for name in targets:
        if name not in genes:
            warnings.append(
                f"{name} was not found in the annotation, by locus tag {targets[name]!r} "
                f"or by product name, so it was not read."
            )

    contigs = read_fasta(args.fasta)
    catalog = read_catalog(args.catalog)

    # Index the coding positions of every target gene so a variant can be placed
    gene_info, position_index = {}, {}
    table_used = args.transl_table
    for name, gene in genes.items():
        if gene["seqid"] not in contigs:
            warnings.append(f"{name} sits on contig {gene['seqid']}, which is not in the FASTA, so it was skipped.")
            continue
        cds_seq = coding_sequence(gene, contigs[gene["seqid"]])
        positions = coding_positions(gene)
        table = gene["transl_table"] or args.transl_table
        if gene["transl_table"]:
            table_used = gene["transl_table"]
        if len(cds_seq) % 3:
            warnings.append(
                f"{name}'s CDS is {len(cds_seq)} bp, which is not a whole number of codons. "
                f"Residue numbering may be off; check the annotation."
            )
        protein = translate(cds_seq, table)
        gene_info[name] = {
            "seqid": gene["seqid"], "strand": gene["strand"], "locus_tag": gene["locus_tag"],
            "cds_len": len(cds_seq), "protein_len": len(protein),
            "cds_seq": cds_seq, "table": table,
        }
        for index, genomic_pos in enumerate(positions):
            position_index[(gene["seqid"], genomic_pos)] = (name, index)
        gene_info[name]["protein"] = protein

    # Check the catalogue against the reference proteins. If a catalogued
    # residue is not what the reference has at that position, either the gene is
    # not the one the paper numbered or the annotation's numbering differs, and
    # every flag for that gene would be suspect.
    mismatches = []
    for (gene_name, position, ref_aa, alt_aa), row in sorted(catalog.items()):
        info = gene_info.get(gene_name)
        if info is None:
            continue
        protein = info["protein"]
        if position > len(protein):
            mismatches.append(
                f"{gene_name} {ref_aa}{position}{alt_aa}: the reference protein is only "
                f"{len(protein)} residues long"
            )
        elif protein[position - 1] != ref_aa:
            mismatches.append(
                f"{gene_name} {ref_aa}{position}{alt_aa}: the reference protein has "
                f"{protein[position - 1]} at position {position}, not {ref_aa}"
            )
    warnings.extend(mismatches)

    target_rows, hits = [], []
    for record in read_vcf(args.vcf, pass_only=not args.all_calls):
        placed = position_index.get((record["chrom"], record["pos"]))
        if placed is None:
            continue
        name, cds_index = placed
        info = gene_info[name]
        aa_pos, ref_aa, alt_aa, kind, codon_note = protein_change(
            genes[name], info["cds_seq"], cds_index, record, info["table"]
        )
        change = f"{ref_aa}{aa_pos}{alt_aa}" if ref_aa and alt_aa else ""
        entry = catalog.get((name, aa_pos, ref_aa, alt_aa)) if kind == "missense" else None

        row = {
            "sample": args.sample, "gene": name, "locus_tag": info["locus_tag"] or "",
            "chrom": record["chrom"], "pos": record["pos"], "ref": record["ref"], "alt": record["alt"],
            "qual": record["qual"], "filter": record["filter"], "depth": genotype_depth(record),
            "aa_pos": aa_pos, "aa_ref": ref_aa, "aa_alt": alt_aa, "change": change, "effect": kind,
            "known_resistance": "yes" if entry else "no",
            "drug_class": entry["drug_class"] if entry else "",
            "confidence": entry["confidence"] if entry else "",
            "note": (entry["note"] if entry else "") or codon_note,
            "source": entry["source"] if entry else "",
        }
        if codon_note and entry:
            row["note"] = f"{entry['note']} [{codon_note}]"
        target_rows.append(row)
        if entry:
            hits.append(row)
        if kind == "ref_mismatch":
            warnings.append(
                f"{record['chrom']}:{record['pos']} in {name}: {codon_note}. "
                f"The VCF and the reference may not be the same assembly."
            )

    target_rows.sort(key=lambda r: (r["gene"], r["aa_pos"]))
    hits.sort(key=lambda r: (r["gene"], r["aa_pos"]))

    write_target_variants(f"{prefix}.target_variants.tsv", target_rows)
    write_target_variants(f"{prefix}.resistance.tsv", hits)
    checked = sum(1 for (gene_name, *_rest) in catalog if gene_name in gene_info)
    write_markdown(f"{prefix}.resistance.md", args.sample, gene_info, hits, target_rows,
                   warnings, table_used, checked, mismatches)

    flagged = [r for r in hits if r["confidence"] in ("confirmed", "reported")]
    if flagged:
        plural = "change" if len(flagged) == 1 else "changes"
        print(f"{args.sample}: {len(flagged)} known resistance {plural}: "
              + ", ".join(f"{r['gene']} {r['change']}" for r in flagged))
    else:
        print(f"{args.sample}: no known resistance change found in {', '.join(sorted(gene_info)) or 'any target gene'}")
    for warning in warnings:
        print(f"WARNING: {warning}", file=sys.stderr)
    if mismatches and args.check_catalog:
        print(f"ERROR: {len(mismatches)} catalogued residue(s) do not match the reference protein.",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
