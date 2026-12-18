#!/usr/bin/env python3
"""
Tests for bin/resistance_report.py.

These build a small synthetic reference with an ERG11-like gene (two exons, plus
strand) and an FKS1-like gene (minus strand), plant known resistance changes in
the variant calls, and check that the report finds them and leaves everything
else alone. Standard library only, so CI can run them with no extra install:

    python3 -m unittest discover -s tests -v
"""

import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "bin" / "resistance_report.py"
CATALOG = REPO / "assets" / "resistance_mutations.tsv"

COMPLEMENT = str.maketrans("ACGT", "TGCA")

# Codons chosen so each catalogued residue carries its published reference amino
# acid and one base change reaches the published alternative.
FILLER = "GCT"            # alanine, used everywhere a residue does not matter
ERG11_RESIDUES = {132: "TAT", 143: "AAA", 125: "GTT", 126: "TTT", 200: "CCG"}
FKS1_RESIDUES = {635: "TTT", 639: "TCT", 642: "GAT", 690: "ATG", 691: "TGG", 1354: "CGT"}

ERG11_CODONS = 260
FKS1_CODONS = 1400
INTRON_LEN = 57
ERG11_EXON1_BP = 300      # a whole number of codons keeps the maths easy to read


def build_cds(n_codons, special):
    codons = [special.get(i + 1, FILLER) for i in range(n_codons)]
    return "".join(codons) + "TAA"


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


class Reference:
    """A synthetic two-contig reference, its GFF, and genomic coordinate maths."""

    def __init__(self, directory, erg11_locus="B9J08_03698", erg11_product="hypothetical protein"):
        self.dir = Path(directory)
        self.erg11_cds = build_cds(ERG11_CODONS, ERG11_RESIDUES)
        self.fks1_cds = build_cds(FKS1_CODONS, FKS1_RESIDUES)

        # Contig 1: 100 bp pad, ERG11 exon 1, intron, ERG11 exon 2, pad
        self.erg11_start = 101
        exon1 = self.erg11_cds[:ERG11_EXON1_BP]
        exon2 = self.erg11_cds[ERG11_EXON1_BP:]
        self.erg11_exon1 = (self.erg11_start, self.erg11_start + len(exon1) - 1)
        intron_start = self.erg11_exon1[1] + 1
        self.erg11_exon2 = (intron_start + INTRON_LEN, intron_start + INTRON_LEN + len(exon2) - 1)
        contig1 = ("A" * 100) + exon1 + ("G" * INTRON_LEN) + exon2 + ("A" * 100)

        # Contig 2: FKS1 on the minus strand, so the contig carries its reverse complement
        self.fks1_start = 51
        self.fks1_end = self.fks1_start + len(self.fks1_cds) - 1
        contig2 = ("A" * 50) + revcomp(self.fks1_cds) + ("A" * 50)

        self.fasta = self.dir / "ref.fna"
        self.fasta.write_text(
            f">contig_1 synthetic\n{contig1}\n>contig_2 synthetic\n{contig2}\n"
        )

        gff_lines = [
            "##gff-version 3",
            f"##sequence-region contig_1 1 {len(contig1)}",
            f"##sequence-region contig_2 1 {len(contig2)}",
            self._cds("contig_1", self.erg11_exon1, "+", 0, erg11_locus, erg11_product, "erg11_cds"),
            self._cds("contig_1", self.erg11_exon2, "+", 0, erg11_locus, erg11_product, "erg11_cds"),
            self._cds("contig_2", (self.fks1_start, self.fks1_end), "-", 0,
                      "B9J08_02922", "1,3-beta-D-glucan synthase", "fks1_cds"),
        ]
        self.gff = self.dir / "ref.gff"
        self.gff.write_text("\n".join(gff_lines) + "\n")

    @staticmethod
    def _cds(seqid, span, strand, phase, locus_tag, product, cds_id):
        attrs = f"ID=cds-{cds_id};Parent=gene-{locus_tag};locus_tag={locus_tag};product={product};transl_table=12"
        return "\t".join([seqid, "test", "CDS", str(span[0]), str(span[1]), ".", strand, str(phase), attrs])

    # -- coordinate helpers ------------------------------------------------

    def erg11_genomic(self, cds_index):
        """Genomic position on contig_1 of a 0-based ERG11 CDS index."""
        if cds_index < ERG11_EXON1_BP:
            return self.erg11_exon1[0] + cds_index
        return self.erg11_exon2[0] + (cds_index - ERG11_EXON1_BP)

    def fks1_genomic(self, cds_index):
        """Genomic position on contig_2 of a 0-based FKS1 CDS index (minus strand)."""
        return self.fks1_end - cds_index

    def erg11_variant(self, residue, offset, alt_aa_base):
        """A plus-strand VCF row changing one base of an ERG11 codon."""
        cds_index = (residue - 1) * 3 + offset
        pos = self.erg11_genomic(cds_index)
        ref = self.erg11_cds[cds_index]
        return ("contig_1", pos, ref, alt_aa_base)

    def fks1_variant(self, residue, offset, alt_cds_base):
        """
        A VCF row changing one base of an FKS1 codon. FKS1 is on the minus
        strand, so REF and ALT are complemented to plus-strand bases, the way a
        caller would report them.
        """
        cds_index = (residue - 1) * 3 + offset
        pos = self.fks1_genomic(cds_index)
        ref = self.fks1_cds[cds_index].translate(COMPLEMENT)
        return ("contig_2", pos, ref, alt_cds_base.translate(COMPLEMENT))


def write_vcf(path, records, gzipped=True):
    """records: (chrom, pos, ref, alt) or (chrom, pos, ref, alt, filter)."""
    header = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample",
    ]
    rows = []
    for record in records:
        chrom, pos, ref, alt = record[:4]
        filt = record[4] if len(record) > 4 else "PASS"
        rows.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t900.0\t{filt}\tDP=31\tGT:DP\t1:31")
    text = "\n".join(header + rows) + "\n"
    if gzipped:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        Path(path).write_text(text)


class ResistanceReportTest(unittest.TestCase):
    def run_report(self, directory, reference, records, extra_args=()):
        vcf = Path(directory) / "sample.vcf.gz"
        write_vcf(vcf, records)
        result = subprocess.run(
            [sys.executable, str(SCRIPT),
             "--vcf", str(vcf), "--fasta", str(reference.fasta), "--gff", str(reference.gff),
             "--catalog", str(CATALOG), "--sample", "TEST01", *extra_args],
            cwd=directory, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, msg=f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}")
        hits_path = Path(directory) / "TEST01.resistance.tsv"
        with open(hits_path) as handle:
            hits = list(csv.DictReader(handle, delimiter="\t"))
        with open(Path(directory) / "TEST01.target_variants.tsv") as handle:
            targets = list(csv.DictReader(handle, delimiter="\t"))
        markdown = (Path(directory) / "TEST01.resistance.md").read_text()
        return result, hits, targets, markdown

    def test_finds_known_erg11_and_fks1_changes(self):
        """Y132F and K143R on a two-exon plus-strand gene, S639F on a minus-strand gene."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            records = [
                reference.erg11_variant(132, 1, "T"),   # TAT -> TTT, Y132F
                reference.erg11_variant(143, 1, "G"),    # AAA -> AGA, K143R
                reference.fks1_variant(639, 1, "T"),     # TCT -> TTT, S639F
            ]
            _, hits, _, markdown = self.run_report(directory, reference, records)

            changes = {(row["gene"], row["change"]) for row in hits}
            self.assertEqual(
                changes, {("ERG11", "Y132F"), ("ERG11", "K143R"), ("FKS1", "S639F")}
            )
            self.assertIn("3 known resistance changes found", markdown)
            for row in hits:
                self.assertIn(row["drug_class"], ("azole", "echinocandin"))
                self.assertTrue(row["source"])
                self.assertEqual(row["depth"], "31")
            self.assertIn("research flags", markdown)

    def test_hot_spot_2_change_on_minus_strand(self):
        """R1354S sits in FKS1 hot spot 2, late in a long minus-strand CDS."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            records = [reference.fks1_variant(1354, 0, "A")]  # CGT -> AGT, R1354S
            _, hits, _, markdown = self.run_report(directory, reference, records)
            self.assertEqual(len(hits), 1)
            self.assertEqual(hits[0]["change"], "R1354S")
            self.assertEqual(hits[0]["gene"], "FKS1")
            self.assertIn("hot spot 2", hits[0]["note"].lower())

    def test_clean_isolate_says_none_found(self):
        """A synonymous change and an off-target call leave the isolate unflagged."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            records = [
                reference.erg11_variant(132, 2, "C"),      # TAT -> TAC, still tyrosine
                ("contig_1", 10, "A", "G"),                 # outside any CDS
            ]
            _, hits, targets, markdown = self.run_report(directory, reference, records)
            self.assertEqual(hits, [])
            self.assertIn("No known resistance change found", markdown)
            self.assertNotIn("clinical", markdown.split("## Genes read")[0].replace(
                "carry no clinical interpretation", ""))
            effects = {row["effect"] for row in targets}
            self.assertEqual(effects, {"synonymous"})

    def test_weak_evidence_is_separated_from_flags(self):
        """D642Y is in the catalogue as low confidence, so it is reported apart."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            records = [reference.fks1_variant(642, 0, "T")]  # GAT -> TAT, D642Y
            _, hits, _, markdown = self.run_report(directory, reference, records)
            self.assertEqual(len(hits), 1)
            self.assertEqual(hits[0]["confidence"], "low")
            self.assertIn("Weak evidence", markdown)
            self.assertIn("No known resistance change found", markdown)

    def test_ctg_codon_is_called_out(self):
        """Tables 1 and 12 disagree only at CTG, so a CTG result says which was used."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            records = [reference.erg11_variant(200, 1, "T")]  # CCG -> CTG
            _, _, targets, markdown = self.run_report(directory, reference, records)
            row = next(r for r in targets if r["aa_pos"] == "200")
            self.assertEqual(row["aa_alt"], "S", msg="table 12 reads CTG as serine")
            self.assertIn("CTG codon", row["note"])
            self.assertIn("Translation table used: 12", markdown)
            self.assertIn("CTG codon", markdown)

    def test_filtered_calls_are_excluded_by_default(self):
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            chrom, pos, ref, _ = reference.erg11_variant(132, 1, "T")
            records = [(chrom, pos, ref, "T", "LowQual")]
            _, hits, _, _ = self.run_report(directory, reference, records)
            self.assertEqual(hits, [])

            _, hits_all, _, _ = self.run_report(directory, reference, records, extra_args=["--all-calls"])
            self.assertEqual([row["change"] for row in hits_all], ["Y132F"])

    def test_gene_found_by_product_when_locus_tag_differs(self):
        """An annotation that tags ERG11 differently is still matched on its product."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(
                directory, erg11_locus="OTHER_00123", erg11_product="sterol 14-alpha-demethylase"
            )
            records = [reference.erg11_variant(132, 1, "T")]
            _, hits, _, markdown = self.run_report(directory, reference, records)
            self.assertEqual([row["change"] for row in hits], ["Y132F"])
            self.assertIn("OTHER_00123", markdown)

    def test_missing_gene_is_warned_not_silent(self):
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            result, _, _, markdown = self.run_report(
                directory, reference, [], extra_args=["--targets", "ERG11=B9J08_03698,CDR1=B9J08_000123"]
            )
            self.assertIn("CDR1", result.stderr)
            self.assertIn("CDR1", markdown)

    def test_indels_are_located_but_not_translated(self):
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            chrom, pos, ref, _ = reference.erg11_variant(132, 0, "T")
            records = [(chrom, pos, ref, ref + "GGG")]      # in-frame insertion
            _, hits, targets, _ = self.run_report(directory, reference, records)
            self.assertEqual(hits, [])
            self.assertEqual(targets[0]["effect"], "inframe_indel")
            self.assertEqual(targets[0]["aa_pos"], "132")

    def test_catalog_check_confirms_the_numbering(self):
        """A clean run says the catalogued positions carry their published residues."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            _, _, _, markdown = self.run_report(
                directory, reference, [], extra_args=["--check-catalog"]
            )
            self.assertIn("catalogued positions in these genes carries", markdown)
            self.assertIn("the numbering lines up", markdown)

    def test_catalog_check_fails_on_wrong_numbering(self):
        """If the reference residue is not what the catalogue says, the run stops."""
        with tempfile.TemporaryDirectory() as directory:
            residues = dict(ERG11_RESIDUES)
            residues[132] = "GCT"          # alanine where the catalogue expects tyrosine
            original = dict(ERG11_RESIDUES)
            ERG11_RESIDUES.clear()
            ERG11_RESIDUES.update(residues)
            try:
                reference = Reference(directory)
                vcf = Path(directory) / "sample.vcf.gz"
                write_vcf(vcf, [])
                result = subprocess.run(
                    [sys.executable, str(SCRIPT),
                     "--vcf", str(vcf), "--fasta", str(reference.fasta), "--gff", str(reference.gff),
                     "--catalog", str(CATALOG), "--sample", "TEST01", "--check-catalog"],
                    cwd=directory, capture_output=True, text=True,
                )
            finally:
                ERG11_RESIDUES.clear()
                ERG11_RESIDUES.update(original)
            self.assertEqual(result.returncode, 1, msg=result.stderr)
            self.assertIn("has A at position 132, not Y", result.stderr)
            markdown = (Path(directory) / "TEST01.resistance.md").read_text()
            self.assertIn("do not match the reference protein", markdown)

    def test_catalog_matches_the_reference_amino_acids(self):
        """Every ERG11/FKS1 entry's reference residue matches the synthetic protein."""
        with tempfile.TemporaryDirectory() as directory:
            reference = Reference(directory)
            sys.path.insert(0, str(REPO / "bin"))
            try:
                import resistance_report as rr
            finally:
                sys.path.pop(0)
            proteins = {
                "ERG11": rr.translate(reference.erg11_cds, 12),
                "FKS1": rr.translate(reference.fks1_cds, 12),
            }
            with open(CATALOG) as handle:
                rows = [line for line in handle if not line.startswith("#")]
            for row in csv.DictReader(rows, delimiter="\t"):
                protein = proteins[row["gene"]]
                position = int(row["position"])
                self.assertLessEqual(position, len(protein), msg=f"{row['gene']} {position} beyond test protein")
                self.assertEqual(
                    protein[position - 1], row["ref_aa"],
                    msg=f"{row['gene']} {row['ref_aa']}{position}{row['alt_aa']} does not match the test protein",
                )


if __name__ == "__main__":
    unittest.main()
