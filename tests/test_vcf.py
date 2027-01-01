import contextlib
import gzip
import io
import os
import tempfile
import unittest

from acvd.cli import main
from acvd.cnv.segments import parse_segments
from acvd.variants import (compare, index_calls, looks_like_vcf, open_text, read_vcf, variant_recommendations,
                           variant_report)
from acvd.variants.advice import gene_roles
from acvd.variants.vcf import annotate

ANN_HEAD = '##INFO=<ID=ANN,Number=.,Type=String,Description="Annotations">\n'
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def vcf(rows, samples=("N", "T")):
    return "##fileformat=VCFv4.2\n##reference=CanFam3.1\n" + ANN_HEAD + COLS + "\t".join(samples) + "\n" + \
           "".join(r + "\n" for r in rows)


def ann(alt, term, impact, gene, hgvs_c, hgvs_p):
    return "ANN=%s|%s|%s|%s|g|transcript|t|protein_coding|1/2|%s|%s" % (alt, term, impact, gene, hgvs_c, hgvs_p)


def row(chrom, pos, ref, alt, n, t, info=".", flt="PASS", fmt="GT:AD:DP"):
    return "\t".join([chrom, str(pos), ".", ref, alt, "50", flt, info, fmt, n, t])


TP53 = ann("T", "missense_variant", "MODERATE", "TP53", "c.524G>A", "p.Arg175His")
PTEN = ann("A", "frameshift_variant", "HIGH", "PTEN", "c.30del", "p.Lys10fs")
BRAF = ann("A", "missense_variant", "MODERATE", "BRAF", "c.1799T>A", "p.Val595Glu")
KIT_HOMOZ = ann("G", "stop_gained", "HIGH", "CDKN2A", "c.10C>T", "p.Gln4Ter")
TEXT = vcf([row("5", 35500000, "C", "T", "0/0:30,0:30", "0/1:20,18:38", TP53),
            row("26", 40900000, "AT", "A", "0/0:22,0:22", "0/1:15,14:29", PTEN),
            row("16", 8300000, "T", "A", "0/0:40,0:40", "0/1:30,12:42", BRAF),
            row("11", 44300000, "C", "G", "0/1:15,14:29", "1/1:0,40:40", KIT_HOMOZ)])


def run_compare(text, species="dog", normal="N", tumor="T", **kw):
    hdr, recs = read_vcf(text.splitlines(True))
    comp = compare(recs, hdr, normal, tumor, gene_roles(species), **kw)
    comp.species = species
    return comp


class Parser(unittest.TestCase):
    def test_reads_samples_and_allele_fraction(self):
        h, it = read_vcf(TEXT.splitlines(True))
        self.assertEqual(h.samples, ["N", "T"])
        r = next(it)
        self.assertEqual((r.chrom, r.pos), ("5", 35500000))
        self.assertAlmostEqual(r.calls[1].vaf(1), 18 / 38)

    def test_reference_text_is_kept_not_guessed_as_a_human_build(self):
        h, _ = read_vcf(TEXT.splitlines(True))
        self.assertEqual(h.build_hint, "CanFam3.1")

    def test_gzip_detected_by_content(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "noext")
            with gzip.open(p, "wt") as fh:
                fh.write(TEXT)
            with open_text(p) as fh:
                self.assertTrue(looks_like_vcf(fh.read()))

    def test_snpeff_annotation(self):
        h, it = read_vcf(TEXT.splitlines(True))
        a = annotate(next(it), 1, h)
        self.assertEqual((a["gene"], a["protein"], a["impact"]), ("TP53", "R175H", "MODERATE"))

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            read_vcf(["##fileformat=VCFv4.2\n", "5\t1\n"])


class Classes(unittest.TestCase):
    def counts(self, n, t):
        hdr, recs = read_vcf(vcf([row("5", 5, "A", "G", n, t)]).splitlines(True))
        return {k: v for k, v in compare(recs, hdr, "N", "T", {}).counts.items() if v}

    def test_each_class(self):
        self.assertEqual(self.counts("0/0:30,0:30", "0/1:20,18:38"), {"somatic": 1})
        self.assertEqual(self.counts("0/1:15,14:29", "0/1:20,19:39"), {"germline": 1})
        self.assertEqual(self.counts("0/1:15,14:29", "1/1:0,40:40"), {"loh": 1})
        self.assertEqual(self.counts("0/0:3,0:3", "0/1:20,18:38"), {"tumor_only": 1})
        self.assertEqual(self.counts("./.", "0/1:20,18:38"), {"tumor_only": 1})


class Species(unittest.TestCase):
    def test_dog_suggestions(self):
        recs = variant_recommendations(run_compare(TEXT))
        by = {r.gene: r for r in recs}
        self.assertEqual(by["PTEN"].strategy, "rep")
        self.assertEqual((by["BRAF"].strategy, by["BRAF"].variant), ("guide", "V595E"))
        self.assertIn("oppos", by["TP53"].reason)
        self.assertEqual([r.gene for r in recs], ["CDKN2A", "PTEN", "BRAF", "TP53"])   # strongest evidence first
        self.assertIn("CDKN2A", by)                               # inherited-style LOH row: CDKN2A is in the dog table

    def test_cat_has_no_gene_table_and_says_so(self):
        comp = run_compare(TEXT, "cat")
        self.assertEqual(variant_recommendations(comp), [])
        self.assertIn("no feline cancer-gene table", variant_report(comp, []))

    def test_horse_point_variants_in_grey_locus_genes_give_nothing(self):
        text = vcf([row("25", 6580000, "C", "T", "0/0:30,0:30", "0/1:20,18:38",
                        ann("T", "missense_variant", "MODERATE", "STX17", "c.1C>T", "p.Ala1Val"))])
        comp = run_compare(text, "horse")
        self.assertEqual(variant_recommendations(comp), [])
        self.assertIn("Grey locus", variant_report(comp, []))

    def test_tumour_only_claims_nothing_acquired(self):
        txt = vcf(["5\t35500000\t.\tC\tT\t50\tPASS\t" + TP53 + "\tGT:AD:DP\t0/1:20,18:38"], samples=("T",))
        comp = run_compare(txt, normal="", tumor="")
        self.assertEqual((comp.mode, comp.counts["unmatched"]), ("tumor_only", 1))
        self.assertEqual(variant_recommendations(comp), [])

    def test_separate_healthy_file(self):
        nh, nrecs = read_vcf(["##fileformat=VCFv4.2\n", COLS + "NORM\n",
                              "11\t44300000\t.\tC\tG\t50\tPASS\t.\tGT:AD:DP\t0/1:15,14:29\n"])
        other = index_calls(nrecs, nh)
        th, trecs = read_vcf(vcf([row("11", 44300000, "C", "G", "1/1:0,40:40", "1/1:0,40:40", KIT_HOMOZ)],
                                 samples=("TUM",)).replace("1/1:0,40:40\t1/1:0,40:40", "1/1:0,40:40").splitlines(True))
        comp = compare(trecs, th, "", "", gene_roles("dog"), other=other)
        self.assertEqual(comp.counts["loh"], 1)

    def test_sample_errors(self):
        with self.assertRaises(ValueError):
            run_compare(vcf([], samples=("A", "B", "C")), normal="", tumor="")
        with self.assertRaises(ValueError):
            run_compare(TEXT, normal="N", tumor="N")


class CnvFromVcf(unittest.TestCase):
    T = ("##fileformat=VCFv4.2\n" + COLS + "S\n"
         "13\t1000\t.\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=30000000\tGT:CN\t.:4\n"
         "5\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n")

    def test_segments_use_the_species_chromosome_names(self):
        segs, vt, notes, _ = parse_segments(self.T, species="dog")
        self.assertEqual((vt, [(s.chrom, s.value) for s in segs]), ("cn", [("13", 4.0)]))

    def test_small_variants_only_points_to_vcf_flag(self):
        with self.assertRaises(ValueError) as cm:
            parse_segments("##fileformat=VCFv4.2\n" + COLS + "S\n5\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n", species="dog")
        self.assertIn("--vcf", str(cm.exception))


class Cli(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.f = os.path.join(self.d, "p.vcf")
        with open(self.f, "w") as fh:
            fh.write(TEXT)

    def run_cli(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(args)
        return code, out.getvalue(), err.getvalue()

    base = ["--normal-sample", "N", "--tumor-sample", "T"]

    def test_report_and_design_carry_the_protein_change(self):
        code, out, err = self.run_cli(["--vcf", self.f] + self.base + ["--out", self.d, "--design-from-vcf", "3",
                                      "--guide-type", "sgRNA", "--target", "GACGTACGTACGTACGTACG"])
        self.assertEqual(code, 0, err)
        self.assertIn("BRAF", out)
        self.assertTrue(os.path.exists(os.path.join(self.d, "T_variants.tsv")))
        txt = [n for n in os.listdir(self.d) if n.endswith(".txt") and "variants" not in n][0]
        with open(os.path.join(self.d, txt)) as fh:
            self.assertIn("V595E", fh.read())

    def test_tumour_spelling_is_accepted(self):
        code, _o, err = self.run_cli(["--vcf", self.f, "--normal-sample", "N", "--tumour-sample", "T", "--out", self.d])
        self.assertEqual(code, 0, err)

    def test_bad_choices(self):
        self.assertEqual(self.run_cli(["--vcf", self.f] + self.base + ["--out", self.d, "--design-from-vcf", "9"])[0], 2)
        self.assertEqual(self.run_cli(["--normal-vcf", self.f])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", os.path.join(self.d, "missing.vcf")])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", self.f])[0], 2)               # two samples, none named
        self.assertEqual(self.run_cli(["--vcf", self.f] + self.base + ["--design-from-vcf", "1", "--cnv", self.f])[0], 2)


if __name__ == "__main__":
    unittest.main()
