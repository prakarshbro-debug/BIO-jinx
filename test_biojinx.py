import unittest

from biojinx import (
    find_motifs, find_orfs, gc_content, parse_sequences, sequence_qc,
    pairwise_alignment, protein_properties, restriction_sites,
)


class SequenceHelpersTests(unittest.TestCase):
    def test_overlapping_motifs(self):
        self.assertEqual(find_motifs("AAAAA", "AAA"), [0, 1, 2])

    def test_gc_excludes_ambiguous_bases(self):
        self.assertAlmostEqual(gc_content("ACGTNN"), 50.0)

    def test_sequence_qc_reports_ambiguity(self):
        result = sequence_qc("ATGCNN")
        self.assertEqual(result["length"], 6)
        self.assertEqual(result["canonical_bases"], 4)
        self.assertEqual(result["ambiguous_bases"], 2)
        self.assertAlmostEqual(result["gc_percent"], 50.0)

    def test_forward_orf_coordinates_are_one_based_inclusive(self):
        result = find_orfs("CCCATGAAATAACCC", min_aa=2)
        self.assertEqual(result[0]["strand"], "+")
        self.assertEqual((result[0]["start"], result[0]["end"]), (4, 12))
        self.assertEqual(result[0]["protein"], "MK")

    def test_reverse_orf_coordinates_map_to_input_sequence(self):
        result = find_orfs("GGGTTATTTCATGGG", min_aa=2)
        self.assertEqual(result[0]["strand"], "-")
        self.assertEqual((result[0]["start"], result[0]["end"]), (4, 12))
        self.assertEqual(result[0]["protein"], "MK")

    def test_orf_screening_rejects_ambiguous_sequence(self):
        with self.assertRaises(ValueError):
            find_orfs("ATGNNNTAA", min_aa=1)

    def test_parse_fasta_text(self):
        records = parse_sequences(">one\nATGC\n>two\nGGCC\n")
        self.assertEqual([record.id for record in records], ["one", "two"])

    def test_pairwise_alignment_reports_identity(self):
        result = pairwise_alignment("ATGC", "ATGC", mode="global")
        self.assertEqual(result["identity_percent"], 100.0)
        self.assertEqual(result["score"], 8.0)
        local = pairwise_alignment("TTATGCAA", "ATGC", mode="local")
        self.assertEqual(local["identity_percent"], 100.0)

    def test_restriction_site_coordinates(self):
        result = restriction_sites("AAGAATTCTT")
        eco = next(hit for hit in result if hit["enzyme"] == "EcoRI")
        self.assertEqual((eco["start_1based"], eco["end_1based"], eco["cut_after"]), (3, 8, 3))

    def test_protein_properties(self):
        result = protein_properties("ACDEFGHIK")
        self.assertEqual(result["length_aa"], 9)
        self.assertGreater(result["molecular_weight_da"], 500)
        self.assertGreater(result["isoelectric_point"], 0)


if __name__ == "__main__":
    unittest.main()
