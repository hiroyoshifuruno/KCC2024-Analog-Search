import unittest

from rdkit import Chem

from chemistry import assemble, mark, parse, split_ligand
from screening import passes


class PipelineTests(unittest.TestCase):
    def test_boundaries(self):
        self.assertTrue(passes(.6, 3, .95))
        self.assertTrue(passes(.6, 3, None))
        self.assertFalse(passes(.5, 3, .95))
        self.assertFalse(passes(.6, 4, .95))
        self.assertFalse(passes(.6, 3, .9))

    def test_round_trip(self):
        for text in ["COc1ccccc1", "Clc1ccc(Cl)cc1", "CC(=O)Nc1ccc(O)cc1"]:
            core, pieces = split_ligand(text)
            mol = parse(core)
            self.assertEqual(mark(mol), len(pieces))
            product = assemble(mol, [parse(piece) for piece in pieces])
            self.assertEqual(Chem.MolToSmiles(product), Chem.MolToSmiles(parse(text)))

    def test_no_scaffold(self):
        with self.assertRaises(ValueError):
            split_ligand("CCC")
