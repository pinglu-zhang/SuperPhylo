"""Smoke tests for SuperPhylo core topology, consensus, QC, and evaluation modules."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from superphylo.analysis.benchmark import evaluate_against_reference
from superphylo.analysis.taxonomy import evaluate_monophyly
from superphylo.analysis.topology import inspect_tree, normalized_rf
from superphylo.cli import build_parser, main as cli_main
from superphylo.config import ToolPaths, stratified_replicates
from superphylo.consensus import build_consensus
from superphylo.qc import run_input_qc


class SuperPhyloSmokeTest(unittest.TestCase):
    def test_stratified_replicates(self) -> None:
        reps = stratified_replicates(25)
        self.assertEqual(len(reps), 25)
        self.assertEqual(reps[0].name, "none_0")
        self.assertEqual(len({r.name for r in reps}), 25)

    def test_qc_and_topology_and_eval(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa = root / "seqs.fa"
            fa.write_text(">A\nMKTLL\n>B\nMKTLV\n>C\nMKTIV\n>D\nMKAIV\n>E\nMRAIV\n", encoding="utf-8")
            qc = run_input_qc(fa, root / "qc")
            self.assertEqual(qc["n_sequences"], 5)
            self.assertEqual(qc["alphabet"], "protein")

            t1 = root / "t1.nwk"
            t2 = root / "t2.nwk"
            t1.write_text("((A:0.1,B:0.1)0.95:0.2,(C:0.1,(D:0.1,E:0.1)0.9:0.2)0.9:0.2);\n", encoding="utf-8")
            t2.write_text("((A:0.1,B:0.1)0.95:0.2,(D:0.1,(C:0.1,E:0.1)0.9:0.2)0.9:0.2);\n", encoding="utf-8")

            info = inspect_tree(t1)
            self.assertTrue(info["is_strictly_binary"])
            self.assertEqual(info["n_leaves"], 5)
            self.assertEqual(info["n_internal_splits"], 2)
            self.assertAlmostEqual(normalized_rf(t1, t1), 0.0)
            self.assertAlmostEqual(normalized_rf(t1, t2), 0.5)

            ev = evaluate_against_reference(t2, t1)
            self.assertAlmostEqual(ev["tree_acc"], 50.0)

            tax = root / "tax.tsv"
            tax.write_text("A\tG1\nB\tG1\nC\tG2\nD\tG2\nE\tG2\n", encoding="utf-8")
            mono = evaluate_monophyly(t1, tax)
            self.assertEqual(mono["monophyletic"], 2)
            self.assertAlmostEqual(mono["mean_f1"], 100.0)

    def test_supermre_consensus(self) -> None:
        binary = ToolPaths.discover().supermre
        if binary is None:
            self.skipTest("bin/supermre not built")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t1 = root / "t1.nwk"
            t2 = root / "t2.nwk"
            t3 = root / "t3.nwk"
            t1.write_text("((A:0.1,B:0.1)0.95:0.2,(C:0.1,(D:0.1,E:0.1)0.9:0.2)0.9:0.2);\n", encoding="utf-8")
            t2.write_text("((A:0.1,B:0.1)0.95:0.2,(C:0.1,(D:0.1,E:0.1)0.9:0.2)0.9:0.2);\n", encoding="utf-8")
            t3.write_text("((A:0.1,B:0.1)0.95:0.2,(D:0.1,(C:0.1,E:0.1)0.9:0.2)0.9:0.2);\n", encoding="utf-8")
            out_nwk = root / "cons.nwk"
            meta = build_consensus([t1, t2, t3], out_nwk, supermre_bin=binary)
            self.assertEqual(meta["n_leaves"], 5)
            self.assertEqual(meta["mre_splits"], 2)
            self.assertAlmostEqual(normalized_rf(out_nwk, t1), 0.0)

    def test_cli_contract(self) -> None:
        parser = build_parser()
        args_run = parser.parse_args(["run", "-i", "seqs.fa", "-o", "out_dir", "--preset", "accurate"])
        self.assertEqual(args_run.command, "run")
        self.assertEqual(args_run.preset, "accurate")

        args_msa = parser.parse_args(["run", "--msa", "msa_dir", "-o", "out_dir", "--until", "supermre"])
        self.assertEqual(args_msa.until, "supermre")

        args_mre = parser.parse_args(["supermre", "-o", "cons.nwk", "t1.nwk", "t2.nwk"])
        self.assertEqual(args_mre.command, "supermre")

        args_ana = parser.parse_args(["analyze", "--tree", "cons.nwk", "--truth", "true.nwk", "--tax", "tax.tsv"])
        self.assertEqual(args_ana.command, "analyze")

        self.assertEqual(cli_main(["check"]), 0)


if __name__ == "__main__":
    unittest.main()
