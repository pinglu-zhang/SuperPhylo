"""Comprehensive unit & integration tests for SuperPhylo Phase 1 & Phase 2 engines."""

from __future__ import annotations

import gzip
import json
import os
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path

from superphylo.analysis.benchmark import evaluate_against_reference
from superphylo.analysis.diagnostics import export_itol_annotations, run_diagnostics
from superphylo.analysis.taxonomy import evaluate_monophyly, evaluate_taxonomy_multi_rank
from superphylo.analysis.topology import inspect_tree, normalized_rf
from superphylo.cli import build_parser, main as cli_main
from superphylo.config import RunConfig, ToolPaths, parse_gpu_ids, stratified_replicates
from superphylo.consensus import build_consensus, restore_leaf_ids, transfer_supports
from superphylo.qc import run_input_qc
from superphylo.tree import build_model_flags, run_tree_ensemble
from superphylo.trim import trim_alignment_gap


class SuperPhyloTestSuite(unittest.TestCase):
    def test_stratified_replicates_and_gpu_parse(self) -> None:
        reps = stratified_replicates(25)
        self.assertEqual(len(reps), 25)
        self.assertEqual(reps[0].name, "none_0")
        self.assertEqual(len({r.name for r in reps}), 25)
        self.assertEqual(parse_gpu_ids("0, 1,2"), ["0", "1", "2"])
        self.assertEqual(parse_gpu_ids(None), [])

    def test_qc_gz_unsafe_ids_dedup_and_nucleotide(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. Protein FASTA with Newick-unsafe ':' IDs + duplicate sequence + gzip
            fa_gz = root / "luca.fa.gz"
            with gzip.open(fa_gz, "wt", encoding="utf-8") as f:
                f.write(
                    ">SG001|seqA:75-340\nMKTLLV\n"
                    ">SG001|seqB:10-200\nMKTLVV\n"
                    ">SG001|seqC:12-210\nMKTLLV\n"  # exact duplicate of seqA
                )
            qc = run_input_qc(fa_gz, root / "qc", sanitize_ids="auto", dedup=True)
            self.assertEqual(qc["n_sequences"], 3)
            self.assertEqual(qc["n_unsafe_newick_ids"], 3)
            self.assertTrue(qc["sanitized_ids"])
            self.assertEqual(qc["n_dedup_dropped"], 1)
            self.assertEqual(qc["alphabet"], "protein")
            self.assertTrue(Path(qc["effective_fasta"]).is_file())
            self.assertTrue(Path(qc["id_map_tsv"]).is_file())

            # Verify restore_leaf_ids restores quoted original ':' IDs
            san_tree = root / "san.nwk"
            san_tree.write_text("(SP0000001:0.1,SP0000002:0.2);\n", encoding="utf-8")
            restored = root / "restored.nwk"
            n_rep = restore_leaf_ids(san_tree, Path(qc["id_map_tsv"]), restored)
            self.assertEqual(n_rep, 2)
            txt = restored.read_text(encoding="utf-8")
            self.assertIn("'SG001|seqA:75-340':0.1", txt)
            self.assertIn("'SG001|seqB:10-200':0.2", txt)

            # 2. Nucleotide auto-detection & model flag selection
            nt_fa = root / "dna.fa"
            nt_fa.write_text(">s1\nACGTACGT\n>s2\nACGTTCGT\n", encoding="utf-8")
            qc_nt = run_input_qc(nt_fa, root / "qc_nt")
            self.assertEqual(qc_nt["alphabet"], "nucleotide")
            self.assertEqual(build_model_flags("auto", "nucleotide"), ["-nt", "-gtr"])
            self.assertEqual(build_model_flags("auto", "protein"), ["-lg"])

    def test_streaming_trim_cpp_and_python_parity(self) -> None:
        diag = ToolPaths.discover().superphylo_diag
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            in_afa = root / "raw.afa"
            # 5 seqs, 6 cols: col0(0% gap), col1(100% gap), col2(80% gap), col3(20% gap), col4(60% gap), col5(100% gap)
            in_afa.write_text(
                ">A\nA--A--\n"
                ">B\nA--AA-\n"
                ">C\nA--AA-\n"
                ">D\nA---A-\n"
                ">E\nA-AA--\n",
                encoding="utf-8",
            )
            out_py = root / "trim_py.afa"
            st_py = trim_alignment_gap(in_afa, out_py, max_gap_fraction=0.60, diag_bin=None)
            self.assertEqual(st_py["raw_cols"], 6)
            self.assertEqual(st_py["kept_cols"], 3)  # cols 0, 3, 4

            # Also test .gz input
            in_gz = root / "raw.afa.gz"
            with gzip.open(in_gz, "wb") as fg:
                fg.write(in_afa.read_bytes())
            out_gz = root / "trim_gz.afa"
            st_gz = trim_alignment_gap(in_gz, out_gz, max_gap_fraction=0.60, diag_bin=diag)
            self.assertEqual(st_gz["kept_cols"], 3)
            self.assertEqual(out_py.read_text(encoding="utf-8"), out_gz.read_text(encoding="utf-8"))

            if diag is not None:
                out_cpp = root / "trim_cpp.afa"
                st_cpp = trim_alignment_gap(in_afa, out_cpp, max_gap_fraction=0.60, diag_bin=diag)
                self.assertEqual(st_cpp["kept_cols"], st_py["kept_cols"])
                self.assertEqual(out_py.read_text(encoding="utf-8"), out_cpp.read_text(encoding="utf-8"))

    def test_supermre_cli_modes_and_error_handling(self) -> None:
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

            # 1. Default Proj20 + edge table
            out_nwk = root / "cons.nwk"
            edge_tsv = root / "edges.tsv"
            meta = build_consensus([t1, t2, t3], out_nwk, supermre_bin=binary, edge_table=edge_tsv)
            self.assertEqual(meta["n_leaves"], 5)
            self.assertEqual(meta["mre_splits"], 2)
            self.assertFalse(meta["strict_binary"])
            self.assertTrue(edge_tsv.is_file())
            self.assertAlmostEqual(normalized_rf(out_nwk, t1), 0.0)

            # 2. Strict binary + @list.txt
            lst = root / "trees.list"
            lst.write_text(f"{t1}\n{t2}\n{t3}\n", encoding="utf-8")
            out_sb = root / "cons_sb.nwk"
            p = subprocess.run(
                [str(binary), "--strict-binary", str(out_sb), f"@{lst}"],
                capture_output=True,
                text=True,
                check=True,
            )
            meta_sb = json.loads(p.stdout.strip().splitlines()[-1])
            self.assertTrue(meta_sb["strict_binary"])
            self.assertEqual(meta_sb["collapsed_splits"], 0)

            # 3. Graceful error on leaf mismatch
            t_bad = root / "t_bad.nwk"
            t_bad.write_text("((A:0.1,B:0.1),(C:0.1,(D:0.1,Z:0.1)));\n", encoding="utf-8")
            p_err = subprocess.run(
                [str(binary), str(root / "bad.nwk"), str(t1), str(t_bad)],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(p_err.returncode, 0)
            self.assertIn("Unknown leaf label", p_err.stderr)

    def test_superphylo_diag_and_transfer_support(self) -> None:
        diag = ToolPaths.discover().superphylo_diag
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 10-leaf tree with 1 GOLD deep split, 1 RED_SH split, and 1 rogue leaf (R1)
            # Truth / Target: (((A1,A2),(A3,A4))0.98:0.2, ((B1,B2),((B3,B4)0.99:0.1,(C1,R1)0.97:0.1)0.96:0.2)0.99:0.2);
            t_target = root / "target.nwk"
            t_target.write_text(
                "(((A1:0.1,A2:0.1)0.99:0.1,(A3:0.1,A4:0.1)0.98:0.1)0.97:0.2,"
                "((B1:0.1,B2:0.1)0.99:0.1,((B3:0.1,B4:0.1)0.98:0.1,(C1:0.1,R1:0.1)0.97:0.1)0.96:0.2)0.99:0.2);\n",
                encoding="utf-8",
            )
            # Replicates: 1 exact match + 5 where R1 jumps next to A4 (EBC = 1/6 = 0.167 < 0.20 -> RED_SH!)
            reps = []
            for idx in range(6):
                rp = root / f"rep_{idx}.nwk"
                if idx == 0:
                    rp.write_text(t_target.read_text(encoding="utf-8"), encoding="utf-8")
                else:
                    rp.write_text(
                        "(((A1:0.1,A2:0.1)0.99:0.1,((A3:0.1,A4:0.1)0.98:0.1,R1:0.1)0.90:0.1)0.97:0.2,"
                        "((B1:0.1,B2:0.1)0.99:0.1,((B3:0.1,B4:0.1)0.98:0.1,C1:0.1)0.96:0.2)0.99:0.2);\n",
                        encoding="utf-8",
                    )
                reps.append(rp)

            # Test transfer_supports (both Python fallback and C++)
            mllen = root / "mllen.nwk"
            mllen.write_text(
                "(((A1:0.11,A2:0.12):0.21,(A3:0.13,A4:0.14):0.22):0.33,"
                "((B1:0.15,B2:0.16):0.23,((B3:0.17,B4:0.18):0.24,(C1:0.19,R1:0.20):0.25):0.26):0.34);\n",
                encoding="utf-8",
            )
            merged_py = root / "merged_py.nwk"
            r_py = transfer_supports(mllen, t_target, merged_py, diag_bin=None)
            self.assertEqual(r_py["matched_supports"], r_py["internal_nodes"])
            self.assertIn("0.99:0.21", merged_py.read_text(encoding="utf-8"))

            if diag is not None:
                merged_cpp = root / "merged_cpp.nwk"
                r_cpp = transfer_supports(mllen, t_target, merged_cpp, diag_bin=diag)
                self.assertEqual(r_cpp["matched_supports"], r_cpp["internal_nodes"])
                self.assertAlmostEqual(normalized_rf(merged_cpp, t_target), 0.0)
                self.assertIn("0.99:0.21", merged_cpp.read_text(encoding="utf-8"))

                # Test benchmark C++ vs Python parity
                ev_cpp = evaluate_against_reference(reps[1], t_target, diag_bin=diag)
                ev_py = evaluate_against_reference(reps[1], t_target, diag_bin=None)
                self.assertEqual(ev_cpp["shared_splits"], ev_py["shared_splits"])
                self.assertEqual(ev_cpp["rf"], ev_py["rf"])
                self.assertAlmostEqual(ev_cpp["f1"], ev_py["f1"], places=3)

                # Test diagnose + Perturbation-TBE rogue detection
                diag_out = root / "diag_out"
                diag_out.mkdir()
                p = subprocess.run(
                    [
                        str(diag),
                        "diagnose",
                        "--tree",
                        str(t_target),
                        "--out-dir",
                        str(diag_out),
                        "--replicates",
                    ]
                    + [str(x) for x in reps],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                dsum = json.loads(p.stdout.strip().splitlines()[-1])
                self.assertEqual(dsum["n_leaves"], 10)
                self.assertEqual(dsum["n_replicates"], 6)
                self.assertGreater(dsum["tiers"]["deep"]["red_sh"], 0)
                self.assertTrue((diag_out / "edges_diagnostics.tsv").is_file())
                self.assertTrue((diag_out / "depth_summary.tsv").is_file())
                self.assertTrue((diag_out / "red_flags.tsv").is_file())
                self.assertTrue((diag_out / "rogue_taxa.tsv").is_file())
                # R1 should appear as top rogue taxon!
                rogue_lines = (diag_out / "rogue_taxa.tsv").read_text(encoding="utf-8").splitlines()
                self.assertTrue(len(rogue_lines) >= 2 and "R1" in rogue_lines[1])

                # Test taxonomy C++ mode
                tax = root / "tax.tsv"
                tax.write_text(
                    "leaf_id\tclade\n"
                    "A1\tGA\nA2\tGA\nA3\tGA\nA4\tGA\n"
                    "B1\tGB\nB2\tGB\nB3\tGB\nB4\tGB\nC1\tGC\nR1\tGA\n",
                    encoding="utf-8",
                )
                det_tsv = root / "tax_details.tsv"
                pt = subprocess.run(
                    [
                        str(diag),
                        "taxonomy",
                        "--tree",
                        str(t_target),
                        "--tax",
                        str(tax),
                        "--details",
                        str(det_tsv),
                        "--replicates",
                    ]
                    + [str(x) for x in reps],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                tsum = json.loads(pt.stdout.strip().splitlines()[-1])
                self.assertEqual(tsum["n_taxa"], 2)  # GA (5), GB (4); GC has 1 (<min_size 2)
                # On t_target: GA has {A1..A4} together (4/5 -> 8/9 = 88.89%), GB has {B1..B4,C1,R1} (4/6 -> 8/10 = 80.0%)
                self.assertAlmostEqual(tsum["per_taxon_f1"]["GA"], 88.8889, places=3)
                self.assertAlmostEqual(tsum["per_taxon_f1"]["GB"], 80.0, places=3)
                # Verify exact parity with pure-Python evaluate_monophyly
                py_tax = evaluate_monophyly(t_target, tax)
                self.assertAlmostEqual(tsum["mean_f1"], py_tax["mean_f1"], places=3)
                self.assertTrue(det_tsv.is_file())

    def test_multi_gpu_and_force_tree_scheduling(self) -> None:
        if os.name != "posix":
            self.skipTest("Mock executable shell script test runs on POSIX")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            mock_bin = root / "mock_sft.sh"
            log_file = root / "calls.log"
            mock_bin.write_text(
                f"#!/usr/bin/env bash\n"
                f"out=''\n"
                f"prev=''\n"
                f"for a in \"$@\"; do\n"
                f"  if [ \"$prev\" = '-out' ]; then out=\"$a\"; fi\n"
                f"  prev=\"$a\"\n"
                f"done\n"
                f"echo \"GPU=${{CUDA_VISIBLE_DEVICES:-NONE}} ARGS=$*\" >> \"{log_file}\"\n"
                f"echo '((A:0.1,B:0.1)0.95:0.2,(C:0.1,(D:0.1,E:0.1)0.9:0.2)0.9:0.2);' > \"$out\"\n",
                encoding="utf-8",
            )
            mock_bin.chmod(mock_bin.stat().st_mode | stat.S_IEXEC)

            msas = []
            for nm in ("r1.afa", "r2.afa"):
                p = root / nm
                p.write_text(">A\nACGT\n>B\nACGA\n>C\nTCGT\n>D\nTCGA\n>E\nTTGA\n", encoding="utf-8")
                msas.append(p)

            cfg = RunConfig(
                output_dir=root / "out",
                tree_engine="superfasttree",
                tree_model="auto",
                gpus="0,1",
                threads=4,
                force=False,
                tools=ToolPaths(superfasttree=mock_bin),
            )
            trees = run_tree_ensemble(msas, root / "trees", cfg)
            self.assertEqual(len(trees), 2)
            lines = log_file.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertTrue(any("-nt -gtr" in ln for ln in lines))
            self.assertTrue(any("-ext CUDA" in ln for ln in lines))
            self.assertTrue(any("GPU=0" in ln or "GPU=1" in ln for ln in lines))

            # Second run without --force skips both
            run_tree_ensemble(msas, root / "trees", cfg)
            self.assertEqual(len(log_file.read_text(encoding="utf-8").splitlines()), 2)

            # Third run WITH --force re-executes both
            cfg.force = True
            run_tree_ensemble(msas, root / "trees", cfg)
            self.assertEqual(len(log_file.read_text(encoding="utf-8").splitlines()), 4)

    def test_phase3_end_to_end_analyze_report_and_itol(self) -> None:
        diag = ToolPaths.discover().superphylo_diag
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t_target = root / "target.nwk"
            t_target.write_text(
                "(((A1:0.1,A2:0.1)0.99:0.1,(A3:0.1,A4:0.1)0.98:0.1)0.97:0.2,"
                "((B1:0.1,B2:0.1)0.99:0.1,((B3:0.1,B4:0.1)0.98:0.1,(C1:0.1,R1:0.1)0.97:0.1)0.96:0.2)0.99:0.2);\n",
                encoding="utf-8",
            )
            reps = []
            for idx in range(6):
                rp = root / f"rep_{idx}.nwk"
                if idx == 0:
                    rp.write_text(t_target.read_text(encoding="utf-8"), encoding="utf-8")
                else:
                    rp.write_text(
                        "(((A1:0.1,A2:0.1)0.99:0.1,((A3:0.1,A4:0.1)0.98:0.1,R1:0.1)0.90:0.1)0.97:0.2,"
                        "((B1:0.1,B2:0.1)0.99:0.1,((B3:0.1,B4:0.1)0.98:0.1,C1:0.1)0.96:0.2)0.99:0.2);\n",
                        encoding="utf-8",
                    )
                reps.append(rp)

            # Verify C++ vs Python diagnostics parity
            d_py = run_diagnostics(t_target, reps, out_dir=root / "d_py", diag_bin=None)
            if diag is not None:
                d_cpp = run_diagnostics(t_target, reps, out_dir=root / "d_cpp", diag_bin=diag)
                for tier in ("shallow", "mid", "deep"):
                    self.assertEqual(d_cpp["tiers"][tier]["total"], d_py["tiers"][tier]["total"])
                    self.assertEqual(d_cpp["tiers"][tier]["red_sh"], d_py["tiers"][tier]["red_sh"])
                    self.assertEqual(d_cpp["tiers"][tier]["gold"], d_py["tiers"][tier]["gold"])

            # Multi-rank taxonomy TSV (phylum + class)
            tax_multi = root / "tax_multi.tsv"
            tax_multi.write_text(
                "leaf_id\tphylum\tclass\n"
                "A1\tPA\tCA1\nA2\tPA\tCA1\nA3\tPA\tCA2\nA4\tPA\tCA2\n"
                "B1\tPB\tCB1\nB2\tPB\tCB1\nB3\tPB\tCB2\nB4\tPB\tCB2\n"
                "C1\tPC\tCC1\nR1\tPA\tCA2\n",
                encoding="utf-8",
            )
            mt = evaluate_taxonomy_multi_rank(
                t_target,
                tax_multi,
                tax_col="all",
                replicate_trees=reps,
                out_dir=root / "tax_out",
                diag_bin=diag,
            )
            self.assertIn("phylum", mt["ranks"])
            self.assertIn("class", mt["ranks"])
            self.assertTrue((root / "tax_out" / "taxonomy_phylum.tsv").is_file())
            self.assertTrue((root / "tax_out" / "taxonomy_class.tsv").is_file())

            # Full `superphylo analyze` CLI with --replicates --tax --truth --convergence -o
            ana_out = root / "ana_out"
            rc = cli_main(
                [
                    "analyze",
                    "--tree",
                    str(t_target),
                    "--replicates",
                    *[str(x) for x in reps],
                    "--tax",
                    str(tax_multi),
                    "--truth",
                    str(reps[1]),
                    "--convergence",
                    "-o",
                    str(ana_out),
                ]
            )
            self.assertEqual(rc, 0)
            self.assertTrue((ana_out / "summary.json").is_file())
            self.assertTrue((ana_out / "report.md").is_file())
            self.assertTrue((ana_out / "diagnostics" / "edges_diagnostics.tsv").is_file())
            self.assertTrue((ana_out / "itol" / "itol_traffic_light.txt").is_file())
            self.assertTrue((ana_out / "convergence.tsv").is_file())
            report_txt = (ana_out / "report.md").read_text(encoding="utf-8")
            self.assertIn("# SuperPhylo Diagnostic Report", report_txt)
            self.assertIn("Top Mid/Deep Red-Flag Splits", report_txt)
            self.assertIn("Taxonomic Monophyly & Clade Anatomy", report_txt)
            self.assertIn("iTOL Visualization Annotations", report_txt)
            itol_txt = (ana_out / "itol" / "itol_traffic_light.txt").read_text(encoding="utf-8")
            self.assertIn("TREE_COLORS", itol_txt)
            self.assertIn("#D73027", itol_txt)

    def test_cli_contract(self) -> None:
        parser = build_parser()
        args_default = parser.parse_args(["run", "-i", "seqs.fa", "-o", "out_dir"])
        self.assertEqual(args_default.preset, "balanced")
        self.assertEqual(RunConfig(output_dir=Path("out_dir")).replicates, 25)
        args_run = parser.parse_args(
            ["run", "-i", "seqs.fa", "-o", "out_dir", "--preset", "accurate", "--strict-binary", "--gpus", "0,1"]
        )
        self.assertEqual(args_run.command, "run")
        self.assertEqual(args_run.preset, "accurate")
        self.assertTrue(args_run.strict_binary)
        self.assertEqual(args_run.gpus, "0,1")

        args_ana = parser.parse_args(
            ["analyze", "--tree", "cons.nwk", "--truth", "true.nwk", "--tax", "tax.tsv", "--mid-frac", "0.01"]
        )
        self.assertEqual(args_ana.command, "analyze")
        self.assertAlmostEqual(args_ana.mid_frac, 0.01)
        self.assertEqual(cli_main(["check"]), 0)


if __name__ == "__main__":
    unittest.main()
