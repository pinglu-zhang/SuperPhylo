# SPDX-License-Identifier: GPL-3.0-or-later
"""SuperPhylo unit tests and native integration checks."""

from __future__ import annotations

import csv
import errno
import gzip
import io
import sys
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import asdict
import json
import os
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from superphylo import __version__
from superphylo.analysis.benchmark import evaluate_against_reference
from superphylo.analysis.diagnostics import (export_dual_support_tree, export_itol_annotations,
                                             export_itol_taxonomy_colorstrips, export_nhx_tree,
                                             run_diagnostics, summarize_edges_taxonomy)
from superphylo.analysis.placement import evaluate_novel_placement_multi_rank
from superphylo.analysis.taxonomy import evaluate_monophyly, evaluate_taxonomy_multi_rank
from superphylo.analysis.report import generate_markdown_report
from superphylo.analysis.topology import build_leaf_hash_map, inspect_tree, normalized_rf
from superphylo.cli import _detect_environment, build_parser, main as cli_main
from superphylo.config import (REPO_ROOT, RunConfig, ToolPaths, available_cpu_count,
                               parse_gpu_ids, select_replicates, stratified_replicates)
from superphylo.consensus import (build_consensus, refit_branch_lengths, restore_duplicate_leaves,
                                    restore_leaf_ids, root_tree, root_tree_midpoint,
                                    root_tree_minvar, root_tree_on_outgroup, transfer_supports)
from superphylo.msa import run_msa_ensemble
from superphylo.qc import compute_fasta_seq_stats, load_seq_stats_tsv, run_input_qc
from superphylo.runner import CommandResult, open_text_stream, parse_native_json, run_command
from superphylo.pipeline import run_pipeline
from superphylo.tree import build_model_flags, detect_msa_alphabet, run_tree_ensemble
from superphylo.trim import run_msa_trimming, trim_alignment_gap


class SuperPhyloTestSuite(unittest.TestCase):
    def test_public_help_and_version(self):
        for flag in ("--help", "--version"):
            stdout, stderr = io.StringIO(), io.StringIO()
            with self.assertRaises(SystemExit) as exited, redirect_stdout(stdout), redirect_stderr(stderr):
                cli_main([flag])
            self.assertEqual(exited.exception.code, 0)
            self.assertFalse(stderr.getvalue())
            if flag == "--version":
                self.assertEqual(stdout.getvalue().splitlines(), [f"superphylo {__version__}"])
            else:
                for command in ("run", "analyze", "check", "--version"):
                    self.assertIn(command, stdout.getvalue())
                self.assertNotIn("prune", stdout.getvalue())
        for subcmd in ("run", "analyze", "check"):
            out_s, err_s = io.StringIO(), io.StringIO()
            with self.assertRaises(SystemExit) as ex, redirect_stdout(out_s), redirect_stderr(err_s):
                cli_main([subcmd, "--help"])
            self.assertEqual(ex.exception.code, 0)
            self.assertFalse(err_s.getvalue())
            self.assertIn(f"superphylo {subcmd}", out_s.getvalue())

    def test_default_config_and_p25_schedule(self):
        cfg = RunConfig(output_dir=Path("out"), tools=ToolPaths())
        reps = [asdict(rep) for rep in stratified_replicates(cfg.replicates)]
        self.assertEqual(len(reps), 25)
        self.assertEqual(reps[0], {"name": "none_0", "perm": "none", "perturb": 0})
        self.assertEqual(reps[-1], {"name": "bca_6", "perm": "bca", "perturb": 6})
        self.assertEqual(cfg.msa_mode, "super5")
        self.assertEqual(cfg.alphabet, "auto")
        self.assertEqual(cfg.sanitize_ids, "auto")
        self.assertFalse(cfg.dedup)
        self.assertEqual(cfg.max_gap_fraction, 0.90)
        self.assertEqual(cfg.tree_engine, "superfasttree")
        self.assertEqual(cfg.tree_model, "auto")
        self.assertTrue(cfg.tree_gamma)
        self.assertTrue(cfg.double_precision)
        self.assertEqual(cfg.collapse_exact, 1)
        self.assertEqual(cfg.collapse_proj, 0.20)
        self.assertFalse(cfg.strict_binary)
        self.assertFalse(cfg.refit_branch_lengths)
        import inspect
        defaults = inspect.signature(run_diagnostics).parameters
        expected_diag = {
            "mid_frac": 0.01, "deep_frac": 0.05, "sh_red": 0.95,
            "ebc_red": 0.20, "ebc_green": 0.90, "sh_gold": 0.90,
        }
        for key, value in expected_diag.items():
            self.assertEqual(defaults[key].default, value)
        self.assertIn("double tbe_max_frac = 0.05;", (REPO_ROOT / "cpp/superphylo_diag.cpp").read_text())

    def _dry_run(self, *args):
        stdout, stderr = io.StringIO(), io.StringIO()
        with patch("subprocess.Popen") as start, redirect_stdout(stdout), redirect_stderr(stderr):
            code = cli_main(["run", "--dry-run", *map(str, args)])
        start.assert_not_called()
        self.assertEqual(code, 0, stderr.getvalue())
        self.assertFalse(stderr.getvalue())
        plan = json.loads(stdout.getvalue())
        self.assertTrue(plan["dry_run"])
        self.assertEqual(plan["n_replicates"], len(plan["replicates"]))
        self.assertEqual(plan["tools"].keys(), plan["probes"].keys())
        for name, path in plan["tools"].items():
            self.assertEqual(plan["probes"][name]["path"], path)
            self.assertIsNone(plan["probes"][name]["gpu"])
            self.assertIsNone(plan["probes"][name]["version"])
        return plan

    def test_fasta_dry_run_and_workflow_defaults(self):
        expected_reps = [asdict(rep) for rep in stratified_replicates(25)]
        fasta = REPO_ROOT / "examples/toy_20seq/seqs.fa"
        with tempfile.TemporaryDirectory() as td:
            dest = Path(td) / "unused"
            plan = self._dry_run("-i", fasta, "-o", dest, "--workers", 3, "-t", 2)
            self.assertEqual(plan["input_fasta"], str(fasta.resolve()))
            self.assertEqual(plan["output_dir"], str(dest.resolve()))
            self.assertEqual(plan["stages"], ["qc", "align", "trim", "tree", "supermre", "analyze"])
            self.assertEqual(plan["msa_mode"], "super5")
            self.assertEqual(plan["alphabet"], "auto")
            self.assertEqual(plan["replicates"], expected_reps)
            self.assertEqual(plan["sanitize_ids"], "auto")
            self.assertFalse(plan["dedup"])
            self.assertEqual(plan["max_gap_fraction"], 0.90)
            self.assertEqual(plan["collapse_exact"], 1)
            self.assertEqual(plan["collapse_proj"], 0.20)
            self.assertFalse(plan["strict_binary"])
            self.assertFalse(plan["refit_branch_lengths"])
            self.assertEqual(plan["tree_engine"], "superfasttree")
            self.assertEqual(plan["tree_model"], "auto")
            self.assertTrue(plan["tree_gamma"])
            self.assertTrue(plan["double_precision"])
            self.assertEqual(plan["worker_threads_total"], 6)
            self.assertEqual(plan["effective_workers"], 3)
            self.assertEqual(plan["requested_device"], "cpu")
            self.assertEqual(plan["effective_device"], "cpu")
            gpu_plan = self._dry_run("-i", fasta, "-o", dest, "-gpu")
            self.assertEqual(gpu_plan["requested_device"], "gpu")
            self.assertEqual(gpu_plan["effective_device"], "gpu")
            gpu_plan2 = self._dry_run("-i", fasta, "-o", dest, "--gpu")
            self.assertEqual(gpu_plan2["requested_device"], "gpu")
            self.assertEqual(gpu_plan2["effective_device"], "gpu")
            short = self._dry_run("-i", fasta, "-o", dest, "--until", "align",
                                  "-k", 1, "--device", "cpu", "--workers", 4)
            self.assertEqual(short["stages"], ["qc", "align"])
            self.assertEqual(short["replicates"], expected_reps[:1])
            self.assertEqual(short["effective_device"], "cpu")
            self.assertEqual(short["effective_workers"], 1)
            self.assertTrue(plan["filter_columns"])
            passthrough = self._dry_run("-i", fasta, "-o", dest, "--until", "trim", "--max-gap", 1)
            self.assertEqual(passthrough["stages"], ["qc", "align", "trim"])
            self.assertFalse(passthrough["filter_columns"])
            self.assertFalse(dest.exists())

        with self.assertRaises(SystemExit) as exited, redirect_stdout(io.StringIO()) as help_text:
            build_parser().parse_args(["run", "--help"])
        self.assertEqual(exited.exception.code, 0)
        self.assertIn("--dry-run", help_text.getvalue())
        self.assertIn(f"balanced (K={len(expected_reps)}, default)", " ".join(help_text.getvalue().split()))

    def test_msa_dry_run_preserves_existing_output(self):
        with tempfile.TemporaryDirectory() as td:
            src, dest = Path(td) / "inputs", Path(td) / "existing"
            src.mkdir()
            dest.mkdir()
            (dest / "summary.json").write_bytes(b"prior summary")
            msa = b">A\nAC-\n>B\nAT-\n>C\nCA-\n>D\nCT-\n"
            (src / "b.faa.gz").write_bytes(gzip.compress(msa))
            (src / "a.aln").write_bytes(msa)
            (src / "ignore.txt").write_text("ignored")
            plan = self._dry_run("--msa", src, "-o", dest, "--gpus", "0,2,4", "-t", 4,
                                 "--force", "--until", "tree", "--max-gap", "1")
            paths = [str((src / name).resolve()) for name in ("a.aln", "b.faa.gz")]
            self.assertEqual(plan["msa_inputs"], paths)
            self.assertEqual(plan["replicates"], [{"name": "a", "msa": paths[0]}, {"name": "b", "msa": paths[1]}])
            self.assertEqual(plan["stages"], ["tree"])
            self.assertFalse(plan["filter_columns"])
            self.assertEqual(plan["effective_device"], "gpu")
            self.assertEqual(plan["effective_workers"], 2)
            self.assertEqual(plan["worker_threads_total"], 8)
            second = self._dry_run("--msa", paths[1], paths[0], "-o", dest, "--preset", "accurate")
            self.assertEqual(second["msa_inputs"], paths[::-1])
            self.assertEqual(second["stages"], ["trim", "tree", "supermre", "analyze"])
            self.assertTrue(second["refit_if_binary"])
            self.assertEqual(list(dest.iterdir()), [dest / "summary.json"])
            self.assertEqual((dest / "summary.json").read_bytes(), b"prior summary")

    def test_dry_run_rejects_invalid_arguments(self):
        with tempfile.TemporaryDirectory() as td, patch.dict(os.environ, {"SUPERPHYLO_DEBUG": "0"}):
            root = Path(td)
            src = root / "rep.afa"
            src.write_text(">A\nAC\n")
            for bad in (["-i", str(root / "missing")], ["--msa", str(src), "-k", "1"],
                        ["--msa", str(src), "--until", "align"], ["-i", str(src), "--max-gap", "nan"],
                        ["-i", str(src), "--device", "cpu", "--gpus", "0"],
                        ["-i", str(src), "--device", "cpu", "--gpu"],
                        ["-i", str(src), "--max-gap", "1.1"],
                        ["-i", str(src), "--alphabet", "protein", "--model", "gtr"]):
                with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
                    rc = cli_main(["run", "--dry-run", "-o", str(root / "unused"), *bad])
                self.assertEqual(rc, 1, bad)
                self.assertIn("superphylo: error:", stderr.getvalue())
                self.assertFalse(stdout.getvalue())
            self.assertFalse((root / "unused").exists())

    def test_cli_errors_and_quiet_analysis(self):
        with tempfile.TemporaryDirectory() as td, patch.dict(os.environ, {"SUPERPHYLO_DEBUG": "0"}):
            root = Path(td)
            target = root / "tree.nwk"
            target.write_text("((A,B),C,D);")
            for bad in (["--device", "cpu", "--gpus", "0"], ["--gpus", "0,0"],
                        ["--gpus", "0,,1"], ["--gpus", "-1"], ["--gpus", "1x"],
                        ["-k", "0"], ["-k", "-1"], ["-t", "0"], ["--workers", "0"]):
                err = io.StringIO()
                with redirect_stderr(err):
                    code = cli_main(["run", "-i", str(target), "-o", str(root), *bad])
                self.assertEqual(code, 1, bad)
                self.assertIn("superphylo: error:", err.getvalue())
                self.assertNotIn("Traceback", err.getvalue())
                self.assertFalse((root / "work").exists())
            with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
                for quiet in (True, False):
                    out, err = io.StringIO(), io.StringIO()
                    with redirect_stdout(out), redirect_stderr(err):
                        code = cli_main(["analyze", "--tree", str(target), "--json"] + (["-q"] if quiet else []))
                    self.assertEqual(code, 0, err.getvalue())
                    self.assertIn("topology", json.loads(out.getvalue()))
                    self.assertEqual(json.loads(out.getvalue())["support_kind"], "sh")
                    self.assertEqual(bool(err.getvalue()), not quiet)
                with redirect_stderr(io.StringIO()) as err:
                    self.assertEqual(cli_main(["analyze", "--tree", str(root / "missing"), "-q"]), 1)
                    self.assertIn("superphylo: error:", err.getvalue())
                self.assertFalse(Path("missing_analysis").exists())
                with patch("superphylo.cli._dispatch", side_effect=KeyboardInterrupt), redirect_stderr(io.StringIO()):
                    self.assertEqual(cli_main(["check"]), 130)

    def test_alphabet_and_execution_options(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            seq = root / "raw.fa"
            seq.write_text(">A\nACGTUNRYSWKMBDHV\n>B\nACGTACGTACGTNNNN\n>C\nACGTACGTACGTACGT\n>D\nACGTACGTACGTACGA\n")
            self.assertEqual(detect_msa_alphabet(seq), "nucleotide")
            self.assertEqual(run_input_qc(seq, root / "qc")["alphabet"], "nucleotide")
            args = ["run", "-i", str(seq), "-o", str(root), "--until", "qc", "--device", "cpu",
                    "--msa-mode", "align", "--alphabet", "protein", "-t", "2", "--workers", "3"]
            with redirect_stdout(io.StringIO()) as out, redirect_stderr(io.StringIO()):
                self.assertEqual(cli_main(args), 0)
            self.assertEqual(json.loads(out.getvalue())["alphabet"], "protein")
            cfg = json.loads((root / "work/run_config.json").read_text())
            self.assertEqual(cfg["tree_ext"], "AUTO")
            self.assertEqual(cfg["effective_device"], "cpu")
            self.assertEqual(cfg["effective_device"], cfg["requested_device"])
            self.assertEqual(cfg["worker_threads_total"], 6)
            spec = json.loads((root / "work/qc/qc.done.json").read_text())["spec"]["parameters"]
            self.assertEqual((spec["msa_mode"], spec["alphabet"]), ("align", "protein"))
            seq.write_text(">A\nMKWVHV\n")
            self.assertEqual(detect_msa_alphabet(seq), "protein")

    def test_native_args_help_and_taxonomy_length(self):
        tools = ToolPaths.discover()
        diag, mre = tools.superphylo_diag, tools.supermre
        if not diag or not mre:
            self.skipTest("Build both native tools first")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            tree, tax, details = root / "a.nwk", root / "t.tsv", root / "nested/details.tsv"
            tree.write_text("((A,B),C,D);")
            long_name = "Taxon_" + "a" * 720
            tax.write_text(f"leaf_id\tphylum\nA\t{long_name}\nB\t{long_name}\nC\tY\nD\tY\n")
            for binary, command in ((mre, "supermre"), (diag, "superphylo-diag")):
                proc = subprocess.run([binary], capture_output=True, text=True, timeout=10)
                self.assertGreater(proc.returncode, 0)
                self.assertFalse(proc.stdout)
                self.assertTrue(proc.stderr.startswith(f"{command}: error:"), proc.stderr)
                proc = subprocess.run([binary, "--help"], check=True, capture_output=True, text=True)
                self.assertIn("Usage:", proc.stdout)
                self.assertFalse(proc.stderr)
            for sub in ("diagnose", "taxonomy", "benchmark", "transfer-support", "trim"):
                for flag in ("-h", "--help"):
                    proc = subprocess.run([diag, sub, flag], check=True, capture_output=True, text=True)
                    self.assertIn(sub, proc.stdout)
            for cmd in ([diag, "diagnose", "--threads", "2x", "--tree", tree, "--replicates", tree],
                        [diag, "diagnose", "--tbe-max-edges", "-1", "--tree", tree, "--replicates", tree],
                        [diag, "taxonomy", "--tree", tree, "--tax", tax, "--min-size", "2a"],
                        [diag, "benchmark", "--tree", tree, "--truth", tree, "--mid-frac", "nan"],
                        [diag, "trim", "--max-gap", "1.1", "--in", tree, "--out", root / "trim"],
                        [mre, "--collapse-proj", "inf", root / "out", tree],
                        [mre, "--collapse-exact", "-1", root / "out", tree],
                        [mre, "--threads", "1bad", root / "out", tree]):
                proc = subprocess.run(cmd, capture_output=True, timeout=10)
                self.assertGreater(proc.returncode, 0, cmd)
                self.assertFalse(proc.stdout)
            proc = subprocess.run([diag, "taxonomy", "--tree", tree, "--tax", tax, "--col", "phylum",
                                   "--details", details], capture_output=True, text=True, check=True)
            self.assertIn(long_name, json.loads(proc.stdout)["per_taxon_f1"])
            with details.open() as fh:
                rows = list(csv.reader(fh, delimiter="\t"))
            self.assertIn(long_name, [row[0] for row in rows])
            self.assertTrue(all(len(row) == 13 for row in rows))
            subprocess.run([diag, "diagnose", "--tree", tree, "--replicates", tree,
                            "--out-dir", root / "diagnostics/sub"], capture_output=True, check=True)
            self.assertTrue((root / "diagnostics/sub/depth_summary.tsv").exists())

    def test_python_fallback_and_taxonomy_columns(self):
        with tempfile.TemporaryDirectory() as td, patch.object(ToolPaths, "discover", return_value=ToolPaths()):
            root = Path(td)
            tree, tax = root / "a.nwk", root / "t.tsv"
            tree.write_text("((A,B),C,D);")
            data = "A\tX\tM\nB\tX\tM\nC\tY\tN\nD\tY\tN\n"
            tax.write_text(data)
            multi = evaluate_taxonomy_multi_rank(tree, tax)
            self.assertEqual(set(multi["ranks"]), {"rank_1", "rank_2"})
            self.assertEqual(multi["ranks"]["rank_1"]["n_taxa"], 2)
            for result in (multi, evaluate_against_reference(tree, tree), run_diagnostics(tree, [tree])):
                self.assertEqual(result["backend"], "python")
                self.assertTrue(result["unavailable_metrics"])
            tax.write_text("leaf_id\ta/b\ta b\n" + data)
            with self.assertRaisesRegex(ValueError, "--tax-col"):
                evaluate_monophyly(tree, tax, col="absent")
            with self.assertRaisesRegex(ValueError, "--tax-col"):
                evaluate_taxonomy_multi_rank(tree, tax, tax_col="0")
            ranks = evaluate_taxonomy_multi_rank(tree, tax, out_dir=root)["ranks"]
            self.assertEqual(len({r["details_tsv"] for r in ranks.values()}), 2)

    def test_bounded_logs_and_native_json(self):
        for bad in ('unexpected\n{"ok": 1}', '[]', '{}\n{}'):
            with self.assertRaises(ValueError):
                parse_native_json(bad)
        with tempfile.TemporaryDirectory() as td:
            log = Path(td) / "worker.log"
            res = run_command([sys.executable, "-c", "import sys; sys.stderr.write('x'*100000)"],
                              log_file=log)
            self.assertLessEqual(len(res.stderr), 16384)
            self.assertGreater(log.stat().st_size, 100000)
            with self.assertRaisesRegex(RuntimeError, "--- stdout tail ---"):
                run_command([sys.executable, "-c", "print('bad'); raise SystemExit(2)"], log_file=log)

    @unittest.skipUnless(os.name == "posix", "Shell fixture")
    def test_zstd_prefix_and_full_read(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            zstd = root / "zstd"
            zstd.write_text("#!/bin/sh\nprintf '>A\\nACGT\\n>B\\nACGT\\n'\nexit 1\n")
            zstd.chmod(0o755)
            path = root / "input.zst"
            self.assertEqual(detect_msa_alphabet(path, zstd, max_seqs=1), "nucleotide")
            with self.assertRaisesRegex(RuntimeError, "decompression failed"):
                with open_text_stream(path, zstd_bin=zstd) as fh:
                    fh.read()

    def test_skip_trim_streams_and_cleans_staging(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            payload = b">A\nAC-G\n>B\nACTG\n"
            src = root / "pair.afa.gz"
            with gzip.open(src, "wb") as stream:
                stream.write(payload)
            cfg = RunConfig(output_dir=root, max_gap_fraction=1.0, tools=ToolPaths(),
                            use_shm=False, quiet=True)
            dst = root / "trim"
            with patch.object(Path, "read_bytes", side_effect=AssertionError("whole-file read")):
                result = run_msa_trimming([src], dst, cfg)
            self.assertEqual(result[0].read_bytes(), payload)
            self.assertEqual(list((dst / "_stage").iterdir()), [])
            cfg.force = True
            with patch("superphylo.runner.shutil.copyfileobj", side_effect=OSError(errno.ENOSPC, "full")):
                with self.assertRaisesRegex(RuntimeError, "--no-shm"):
                    run_msa_trimming([src], dst, cfg)
            self.assertEqual(list((dst / "_stage").iterdir()), [])
            self.assertEqual(result[0].read_bytes(), payload)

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
                    ">SG001|seqD:11-212\nMKTLMV\n>SG001|seqE:55-382\nMKKLMV\n"
                    ">SG001|seqC:12-210\nMKTLLV\n"  # exact duplicate of seqA
                )
            qc = run_input_qc(fa_gz, root / "qc", sanitize_ids="auto", dedup=True)
            self.assertEqual(qc["n_sequences"], 5)
            self.assertEqual(qc["n_unsafe_newick_ids"], 5)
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
            nt_fa.write_text(">s1\nACGTACGT\n>s2\nACGTTCGT\n>s3\nACGTTCGA\n>s4\nACGTTCGC\n", encoding="utf-8")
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
            meta_sb = json.loads(p.stdout.strip())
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
            # One of six replicates contains the target split, giving EBC = 1/6.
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
                dsum = json.loads(p.stdout.strip())
                self.assertEqual(dsum["n_leaves"], 10)
                self.assertEqual(dsum["n_replicates"], 6)
                self.assertGreater(dsum["tiers"]["deep"]["red_sh"], 0)
                self.assertTrue((diag_out / "edges_diagnostics.tsv").is_file())
                self.assertTrue((diag_out / "depth_summary.tsv").is_file())
                self.assertTrue((diag_out / "red_flags.tsv").is_file())
                self.assertTrue((diag_out / "rogue_taxa.tsv").is_file())
                # R1 has the highest transfer-hit count.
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
                tsum = json.loads(pt.stdout.strip())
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
                "#!/usr/bin/env bash\n"
                "if [ \"$1\" = --version ]; then echo 'SuperFastTree 1.0.0 (OpenMP, CUDA)'; exit 0; fi\n"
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
            with patch("superphylo.config.available_gpu_ids", return_value=["0", "1"]):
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

            # Without visible GPUs, --gpus / --gpu must cleanly fall back to CPU (no -ext CUDA)
            log_file.unlink()
            cfg_fb = RunConfig(
                output_dir=root / "out_fb",
                tree_engine="superfasttree",
                tree_model="auto",
                gpus="0,1",
                threads=4,
                force=True,
                tools=ToolPaths(superfasttree=mock_bin),
            )
            with patch("superphylo.config.available_gpu_ids", return_value=[]):
                self.assertEqual(cfg_fb.resolve_tree_device(probe=True), "cpu")
                run_tree_ensemble(msas[:1], root / "trees_fb", cfg_fb)
            fb_lines = log_file.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(fb_lines), 1)
            self.assertNotIn("-ext CUDA", fb_lines[0])
            self.assertIn("GPU=NONE", fb_lines[0])

    def test_end_to_end_analyze_report_and_itol(self) -> None:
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
            with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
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
                    "--itol",
                    "-o",
                    str(ana_out),
                ]
            )
            self.assertEqual(rc, 0)
            self.assertTrue((ana_out / "supplementary" / "summary.json").is_file())
            self.assertTrue((ana_out / "report.md").is_file())
            self.assertEqual([p.name for p in ana_out.iterdir() if p.is_file()], ["report.md"])
            self.assertTrue((ana_out / "supplementary" / "edges.tsv").is_file())
            self.assertTrue((ana_out / "visualization" / "annotated.nhx").is_file())
            self.assertTrue((ana_out / "visualization" / "itol" / "itol_traffic_light.txt").is_file())
            self.assertTrue((ana_out / "supplementary" / "convergence.tsv").is_file())
            self.assertFalse((ana_out / "supplementary" / "work_convergence").exists())
            report_txt = (ana_out / "report.md").read_text(encoding="utf-8")
            self.assertIn("# SuperPhylo Diagnostic Report", report_txt)
            self.assertIn("## Executive Summary", report_txt)
            self.assertIn("Top Mid/Deep Red-Flag Splits", report_txt)
            self.assertIn("Taxonomy & Novel Clades", report_txt)
            self.assertIn("iTOL Visualization Annotations", report_txt)
            itol_txt = (ana_out / "visualization" / "itol" / "itol_traffic_light.txt").read_text(encoding="utf-8")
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
            ["analyze", "--tree", "cons.nwk", "--truth", "true.nwk", "--tax", "tax.tsv", "--mid-frac", "0.01", "-q"]
        )
        self.assertEqual(args_ana.command, "analyze")
        self.assertAlmostEqual(args_ana.mid_frac, 0.01)
        self.assertTrue(args_ana.quiet)
        self.assertEqual(cli_main(["check"]), 0)

        env = _detect_environment()
        self.assertEqual(env["superphylo_version"], "1.0.0")
        self.assertIn("ready_core", env)
        self.assertIn("ready_end_to_end", env)
        self.assertIn("install_hints", env)

    def test_msa_gpu_flag_log_archive_and_error_surface(self) -> None:
        if os.name != "posix":
            self.skipTest("Mock executable shell script test runs on POSIX")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            mock_muscle = root / "mock_muscle.sh"
            call_log = root / "muscle_calls.log"
            mock_muscle.write_text(
                "#!/usr/bin/env bash\n"
                "if [ \"$1\" = --version ]; then echo 'SuperMUSCLE 1.0.0'; exit 0; fi\n"
                "if [ \"$1\" = -h ]; then echo '    -gpu (default: CPU only)'; exit 0; fi\n"
                f"out=''\nprev=''\n"
                f"for a in \"$@\"; do\n"
                f"  if [ \"$prev\" = '-output' ]; then out=\"$a\"; fi\n"
                f"  prev=\"$a\"\n"
                f"done\n"
                f"echo \"GPU=${{CUDA_VISIBLE_DEVICES:-NONE}} ARGS=$*\" >> \"{call_log}\"\n"
                f"echo 'mock muscle stderr banner' >&2\n"
                f"printf '>A\\nACGT\\n>B\\nACGA\\n' > \"$out\"\n",
                encoding="utf-8",
            )
            mock_muscle.chmod(mock_muscle.stat().st_mode | stat.S_IEXEC)

            fa = root / "in.fa"
            fa.write_text(">A\nACGT\n>B\nACGA\n", encoding="utf-8")
            reps = stratified_replicates(2)

            # 1. With --gpus 0,1 and visible GPUs -> must pass -gpu, set CUDA_VISIBLE_DEVICES, and archive log
            cfg_gpu = RunConfig(
                output_dir=root / "out_gpu",
                gpus="0,1",
                threads=4,
                quiet=True,
                tools=ToolPaths(supermuscle=mock_muscle),
            )
            with patch("superphylo.config.available_gpu_ids", return_value=["0", "1"]):
                msas_gpu = run_msa_ensemble(fa, root / "out_gpu" / "msa", reps, cfg_gpu)
            self.assertEqual(len(msas_gpu), 2)
            lines_gpu = call_log.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines_gpu), 2)
            self.assertTrue(all(" -gpu" in ln for ln in lines_gpu))
            self.assertTrue(any("GPU=0 " in ln or "GPU=1 " in ln for ln in lines_gpu))
            log_file = root / "out_gpu" / "work" / "logs" / "msa" / "none_0.log"
            self.assertTrue(log_file.is_file())
            self.assertIn("mock muscle stderr banner", log_file.read_text(encoding="utf-8"))

            # 1b. With --gpu and NO visible GPU -> falls back cleanly to CPU without -gpu
            call_log.unlink()
            cfg_fb = RunConfig(
                output_dir=root / "out_gpu_fb",
                requested_device="gpu",
                threads=4,
                quiet=True,
                tools=ToolPaths(supermuscle=mock_muscle),
            )
            with patch("superphylo.config.available_gpu_ids", return_value=[]):
                self.assertEqual(cfg_fb.resolve_msa_device(probe=True), "cpu")
                self.assertTrue(cfg_fb.gpu_fallback_reasons())
                run_msa_ensemble(fa, root / "out_gpu_fb" / "msa", reps[:1], cfg_fb)
            lines_fb = call_log.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines_fb), 1)
            self.assertNotIn(" -gpu", lines_fb[0])

            # 2. CPU-only mode -> must NOT pass -gpu
            call_log.unlink()
            cfg_cpu = RunConfig(
                output_dir=root / "out_cpu",
                tree_ext="AVX2",
                gpus=None,
                threads=4,
                quiet=True,
                tools=ToolPaths(supermuscle=mock_muscle),
            )
            run_msa_ensemble(fa, root / "out_cpu" / "msa", reps[:1], cfg_cpu)
            lines_cpu = call_log.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines_cpu), 1)
            self.assertNotIn(" -gpu", lines_cpu[0])

            for mode, alphabet, override in (("super5", "nucleotide", "-nt"),
                                             ("super5", "protein", "-amino"),
                                             ("align", "protein", None)):
                cfg_cpu.alphabet = alphabet
                cfg_cpu.msa_mode = mode
                run_msa_ensemble(fa, root / "out_cpu" / "msa", reps[:1], cfg_cpu)
                args = call_log.read_text().splitlines()[-1].split("ARGS=")[1].split()
                self.assertEqual(args[0], "-" + mode)
                self.assertEqual(set(args) & {"-nt", "-amino"}, {override} if override else set())

            # 3. Failing command surfaces stderr tail inside RuntimeError
            fail_sh = root / "fail.sh"
            fail_sh.write_text("#!/usr/bin/env bash\necho 'FATAL_MOCK_ENGINE_ERR' >&2\nexit 7\n", encoding="utf-8")
            fail_sh.chmod(fail_sh.stat().st_mode | stat.S_IEXEC)
            fail_log = root / "fail.log"
            with self.assertRaises(RuntimeError) as ctx:
                run_command([str(fail_sh)], check=True, log_file=fail_log)
            self.assertIn("FATAL_MOCK_ENGINE_ERR", str(ctx.exception))
            self.assertTrue(fail_log.is_file())

    def test_qc_refuses_ambiguous_inputs_and_restores_cached_membership(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa = root / "input.fa"
            good = ">a:1\nAAAT\n>b\nAAAG\n>c\nAAAC\n>d\nAAAA\n"
            for tail, error in ((">a:1\nAACC\n", "a:1"), (">\nAAAA\n", "header"),
                                (">e\n", "all-gap"), (">e\n--..\n", "all-gap")):
                fa.write_text(good + tail)
                with self.assertRaisesRegex(ValueError, error):
                    run_input_qc(fa, root, dedup=True)
            fa.write_text(good.replace("AAAT", "AAAA"))
            with self.assertRaisesRegex(ValueError, "4 unique"):
                run_input_qc(fa, root, dedup=True)
            fa.write_text(good + ">e\nAAAT\n")
            first = run_input_qc(fa, root, dedup=True)
            self.assertEqual(first, run_input_qc(fa, root, dedup=True))
            self.assertEqual(first["n_dedup_dropped"], 1)
            membership = Path(first["dedup_map_tsv"])
            membership.write_text("broken")
            run_input_qc(fa, root, dedup=True)
            self.assertIn("SP0000001\te", membership.read_text())
            fa.write_text(good + ">e\nACAT\n")
            self.assertEqual(run_input_qc(fa, root, dedup=True)["n_dedup_dropped"], 0)

    def test_model_allowlist_and_msa_stopping_points(self):
        self.assertEqual(build_model_flags("jtt", "protein"), [])
        for model, alphabet in (("gtr", "protein"), ("wag", "nucleotide"), ("guess", "protein")):
            with self.assertRaises(ValueError):
                build_model_flags(model, alphabet)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            a, b = root / "a", root / "b"
            a.mkdir()
            b.mkdir()
            msa = ">A\nAC-\n>B\nAT-\n>C\nCA-\n>D\nCT-\n"
            (a / "rep.aln").write_text(msa)
            (a / "other.txt.gz").write_text("ignored")
            (b / "rep.faa.gz").write_bytes(gzip.compress(msa.encode()))
            cfg = RunConfig(output_dir=root / "out", msa_inputs=[a, b], until="trim", tools=ToolPaths())
            with self.assertRaisesRegex(ValueError, "rep.aln.*rep.faa.gz"):
                run_pipeline(cfg)
            (a / "empty.fna").touch()
            cfg.msa_inputs = [a]
            with self.assertRaisesRegex(ValueError, "empty"):
                run_pipeline(cfg)
            (a / "empty.fna").unlink()
            for cfg.until in ("qc", "align"):
                with self.assertRaisesRegex(ValueError, "--until"):
                    run_pipeline(cfg)
            cfg.until = "trim"
            result = run_pipeline(cfg)
            self.assertEqual(result["n_replicates"], 1)
            self.assertNotIn("-", Path(result["trimmed_files"][0]).read_text())
            cfg.max_gap_fraction = 1.0
            result = run_pipeline(cfg)
            self.assertEqual(result["trimmed_files"], [str((a / "rep.aln").resolve())])
            config = json.loads((cfg.output_dir / "work/run_config.json").read_text())
            self.assertEqual(config["msa_inputs"], result["trimmed_files"])
            self.assertFalse((cfg.output_dir / "work/trees").exists())

    def test_newick_validation_and_native_output_errors(self):
        tools = ToolPaths.discover()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            ref, other = root / "ref.nwk", root / "other.nwk"
            ref.write_text("((A,B),C,D);")
            other.write_text("(('A,one','B''two'),C,D);")
            self.assertEqual(set(build_leaf_hash_map(other)[0]), {"A,one", "B'two", "C", "D"})
            for bad in ("((A,B),B,D);", "(A,B,C);", "(A,B,C,D", "(A,B,,C,D);",
                        "(A,B,C,D));", "((A,B),C,D;", "(A,B,C,D:);", "(A,B,C,D);;"):
                other.write_text(bad)
                with self.assertRaises(ValueError):
                    normalized_rf(ref, other)
                commands = []
                if tools.supermre:
                    commands.append([tools.supermre, root / "out", ref, other])
                if tools.superphylo_diag:
                    commands.append([tools.superphylo_diag, "diagnose", "--tree", ref, "--replicates", other])
                for cmd in commands:
                    result = subprocess.run(cmd, capture_output=True, timeout=10)
                    self.assertGreater(result.returncode, 0, bad)
                    self.assertFalse(result.stdout)
            for dest in [ref] + ([Path("/dev/full")] if Path("/dev/full").exists() else []):
                if tools.supermre:
                    self.assertGreater(subprocess.run([tools.supermre, dest, ref], capture_output=True).returncode, 0)
                if tools.superphylo_diag:
                    cmd = [tools.superphylo_diag, "transfer-support", "--topology", ref, "--support", ref, "--out", dest]
                    self.assertGreater(subprocess.run(cmd, capture_output=True).returncode, 0)
                self.assertEqual(ref.read_text(), "((A,B),C,D);")

    def test_refit_rejects_topology_or_support_changes(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cons, out = root / "cons.nwk", root / "out.nwk"
            cons.write_text("(A,B,C,D);")
            args = (cons, root / "in.afa", out)
            with patch("superphylo.consensus.run_command") as command:
                skipped = refit_branch_lengths(*args, tree_bin=Path("unused"))
                self.assertEqual(skipped["status"], "skipped")
                self.assertIn("--strict-binary", skipped["reason"])
                command.assert_not_called()
            self.assertFalse(out.exists())
            cons.write_text("((A,B)0.8,C,D);")

            def emulate(cmd, **kwargs):
                self.assertEqual(kwargs["log_file"], root / "logs/refit.log")
                Path(cmd[cmd.index("-out") + 1]).write_text(candidate)
                return CommandResult(0, 0.01, "", "")

            with patch("superphylo.consensus.run_command", side_effect=emulate):
                for candidate in ("((A,C),B,D);", "((A,B),C,E);", "((A,B),C,D,E);"):
                    with self.assertRaisesRegex(RuntimeError, "topology|leaf count"):
                        refit_branch_lengths(*args, tree_bin=Path("mock"))
                candidate = "(A,B,(C,D));"
                with patch("superphylo.consensus.transfer_supports",
                           return_value={"matched_supports": 0, "internal_nodes": 1}):
                    with self.assertRaisesRegex(RuntimeError, "Incomplete support"):
                        refit_branch_lengths(*args, tree_bin=Path("mock"))
                with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
                    result = refit_branch_lengths(*args, tree_bin=Path("mock"))
                self.assertEqual(result["normalized_rf"], 0.0)
                self.assertEqual(result["matched_supports"], 1)
                self.assertIn("0.8", out.read_text())

    def test_support_kinds_and_report_thresholds(self):
        native = ToolPaths.discover().superphylo_diag
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            target, other = root / "ref.nwk", root / "alternative.nwk"
            target.write_text("((A,B)1,C,D);")
            other.write_text("((A,C),B,D);")
            for binary in ([None, native] if native else [None]):
                for kind in ("sh", "ebc", "bootstrap", "unknown"):
                    with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
                        result = run_diagnostics(target, [target], root, support_kind=kind, diag_bin=binary)
                        conflict = run_diagnostics(target, [other], root, support_kind=kind, diag_bin=binary,
                                                   mid_frac=.03, deep_frac=.08, ebc_green=.81,
                                                   sh_red=.93, ebc_red=.22, sh_gold=.88)
                    self.assertEqual(result["support_kind"], kind)
                    self.assertEqual(result["tiers"]["deep"]["gold"], int(kind == "sh"))
                    self.assertEqual(conflict["tiers"]["deep"]["red_sh"], int(kind == "sh"))
                    with (root / "edges_diagnostics.tsv").open() as f:
                        row = next(csv.DictReader(f, delimiter="\t"))
                    self.assertEqual(float(row["sh_support"]), 1 if kind == "sh" else -1)
                    paths = export_itol_annotations(root, root / "itol", n_leaves=4)
                    self.assertIn(f"support_kind={kind}", Path(paths["traffic_light"]).read_text())
                    summary = {"diagnostics": conflict, "taxonomy": {"shattered_cut": .73}}
                    report = generate_markdown_report(summary, root / "report.md").read_text()
                    for item in ("3%", "8%", "81%", "22%", "73%", kind):
                        self.assertIn(item, report)
                    if kind == "sh":
                        self.assertIn("93%", report)
                        self.assertIn("88%", report)
                    self.assertNotIn("98.4%", report)
            for params, label in (({"mid_frac": .027, "deep_frac": .063}, "2.7% and 6.3%"),
                                  ({"mid_cut": 2, "deep_cut": 3}, "2 and 3 leaves")):
                bench = evaluate_against_reference(target, other, **params)
                report = generate_markdown_report({"benchmark": bench}, root / "report.md").read_text()
                self.assertIn(label, report)
            args = build_parser().parse_args(["analyze", "--tree", str(target), "--support-kind", "ebc"])
            self.assertEqual(args.support_kind, "ebc")

    @unittest.skipUnless(os.name == "posix", "POSIX executable probes")
    def test_probes_override_and_strict_readiness(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            def executable(name, text):
                path = root / name
                path.write_text(f"#!/bin/sh\necho '{text}'\n")
                path.chmod(0o755)
                return path

            tools = ToolPaths(supermuscle=executable("muscle", "MUSCLE 3.8.31"),
                              veryfasttree=executable("vft", "VeryFastTree 4.0.5"),
                              supermre=executable("mre", "supermre 1.0.0"),
                              superphylo_diag=executable("diag", "superphylo-diag 1.0.0"))
            with self.assertRaisesRegex(RuntimeError, "Expected supermuscle"):
                tools.require("supermuscle")
            tools.supermuscle = executable("cpu", "SuperMUSCLE 1.0.0 CPU_ONLY")
            with self.assertRaisesRegex(RuntimeError, "CUDA"):
                tools.require("supermuscle", gpu=True)
            with patch.object(ToolPaths, "discover", return_value=tools):
                self.assertFalse(_detect_environment()["ready_end_to_end"])
                self.assertEqual(cli_main(["check", "--strict"]), 1)
                self.assertEqual(cli_main(["check", "--strict", "--engine", "veryfasttree"]), 0)
            for override in (root / "missing", tools.supermuscle):
                if override.exists():
                    override.chmod(0o644)
                with patch.dict(os.environ, SUPERPHYLO_SUPERMUSCLE=str(override)):
                    discovered = ToolPaths.discover()
                    self.assertIsNone(discovered.supermuscle)
                    self.assertIn("SUPERPHYLO_SUPERMUSCLE", discovered.errors["supermuscle"])

    @unittest.skipUnless(os.name == "posix", "POSIX engine stubs")
    def test_pipeline_lineage_sanitized_ids_and_dedup(self):
        tools = ToolPaths.discover()
        if not tools.supermre or not tools.superphylo_diag:
            self.skipTest("Build the native consensus and diagnostic tools first")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa, tax, out = root / "input.fa", root / "tax.tsv", root / "out"
            fa.write_text(">a:1\nAAAT\n>b:2\nAAAG\n>c:3\nAAAC\n>d:4\nAAAA\n>duplicate\nAAAT\n")
            tax.write_text("leaf_id\tfamily\na:1\tX\nb:2\tX\nc:3\tY\nd:4\tY\n")
            calls = root / "calls"
            tools.supermuscle = root / "msa"
            tools.superfasttree = root / "sft"
            tools.supermuscle.write_text(
                "#!/bin/sh\ncase $1 in --version|-h) echo 'SuperMUSCLE 1.0.0 CPU_ONLY'; exit 0;; esac\n"
                f"echo msa >> '{calls}'\ncp \"$2\" \"$4\"\n"
            )
            tools.superfasttree.write_text(
                "#!/bin/sh\ncase $1 in --version) echo 'SuperFastTree 1.0.0'; exit 0;; esac\n"
                f"echo tree >> '{calls}'\n"
                "while [ \"$1\" != '-out' ]; do shift; done\n"
                "echo '((SP0000001,SP0000002)0.97,SP0000003,SP0000004);' > \"$2\"\n"
            )
            for path in (tools.supermuscle, tools.superfasttree):
                path.chmod(0o755)
            cfg = RunConfig(input_fasta=fa, output_dir=out, tools=tools, taxonomy_path=tax,
                            dedup=True, replicates=2, strict_binary=True, threads=1,
                            export_itol=True, export_single_tree=True)
            first = run_pipeline(cfg)
            self.assertEqual([first[k] for k in ("input_sequences", "representative_sequences",
                                                "duplicate_sequences_removed", "output_tree_leaves", "leaf_set")],
                             [5, 4, 1, 4, "representatives"])
            self.assertEqual(first["taxonomy"]["ranks"]["family"]["n_replicates"], 2)
            self.assertEqual(first["support_kind"], "ebc")
            self.assertEqual(first["diagnostics_consensus"]["support_kind"], "ebc")
            self.assertEqual(first["diagnostics_single_tree"]["support_kind"], "sh")
            self.assertEqual(set(build_leaf_hash_map(out / "superphylo.nwk")[0]), {"a:1", "b:2", "c:3", "d:4"})
            # Root must contain ONLY the primary tree + report.md (all secondary outputs in visualization/ & supplementary/)
            self.assertEqual(sorted(p.name for p in out.iterdir() if p.is_file()), ["report.md", "superphylo.nwk"])
            single_nwk = out / "supplementary" / "single_tree.nwk"
            self.assertTrue(single_nwk.is_file())
            self.assertEqual(set(build_leaf_hash_map(single_nwk)[0]), {"a:1", "b:2", "c:3", "d:4"})
            edges_txt = (out / "supplementary" / "edges.tsv").read_text()
            self.assertNotIn("SP000", edges_txt)
            self.assertRegex(edges_txt, r"[abcd]:[1234]")
            # Empty tables (0 red flags, 0 rogues) and temp lists must NOT be written
            self.assertFalse((out / "supplementary" / "red_flags.tsv").exists())
            self.assertFalse((out / "supplementary" / "rogue_taxa.tsv").exists())
            self.assertFalse(list((out / "supplementary").rglob("replicates.list")))
            for path in (out / "visualization" / "itol").glob("*.txt"):
                self.assertNotIn("SP000", path.read_text())
                self.assertRegex(path.read_text(), r"[abcd]:[1234]")
            with (out / "supplementary/taxonomy/taxonomy_family.tsv").open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
                self.assertEqual(len(rows), 2)
                for row in rows:
                    self.assertEqual(float(row["ensemble_mono_rate"]), 100)
                    self.assertEqual(float(row["ensemble_mean_f1"]), 100)
            self.assertFalse(list((out / "work/msa/raw").glob("*.afa")))
            self.assertEqual(run_pipeline(cfg)["duplicate_sequences_removed"], 1)
            self.assertEqual(calls.read_text().splitlines(), ["msa", "msa", "tree", "tree"])
            cfg.tree_model = "jc"
            run_pipeline(cfg)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 4)
            self.assertEqual(calls.read_text().splitlines().count("msa"), 2)
            (out / "work/msa/trimmed/none_0.afa").unlink()
            run_pipeline(cfg)
            self.assertEqual(len(calls.read_text().splitlines()), 6)
            (out / "work/trees/none_1.nwk").write_text("corrupt")
            run_pipeline(cfg)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 5)
            fa.write_text(fa.read_text().replace("AAAC", "ACAC"))
            run_pipeline(cfg)
            self.assertEqual(calls.read_text().splitlines().count("msa"), 4)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 7)
            for dirname in ("visualization", "supplementary"):
                (out / dirname / "stale").write_text("old output")
            cfg.force = True
            run_pipeline(cfg)
            for dirname in ("visualization", "supplementary"):
                self.assertFalse((out / dirname / "stale").exists())

    def test_release_files_and_versions(self):
        for rel in (".github/workflows/ci.yml", "CONTRIBUTING.md", "CHANGELOG.md",
                    "docs/INSTALLATION.md", "docs/USER_GUIDE.md", "docs/CLI_REFERENCE.md",
                    "docs/DIAGNOSTICS.md", "docs/ARCHITECTURE.md", "docs/TROUBLESHOOTING.md",
                    "examples/toy_20seq/seqs.fa", "examples/toy_20seq/taxonomy.tsv",
                    "examples/toy_20seq/truth.nwk", "examples/toy_20seq/README.md",
                    "docs/README.md", "cpp/checked_io.h", "tests/verify_release.sh", "LICENSE", "CITATION.cff"):
            self.assertTrue((REPO_ROOT / rel).is_file(), rel)
        for rel in ("pyproject.toml", "README.md", "CHANGELOG.md"):
            self.assertIn(__version__, (REPO_ROOT / rel).read_text(encoding="utf-8"))
        for rel in ("LICENSE", "pyproject.toml", "README.md", "CONTRIBUTING.md"):
            self.assertIn("GPL-3.0-or-later", (REPO_ROOT / rel).read_text(encoding="utf-8"))
        self.assertIn("install: $(TARGETS)", (REPO_ROOT / "Makefile").read_text())

    def test_unified_versions_and_bundled_toy_demo(self) -> None:
        self.assertEqual(__version__, "1.0.0")
        tools = ToolPaths.discover()
        if tools.supermre is not None:
            p = subprocess.run([str(tools.supermre), "--version"], capture_output=True, text=True, check=True)
            self.assertEqual(p.stdout.splitlines(), ["supermre 1.0.0"])
            self.assertFalse(p.stderr)
        if tools.superphylo_diag is not None:
            p = subprocess.run([str(tools.superphylo_diag), "--version"], capture_output=True, text=True, check=True)
            self.assertEqual(p.stdout.splitlines(), ["superphylo-diag 1.0.0"])
            self.assertFalse(p.stderr)

        toy_dir = REPO_ROOT / "examples" / "toy_20seq"
        rep_files = sorted((toy_dir / "trees").glob("rep_*.nwk"))
        self.assertEqual(len(rep_files), 6)
        truth = toy_dir / "truth.nwk"
        tax = toy_dir / "taxonomy.tsv"

        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td) / "toy_out"
            if tools.supermre is not None:
                cons = Path(td) / "toy_cons.nwk"
                edge_tsv = Path(td) / "toy_edges.tsv"
                meta = build_consensus(rep_files, cons, supermre_bin=tools.supermre, edge_table=edge_tsv)
                self.assertEqual(meta["n_leaves"], 20)
                self.assertTrue(edge_tsv.is_file())
                # Compare the consensus and first replicate against the toy reference tree.
                self.assertLess(normalized_rf(cons, truth), normalized_rf(rep_files[0], truth))

            rc = cli_main(
                [
                    "analyze",
                    "--tree",
                    str(rep_files[0]),
                    "--replicates",
                    *[str(p) for p in rep_files],
                    "--tax",
                    str(tax),
                    "--truth",
                    str(truth),
                    "--convergence",
                    "--itol",
                    "--quiet",
                    "-o",
                    str(out_dir),
                ]
            )
            self.assertEqual(rc, 0)
            summary = json.loads((out_dir / "supplementary" / "summary.json").read_text(encoding="utf-8"))
            self.assertGreater(summary["diagnostics"]["tiers"]["deep"]["red_sh"], 0)
            self.assertIn("phylum", summary["taxonomy"]["ranks"])
            self.assertIn("class", summary["taxonomy"]["ranks"])
            self.assertTrue((out_dir / "report.md").is_file())
            self.assertTrue((out_dir / "visualization" / "annotated.nhx").is_file())
            self.assertTrue((out_dir / "visualization" / "itol" / "itol_traffic_light.txt").is_file())
            self.assertTrue((out_dir / "supplementary" / "convergence.tsv").is_file())
            rogue_lines = (out_dir / "supplementary" / "rogue_taxa.tsv").read_text(encoding="utf-8").splitlines()
            self.assertGreaterEqual(len(rogue_lines), 2)
            self.assertEqual(rogue_lines[1].split("\t")[1], "T20", f"Expected T20 #1 rogue, got: {rogue_lines[1]}")

    def test_supermre_out_flag_overwrite_guard_and_median_branch_lengths(self) -> None:
        binary = ToolPaths.discover().supermre
        if binary is None:
            self.skipTest("bin/supermre not built")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t1, t2, t3 = root / "t1.nwk", root / "t2.nwk", root / "t3.nwk"
            t1.write_text("((A:0.1,B:0.2)0.95:0.3,(C:0.4,(D:0.5,E:0.6)0.9:0.7)0.9:0.8);\n", encoding="utf-8")
            t2.write_text("((A:0.1,B:0.2)0.95:0.3,(C:0.4,(D:0.5,E:0.6)0.9:0.7)0.9:0.8);\n", encoding="utf-8")
            t3.write_text("((A:0.3,B:0.2)0.95:0.5,(C:0.4,(D:0.5,E:0.6)0.9:0.7)0.9:0.8);\n", encoding="utf-8")

            # 1. Wildcard-style mistake `supermre t1 t2 t3` must NOT overwrite existing Newick t1
            orig_t1 = t1.read_text(encoding="utf-8")
            guard = subprocess.run([str(binary), str(t1), str(t2), str(t3)], capture_output=True, text=True)
            self.assertNotEqual(guard.returncode, 0)
            self.assertIn("Refusing to overwrite", guard.stderr)
            self.assertEqual(t1.read_text(encoding="utf-8"), orig_t1)

            # 2. Safe -o output emits median branch lengths + --binary-out
            out_nwk = root / "cons.nwk"
            bin_nwk = root / "cons_bin.nwk"
            p = subprocess.run(
                [str(binary), "-o", str(out_nwk), "--binary-out", str(bin_nwk), str(t1), str(t2), str(t3)],
                capture_output=True, text=True, check=True,
            )
            meta = json.loads(p.stdout.strip())
            self.assertTrue(meta["has_branch_lengths"])
            self.assertIn(":0.1", out_nwk.read_text(encoding="utf-8"))
            self.assertTrue(inspect_tree(bin_nwk)["is_strictly_binary"])

            # 3. --no-branch-lengths suppresses lengths
            out_nobl = root / "cons_nobl.nwk"
            p2 = subprocess.run(
                [str(binary), "--no-branch-lengths", "-o", str(out_nobl), str(t1), str(t2), str(t3)],
                capture_output=True, text=True, check=True,
            )
            self.assertFalse(json.loads(p2.stdout.strip())["has_branch_lengths"])
            self.assertNotIn(":", out_nobl.read_text(encoding="utf-8"))

    def test_refit_with_proj20_polytomy_collapse(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cons_poly = root / "cons_poly.nwk"
            cons_bin = root / "cons_bin.nwk"
            msa = root / "trim.afa"
            out = root / "refit.nwk"
            msa.write_text(">A\nACGT\n>B\nACGA\n>C\nTCGT\n>D\nTCGA\n>E\nTTGA\n", encoding="utf-8")
            # Consensus has 1 split (A,B) and a 4-way polytomy; pre-collapse binary has extra split (D,E).
            cons_poly.write_text("((A,B)0.8,C,D,E);\n", encoding="utf-8")
            cons_bin.write_text("((A,B)0.8,C,(D,E)0.04);\n", encoding="utf-8")

            def emulate(cmd, **kwargs):
                self.assertIn(str(cons_bin), cmd)
                Path(cmd[cmd.index("-out") + 1]).write_text(
                    "((A:0.11,B:0.12):0.25,C:0.31,(D:0.14,E:0.15):0.02);\n",
                    encoding="utf-8",
                )
                return CommandResult(0, 0.05, "", "")

            with patch("superphylo.consensus.run_command", side_effect=emulate):
                res = refit_branch_lengths(cons_poly, msa, out, tree_bin=Path("mock"), binary_nwk=cons_bin)
            self.assertEqual(res["status"], "completed")
            self.assertEqual(res["refit_mode"], "binary_then_collapse")
            self.assertEqual(res["collapsed_edges"], 1)
            self.assertEqual(res["matched_supports"], 1)
            self.assertEqual(res["internal_nodes"], 1)
            self.assertAlmostEqual(normalized_rf(cons_poly, out), 0.0)
            txt = out.read_text(encoding="utf-8")
            self.assertIn("0.8:0.25", txt)
            self.assertIn("D:0.14", txt)
            self.assertFalse(inspect_tree(out)["is_strictly_binary"])

    def test_restore_duplicates_and_outgroup_rooting(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            tree = root / "tree.nwk"
            tree.write_text("((A:0.1,B:0.2)0.9:0.3,(C:0.4,D:0.5)0.8:0.6,E:0.7);\n", encoding="utf-8")

            # 1. Single-leaf & multi-leaf outgroup rooting preserve unrooted splits
            rooted1 = root / "rooted1.nwk"
            r1 = root_tree_on_outgroup(tree, ["E"], rooted1)
            self.assertTrue(r1["rooted"])
            self.assertAlmostEqual(normalized_rf(tree, rooted1), 0.0)
            self.assertTrue(rooted1.read_text(encoding="utf-8").startswith("(E:0.35,"))

            rooted2 = root / "rooted2.nwk"
            r2 = root_tree_on_outgroup(tree, ["C", "D"], rooted2)
            self.assertEqual(r2["outgroup_size"], 2)
            self.assertAlmostEqual(normalized_rf(tree, rooted2), 0.0)
            self.assertIn("0.8:0.3", rooted2.read_text(encoding="utf-8"))

            with self.assertRaisesRegex(ValueError, "not monophyletic"):
                root_tree_on_outgroup(tree, ["A", "C"], root / "bad_og.nwk")
            with self.assertRaisesRegex(ValueError, "not found"):
                root_tree_on_outgroup(tree, ["Z"], root / "missing_og.nwk")

            # 2. Restore duplicate sequences as zero-length sister tips
            dm = root / "dedup_map.tsv"
            dm.write_text(
                "representative_id\tmember_orig_id\n"
                "A\tA\nA\tA_dup1\nA\tA_dup2\nB\tB\n",
                encoding="utf-8",
            )
            restored = root / "restored.nwk"
            n_rest = restore_duplicate_leaves(rooted1, dm, restored)
            self.assertEqual(n_rest, 2)
            self.assertEqual(inspect_tree(restored)["n_leaves"], 7)
            rtxt = restored.read_text(encoding="utf-8")
            self.assertIn("(A:0,A_dup1:0,A_dup2:0):0.1", rtxt)

    def test_auto_device_gpu_msa_and_worker_thread_budget(self) -> None:
        if os.name != "posix":
            self.skipTest("Mock executable shell script test runs on POSIX")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            mock_muscle = root / "mock_muscle.sh"
            call_log = root / "calls.log"
            mock_muscle.write_text(
                "#!/usr/bin/env bash\n"
                "if [ \"$1\" = --version ]; then echo 'SuperMUSCLE 1.0.0'; exit 0; fi\n"
                "if [ \"$1\" = -h ]; then echo '    -gpu (default: CPU only)'; exit 0; fi\n"
                f"out=''\nprev=''\n"
                f"for a in \"$@\"; do if [ \"$prev\" = '-output' ]; then out=\"$a\"; fi; prev=\"$a\"; done\n"
                f"echo \"$*\" >> \"{call_log}\"\n"
                f"printf '>A\\nACGT\\n>B\\nACGA\\n>C\\nTCGT\\n>D\\nTCGA\\n' > \"$out\"\n",
                encoding="utf-8",
            )
            mock_muscle.chmod(mock_muscle.stat().st_mode | stat.S_IEXEC)
            fa = root / "in.fa"
            fa.write_text(">A\nACGT\n>B\nACGA\n>C\nTCGT\n>D\nTCGA\n", encoding="utf-8")
            reps = stratified_replicates(1)
            # Default mode runs CPU even when CUDA hardware is present; --device auto / --gpu enables GPU
            cfg_default = RunConfig(output_dir=root / "out_def", threads=2,
                                    quiet=True, tools=ToolPaths(supermuscle=mock_muscle))
            with patch("superphylo.config.available_gpu_ids", return_value=["0"]):
                self.assertEqual(cfg_default.resolve_msa_device(probe=True), "cpu")
            cfg = RunConfig(output_dir=root / "out_auto", requested_device="auto", threads=2,
                            quiet=True, tools=ToolPaths(supermuscle=mock_muscle))
            with patch("superphylo.config.available_gpu_ids", return_value=["0"]):
                self.assertEqual(cfg.resolve_msa_device(probe=True), "gpu")
                run_msa_ensemble(fa, root / "out_auto/msa", reps, cfg)
            self.assertIn(" -gpu", call_log.read_text(encoding="utf-8"))

            # Worker thread division avoids oversubscription when -t is omitted (including SLURM cgroups)
            with patch("superphylo.cli.available_cpu_count", return_value=16):
                plan = self._dry_run("-i", fa, "-o", root / "unused", "--device", "cpu", "--workers", 4)
            self.assertEqual(plan["threads"], 4)
            self.assertEqual(plan["worker_threads_total"], 16)
            with patch.dict(os.environ, {"SLURM_CPUS_PER_TASK": "6"}):
                self.assertLessEqual(available_cpu_count(), 6)

    def test_msa_preflight_heartbeat_report_lca_and_analyze_ebc_warning(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. --msa pre-flight catches mismatched IDs & unsafe Newick punctuation upfront
            m1, m2 = root / "m1.afa", root / "m2.afa"
            m1.write_text(">A\nACGT\n>B\nACGA\n>C\nTCGT\n>D\nTCGA\n", encoding="utf-8")
            m2.write_text(">A\nACGT\n>B\nACGA\n>C\nTCGT\n>E\nTCGA\n", encoding="utf-8")
            cfg = RunConfig(output_dir=root / "out_m", msa_inputs=[m1, m2], until="trim", tools=ToolPaths())
            with self.assertRaisesRegex(ValueError, "sequence ID mismatch"):
                run_pipeline(cfg)
            m2.write_text(">A:1\nACGT\n>B\nACGA\n>C\nTCGT\n>D\nTCGA\n", encoding="utf-8")
            cfg.msa_inputs = [m2]
            cfg.sanitize_ids = "never"
            with self.assertRaisesRegex(ValueError, "Unsafe Newick"):
                run_pipeline(cfg)
            cfg.sanitize_ids = "auto"

            # 2. Heartbeat logs progress & live log path for slow subprocesses
            log = root / "slow.log"
            err = io.StringIO()
            with redirect_stderr(err):
                run_command([sys.executable, "-c", "import time; time.sleep(0.18)"],
                            log_file=log, label="[test] slow", quiet=False, heartbeat_seconds=0.05)
            self.assertIn("Still running [test] slow", err.getvalue())
            self.assertIn(str(log), err.getvalue())

            # 3. `analyze` auto-detects EBC on consensus trees by default, and warns if explicit --support-kind sh is forced
            t_cons = root / "superphylo.nwk"
            t_rep = root / "rep.nwk"
            t_cons.write_text("(((A,B)1,(C,D)1)1,E,F);\n", encoding="utf-8")
            t_rep.write_text("(((A,B)0.95,(C,D)0.92)0.98,E,F);\n", encoding="utf-8")
            with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
                # Default --support-kind auto cleanly resolves superphylo.nwk as ebc with zero warning
                out_auto, err_auto = io.StringIO(), io.StringIO()
                with redirect_stdout(out_auto), redirect_stderr(err_auto):
                    rc = cli_main(["analyze", str(t_cons), "-r", str(t_rep), "-o", str(root / "ana_auto")])
                self.assertEqual(rc, 0)
                self.assertEqual(json.loads(out_auto.getvalue())["support_kind"], "ebc")
                self.assertNotIn("--support-kind ebc", err_auto.getvalue())

                # Explicit --support-kind sh on consensus tree still warns the user
                err_sh = io.StringIO()
                with redirect_stdout(io.StringIO()), redirect_stderr(err_sh):
                    rc = cli_main(["analyze", "--tree", str(t_cons), "--support-kind", "sh",
                                   "--replicates", str(t_rep), "-o", str(root / "ana_warn")])
                self.assertEqual(rc, 0)
                self.assertIn("--support-kind ebc", err_sh.getvalue())

                err_ebc = io.StringIO()
                with redirect_stdout(io.StringIO()), redirect_stderr(err_ebc):
                    rc = cli_main(["analyze", "--tree", str(t_cons), "--replicates", str(t_rep),
                                   "--support-kind", "ebc", "-o", str(root / "ana_ebc")])
                self.assertEqual(rc, 0)
                self.assertNotIn("--support-kind ebc", err_ebc.getvalue())

            # 4. Red-Flag table in report.md includes LCA Leaf Pair
            rf_dir = root / "diag_rf"
            rf_dir.mkdir()
            (rf_dir / "red_flags.tsv").write_text(
                "edge_id\tclade_size\trel_depth\tdepth_tier\tsh_support\texact_count\tebc\t"
                "traffic_light\tpert_tbe\tpert_tbe_tol\tmean_transfer\tbranch_length\tlca_leaf_a\tlca_leaf_b\n"
                "7\t5\t0.25\tdeep\t0.990\t1\t0.04\tRED_SH\t0.40\t0.10\t2.0\t0.1\tLeafA\tLeafB\n",
                encoding="utf-8",
            )
            rep_md = generate_markdown_report(
                {"diagnostics": {"n_leaves": 20, "n_replicates": 25, "n_target_splits": 17,
                                 "support_kind": "sh", "tiers": {}, "thresholds": {}}},
                root / "rf_report.md",
                diag_dir=rf_dir,
            ).read_text(encoding="utf-8")
            self.assertIn("LCA Leaf Pair", rep_md)
            self.assertIn("`LeafA` \\| `LeafB`", rep_md)

    def test_stop_codons_all_gap_trim_and_offline_nhx_export(self) -> None:
        diag = ToolPaths.discover().superphylo_diag
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. Protein trailing '*' stripped & internal '*' counted
            fa = root / "orfs.fa"
            fa.write_text(
                ">P1\nMKTLLV*\n>P2\nMKTLVV*\n>P3\nMK*LMV*\n>P4\nMKKLMV\n>P5\nMKTLLV\n",
                encoding="utf-8",
            )
            qc = run_input_qc(fa, root / "qc", dedup=True)
            self.assertEqual(qc["alphabet"], "protein")
            self.assertEqual(qc["n_trailing_stops_stripped"], 3)
            self.assertEqual(qc["n_internal_stops"], 1)
            # P1 ('MKTLLV*') stripped matches P5 ('MKTLLV') under --dedup!
            self.assertEqual(qc["n_dedup_dropped"], 1)
            cleaned = Path(qc["effective_fasta"]).read_text(encoding="utf-8")
            self.assertNotIn("MKTLLV*", cleaned)
            self.assertIn("MK*LMV\n", cleaned)

            # 2. All-gap fragment detection in both Python and C++ trimmers
            msa = root / "frag.afa"
            msa.write_text(
                ">S1\nAAAA----\n>S2\nAAAG----\n>S3\nAAAC----\n>S4\nAAAT----\n>FRAG\n----ACGT\n",
                encoding="utf-8",
            )
            for binary in ([None, diag] if diag else [None]):
                out_t = root / f"trim_{'cpp' if binary else 'py'}.afa"
                st = trim_alignment_gap(msa, out_t, max_gap_fraction=0.50, diag_bin=binary)
                self.assertEqual(st["kept_cols"], 4)
                self.assertEqual(st["n_all_gap_seqs"], 1)
                self.assertEqual(st["all_gap_ids"], ["FRAG"])

            # 3. Offline NHX tree export attaches [&&NHX:...] attributes onto target tree
            t = root / "target.nwk"
            t.write_text("((A:0.1,B:0.2)0.99:0.3,(C:0.1,D:0.2)0.95:0.4,E:0.5);\n", encoding="utf-8")
            r1 = root / "r1.nwk"
            r1.write_text("((A:0.1,C:0.2)0.99:0.3,(B:0.1,D:0.2)0.95:0.4,E:0.5);\n", encoding="utf-8")
            d_out = root / "diag"
            run_diagnostics(t, [t, r1], out_dir=d_out, support_kind="sh", diag_bin=diag)
            nhx_p = export_nhx_tree(t, d_out, root / "annotated.nhx")
            self.assertIsNotNone(nhx_p)
            nhx_txt = nhx_p.read_text(encoding="utf-8")
            self.assertIn("[&&NHX:", nhx_txt)
            self.assertIn("ebc=", nhx_txt)
            self.assertIn("light=", nhx_txt)
            self.assertAlmostEqual(normalized_rf(t, nhx_p), 0.0)

    @unittest.skipUnless(os.name == "posix", "POSIX engine stubs")
    def test_replicate_sharding_and_compact_work(self) -> None:
        tools = ToolPaths.discover()
        if not tools.supermre or not tools.superphylo_diag:
            self.skipTest("Build the native consensus and diagnostic tools first")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa, out = root / "seqs.fa", root / "shared_out"
            fa.write_text(">A\nMKTLLV\n>B\nMKTLVV\n>C\nMKTLMV\n>D\nMKKLMV\n", encoding="utf-8")
            calls = root / "calls"
            tools.supermuscle = root / "msa"
            tools.superfasttree = root / "sft"
            tools.supermuscle.write_text(
                "#!/bin/sh\ncase $1 in --version|-h) echo 'SuperMUSCLE 1.0.0 CPU_ONLY'; exit 0;; esac\n"
                f"echo msa >> '{calls}'\ncp \"$2\" \"$4\"\n"
            )
            tools.superfasttree.write_text(
                "#!/bin/sh\ncase $1 in --version) echo 'SuperFastTree 1.0.0'; exit 0;; esac\n"
                f"echo tree >> '{calls}'\n"
                "while [ \"$1\" != '-out' ]; do shift; done\n"
                "echo '((A:0.1,B:0.1)0.98:0.2,C:0.1,D:0.1);' > \"$2\"\n"
            )
            for p in (tools.supermuscle, tools.superfasttree):
                p.chmod(0o755)

            # Verify select_replicates validation
            reps = stratified_replicates(3)
            self.assertEqual([r.name for r in select_replicates(reps, "0,2", lambda r: r.name)],
                             ["none_0", "none_2"])
            self.assertEqual([r.name for r in select_replicates(reps, "0-1", lambda r: r.name)],
                             ["none_0", "none_1"])
            with self.assertRaises(ValueError):
                select_replicates(reps, "99", lambda r: r.name)

            # Run 3 independent SLURM-array-style shards into the same output directory
            for idx in ("0", "1", "none_2"):
                shard_cfg = RunConfig(input_fasta=fa, output_dir=out, tools=tools,
                                      replicates=3, replicate_filter=idx, threads=1, quiet=True)
                shard_res = run_pipeline(shard_cfg)
                self.assertEqual(shard_res["mode"], "shard")
                self.assertEqual(len(shard_res["tree_files"]), 1)
            self.assertFalse((out / "supplementary" / "summary.json").exists())
            self.assertEqual(calls.read_text().splitlines().count("msa"), 3)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 3)

            # Final merge run reuses all 3 cached shards + compacts trimmed MSAs + exports NHX
            merge_cfg = RunConfig(input_fasta=fa, output_dir=out, tools=tools,
                                  replicates=3, compact_work=True, threads=1, quiet=True)
            merged = run_pipeline(merge_cfg)
            self.assertEqual(calls.read_text().splitlines().count("msa"), 3)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 3)
            self.assertFalse(list((out / "work/msa/trimmed").glob("*.afa")))
            # Minimal default output: ONLY visualization/superphylo.nhx (no opt-in itol, dual-support, or single_tree)
            self.assertEqual([p.name for p in (out / "visualization").iterdir()], ["superphylo.nhx"])
            self.assertTrue((out / "visualization/superphylo.nhx").is_file())
            self.assertFalse((out / "supplementary/single_tree.nwk").exists())
            self.assertEqual(merged["nhx"], str(out / "visualization/superphylo.nhx"))
            # Subsequent resume after --compact-work still hits 100% cache!
            run_pipeline(merge_cfg)
            self.assertEqual(calls.read_text().splitlines().count("msa"), 3)
            self.assertEqual(calls.read_text().splitlines().count("tree"), 3)

    def test_p0_yellow_tbe_dual_support_rooting_colorstrips_and_taxa_summaries(self) -> None:
        tools = ToolPaths.discover()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            # 1. Exact midpoint & MinVar rooting + tolerant outgroup rooting
            asym = root / "asym.nwk"
            # Clock-like asymmetric tree: root at dist 2 from (A,B) and 3 from C,D gives root-to-tip = 3 everywhere
            asym.write_text("((A:1,B:1)0.95:2,C:3,D:3);\n", encoding="utf-8")
            mid_out = root / "mid.nwk"
            mv_out = root / "mv.nwk"
            r_mid = root_tree_midpoint(asym, mid_out)
            r_mv = root_tree_minvar(asym, mv_out)
            self.assertEqual(r_mid["method"], "midpoint")
            self.assertAlmostEqual(r_mid["diameter"], 6.0, places=5)
            self.assertAlmostEqual(normalized_rf(asym, mid_out), 0.0)
            self.assertEqual(r_mv["method"], "minvar")
            self.assertAlmostEqual(r_mv["root_to_tip_variance"], 0.0, places=6)
            self.assertAlmostEqual(r_mv["root_to_tip_mean"], 3.0, places=5)
            self.assertAlmostEqual(normalized_rf(asym, mv_out), 0.0)

            # Tolerant outgroup rooting handles non-monophyletic outgroup without crashing
            og_tree = root / "og.nwk"
            og_tree.write_text("((((A:0.1,B:0.1)0.9:0.1,F:0.1)0.9:0.1,X:0.1)0.8:0.3,(C:0.1,D:0.1)0.9:0.2,(E:0.2,G:0.2)0.9:0.2);\n",
                               encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "not monophyletic"):
                root_tree(og_tree, root / "strict_og.nwk", method="outgroup", outgroup=["C", "D", "X"])
            r_tol = root_tree(og_tree, root / "tol_og.nwk", method="outgroup-tolerant", outgroup=["C", "D", "X"])
            self.assertTrue(r_tol["rooted"])
            self.assertFalse(r_tol["monophyletic"])
            self.assertAlmostEqual(r_tol["outgroup_f1"], 0.8, places=4)
            self.assertEqual(r_tol["core_outgroup"], 2)
            self.assertAlmostEqual(normalized_rf(og_tree, root / "tol_og.nwk"), 0.0)

            # 2. P0-1 & P0-3 on toy_20seq: consensus yellow-split TBE, dual EBC/TBE tree,
            #    iTOL taxonomy colorstrips & minor-clade taxa summary in report.md
            if tools.supermre is not None and tools.superphylo_diag is not None:
                toy_dir = REPO_ROOT / "examples/toy_20seq"
                reps = sorted((toy_dir / "trees").glob("rep_*.nwk"))
                cons = root / "toy_cons.nwk"
                build_consensus(reps, cons, supermre_bin=tools.supermre)
                ana_out = root / "cons_ana"
                rc = cli_main([
                    "analyze", "--tree", str(cons), "--support-kind", "ebc",
                    "--replicates", *[str(p) for p in reps],
                    "--tax", str(toy_dir / "taxonomy.tsv"),
                    "--fasta", str(toy_dir / "seqs.fa"),
                    "--itol", "--dual-support",
                    "-o", str(ana_out), "-q",
                ])
                self.assertEqual(rc, 0)
                s = json.loads((ana_out / "supplementary" / "summary.json").read_text(encoding="utf-8"))
                # Yellow mid/deep splits on consensus now get Perturbation-TBE + rogue T20!
                self.assertGreater(s["diagnostics"]["tiers"]["deep"]["tbe_evaluated"], 0)
                rogue_txt = (ana_out / "supplementary" / "rogue_taxa.tsv").read_text(encoding="utf-8")
                self.assertIn("T20", rogue_txt)
                # Empty red_flags.tsv must NOT exist on EBC consensus analysis
                self.assertFalse((ana_out / "supplementary" / "red_flags.tsv").exists())
                # Dual EBC/TBE support tree exported under visualization/ with unchanged topology
                dual_p = Path(s["dual_support_tree"])
                self.assertEqual(dual_p.parent.name, "visualization")
                self.assertTrue(dual_p.is_file())
                self.assertAlmostEqual(normalized_rf(cons, dual_p), 0.0)
                self.assertRegex(dual_p.read_text(encoding="utf-8"), r"\d\.\d\d/\d\.\d\d")
                # iTOL taxonomy colorstrips exported per rank
                self.assertIn("tax_phylum_colorstrip", s["itol"])
                self.assertIn("tax_class_colorstrip", s["itol"])
                cs_txt = Path(s["itol"]["tax_phylum_colorstrip"]).read_text(encoding="utf-8")
                self.assertIn("DATASET_COLORSTRIP", cs_txt)
                self.assertIn("Phylum_A", cs_txt)
                # Report includes yellow-split TBE table, minor-clade taxa, and sequence QC cols
                rep_md = (ana_out / "report.md").read_text(encoding="utf-8")
                self.assertIn("Top Mid/Deep Yellow Splits with Perturbation-TBE", rep_md)
                self.assertIn("Minor-Clade Taxa", rep_md)
                self.assertIn("Phylum_C", rep_md)
                self.assertIn("QC Flag", rep_md)

                # Also check single-tree red-flag minor-clade taxa summary
                sing_out = root / "sing_ana"
                rc2 = cli_main([
                    "analyze", "--tree", str(reps[0]), "--support-kind", "sh",
                    "--replicates", *[str(p) for p in reps],
                    "--tax", str(toy_dir / "taxonomy.tsv"),
                    "-o", str(sing_out), "-q",
                ])
                self.assertEqual(rc2, 0)
                sing_md = (sing_out / "report.md").read_text(encoding="utf-8")
                self.assertIn("Minor-Clade Taxa", sing_md)
                self.assertIn("Phylum_A", sing_md)

    def test_p1_novel_placement_qc_seq_stats_and_analyze_shorthands(self) -> None:
        tools = ToolPaths.discover()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            # 1. P1-1: Novel/unclassified sequence placement across all 4 placement types
            tree = root / "mixed.nwk"
            tree.write_text(
                "(((((A1:0.1,A2:0.1)1.0:0.1,Q_NEST:0.1)0.95:0.1,(A3:0.1,A4:0.1)1.0:0.1)0.98:0.2,"
                "((B1:0.1,(B2:0.1,B3:0.1)1.0:0.1)0.99:0.1,Q_SIS:0.1)0.92:0.2)0.91:0.2,"
                "Q_AMB:0.1,((C1:0.1,C2:0.1)1.0:0.1,((N1:0.1,N2:0.1)0.95:0.1,N3:0.1)0.96:0.2)0.88:0.2);\n",
                encoding="utf-8",
            )
            tax = root / "partial_tax.tsv"
            tax.write_text(
                "leaf_id\tphylum\n"
                "A1\tPhylum_A\nA2\tPhylum_A\nA3\tPhylum_A\nA4\tPhylum_A\n"
                "B1\tPhylum_B\nB2\tPhylum_B\nB3\tPhylum_B\n"
                "C1\tPhylum_C\nC2\tPhylum_C\n"
                "Q_AMB\tunclassified\n",
                encoding="utf-8",
            )
            pl = evaluate_novel_placement_multi_rank(tree, tax, min_novel_size=3, out_dir=root / "pl")
            self.assertIsNotNone(pl)
            pinfo = pl["ranks"]["phylum"]
            self.assertEqual(pinfo["n_known_leaves"], 9)
            self.assertEqual(pinfo["n_query_leaves"], 6)
            self.assertEqual(pinfo["counts"]["crown_nested"], 1)
            self.assertEqual(pinfo["counts"]["sister_to_taxon"], 1)
            self.assertEqual(pinfo["counts"]["novel_clade"], 3)
            self.assertEqual(pinfo["counts"]["ambiguous_backbone"], 1)
            self.assertEqual(pinfo["n_novel_clades"], 1)
            self.assertEqual(pinfo["high_conf_novel_clades"], 1)
            rows = {r["leaf_id"]: r for r in csv.DictReader((root / "pl/placement_phylum.tsv").open(), delimiter="\t")}
            self.assertEqual((rows["Q_NEST"]["placement_type"], rows["Q_NEST"]["assigned_taxon"], rows["Q_NEST"]["confidence"]),
                             ("crown_nested", "Phylum_A", "HIGH"))
            self.assertEqual((rows["Q_SIS"]["placement_type"], rows["Q_SIS"]["assigned_taxon"], rows["Q_SIS"]["confidence"]),
                             ("sister_to_taxon", "Phylum_B", "HIGH"))
            self.assertEqual((rows["N1"]["placement_type"], rows["N1"]["confidence"]), ("novel_clade", "HIGH"))
            self.assertTrue(rows["N1"]["novel_clade_id"].startswith("Novel_phylum_"))
            self.assertEqual(rows["Q_AMB"]["placement_type"], "ambiguous_backbone")
            self.assertTrue((root / "pl/novel_clades_phylum.tsv").is_file())

            # 2. P1-2: QC seq_stats.tsv detects short fragments & high ambiguity
            fa = root / "qc_frag.fa"
            fa.write_text(
                ">S1\n" + "MKTLLVAGIL" * 10 + "\n"
                ">S2\n" + "MKTLLVAGIK" * 10 + "\n"
                ">S3\n" + "MKTLLVAGIR" * 10 + "\n"
                ">FRAG\n" + "MKTLLV" * 3 + "\n"
                ">AMBIG\n" + "XXXXXXXXXX" + "MKTLLVAGIL" * 9 + "\n",
                encoding="utf-8",
            )
            qc = run_input_qc(fa, root / "qc_out")
            self.assertEqual(qc["n_short_fragments"], 1)
            self.assertEqual(qc["n_high_ambig_seqs"], 1)
            st = load_seq_stats_tsv(Path(qc["seq_stats_tsv"]))
            self.assertTrue(st["FRAG"]["is_short_fragment"])
            self.assertFalse(st["S1"]["is_short_fragment"])
            self.assertGreaterEqual(st["AMBIG"]["ambig_frac"], 0.09)
            st_direct = compute_fasta_seq_stats(fa)
            self.assertTrue(st_direct["FRAG"]["is_short_fragment"])

            # 3. Simplified `superphylo analyze <run_dir>` shorthand auto-loads superphylo.nwk, replicates & seq_stats
            if tools.supermre is not None and tools.superphylo_diag is not None:
                toy_dir = REPO_ROOT / "examples/toy_20seq"
                reps = sorted((toy_dir / "trees").glob("rep_*.nwk"))
                mock_run = root / "mock_run"
                (mock_run / "work" / "trees").mkdir(parents=True)
                for rp in reps:
                    (mock_run / "work" / "trees" / rp.name).write_text(rp.read_text(encoding="utf-8"), encoding="utf-8")
                build_consensus(reps, mock_run / "superphylo.nwk", supermre_bin=tools.supermre)
                run_input_qc(toy_dir / "seqs.fa", mock_run / "work" / "qc")

                ana_from_dir = root / "ana_from_dir"
                self.assertEqual(cli_main([
                    "analyze", str(mock_run),
                    "--tax", str(toy_dir / "taxonomy.tsv"),
                    "-o", str(ana_from_dir), "-q",
                ]), 0)
                s = json.loads((ana_from_dir / "supplementary" / "summary.json").read_text(encoding="utf-8"))
                self.assertEqual(s["support_kind"], "ebc")
                self.assertEqual(s["diagnostics"]["n_replicates"], 6)
                self.assertIn("T20", (ana_from_dir / "supplementary" / "rogue_taxa.tsv").read_text(encoding="utf-8"))
                self.assertIn("QC Flag", (ana_from_dir / "report.md").read_text(encoding="utf-8"))

                # Positional tree + -r auto-detects SH on rep_0.nwk without --support-kind (and -r accepts a directory)
                ana_pos = root / "ana_pos"
                self.assertEqual(cli_main([
                    "analyze", str(reps[0]), "-r", str(toy_dir / "trees"),
                    "-o", str(ana_pos), "-q",
                ]), 0)
                sp = json.loads((ana_pos / "supplementary" / "summary.json").read_text(encoding="utf-8"))
                self.assertEqual(sp["support_kind"], "sh")
                self.assertGreater(sp["diagnostics"]["tiers"]["deep"]["red_sh"], 0)

                # Default -o Option A: run directory without -o writes to <run_dir>/analysis/
                (mock_run / "report.md").write_text("original report", encoding="utf-8")
                self.assertEqual(cli_main([
                    "analyze", str(mock_run), "--tax", str(toy_dir / "taxonomy.tsv"), "-q",
                ]), 0)
                self.assertTrue((mock_run / "analysis" / "report.md").is_file())
                self.assertEqual((mock_run / "report.md").read_text(encoding="utf-8"), "original report")

                # Directory of trees passed directly to analyze -> auto-builds SuperMRE consensus + diagnostics
                ana_trees = root / "ana_trees_dir"
                self.assertEqual(cli_main([
                    "analyze", str(toy_dir / "trees"),
                    "--tax", str(toy_dir / "taxonomy.tsv"),
                    "-o", str(ana_trees), "-q",
                ]), 0)
                self.assertTrue((ana_trees / "superphylo.nwk").is_file())
                self.assertTrue((ana_trees / "report.md").is_file())
                self.assertTrue((ana_trees / "visualization" / "annotated.nhx").is_file())
                sd = json.loads((ana_trees / "supplementary" / "summary.json").read_text(encoding="utf-8"))
                self.assertEqual(sd["support_kind"], "ebc")
                self.assertEqual(sd["supermre"]["n_trees"], 6)
                self.assertEqual(sd["diagnostics"]["n_replicates"], 6)

                # Re-analyzing the auto-consensus directory chains seamlessly via saved tree_files
                self.assertEqual(cli_main(["analyze", str(ana_trees), "-q"]), 0)
                self.assertTrue((ana_trees / "analysis" / "report.md").is_file())
                sd2 = json.loads((ana_trees / "analysis" / "supplementary" / "summary.json").read_text(encoding="utf-8"))
                self.assertEqual(sd2["diagnostics"]["n_replicates"], 6)

                # Multiple positional tree files -> auto-builds SuperMRE consensus
                ana_multi = root / "ana_multi"
                self.assertEqual(cli_main([
                    "analyze", *[str(p) for p in reps[:4]],
                    "-o", str(ana_multi), "-q",
                ]), 0)
                self.assertTrue((ana_multi / "superphylo.nwk").is_file())
                self.assertEqual(
                    json.loads((ana_multi / "supplementary" / "summary.json").read_text(encoding="utf-8"))["supermre"]["n_trees"],
                    4,
                )

    def test_p0_p1_taxonomy_bom_csv_overlap_nonfasta_msa_sanitize_and_tty_summary(self) -> None:
        tools = ToolPaths.discover()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            # 1. Non-FASTA format detection in QC and --msa mode
            for fname, content, expected_fmt in (
                ("aln.phy", " 4 8\nA ACGTACGT\nB ACGTACGA\nC TCGTACGT\nD TCGTACGA\n", "PHYLIP"),
                ("aln.nex", "#NEXUS\nBEGIN DATA;\nEND;\n", "NEXUS"),
                ("aln.sto", "# STOCKHOLM 1.0\nA ACGT\n//\n", "Stockholm"),
                ("aln.aln", "CLUSTAL W (1.81) multiple sequence alignment\n\nA ACGT\n", "Clustal"),
                ("reads.fq", "@read1\nACGT\n+\nIIII\n", "FASTQ"),
            ):
                p = root / fname
                p.write_text(content, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, expected_fmt):
                    run_input_qc(p, root / f"qc_{fname}")
                cfg_bad = RunConfig(output_dir=root / f"out_{fname}", msa_inputs=[p], until="trim", tools=ToolPaths())
                with self.assertRaisesRegex(ValueError, expected_fmt):
                    run_pipeline(cfg_bad)

            phy_dir = root / "phy_only"
            phy_dir.mkdir()
            (phy_dir / "rep1.phy").write_text("4 4\nA ACGT\nB ACGA\nC TCGT\nD TCGA\n", encoding="utf-8")
            with self.assertRaisesRegex(FileNotFoundError, "non-FASTA"):
                run_pipeline(RunConfig(output_dir=root / "out_phy_dir", msa_inputs=[phy_dir], until="trim", tools=ToolPaths()))

            # 2. Taxonomy with UTF-8 BOM + CSV + quoted comma + trailing spaces (both Python & C++)
            tree = root / "t.nwk"
            tree.write_text("((A1:0.1,A2:0.1)0.99:0.2,(B1:0.1,B2:0.1)0.98:0.2,U1:0.2);\n", encoding="utf-8")
            csv_bom = root / "tax_excel.csv"
            csv_bom.write_bytes(
                b"\xef\xbb\xbfleaf_id,phylum,class\r\n"
                b"A1 , \"Alpha, group 1\" , C1 \r\n"
                b"A2 , \"Alpha, group 1\" , C1 \r\n"
                b"B1,Beta,C2\r\n"
                b"B2,Beta,C2\r\n"
            )
            for backend_bin in ([None, tools.superphylo_diag] if tools.superphylo_diag else [None]):
                with patch.object(ToolPaths, "discover", return_value=ToolPaths()):
                    res_tax = evaluate_taxonomy_multi_rank(tree, csv_bom, diag_bin=backend_bin, quiet=True)
                self.assertEqual(res_tax["id_overlap"]["n_matched_leaves"], 4)
                self.assertEqual(res_tax["ranks"]["phylum"]["monophyletic"], 2)
                self.assertIn("Alpha, group 1", res_tax["ranks"]["phylum"]["per_taxon_f1"])
            if tools.superphylo_diag:
                direct = subprocess.run(
                    [str(tools.superphylo_diag), "taxonomy", "--tree", str(tree), "--tax", str(csv_bom), "--col", "phylum"],
                    capture_output=True, text=True, check=True,
                )
                self.assertIn("Alpha, group 1", json.loads(direct.stdout)["per_taxon_f1"])

            pl_csv = evaluate_novel_placement_multi_rank(tree, csv_bom)
            self.assertIsNotNone(pl_csv)
            self.assertEqual(pl_csv["ranks"]["phylum"]["n_query_leaves"], 1)
            self.assertEqual(pl_csv["ranks"]["phylum"]["n_known_leaves"], 4)

            # 3. Zero-overlap taxonomy emits clear warning in stderr & report.md and suppresses bogus placement
            bad_tax = root / "mismatch.tsv"
            bad_tax.write_text("leaf_id\tphylum\nX1\tP1\nX2\tP1\nX3\tP2\nX4\tP2\n", encoding="utf-8")
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                res_zero = evaluate_taxonomy_multi_rank(tree, bad_tax, diag_bin=tools.superphylo_diag, quiet=False)
            self.assertEqual(res_zero["id_overlap"]["n_matched_leaves"], 0)
            self.assertIn("matched 0/5 tree leaves", err_buf.getvalue())
            self.assertIsNone(evaluate_novel_placement_multi_rank(tree, bad_tax))
            rep_zero = generate_markdown_report(
                {"output_tree": str(tree), "root_method": "none", "taxonomy": res_zero},
                root / "zero_report.md",
            ).read_text(encoding="utf-8")
            self.assertIn("Taxonomy ID warning", rep_zero)
            self.assertIn("--root minvar", rep_zero)

            # 4. --msa mode automatically sanitizes and restores Newick-unsafe IDs
            if os.name == "posix" and tools.supermre and tools.superphylo_diag:
                m_uns = root / "msa_unsafe.afa"
                m_uns.write_text(
                    ">Virus|A:1\nACGT\n>Virus|B(2)\nACGA\n>Virus|C;3\nTCGT\n>Virus|D:4\nTCGA\n",
                    encoding="utf-8",
                )
                stub_sft = root / "stub_sft"
                stub_sft.write_text(
                    "#!/bin/sh\ncase $1 in --version) echo 'SuperFastTree 1.0.0'; exit 0;; esac\n"
                    "while [ \"$1\" != '-out' ]; do shift; done\n"
                    "echo '((SP0000001:0.1,SP0000002:0.1)0.99:0.2,SP0000003:0.1,SP0000004:0.1);' > \"$2\"\n",
                    encoding="utf-8",
                )
                stub_sft.chmod(0o755)
                msa_tools = ToolPaths(superfasttree=stub_sft, supermre=tools.supermre,
                                      superphylo_diag=tools.superphylo_diag)
                msa_out = root / "msa_san_out"
                msa_res = run_pipeline(RunConfig(
                    msa_inputs=[m_uns], output_dir=msa_out, tools=msa_tools,
                    threads=1, quiet=True,
                ))
                self.assertEqual(msa_res["root_method"], "none")
                self.assertEqual(
                    set(build_leaf_hash_map(msa_out / "superphylo.nwk")[0]),
                    {"Virus|A:1", "Virus|B(2)", "Virus|C;3", "Virus|D:4"},
                )
                self.assertIn("--root minvar", (msa_out / "report.md").read_text(encoding="utf-8"))

            # 5. Interactive TTY prints concise human summary; --json forces JSON even on a TTY
            class _TtyIO(io.StringIO):
                def isatty(self) -> bool:
                    return True

            tty_out = _TtyIO()
            with redirect_stdout(tty_out):
                self.assertEqual(cli_main(["check"]), 0)
            self.assertIn("environment check", tty_out.getvalue())
            self.assertNotIn("{", tty_out.getvalue())

            tty_json = _TtyIO()
            with redirect_stdout(tty_json):
                self.assertEqual(cli_main(["check", "--json"]), 0)
            self.assertEqual(json.loads(tty_json.getvalue())["superphylo_version"], __version__)

            tty_ana = _TtyIO()
            ana_dir = root / "tty_ana_out"
            with redirect_stdout(tty_ana):
                self.assertEqual(cli_main(["analyze", str(tree), "-o", str(ana_dir), "-q"]), 0)
            self.assertIn("SuperPhylo analyze complete", tty_ana.getvalue())
            self.assertIn("report.md", tty_ana.getvalue())

            tty_ana_json = _TtyIO()
            with redirect_stdout(tty_ana_json):
                self.assertEqual(cli_main(["analyze", str(tree), "-o", str(ana_dir), "-q", "--json"]), 0)
            self.assertEqual(json.loads(tty_ana_json.getvalue())["output_tree"], str(tree))

            # 6. Windows Conda Library/bin sibling discovery works without PATH activation
            conda_prefix = root / "conda_win"
            lib_bin = conda_prefix / "Library" / "bin"
            lib_bin.mkdir(parents=True)
            fake_py = conda_prefix / "python.exe"
            fake_py.write_bytes(b"")
            for exe_name in ("supermuscle.exe", "superfasttree.exe", "supermre.exe", "superphylo-diag.exe"):
                exe = lib_bin / exe_name
                exe.write_bytes(b"")
                exe.chmod(0o755)
            with patch("superphylo.config.REPO_ROOT", root / "isolated_repo"), \
                 patch("superphylo.config._is_windows", return_value=True), \
                 patch("superphylo.config.sys.executable", str(fake_py)), \
                 patch("superphylo.config.shutil.which", return_value=None), \
                 patch.dict(os.environ, {}, clear=True):
                win_tools = ToolPaths.discover()
            self.assertEqual(win_tools.supermuscle, (lib_bin / "supermuscle.exe").resolve())
            self.assertEqual(win_tools.superfasttree, (lib_bin / "superfasttree.exe").resolve())
            self.assertEqual(win_tools.supermre, (lib_bin / "supermre.exe").resolve())
            self.assertEqual(win_tools.superphylo_diag, (lib_bin / "superphylo-diag.exe").resolve())


if __name__ == "__main__":
    unittest.main()
