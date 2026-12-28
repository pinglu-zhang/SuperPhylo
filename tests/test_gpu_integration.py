# SPDX-License-Identifier: GPL-3.0-or-later
"""Live NVIDIA GPU integration tests for SuperPhylo.

Automatically runs when CUDA-enabled `supermuscle` and `superfasttree` plus a visible
NVIDIA GPU are available (`superphylo check` reports `ready_gpu=True`), and skips cleanly
on CPU-only hosts unless `SUPERPHYLO_REQUIRE_GPU=1` is set.
"""

from __future__ import annotations

import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from superphylo.cli import _detect_environment, main as cli_main  # noqa: E402


class SuperPhyloGpuIntegrationTest(unittest.TestCase):
    def _require_or_skip_gpu(self) -> dict:
        env_info = _detect_environment("superfasttree")
        if not env_info.get("ready_gpu"):
            msg = (
                "Live GPU integration test requires CUDA-enabled supermuscle + superfasttree "
                f"and a visible NVIDIA GPU (ready_gpu={env_info.get('ready_gpu')}, "
                f"gpus={env_info.get('hardware', {}).get('gpus')})"
            )
            if os.environ.get("SUPERPHYLO_REQUIRE_GPU") == "1":
                self.fail(msg)
            self.skipTest(msg)
        return env_info

    def test_live_gpu_run_cpu_default_and_fallback(self) -> None:
        self._require_or_skip_gpu()
        toy_dir = REPO_ROOT / "examples" / "toy_20seq"
        seqs_fa = toy_dir / "seqs.fa"
        tax_tsv = toy_dir / "taxonomy.tsv"

        with tempfile.TemporaryDirectory(prefix="sp_gpu_it_") as td:
            root = Path(td)

            # 1. Explicit --gpu uses CUDA for both MSA and ML tree inference
            gpu_out = root / "gpu_out"
            out_s, err_s = io.StringIO(), io.StringIO()
            with redirect_stdout(out_s), redirect_stderr(err_s):
                rc = cli_main([
                    "run", "-i", str(seqs_fa), "-o", str(gpu_out),
                    "-k", "3", "-t", "4", "--gpu", "--tax", str(tax_tsv), "--json",
                ])
            self.assertEqual(rc, 0, err_s.getvalue())
            gpu_cfg = json.loads((gpu_out / "work" / "run_config.json").read_text(encoding="utf-8"))
            self.assertEqual(gpu_cfg["requested_device"], "gpu")
            self.assertEqual(gpu_cfg["effective_device"], "gpu")
            self.assertEqual(gpu_cfg["msa_device"], "gpu")
            self.assertEqual(gpu_cfg["tree_device"], "gpu")
            self.assertTrue((gpu_out / "superphylo.nwk").is_file())
            self.assertTrue((gpu_out / "report.md").is_file())
            self.assertTrue((gpu_out / "visualization" / "superphylo.nhx").is_file())
            self.assertTrue((gpu_out / "supplementary" / "edges.tsv").is_file())
            # Confirm SuperFastTree actually ran on CUDA
            tree_log = (gpu_out / "work" / "logs" / "trees" / "none_0.log").read_text(encoding="utf-8")
            self.assertIn("with CUDA", tree_log)

            # 2. Option A `superphylo analyze <gpu_out>` preserves original report.md
            orig_report = (gpu_out / "report.md").read_text(encoding="utf-8")
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc_ana = cli_main(["analyze", str(gpu_out), "--tax", str(tax_tsv), "-q"])
            self.assertEqual(rc_ana, 0)
            self.assertTrue((gpu_out / "analysis" / "report.md").is_file())
            self.assertEqual((gpu_out / "report.md").read_text(encoding="utf-8"), orig_report)

            # 3. Default run (without --gpu) stays on CPU even when GPU hardware exists
            cpu_out = root / "cpu_out"
            out_c, err_c = io.StringIO(), io.StringIO()
            with redirect_stdout(out_c), redirect_stderr(err_c):
                rc_cpu = cli_main([
                    "run", "-i", str(seqs_fa), "-o", str(cpu_out),
                    "-k", "3", "-t", "4", "--json",
                ])
            self.assertEqual(rc_cpu, 0, err_c.getvalue())
            cpu_cfg = json.loads((cpu_out / "work" / "run_config.json").read_text(encoding="utf-8"))
            self.assertEqual(cpu_cfg["requested_device"], "cpu")
            self.assertEqual(cpu_cfg["effective_device"], "cpu")
            self.assertTrue((cpu_out / "superphylo.nwk").is_file())

            # 4. --gpu with CUDA_VISIBLE_DEVICES="" falls back cleanly to CPU
            fb_out = root / "fb_out"
            out_f, err_f = io.StringIO(), io.StringIO()
            with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": ""}):
                with redirect_stdout(out_f), redirect_stderr(err_f):
                    rc_fb = cli_main([
                        "run", "-i", str(seqs_fa), "-o", str(fb_out),
                        "-k", "3", "-t", "4", "--gpu", "--json",
                    ])
            self.assertEqual(rc_fb, 0, err_f.getvalue())
            fb_cfg = json.loads((fb_out / "work" / "run_config.json").read_text(encoding="utf-8"))
            self.assertEqual(fb_cfg["requested_device"], "gpu")
            self.assertEqual(fb_cfg["effective_device"], "cpu")
            self.assertTrue((fb_out / "superphylo.nwk").is_file())


if __name__ == "__main__":
    unittest.main()
